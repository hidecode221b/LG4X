"""
xps_formats.py -- readers for instrument data files, for LG4X.

Supported (validated against example files, see test_formats.py):

    SPECS SpecsLab Prodigy  .xy    text export; regions / cycles / scans
    PHI MultiPak            .spe   text header + binary data (PC little-endian
                                   float32 and UNIX big-endian float64)
    Thermo Avantage         .vgd   OLE compound document (needs `olefile`)
    Thermo Avantage         .xls/.xlsx  Excel export, one sheet per spectrum ('Kinetic Energy (E)' or
                                   'Binding Energy (E)' column, 'Counts / s' column(s), acquisition
                                   parameters beside it); needs `xlrd` (.xls) or `openpyxl` (.xlsx)
    generic two-column      .xy/.dat/.txt  (with '#' comments)

VAMAS (.vms/.npl) is handled by vamas.py / vamas_export.py.

Every reader returns a list of Spectrum objects.  ``convert_file`` writes each
spectrum as a two-column, tab-delimited text file in the format LG4X already
reads (header 'BE/eV<TAB>PE: <hv> eV', binding energy, intensity), next to the
source file (or into a temporary folder when that is not writable), and returns
the paths.

Energy conversion:  BE = hv - KE - WF  (WF = analyser / effective work function
given in the file; Prodigy 'Eff. Workfunction', Avantage 'ChamberWorkFunction').
When the photon energy is unknown, kinetic-energy data are written unchanged
with a 'KE/eV' header.

Intensity units are taken as stored: PHI '.spe' stores counts per second
('c/s'), Prodigy states its unit in 'ColumnLabels', and Avantage '.vgd' does not
state it.  Poisson weighting in LG4X assumes raw counts.
"""

import os
import re
import struct
import tempfile

import numpy as np


class Spectrum:
    def __init__(self, name, x, y, axis='BE', hv=None, wf=None, meta=None):
        self.name = name
        self.x = np.asarray(x, dtype=float)
        self.y = np.asarray(y, dtype=float)
        self.axis = axis            # 'BE' or 'KE'
        self.hv = hv
        self.wf = wf
        self.meta = meta or {}

    def binding_energy(self):
        """(x, axis) with x converted to BE when possible."""
        if self.axis == 'BE':
            return self.x, 'BE'
        if self.hv is not None:
            return self.hv - self.x - (self.wf or 0.0), 'BE'
        return self.x, 'KE'

    def __repr__(self):
        return f'<Spectrum {self.name}: {len(self.x)} pts, {self.axis}, hv={self.hv}>'


class FormatError(Exception):
    pass


def _clean(s):
    return ''.join(c for c in str(s) if c.isalnum() or c in '-_.') or 'spectrum'


# ==========================================================================
# SPECS Prodigy .xy
# ==========================================================================
def is_prodigy_xy(path):
    try:
        with open(path, 'r', encoding='utf-8', errors='replace') as f:
            head = f.read(4000)
    except OSError:
        return False
    return 'SpecsLab Prodigy' in head or ('# Region:' in head and '# ColumnLabels:' in head)


def read_prodigy_xy(path):
    """SpecsLab Prodigy .xy export.

    Header lines '# Key: value' set (and later override) acquisition values;
    each data block follows '# Cycle: c, Curve: k[, Scan: s]' and
    '# ColumnLabels: ...'.  Scans of the same region/cycle/curve are averaged
    (the stored unit is usually counts/s, so averaging keeps the unit);
    different cycles and curves become separate spectra.
    """
    meta = {}
    blocks = []               # (region, group, cycle, curve, scan, meta-snapshot, rows)
    cur = None
    with open(path, 'r', encoding='utf-8', errors='replace') as f:
        for raw in f:
            line = raw.strip()
            if not line:
                cur = None
                continue
            if line.startswith('#'):
                body = line[1:].strip()
                m = re.match(r'Cycle:\s*(\d+)\s*,\s*Curve:\s*(\d+)(?:\s*,\s*Scan:\s*(\d+))?', body)
                if m:
                    cur = [meta.get('Region', 'region'), meta.get('Group', ''), int(m.group(1)), int(m.group(2)),
                           int(m.group(3)) if m.group(3) is not None else 0, dict(meta), []]
                    blocks.append(cur)
                    continue
                if ':' in body:
                    k, v = body.split(':', 1)
                    meta[k.strip()] = v.strip()
                continue
            if cur is None:
                continue
            parts = line.replace(',', ' ').split()
            try:
                cur[6].append((float(parts[0]), float(parts[1])))
            except (ValueError, IndexError):
                continue

    groups = {}
    for region, group, cyc, curve, scan, m, rows in blocks:
        if not rows:
            continue
        groups.setdefault((region, group, cyc, curve), []).append((m, np.array(rows)))
    if not groups:
        raise FormatError('no data blocks found')

    n_cyc = {}
    for (region, group, cyc, curve) in groups:
        n_cyc.setdefault((region, group), set()).add((cyc, curve))
    out = []
    for (region, group, cyc, curve), scans in groups.items():
        m, first = scans[0]
        x = first[:, 0]
        same = [a[:, 1] for _, a in scans if len(a) == len(x) and np.allclose(a[:, 0], x)]
        y = np.mean(same, axis=0)
        axis = 'BE' if 'binding' in m.get('Energy Axis', 'Kinetic Energy').lower() else 'KE'
        hv = _float(m.get('Excitation Energy'))
        wf = _float(m.get('Eff. Workfunction'), 0.0)
        name = region
        if len(n_cyc[(region, group)]) > 1:
            name += f'_c{cyc}' + (f'k{curve}' if curve else '')
        meta_out = dict(m, scans_averaged=len(same), unit=m.get('ColumnLabels', ''))
        out.append(Spectrum(name, x, y, axis, hv, wf, meta_out))
    return out


def _float(s, default=None):
    try:
        return float(str(s).split()[0])
    except (ValueError, IndexError, TypeError):
        return default


# ==========================================================================
# PHI MultiPak .spe
# ==========================================================================
def read_phi_spe(path):
    """PHI MultiPak spectrum file (.spe).

    Layout: ASCII header 'SOFH' ... 'EOFH', then a binary block:
        16-byte block header: int32 [1, n_regions, n_regions*96, 16]
        n_regions x 96-byte descriptors: region number at byte 0, number of
            points at byte 20, data type tag ('f4' float32 / 'f8' float64) at
            byte 72, followed by int32 data length and data offset (bytes,
            relative to the start of the binary block)
        data arrays.
    Byte order: little-endian ('Platform: PC') or big-endian ('Platform:
    UNIX'), detected from the block header.  The energy axis comes from the
    'SpectralRegDef:' header lines (binding energy start and step).
    """
    with open(path, 'rb') as f:
        b = f.read()
    i = b.find(b'EOFH')
    if not b.startswith(b'SOFH') or i < 0:
        raise FormatError('not a PHI MultiPak file (SOFH/EOFH header missing)')
    hdr = b[:i].decode('latin1')
    j = b.index(b'\n', i) + 1
    data = b[j:]
    keys = {}
    for line in hdr.splitlines():
        if ':' in line:
            k, v = line.split(':', 1)
            keys.setdefault(k.strip(), v.strip())
    if keys.get('FileType', 'SPECTRUM').upper() != 'SPECTRUM':
        raise FormatError(f"PHI file type '{keys.get('FileType')}' is not supported (only SPECTRUM)")
    if len(data) < 16:
        raise FormatError('binary data block missing')
    end = '<' if struct.unpack('<i', data[:4])[0] == 1 else '>'
    if struct.unpack(end + 'i', data[:4])[0] != 1:
        raise FormatError('unexpected binary header')
    _, nreg, dsize, hsize = struct.unpack(end + '4i', data[:16])
    desc_len = dsize // nreg if nreg else 96

    regdefs = {}
    for line in hdr.splitlines():
        if line.startswith('SpectralRegDef:'):
            f_ = line.split(':', 1)[1].split()
            regdefs[int(f_[0])] = f_

    hv = None
    m = re.search(r'XraySource:\s*\S+\s+([0-9.]+)', hdr)
    if m:
        hv = float(m.group(1))
    tech = keys.get('Technique', 'XPS')
    out = []
    for r in range(nreg):
        d = data[hsize + desc_len * r: hsize + desc_len * (r + 1)]
        reg_no = struct.unpack(end + 'i', d[:4])[0]
        npts = struct.unpack(end + 'i', d[20:24])[0]
        k = max(d.find(b'f4'), d.find(b'f8'))
        if k < 0:
            raise FormatError(f'region {reg_no}: data type tag not found')
        dt = d[k:k + 2].decode()
        ln, off = struct.unpack(end + '2i', d[k + 4:k + 12])
        arr = np.frombuffer(data[off:off + ln], dtype=end + dt).astype(float)
        f_ = regdefs.get(reg_no)
        if f_ is None:
            raise FormatError(f'no SpectralRegDef for region {reg_no}')
        name, n_hdr, step, start = f_[2], int(f_[4]), float(f_[5]), float(f_[6])
        if n_hdr != npts:
            raise FormatError(f'region {name}: {npts} points in data, {n_hdr} in header')
        x = start + step * np.arange(npts)
        n_arr = len(arr) // npts
        if n_arr < 1:
            raise FormatError(f'region {name}: data shorter than expected')
        for a in range(n_arr):
            nm = name if n_arr == 1 else f'{name}_{a + 1}'
            out.append(Spectrum(nm, x, arr[a * npts:(a + 1) * npts], 'BE' if tech in ('XPS', 'UPS') else 'KE',
                                hv, None, {'technique': tech, 'unit': 'c/s', 'pass_energy': f_[11] if len(f_) > 11 else ''}))
    return out


# ==========================================================================
# Thermo Avantage .vgd
# ==========================================================================
def _ole_propset(raw):
    """Minimal MS-OLEPS reader: returns {name: value} of the first section."""
    off = struct.unpack('<I', raw[44:48])[0]
    _, nprop = struct.unpack('<II', raw[off:off + 8])
    entries = [struct.unpack('<II', raw[off + 8 + 8 * k: off + 16 + 8 * k]) for k in range(nprop)]
    names, vals = {}, {}
    for pid, poff in entries:
        p = off + poff
        if pid == 0:                                  # dictionary
            n = struct.unpack('<I', raw[p:p + 4])[0]
            q = p + 4
            for _ in range(n):
                i2, ln = struct.unpack('<II', raw[q:q + 8])
                q += 8
                names[i2] = raw[q:q + 2 * ln].decode('utf-16-le', 'replace').rstrip('\x00')
                q += 2 * ln
                q += (-q) % 4
            continue
        vt = struct.unpack('<H', raw[p:p + 2])[0]
        d = raw[p + 4:]
        try:
            if vt == 5:
                v = struct.unpack('<d', d[:8])[0]
            elif vt == 4:
                v = struct.unpack('<f', d[:4])[0]
            elif vt in (3, 22):
                v = struct.unpack('<i', d[:4])[0]
            elif vt == 2:
                v = struct.unpack('<h', d[:2])[0]
            elif vt == 11:
                v = bool(struct.unpack('<h', d[:2])[0])
            elif vt == 31:
                ln = struct.unpack('<I', d[:4])[0]
                v = d[4:4 + 2 * ln].decode('utf-16-le', 'replace').rstrip('\x00')
            elif vt == 30:
                ln = struct.unpack('<I', d[:4])[0]
                v = d[4:4 + ln].decode('latin1').rstrip('\x00')
            else:
                continue
        except struct.error:
            continue
        vals[pid] = v
    return {names.get(k, k): v for k, v in vals.items()}


def read_vgd(path):
    """Thermo Avantage single-spectrum file (.vgd, OLE compound document).

    Streams used:  'VGData' (float64 intensities), 'VGSpaceAxes' (int32 number
    of points at byte 26, float64 start and step at bytes 30 and 38), and the
    property-set stream holding 'SourceEnergy', 'ChamberWorkFunction',
    'EnergyScale' (0 = kinetic energy), 'PassEnergy', 'Scans'.
    """
    try:
        import olefile
    except ImportError:
        raise FormatError('reading .vgd needs the olefile package:  pip install olefile')
    if not olefile.isOleFile(path):
        raise FormatError('not an OLE compound file')
    with olefile.OleFileIO(path) as o:
        if not o.exists('VGData') or not o.exists('VGSpaceAxes'):
            raise FormatError('VGData / VGSpaceAxes streams not found (not a spectrum .vgd?)')
        y = np.frombuffer(o.openstream('VGData').read(), '<f8').astype(float)
        sa = o.openstream('VGSpaceAxes').read()
        n = struct.unpack('<i', sa[26:30])[0]
        start, step = struct.unpack('<2d', sa[30:46])
        if n != len(y):
            raise FormatError(f'axis has {n} points but data {len(y)}: unsupported VGD layout '
                              '(multi-dimensional data?)')
        props = {}
        for entry in o.listdir(streams=True):
            nm = entry[-1]
            if nm.startswith('\x05') and 'SummaryInformation' not in nm:
                try:
                    p = _ole_propset(o.openstream(entry).read())
                except Exception:
                    continue
                if 'SourceEnergy' in p:
                    props = p
                    break
    hv = props.get('SourceEnergy')
    wf = props.get('ChamberWorkFunction')                # None when the file does not say
    axis = 'KE' if int(props.get('EnergyScale', 0)) == 0 else 'BE'
    x = start + step * np.arange(n)
    name = os.path.splitext(os.path.basename(path))[0]
    meta = {k: props[k] for k in ('PassEnergy', 'Scans', 'DwellTime', 'LensMode', 'Instrument') if k in props}
    if props.get('DwellTime') and props.get('Scans'):
        meta['count_time'] = float(props['DwellTime']) * float(props['Scans'])     # Avantage stores counts / s
    return [Spectrum(name, x, y, axis, hv, wf, meta)]


# ==========================================================================
# Thermo Avantage Excel export (.xls / .xlsx)
# ==========================================================================
def _excel_sheets(path):
    """[(sheet name, rows as lists of cell values)] of an .xls or .xlsx workbook."""
    ext = os.path.splitext(path)[1].lower()
    if ext == '.xlsx' or ext == '.xlsm':
        try:
            import openpyxl
        except ImportError:
            raise FormatError('reading .xlsx needs the openpyxl package:  pip install openpyxl')
        wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
        out = [(ws.title, [['' if v is None else v for v in row] for row in ws.iter_rows(values_only=True)])
               for ws in wb.worksheets]
        wb.close()
        return out
    try:
        import xlrd
    except ImportError:
        raise FormatError('reading .xls needs the xlrd package:  pip install xlrd')
    try:
        wb = xlrd.open_workbook(path, on_demand=True)
    except xlrd.XLRDError as e:
        raise FormatError(f'not an Excel workbook ({e})')
    out = []
    for sh in wb.sheets():
        out.append((sh.name, [sh.row_values(r) for r in range(sh.nrows)]))
    wb.release_resources()
    return out


def _seconds(text):
    """'2 mins 55.5 secs' / '1 hr 3 mins' / '12.0 s' -> seconds (None if not understood)."""
    t = str(text).lower()
    total, found = 0.0, False
    for num, unit in re.findall(r'([0-9.]+)\s*(h|hr|hrs|hour|hours|m|min|mins|minute|minutes|s|sec|secs|second|seconds)\b', t):
        total += float(num) * (3600 if unit.startswith('h') else 60 if unit.startswith('m') else 1)
        found = True
    if not found:
        try:
            return float(t)
        except ValueError:
            return None
    return total


def photon_energy_hint(*texts):
    """A photon energy written in a file or folder name, e.g. 'XPS_G2_PE700eV' or 'hv=650 eV' (None if none).

    Only a hint for the user to confirm: 'PE' immediately followed by a number is read as photon energy, as in
    the BL3.2Ua folder names; 'Pass Energy 50 eV' is not matched."""
    for t in texts:
        m = re.search(r'(?:h\s*nu|hv|h\u03bd|photon[ _-]?energy|(?<![A-Za-z])PE)[ _=:-]*([0-9]{2,5}(?:\.[0-9]+)?)\s*eV',
                      str(t), re.I)
        if m:
            return float(m.group(1))
    return None


def is_avantage_excel(path):
    return os.path.splitext(path)[1].lower() in ('.xls', '.xlsx', '.xlsm')


def read_avantage_excel(path):
    """Spectra exported from Thermo Avantage to Excel: one spectrum per sheet (more if a sheet has several
    intensity columns, e.g. a depth profile).  Sheets without an energy column ('Titles', empty) are skipped.

    Layout (rows counted from 0): a cell 'Kinetic Energy (E)' or 'Binding Energy (E)' in column A; the next row
    holds the units ('eV' under the energy, 'Counts / s' over each intensity column); numbers follow until the
    first empty energy cell.  The 'Acquisition Parameters' block beside the data gives the scans, steps, total
    acquisition time, lens and analyser mode.

    The photon energy is not part of this export: kinetic-energy spectra come back with ``hv = None`` and
    ``meta['hv_hint']`` holding a photon energy found in the file or folder names, for the user to confirm.
    Intensities are kept as exported (counts per second).  ``meta['count_time']`` = total acquisition time /
    number of energy steps = dwell time x scans, in seconds, so that counts ~ intensity x count_time
    (used for counting-statistics weighting)."""
    sheets = _excel_sheets(path)
    stem = os.path.splitext(os.path.basename(path))[0]
    out = []
    for name, rows in sheets:
        head = None
        for r, row in enumerate(rows[:60]):
            c0 = str(row[0]).strip().lower() if row else ''
            if c0.startswith('kinetic energy') or c0.startswith('binding energy'):
                head = r
                break
        if head is None or head + 2 >= len(rows):
            continue
        axis = 'KE' if str(rows[head][0]).strip().lower().startswith('kinetic') else 'BE'
        units = rows[head + 1]
        cols = [c for c in range(1, len(units)) if str(units[c]).strip()]
        data = []
        for row in rows[head + 2:]:
            if not row or row[0] == '' or row[0] is None:
                break
            try:
                data.append([float(row[0])] + [float(row[c]) if c < len(row) and row[c] != '' else np.nan for c in cols])
            except (TypeError, ValueError):
                break
        if len(data) < 5:
            continue
        a = np.array(data, float)
        if not cols:                                            # no unit labels: take the first numeric column
            raise FormatError(f'sheet {name}: no intensity column found')
        # acquisition parameters: 'Parameter' label, value one column to the right
        params, desc = {}, ''
        for r, row in enumerate(rows[:head]):
            for c, v in enumerate(row):
                sv = str(v).strip()
                if sv == 'Acquisition Parameters :':
                    for rr in range(r + 2, head):
                        if c + 1 < len(rows[rr]) and str(rows[rr][c]).strip():
                            params[str(rows[rr][c]).strip()] = rows[rr][c + 1]
                if sv == 'Experiment Descriptions :' and r + 2 < len(rows) and c < len(rows[r + 2]):
                    desc = str(rows[r + 2][c]).strip()
        src = ''
        for row in rows[:head]:
            for v in row:
                if isinstance(v, str) and re.search(r'\.vgd\b', v, re.I):
                    src = v.strip()
        meta = {'format': 'Avantage Excel', 'sheet': name, 'unit': str(units[cols[0]]).strip()}
        for key, nm in (('Number of Scans', 'Scans'), ('Lens Mode', 'LensMode'), ('Analyser Mode', 'AnalyserMode'),
                        ('Energy Step Size', 'StepSize'), ('Total acquisition time', 'AcquisitionTime')):
            if key in params:
                meta[nm] = params[key]
        m = re.search(r'pass energy\s*([0-9.]+)', str(params.get('Analyser Mode', '')), re.I)
        if m:
            meta['PassEnergy'] = float(m.group(1))
        tt = _seconds(params.get('Total acquisition time', ''))
        if tt and len(a) > 1 and 'count' in meta['unit'].lower() and '/' in meta['unit']:
            meta['count_time'] = tt / len(a)
        if desc:
            meta['Description'] = desc
        if src:
            meta['VGD'] = src
        hint = photon_energy_hint(desc, src, path)
        if hint and axis == 'KE':
            meta['hv_hint'] = hint
        for k, c in enumerate(cols):
            label = name if len(cols) == 1 else f'{name} {str(rows[head][c]).strip() or k + 1}'
            ok = np.isfinite(a[:, k + 1])
            out.append(Spectrum(label, a[ok, 0], a[ok, k + 1], axis, None, None, dict(meta, workbook=stem)))
    if not out:
        raise FormatError('no Avantage spectrum sheets found (a sheet needs a "Kinetic Energy" or '
                          '"Binding Energy" column)')
    return out


# ==========================================================================
# generic two-column text
# ==========================================================================
def read_generic_xy(path):
    a = np.loadtxt(path, comments='#', usecols=(0, 1), ndmin=2)
    x = a[:, 0]
    return [Spectrum(os.path.splitext(os.path.basename(path))[0], x, a[:, 1],
                     'BE' if x[0] > x[-1] else 'KE')]


# ==========================================================================
# dispatch and conversion
# ==========================================================================
def read_any(path):
    ext = os.path.splitext(path)[1].lower()
    if is_avantage_excel(path):                                   # .xls is an OLE file too: test it first
        return read_avantage_excel(path)
    with open(path, 'rb') as f:
        magic = f.read(8)
    if magic.startswith(b'SOFH'):
        return read_phi_spe(path)
    if magic == b'\xd0\xcf\x11\xe0\xa1\xb1\x1a\xe1':           # OLE compound file
        return read_vgd(path)
    if ext in ('.xy', '.txt', '.dat') and is_prodigy_xy(path):
        return read_prodigy_xy(path)
    if ext in ('.spe',):
        return read_phi_spe(path)
    if ext in ('.vgd',):
        return read_vgd(path)
    if ext in ('.xy', '.dat', '.txt'):
        return read_generic_xy(path)
    raise FormatError(f'unknown file format: {ext}')


def _out_dir(path):
    d = os.path.dirname(os.path.abspath(path))
    if os.access(d, os.W_OK):
        return d
    d = os.path.join(tempfile.gettempdir(), 'LG4X_import')
    os.makedirs(d, exist_ok=True)
    return d


def convert_file(path):
    """Read an instrument file and write LG4X two-column text files.

    Returns (list of written paths, list of Spectrum)."""
    spectra = read_any(path)
    d = _out_dir(path)
    stem = os.path.splitext(os.path.basename(path))[0]
    ext = os.path.splitext(path)[1].lower().lstrip('.')
    written, used = [], set()
    for s in spectra:
        x, axis = s.binding_energy()
        base = f'{_clean(stem)}_{_clean(s.name)}_{ext}'
        nm, k = base, 2
        while nm in used:
            nm, k = f'{base}_{k}', k + 1
        used.add(nm)
        fn = os.path.join(d, nm + '.txt')
        head = ('BE/eV' if axis == 'BE' else 'KE/eV') + ('\tPE: ' + f'{s.hv:g}' + ' eV' if s.hv else '')
        with open(fn, 'w', encoding='utf-8', newline='\n') as f:
            f.write(head + '\n')
            for xi, yi in zip(x, s.y):
                f.write(f'{xi:.6f}\t{yi:.6g}\n')
        written.append(fn)
    return written, spectra
