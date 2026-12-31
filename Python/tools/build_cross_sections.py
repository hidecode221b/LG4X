"""Pack the WebCross files of EX3ms (database.zip -> WebCross/<element><level>.txt) into one LG4X table.

    python tools/build_cross_sections.py <WebCross folder>

Input:  one file per subshell, tab-separated: photon energy (eV), cross-section (Mb), ..., column 5 the
        asymmetry parameter beta (length form, the columns EX3ms uses)
Output: lg4x/data/cross_sections.txt, one line per subshell:  C 1s <tab> 295:0.9132:2 <space> 300:0.8591:2 ...
        (energy:sigma:beta)
Only the levels that LG4X knows (library.LINES) are kept.  Rows are sorted; repeated energies are dropped."""
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from lg4x import library  # noqa: E402

HEADER = """# Atomic subshell photoionization: photon energy (eV):cross-section (Mb):asymmetry parameter beta
# J.J. Yeh and I. Lindau, At. Data Nucl. Data Tables 32, 1-155 (1985); J.J. Yeh, Atomic Calculation of
# Photoionization Cross-Sections and Asymmetry Parameters, Gordon and Breach (1993).
# From Elettra WebCrossSections (https://vuo.elettra.eu/services/elements/WebElements.html) through the EX3ms database.
"""


def main(folder):
    out, missing = [], []
    for name in library.LINES:
        path = os.path.join(folder, name.replace(' ', '').lower() + '.txt')
        if not os.path.exists(path):
            missing.append(name)
            continue
        points = {}
        with open(path, encoding='utf-8', errors='replace') as f:
            for row in f:
                try:
                    v = [float(t) for t in row.split()]
                    e, s, b = v[0], v[1], v[4]
                except (ValueError, IndexError):
                    continue
                points.setdefault(e, (s, b))
        out.append(name + '\t' + ' '.join(f'{e:g}:{points[e][0]:g}:{points[e][1]:g}' for e in sorted(points)))
    target = os.path.join(ROOT, 'lg4x', 'data', 'cross_sections.txt')
    with open(target, 'w', encoding='utf-8', newline='\n') as f:
        f.write(HEADER + '\n'.join(out) + '\n')
    print(f'{len(out)} levels written to {target}; missing: {missing or "none"}')


if __name__ == '__main__':
    main(sys.argv[1])
