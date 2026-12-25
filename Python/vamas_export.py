# XPS vamas format conversion into tab-delimited text files
import os
import vamas


def list_vms(filePath):
	"""Convert every block of a VAMAS file into a two-column, tab-delimited
	text file next to the .vms file. Returns the list of written paths."""
	vamas1 = vamas.VAMAS(filePath)

	print(str(vamas1.header.format))
	print('Number of blocks: ' + str(vamas1.header.num_blocks))

	dir = os.path.dirname(filePath)
	fileName = os.path.splitext(os.path.basename(filePath))[0]
	list_file = []
	for p, block in enumerate(vamas1.blocks, 1):
		id = ''.join(e for e in (block.sample + block.name) if e.isalnum())
		ElemD = ''.join(e for e in (block.species + block.transition) if e.isalnum())
		tfilePath = os.path.join(dir, fileName + '_' + id + '_' + ElemD + '.txt')
		print(str(p) + ' : ' + str(id) + ' -> ' + tfilePath)
		numData = int(float(block.num_ordinate_values) / float(block.num_corresponding_variables))
		if vamas1.header.scan_mode != 'REGULAR':
			print('Block ' + str(p) + ': irregular scan mode is not supported, skipped.')
			continue
		label = block.abscissa_label.lower()
		if 'binding' in label:
			strMode = 'BE/eV'
		elif 'kinetic' in label:
			strMode = 'KE/eV'
		elif 'photon' in label:
			strMode = 'PE/eV'
		else:
			strMode = block.abscissa_label + '/' + block.abscissa_units

		if block.technique in ['XPS', 'UPS'] and hasattr(block, 'binding_axis'):
			lines = ['BE/eV' + '\t' + 'PE: ' + str(block.source_energy) + ' eV']
			xs = block.binding_axis
		else:
			lines = [strMode + '\t' + 'EE: ' + str(block.source_energy) + ' eV']
			xs = block.axis
		for j in range(numData):
			lines.append(str(xs[j]) + '\t' + str(block.data[0][j]))
		with open(tfilePath, 'w', encoding='utf-8', newline='\n') as file:
			file.write('\n'.join(lines) + '\n')
		list_file.append(tfilePath)

	return list_file
