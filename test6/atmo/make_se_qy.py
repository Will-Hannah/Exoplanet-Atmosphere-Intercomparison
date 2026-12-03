import os
import numpy as np

chemical_network = 'SNCHO_photo_network_2025.txt'
output_dir = 'atmo_photo'

grid = np.arange(1, 901)
fine = 0.5 + 0.01 * (np.arange(len(grid) * 100) + 0.5)

def average(values):
    return values.reshape(len(grid), 100).mean(axis = 1)

def read_csv(filename):
    data = np.nan_to_num(np.genfromtxt(filename, delimiter = ',', comments = '#'))
    return data[np.argsort(data[:, 0 ])]

def write_atmo(filename, values):
    values = np.where(values < 1e-99, 0, values)
    with open(filename, 'w') as f:
        for wavelength, v in zip(grid, values):
            f.write(f' {wavelength:7.1f} { v:11.5e}\n')

# VULCAN's photolysis branches
branches = {}
in_photo = False
for line in open(chemical_network):
    if line.startswith('# photo disscoiation'):
        in_photo = True
    elif in_photo and not line.startswith('#') and line.strip():
        molecule, branch = line.split(']')[1].split()[:2]
        branches.setdefault(molecule, []).append(int(branch))

os.makedirs(output_dir, exist_ok = True)

for molecule, numbers in branches.items():
    cross = read_csv(f'photo_cross/{molecule}/{molecule}_cross.csv')
    absorb_fine = np.interp(fine, cross[:, 0], cross[:, 1], left = 0, right = 0)
    dissoc_fine = np.interp(fine, cross[:, 0], cross[:, 2], left = 0, right = 0)
    absorb = average(absorb_fine)
    write_atmo(f'{output_dir}/se{molecule}.dat', absorb)

    br = read_csv(f'photo_cross/{molecule}/{molecule}_branch.csv')
    for n in sorted(numbers):
        ratio_fine = np.interp(fine, br[:,0], br[:,n])
        top = average(dissoc_fine * ratio_fine)
        qy = np.divide(top, absorb, out = np.zeros(len(grid)), where = absorb > 0 )
        write_atmo(f'{output_dir}/qy{molecule}_{n}.dat', qy)

print(f'Done: files are in {output_dir}/')