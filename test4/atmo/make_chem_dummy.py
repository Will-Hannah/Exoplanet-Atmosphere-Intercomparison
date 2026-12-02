"""
Creates a netCDF file with the starting abundances for ATMO
for ISSI test 4 with the SNCHO chemical network

"""

import shutil
import numpy as np
from netCDF4 import Dataset

template = 'tsai2025/chem_tsai2025.ncdf'
output = 'chem_dummy_test4.ncdf'

const_mix = {
    'H2': 0.83158,
    'He': 0.16628,
    'C': 6.6521e-4,
    'O': 1.3308e-3,
    'N': 1.2049e-4,
    'S': 2.4039e-5
}

shutil.copy(template, output)

with Dataset(output, 'r+') as d:
    names = [row.tobytes().decode().strip().strip('\x00') for row in d['molname'][:]]
    abundances = np.zeros(d['abundances'].shape)
    for sp, x in const_mix.items():
        abundances[names.index(sp), :] = x
    d['abundances'][:] = abundances

print(f'Created {output}')