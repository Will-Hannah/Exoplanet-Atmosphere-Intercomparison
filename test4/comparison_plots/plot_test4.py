"""

Plotting script for ISSI Test 4

A 0D 'box' model with no vertical mixing or molecular diffusion.
Solves the chemical system from some initial conditions to a steady state
for a single pressure and temperature point in the atmosphere.

4a: 100 bar, 2000 K

4b: 1e-3 bar, 800 K

Outputs:
    
    - /4a/4a_H2O.png, 4a_CH4.png, 4a_CO.png, 4a_CO2.png, 4a_NH3.png, 4a_HCN.png, 4a_H2S.png, 4a_S2.png

    or

    - /4b/4b_H2O.png, 4b_CH4.png, 4b_CO.png, 4b_CO2.png, 4b_NH3.png, 4b_HCN.png, 4b_H2S.png, 4b_S2.png

depending on the test selected.

"""

import os
import pickle
import re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from photochem.io import evo_read_evolve_output

test = '4a'

out_dir = test
os.makedirs(out_dir, exist_ok=True)

vulcan_file = 'TEST4a_vulcan.vul'
photochem_file = 'TEST4a_photochem.dat'
atmo_file = 'TEST4a_chem_evo.dat'

species = ['H2O', 'CH4', 'CO', 'CO2', 'NH3', 'HCN', 'H2S', 'S2']

# VULCAN names to photochem names
pc_names = {'SH': 'HS', 'COS': 'OCS', 'O_1': 'O1D', 'CH2_1': '1CH2'}

# read VULCAN
var = pickle.load(open(vulcan_file, 'rb'))['variable']
vulcan_names = list(var['species'])
t_vulcan = np.array(var['t_time'])
n_vulcan = np.array(var['y_time'])[:, 5, :] # layer 5 of vulcan sim
y_vulcan = n_vulcan / n_vulcan.sum(axis=1, keepdims=True)

# read Photochem
var2 = evo_read_evolve_output(photochem_file)
photochem_names = list(var2['species_names'])
t_photochem = np.array(var2['time'])
n_photochem = var2['usol'][:, 5, :] # layer 5 of photochem sim
y_photochem = n_photochem / n_photochem.sum(axis=0)

# read ATMO
with open(atmo_file) as f:
    atmo_names = f.readline().split()[1:]
    text = re.sub(r'(\d)([-+]\d{3})', r'\1E\2', f.read())
atmo = np.array(text.split(), dtype=float).reshape(-1, len(atmo_names) + 1)
t_atmo, y_atmo = atmo[:, 0], atmo[:, 1:]

for sp in species:
    pc_sp = pc_names.get(sp, sp)
    v, a = t_vulcan > 0, t_atmo > 0

    fig, ax = plt.subplots(figsize=(9, 6))
    if sp in vulcan_names:
        ax.plot(t_vulcan[v], y_vulcan[v, vulcan_names.index(sp)], linestyle = '-', color='k', linewidth = 2, label='VULCAN')
    if pc_sp in photochem_names:
        ax.plot(t_photochem, y_photochem[photochem_names.index(pc_sp)], linestyle = '--', color='r', linewidth = 2, label='PHOTOCHEM')
    if sp in atmo_names:
        ax.plot(t_atmo[a], y_atmo[a, atmo_names.index(sp)], linestyle = '-.', color='b', linewidth = 2, label='ATMO')

    
    top = max(line.get_ydata().max() for line in ax.get_lines())
    ax.set_ylim(top / 1e12, top * 5)
    
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_xlabel('Time [s]', fontsize = 18)
    ax.set_ylabel('Mixing Ratio', fontsize = 18)
    ax.set_title(sp, fontsize = 18)
    ax.tick_params(labelsize=14)
    ax.legend(fontsize=13, frameon = False)

    output_file = os.path.join(out_dir, f'{test}_{sp}.png')
    fig.savefig(output_file, dpi=150, bbox_inches='tight')
    plt.close(fig)
    print(f'Saved {output_file}')




