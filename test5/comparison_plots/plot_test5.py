"""

Plotting script for ISSI Test 5

A 0D 'box' model with no vertical mixing or molecular diffusion.
Using a simple 4-reaction network with 4 species so an analytical solution
can be derived based on Heng (2017, section 6.3.2).

set test before running the script e.g.
test = '5a' or test = '5b'

5a:
    - k1 = 2, k2 = 1, J = 1
    - 1 bar, 800 K

5b:
    - k1 = 100, k2 = 1, J = 1
    - 1 bar, 800 K

Outputs
    - test5a_comparison.png or test5b_comparison.png (depending on the test selected)

"""

import pickle
import re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

test = '5b'
k1 = {'5a': 2, '5b': 100}[test]

# input files
atmo_file = '../run/test5/chem/5b_chem_evo.dat'
vulcan_file = '../../VULCAN/output/test5b.vul'             
photochem_file = 'TEST5b_photochem.txt'

species = [('A', 'H', 'XA'), ('B', 'F', 'XB'), ('C', 'C', 'XC'), ('D', 'P', 'XD')]

# read ATMO
with open(atmo_file) as f:
    atmo_names = f.readline().split()[1:]
    text = re.sub(r'(\d)([-+]\d{3})', r'\1E\2', f.read())
atmo = np.array(text.split(), dtype=float).reshape(-1, len(atmo_names) + 1)
t_atmo, y_atmo = atmo[:, 0], atmo[:, 1:]

# read VULCAN
var = pickle.load(open(vulcan_file, 'rb'))['variable']
vulcan_names = list(var['species'])
t_vulcan = np.array(var['t_time'])
n_vulcan = np.array(var['y_time'])[:, 5, :] # layer 5 of VULCAN sim
y_vulcan = n_vulcan / n_vulcan.sum(axis=1, keepdims=True)

# read Photochem
photochem_names = open(photochem_file).readline().split()[1:]
photochem = np.loadtxt(photochem_file, skiprows=1)
t_photochem, y_photochem = photochem[:, 0], photochem[:, 1:]


# ANALYTICAL SOLUTION from ISSI
# based on Heng (2017, section 6.3.2)

def analytical_solution(t, k1, k2, J):

    # constants
    nA = 0.5 
    nB = 0.5
    n1 = nA + nB
    n2 = nA + (2 * nB)
    c1 = (2 * k1) + k2
    c2 = -(k1 + k2 + J)

    # the square bracket in equations 1 and 2
    sq_bracket = n2 * np.exp(c2 * t) - (c1 * n1 / (c2 + J)) * (np.exp(-J * t) - np.exp(c2 * t))

    # the second bracket in equations 3 and 4
    bracket2 = (J * n2 / c2) + (n1 * c1 * J / ((c2 + J) * c2))

    A = 2 * n1 * np.exp(-J * t) - sq_bracket
    B = sq_bracket - n1 * np.exp(-J * t)
    C = (2 * n1 + (n1 * c1 / (c2 + J))) * (1 - np.exp(-J * t)) + bracket2 * (1 - np.exp(c2 * t))
    D = (n1 + (n1 * c1 / (c2 + J))) * (np.exp(-J * t) - 1) + bracket2 * (np.exp(c2 * t) - 1)

    return {'A': A, 'B': B, 'C': C, 'D': D}

t = np.logspace(-5, 5, 41)
solution = analytical_solution(t, k1=k1, k2=1, J=1)

# Plotting the results
fig, axes = plt.subplots(2,2, figsize=(14, 11))
for ax, (issi, atmo_sp, vul_sp) in zip(axes.flat, species):
    v, a = t_vulcan > 0, t_atmo > 0
    ax.plot(t_vulcan[v], y_vulcan[v, vulcan_names.index(vul_sp)], linestyle='-', color = 'k', linewidth =1.5, label = 'VULCAN')
    ax.plot(t_photochem, y_photochem[:, photochem_names.index(vul_sp)], linestyle='--', color = 'r', linewidth =1.5, label = 'PHOTOCHEM')
    ax.plot(t_atmo[a], y_atmo[a, atmo_names.index(atmo_sp)], linestyle='-.', color = 'b', linewidth =1.5, label = 'ATMO')
    ax.plot(t, solution[issi], linestyle = 'none',  color = 'k', marker='.', markersize=10, label = 'Analytical')

    ax.set_xscale('log')
    ax.set_xlim([1e-5, 1e5])
    ax.set_xticks(10.0 ** np.arange(-5, 6))
    ax.set_title(issi, fontsize=18)
    ax.set_xlabel('Time [s]', fontsize=20)
    ax.set_ylabel('Mole fraction', fontsize=20)
    ax.tick_params(labelsize=12)
    ax.legend(fontsize=13, frameon=False)

fig.tight_layout()
output_file = f'test{test}_comparison.png'
fig.savefig(output_file, dpi = 150, bbox_inches='tight')
print('Created:', output_file)