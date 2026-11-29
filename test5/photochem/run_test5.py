"""

Photochem parameter file for Test 5

A 0D 'box' model with no vertical mixing or molecular diffusion.
Very similar to test4 however the chemical system is a simple 4-reaction network with 4 species.
A, B, C, D = XA, XB, XC, XD

5a:
    - chemical network: test5a.yaml
    - 1 bar, 800 K

5b:
    - chemical network: test5b.yaml
    - 1 bar, 800 K

Outputs:
    test5_evo.dat        abundances at every saved time
    test5_evo.png        mixing ratios vs time plot

"""

import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import numba as nb
import yaml
from photochem import EvoAtmosphere
from photochem.io import evo_read_evolve_output

test = '5a'

here = os.path.dirname(os.path.abspath(__file__))
output_dir = os.path.join(here, f'Test{test}_test')
os.makedirs(output_dir, exist_ok=True)

# input file
chem_network = os.path.join(here, f'test{test}.yaml')

# Parameters for the box
p_bar = 1                           # box pressure, bar
t_box = 800.0                       # isothermal temperature, K
nz = 10                             # number of layers, should all be the same

# initial mixing ratios
const_mix = {
    'XA': 0.5,
    'XB': 0.5,
}

t_end = 1e5
n_save = 200

# species to plot
plot_spec = ['XA', 'XB', 'XC', 'XD']

settings_file = os.path.join(output_dir, f'test{test}_settings.yaml')
settings = {
    'atmosphere-grid': {'number-of-layers': nz},
    'planet': {
        'planet-mass': 2.17e30,
        'planet-radius': 8.14e9,
        'surface-albedo': 0.0,
        'solar-zenith-angle': 60.0,
        'photon-scale-factor': 0.0,
        'hydrogen-escape': {'type': 'none'},
        'water': {'gas-rainout': False},
},
'boundary-conditions': [{'name': 'XA', 'lower-boundary': {'type': 'vdep', 'vdep': 0.0},
                         'upper-boundary': {'type': 'veff', 'veff': 0}}]
}
with open(settings_file, 'w') as f:
    yaml.dump(settings, f)

# Photochem needs a stellar flux even if its not being used.
flux_file = os.path.join(output_dir, f'test{test}_flux.txt')
np.savetxt(flux_file, np.array([[1, 0], [1000, 0]]), header='wv(nm) flux')

# essentially no molecular diffusion between layers
@nb.cfunc(nb.double(nb.double, nb.double, nb.double))
def no_moldiff(mu_i, mubar, T):
    return 1e-30

# set up the model
pc = EvoAtmosphere(chem_network, settings_file, flux_file)
pc.var.verbose = 0
pc.var.atol = 1e-30
pc.var.initial_dt = 1e-15
pc.var.mxsteps = 100000
pc.var.custom_binary_diffusion_fcn = no_moldiff

pressure = np.array([p_bar * 1e6, 0.99 * p_bar * 1e6]) # dyn/cm^2
temperature = np.full(2, t_box) # isothermal box
eddy = np.full(2, 1e-30) # no eddy mixing
mix = {sp: np.full(2, x) for sp, x in const_mix.items()}
pc.initialize_atmosphere_p(pressure, temperature, eddy, mix=mix, default_mix=1e-40)

# nothing enters or leaves the box.
gases = pc.dat.species_names[pc.dat.np:pc.dat.ng]
for sp in gases:
    pc.set_lower_bc(sp, "vdep", vdep=0.0)
    pc.set_upper_bc(sp, "veff", veff=0.0)

# start from t = 0
evo_file = os.path.join(output_dir, f'test{test}_evo.dat')
t_eval = np.logspace(-10, np.log10(t_end), n_save)
usol0 = np.array(pc.wrk.usol, copy=True)
ok = pc.evolve(evo_file, 0.0, usol0, t_eval, overwrite=True)
print("Integration finished OK" if ok else "Integration stopped early (plotting what was saved)")

# number densities to mixing ratios in the middle layer
sol = evo_read_evolve_output(evo_file)
names, t, u = sol["species_names"], sol["time"], sol["usol"]
k = nz // 2
ntot = u[pc.dat.np:pc.dat.ng, k, :].sum(axis=0)
ymix = {sp: u[i, k, :] / ntot for i, sp in enumerate(names)}

# mixing ratio vs time
colors = plt.cm.rainbow(np.linspace(0, 1, len(plot_spec)))
fig, axis = plt.subplots()
for sp, c in zip(plot_spec, colors):
    axis.loglog(t, ymix[sp], color=c, label=sp)
axis.set_xlabel("time")
axis.set_ylabel("mixing ratios")
axis.set_ylim(1e-20, 1)
axis.set_title(f"Photochem TEST {test}: {p_bar:g} bar, {t_box:g} K")
axis.legend(frameon=False, fontsize=12)
fig.savefig(os.path.join(output_dir, f'test{test}_evo.png'), dpi=150, bbox_inches="tight")
plt.close(fig)