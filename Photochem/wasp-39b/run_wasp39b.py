"""

Photochem parameter file for WASP-39 b

Outputs (in output_dir):
    stellar_flux.txt        the stellar spectrum scaled to the planet
    fig1_PT_Kzz.png         temperature and Kzz profile
    fig2_sulfur.png         H2S, S, S2, SO, SO2
    fig3_main_species.png   H2O, CO, CO2, CH4, NH3, HCN
    results.txt             Chemical abundances of all species at all pressures

"""

import os
import time
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy import constants
from photochem.extensions import EvoAtmosphereGasGiant
from photochem.utils import stars

here = os.path.dirname(os.path.abspath(__file__))
output_dir = os.path.join(here, 'wasp39b_results')
os.makedirs(output_dir, exist_ok=True)

# input files
chem_network = os.path.join(here, 'SNCHO_vulcan_2025.yaml')
sflux_file = os.path.expanduser('~/VULCAN/atm/stellar_flux/hnu_uv_wasp39.txt')
pt_profile = os.path.expanduser('~/VULCAN/atm/wasp39b_atmo_pt_100.txt')

# Parameters for the planet and star
Rp = 1.279 * 7.1492e9               # Rp = 1.279*7.1492E9 cm
gs = 423.0                          # gs = 423.0 cm/s^2
Rs = 0.939                          # r_star, solar radii
orbit_radius = 0.048                # orbit_radius, AU
sl_angle = 60.0                     # sl_angle = 60 degrees
f_diurnal = 0.5                     # f_diurnal = 0.5

use_photo = False
nz = 100
const_kzz = 1e9
p_t = 10                           # dyn/cm^2

# Elemental abundances relative to H (converged from ATMO model)
elemental_abundances = {
    "H": 1.0,
    "He": 9.5500e-02,   # He_H
    "C": 3.1623e-04,    # C_H
    "N": 7.2444e-05,    # N_H
    "O": 5.7544e-04,    # O_H
    "S": 1.4454e-05,    # S_H
}

# constants
r_sun = 6.957e10                    # cm (VULCAN's value, phy_const.py)
au = 1.49597871e13                  # cm (VULCAN's value, phy_const.py)

# stellar flux, scaled from the star's surface to the planet like VULCAN
stellar_flux = os.path.join(output_dir, 'stellar_flux.txt')
wavelengths, flux_surface = np.loadtxt(sflux_file, skiprows=1).T
scaled_flux = (Rs * r_sun / (orbit_radius * au)) ** 2
stars.save_photochem_spectrum(wavelengths, flux_surface * scaled_flux,
                              stellar_flux, scale_to_planet=False)
print(f"Stellar flux scaled by (R*/a)^2 = {scaled_flux:.3e}")

# set up the model
Mp = gs * Rp**2 / constants.G.cgs.value    # planet mass that gives gs at Rp

pc = EvoAtmosphereGasGiant(
    mechanism_file=chem_network,
    thermo_file=chem_network,
    stellar_flux_file=stellar_flux,
    planet_mass=Mp,
    planet_radius=Rp,
    P_ref=1.0e6,
    solar_zenith_angle=sl_angle,
    photon_scale_factor=1.0 if use_photo else 0.0,
    nz=nz,
)
pc.gdat.verbose = False
pc.var.diurnal_fac = f_diurnal
pc.var.toa_pressure_maintenance.target_pressure = p_t
pc.gdat.initial_cond_with_quenching = False    # start from equilibrium

# replace Photochem's solar reference with custom abundances
abundance_total = sum(elemental_abundances.values())
pc.gdat.gas.molfracs_atoms_sun = np.array(
    [elemental_abundances[atom] / abundance_total for atom in pc.gdat.gas.atoms_names]
)

# pressure, temperature and eddy diffusion
pressure, temperature = np.loadtxt(pt_profile, skiprows=2).T    # dyn/cm^2, K
pressure_bar = pressure / 1.0e6
eddy = const_kzz * np.ones_like(pressure)

fig, ax = plt.subplots(1, 2, figsize=(9, 5), sharey=True)
ax[0].plot(temperature, pressure_bar)
ax[0].set_xlabel("Temperature (K)")
ax[0].set_ylabel("Pressure (bar)")
ax[0].set_yscale("log")
ax[0].invert_yaxis()
ax[1].plot(eddy, pressure_bar)
ax[1].set_xscale("log")
ax[1].set_xlabel("Kzz (cm$^2$ s$^{-1}$)")
fig.savefig(os.path.join(output_dir, 'fig1_PT_Kzz.png'), dpi=150, bbox_inches="tight")
plt.close(fig)

# start at chemical equilibrium
pc.initialize_to_climate_equilibrium_PT(
    pressure, temperature, eddy, metallicity=1.0, CtoO=1.0
)

print(f"Prescribed pressure range: {pressure_bar[0]:.1f} to {pressure_bar[-1]:.1e} bar")
print(f"Photochemical range: {pc.wrk.pressure[0] / 1e6:.2f} to {pc.wrk.pressure[-1] / 1e6:.1e} bar")

# evolve to steady state
pc.initialize_robust_stepper(pc.wrk.usol)
converged = False
give_up = False
robust_steps = 0
start_time = time.perf_counter()
try:
    while not converged and not give_up:
        give_up, converged = pc.robust_step()
        robust_steps += 1
        if robust_steps % 300 == 0 or converged or give_up:
            print(f"Robust step {robust_steps:4d}: t = {pc.wrk.tn:.3e} s, converged = {converged}")
finally:
    pc.destroy_stepper()

elapsed = time.perf_counter() - start_time
if not converged:
    raise RuntimeError("The calculation did not reach steady state.")
print(f"Reached steady state in {elapsed:.1f} seconds.")

# results
atmosphere = pc.return_atmosphere()
p_out = atmosphere["pressure"] / 1.0e6

def plot_species(species_list, fname, xlim):
    """Plot mixing ratios against pressure and save to output_dir."""
    fig, axis = plt.subplots(figsize=(5.5, 5.0))
    for species in species_list:
        axis.plot(atmosphere[species], p_out, linewidth=2, label=species)
    axis.set_xscale("log")
    axis.set_yscale("log")
    axis.set_xlim(*xlim)
    axis.set_ylim(p_out.max(), p_out.min())
    axis.set_xlabel("Mixing ratio")
    axis.set_ylabel("Pressure (bar)")
    axis.legend()
    fig.savefig(os.path.join(output_dir, fname), dpi=150, bbox_inches="tight")
    plt.close(fig)

plot_species(["H2S", "S", "S2", "SO", "SO2"], 'fig2_sulfur.png', (1e-12, 1e-3))
plot_species(["H2O", "CO", "CO2", "CH4", "NH3", "HCN"], 'fig3_main_species.png', (1e-12, 1e-2))

# every species at every pressure, as a plain text table
not_species = ("pressure", "temperature", "Kzz", "z", "density")
species_list = [k for k in atmosphere if k not in not_species]
table = np.column_stack([p_out, atmosphere["temperature"]] + [atmosphere[sp] for sp in species_list])
np.savetxt(os.path.join(output_dir, 'results.txt'), table, fmt="%.6e",
           header=" ".join(["pressure[bar]", "temperature[K]"] + species_list))

print(f"Done. Results are in {output_dir}")