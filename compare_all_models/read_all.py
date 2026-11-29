"""
read_all.py

This script reads outputs for a P-T profile and chemical abundances for various one-dimensional
Exoplanet atmospheric models and plots them together for direct comparison.

Supported models:

ATMO
VULCAN
FRECKLL
PACT
Photochem (plot_abundances only)

Functions:

plot_pt
    - Plots the pressure-temperature profiles for ATMO, VULCAN, PACT, and FRECKLL

plot_abundances
    - Plots the chemical abundances for any combination of the 5 supported models

outputs:

each function outputs a PNG image named after the plot's title.

Example input:

import read_all as ra

ra.plot_abundances(
atmo_file='../run/hd-189b/hd189b_chem_neq.ncdf', vulcan_file=None, photochem_file='hd189b.txt',pact_file=None, 
tit="HD189b ATMO and PHOTOCHEM", species=("H2O", "CO", "S2", "CH4", "H2S", "NH3", "H")
)

"""

import os
import pickle
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
from netCDF4 import Dataset
from matplotlib.lines import Line2D

# Plots P-T profiles for ATMO, VULCAN, PACT, and FRECKLL

def plot_pt(atmo_file, vulcan_file, pact_file, freckll_file, tit = 'HD209 P-T'):

    linewidth = 2.5

    linestyles = ['-', '--', '-.', ':']
    files = [atmo_file, vulcan_file, pact_file, freckll_file]
    models = ['ATMO', 'VULCAN', 'PACT', 'FRECKLL']

    # reads pressure and Temperature from each model
    def read_data(model, fpath):

        if model == 'ATMO':
            nc = Dataset(fpath, 'r')
            tt = np.array(nc.variables['temperature'][:], dtype = float)
            pp = np.array(nc.variables['pressure'][:], dtype = float) / 1e6 # converts pressure to bar

            nc.close()
            return tt, pp
        
        elif model == 'VULCAN':
            with open(fpath, 'rb') as handle:
                data = pickle.load(handle)
            tt = np.array(data['atm']['Tco'], dtype = float)
            pp = np.array(data['atm']['pco'], dtype = float) / 1e6 # converts pressure to bar

            return tt, pp 
        
        elif model == 'PACT':

            # skips lines starting with !
            with open(fpath, 'r') as fh:
                lines = fh.readlines()
            header_idx = next(i for i, line in enumerate(lines) if not line.startswith('!'))
            columns = lines[header_idx].split()
            arr = np.loadtxt(fpath, comments='!', skiprows=header_idx+1)
            col_idx = {name: i for i, name in enumerate(columns)}
            tt = arr[:, col_idx['temperature[K]']]
            pp = arr[:, col_idx['pressure[bar]']]

            return tt, pp
        
        elif model == 'FRECKLL':
            nc = Dataset(fpath, 'r')
            tt = np.array(nc.variables['temperature'][:], dtype = float)
            pp = np.array(nc.variables['pressure'][:], dtype = float) / 1000 # converts milibar to bar
            nc.close()
            return tt, pp

    fig, ax = plt.subplots(figsize=(10, 8))

    for i, (fpath, model) in enumerate(zip(files, models)):
        tt, pp = read_data(model, fpath)
        ax.semilogy(tt, pp, label = model, linestyle = linestyles[i], linewidth = linewidth)
            
    ax.set_xlim(600, 2000)
    ax.set_ylim(1e2, 1e-5)

    ax.set_xlabel('Temperature (K)', fontsize = 20)
    ax.set_ylabel('Pressure (bar)', fontsize = 20)
    ax.set_title(tit, fontsize = 20)

    ax.tick_params(labelsize = 16)
    ax.legend(frameon = False, fontsize = 16)

    plt.tight_layout()
    output = tit.replace(' ', '_') + '.png'
    plt.savefig(output, dpi=300, bbox_inches='tight')
    plt.close()
    print('Created:', output)




# Plots chemical abundances for ATMO, VULCAN, PACT, FRECKLL, and Photochem

def plot_abundances(atmo_file = None, vulcan_file = None, pact_file = None, freckll_file = None, photochem_file = None, tit = 'HD 209 Chemical Kinetics', species = ['H2O', 'H', 'CO', 'CH4', 'NH3', 'H2', 'He']):

    photochem_linestyle = (0, (6, 2, 1.5, 2, 1.5, 2)) # dash, dot, dot    
    
    linewidth = 2.5
    freckll_time_index = -1
    pact_log10 = True

    # strip b' from molecule names in ATMO
    def decode(row):
        return row.tobytes().decode('utf-8', errors='ignore').replace('\x00','').strip()
    
    # same for FRECKLL
    def decode_species(arr):
        out = []
        for x in arr:
            if isinstance(x, bytes):
                out.append(x.decode('utf-8', errors='ignore').strip())
            else:
                out.append(str(x).strip())
        return out
    
    species = list(species)

    # each model's species lookups are empty so a model that isn't given plots nothing
    atmo_idx = {}
    vul_idx = {}
    freckll_idx = {}
    pact_abundances = {}
    photochem_abundances = {}

    # read ATMO
    if atmo_file is not None:
        nc_atmo = Dataset(atmo_file, 'r')
        ab_atmo = np.array(nc_atmo.variables['abundances'][:, :])
        p_atmo = np.array(nc_atmo.variables['pressure'][:]) / 1e6 # convert pressure to bar
        molenames = nc_atmo.variables['molname'][:, :]
        nc_atmo.close()

        atmo_idx = {decode(molenames[i]): i for i in range(molenames.shape[0])}

    # read VULCAN
    if vulcan_file is not None:
        with open(vulcan_file, 'rb') as f:
            vulcan_data = pickle.load(f)
        ymix = np.array(vulcan_data['variable']['ymix'])
        p_vul = np.array(vulcan_data['atm']['pco']) / 1e6 # convert pressure to bar
        vul_idx = {m: i for i, m in enumerate(vulcan_data['variable']['species'])}

    # read PACT
    if pact_file is not None:
        with open(pact_file, 'r') as fh:
            lines = fh.readlines()

        # commenting lines that start with !
        header_idx = next(i for i, line in enumerate(lines) if not line.startswith('!'))
        columns = lines[header_idx].split()
        arr = np.loadtxt(pact_file, comments='!', skiprows=header_idx+1)
        col_idx = {name: i for i, name in enumerate(columns)}
        p_pact = arr[:, col_idx['pressure[bar]']]
        meta_cols = {'height[km]', 'pressure[bar]', 'temperature[K]'}
        for sp in [c for c in columns if c not in meta_cols]:
            vals = arr[:, col_idx[sp] ]
            pact_abundances[sp] = 10**vals if pact_log10 else vals

    # read FRECKLL
    if freckll_file is not None:
        nc_freckll = Dataset(freckll_file, 'r')
        p_freckll = np.array(nc_freckll.variables['pressure'][:], dtype=float) / 1000 # convert milibar to bar
        freckll_vmrs = np.array(nc_freckll.variables['vmrs'][freckll_time_index, :, :], dtype=float)
        freckll_species = decode_species(nc_freckll.variables['species_formula'][:])
        nc_freckll.close()

        freckll_idx = {}
        for i, m in enumerate(freckll_species):
            if m not in freckll_idx:
                freckll_idx[m] = i

    # read Photochem
    if photochem_file is not None:
        rename = {'HS': 'SH', 'OCS': 'COS', 'O1D': 'O_1', '1CH2': 'CH2_1', 'N2D': 'N_2D', 'NNH': 'N2H'}
        with open(photochem_file, 'r') as fh:
            pc_columns = fh.readline().lstrip('#').split()
        pc_arr = np.loadtxt(photochem_file)
        p_photochem = pc_arr[:, pc_columns.index('pressure[bar]')]
        for j, name in enumerate(pc_columns):
            if name in ('pressure[bar]', 'temperature[K]', 'Kzz[cm2/s]') or name.endswith('aer'):
                continue
            photochem_abundances[rename.get(name, name)] = pc_arr[:, j] 

    # plotting the models
    fig, ax = plt.subplots(figsize = (10, 8 ))
    colors = plt.rcParams['axes.prop_cycle'].by_key()['color']

    for i, mol in enumerate(species):
        c = colors[i % len(colors)]
        if mol in atmo_idx:
            ax.plot(ab_atmo[atmo_idx[mol], :], p_atmo, linewidth = linewidth, linestyle = '-', color = c)
        if mol in vul_idx:
            ax.plot(ymix[:, vul_idx[mol]], p_vul, linewidth = linewidth, linestyle = '--', color = c)
        if mol in pact_abundances:
            ax.plot(pact_abundances[mol], p_pact, linewidth = linewidth, linestyle = '-.', color = c)
        if mol in freckll_idx:
            ax.plot(freckll_vmrs[freckll_idx[mol], :], p_freckll, linewidth = linewidth, linestyle = ':', color = c)
        # FRECKLL USES A DIFFERENT NAME FOR NH3 (H3N)
        elif mol == 'NH3' and 'H3N' in freckll_idx:
            ax.plot(freckll_vmrs[freckll_idx['H3N'], :], p_freckll, linewidth=linewidth, linestyle=':', color=c)
        if mol in photochem_abundances:
            ax.plot(photochem_abundances[mol], p_photochem, linewidth = linewidth, linestyle = photochem_linestyle, color = c)

    ax.set_yscale('log')
    ax.set_xscale('log')

    ax.set_xlim(1e-9, 1e0)
    ax.set_ylim(1e2, 1e-5)

    ax.set_xlabel('Abundances', fontsize = 20)
    ax.set_ylabel('Pressure (bar)', fontsize = 20)
    ax.set_title(tit, fontsize = 20)
    ax.tick_params(labelsize = 16)

    # legend for chemical species
    species_handles = [Line2D([0], [0], color = colors[i % len(colors)], linewidth = linewidth) for i in range(len(species))]
    leg1 = ax.legend(species_handles, species, loc = 'lower left', fontsize = 14, frameon = False)
    ax.add_artist(leg1)

    all_models = [
        ('ATMO', atmo_file, '-'),
        ('VULCAN', vulcan_file, '--'),
        ('PACT', pact_file, '-.'),
        ('FRECKLL', freckll_file, ':'),
        ('PHOTOCHEM', photochem_file, photochem_linestyle)
        ]
    model_names = [name for name, f, ls in all_models if f is not None]
    model_handles = [Line2D([0], [0], color = 'k', linewidth = linewidth, linestyle = ls) for name, f, ls in all_models if f is not None]
    ax.legend(model_handles, model_names, loc = 'lower left', bbox_to_anchor = (0, 0.37), fontsize = 14, frameon = False)

    plt.tight_layout()
    output = tit.replace(' ', '_') + '.png'
    plt.savefig(output, dpi=300, bbox_inches='tight')
    plt.close()
    print('Created:', output)
