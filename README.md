# Exoplanet Atmospheric Model Intercomparison

*Will Hannah · MPhys project · Supervised by Dr. Éric Hébrard, University of Exeter*

The study of exoplanet atmospheres relies heavily on modelling to interpret
spectra obtained from observations. However, models from the literature often
use different assumptions and chemical networks, leading to discrepancies in
predicted atmospheric structure and composition. The aim of this project is to
perform an intercomparison study between one-dimensional atmospheric models,
including the radiative-convective model ATMO, the chemical kinetics code
VULCAN, and other models from the literature.

As part of the project, I am working with the **ATMO** and **VULCAN** models.
The initial focus is on bringing the underlying physics of the models into
agreement, before investigating whether differences in chemistry and
chemical kinetics account for remaining discrepancies in their atmospheric
structures and spectra.

This repository contains the model inputs, conversion scripts, analysis
scripts and results used in the intercomparison.

I have also started work with the PHOTOCHEM model (yet to be added to this repository)

## Repository Structure

```

├── ATMO
│   ├── hd-189b
│   │   ├── output
│   │   │   ├── hd189b_chem_eq_test3.ncdf
│   │   │   ├── hd189b_chem_eq_tests1_2_6.ncdf
│   │   │   ├── hd189b_chem_neq_test3.ncdf
│   │   │   └── hd189b_chem_neq_tests_1_2_6.ncdf
│   │   ├── tsai2025
│   │   │   ├── chem_tsai2025.ncdf
│   │   │   ├── chem_tsai2025.txt
│   │   │   ├── coeff9_NASA_sc.dat
│   │   │   ├── network_param.dat
│   │   │   ├── reactions_1.dat
│   │   │   ├── reactions_2.dat
│   │   │   ├── reactions_3.dat
│   │   │   ├── reactions_4.dat
│   │   │   ├── reactions_5.dat
│   │   │   └── reactions_6.dat
│   │   ├── atmo.x
│   │   ├── hd189b.in
│   │   ├── tp_test3.ncdf
│   │   └── tp_tests1_2_6.ncdf
│   ├── hd-209b
│   │   ├── output
│   │   │   ├── chem_hd209b_pt_eq.ncdf
│   │   │   ├── hd209b_chem_eq.ncdf
│   │   │   ├── hd209b_chem_neq.ncdf
│   │   │   └── hd209b_pt_eq.ncdf
│   │   ├── tsai2025
│   │   │   ├── chem_tsai2025.ncdf
│   │   │   ├── chem_tsai2025.txt
│   │   │   ├── coeff9_NASA_sc.dat
│   │   │   ├── network_param.dat
│   │   │   ├── reactions_1.dat
│   │   │   ├── reactions_2.dat
│   │   │   ├── reactions_3.dat
│   │   │   ├── reactions_4.dat
│   │   │   ├── reactions_5.dat
│   │   │   └── reactions_6.dat
│   │   ├── atmo.x
│   │   ├── chem_dummy.ncdf
│   │   ├── HD209.ncdf
│   │   ├── hd209b_pt_eq.in
│   │   └── hd209b.in
│   ├── wasp-39b
│   │   ├── output
│   │   │   ├── chem_wasp39b_pt_eq.ncdf
│   │   │   ├── wasp39b_chem_eq.ncdf
│   │   │   ├── wasp39b_chem_neq.ncdf
│   │   │   └── wasp39b_pt_eq.ncdf
│   │   ├── tsai2025
│   │   │   ├── chem_tsai2025.ncdf
│   │   │   ├── chem_tsai2025.txt
│   │   │   ├── coeff9_NASA_sc.dat
│   │   │   ├── network_param.dat
│   │   │   ├── reactions_1.dat
│   │   │   ├── reactions_2.dat
│   │   │   ├── reactions_3.dat
│   │   │   ├── reactions_4.dat
│   │   │   ├── reactions_5.dat
│   │   │   └── reactions_6.dat
│   │   ├── atmo.x
│   │   ├── chem_dummy.ncdf
│   │   ├── WASP39.ncdf
│   │   ├── wasp39b_pt_eq.in
│   │   └── wasp39b.in
│   └── read_atmo.py
├── file-conversion
│   ├── atmo_to_vulcan_pt.py
│   ├── bt-settl_convert_to_atmo.py
│   ├── h5_to_ncdf.py
│   ├── photon_to_energy_flux.py
│   └── sflux_atmo_to_vulcan.py
├── model-comparison
│   ├── read_all.py
│   ├── read_atmo_vulcan_pact.py
│   └── read_atmo_vulcan.py
├── Photochem
│   ├── hd-189b
│   │   ├── output_tp_test3
│   │   │   ├── fig1_PT_Kzz.png
│   │   │   ├── fig2_sulfur.png
│   │   │   ├── fig3_main_species.png
│   │   │   ├── results.txt
│   │   │   └── stellar_flux.txt
│   │   ├── output_tp_tests1_2_6
│   │   │   ├── fig1_PT_Kzz.png
│   │   │   ├── fig2_sulfur.png
│   │   │   ├── fig3_main_species.png
│   │   │   ├── results.txt
│   │   │   └── stellar_flux.txt
│   │   ├── run_hd189b.py
│   │   ├── tp_test3.txt
│   │   └── tp_tests1_2_6.txt
│   ├── wasp-39b
│   │   ├── output
│   │   │   ├── fig1_PT_Kzz.png
│   │   │   ├── fig2_sulfur.png
│   │   │   ├── fig3_main_species.png
│   │   │   ├── results.txt
│   │   │   └── stellar_flux.txt
│   │   ├── run_wasp39b.py
│   │   └── wasp39b_atmo_pt_100.txt
│   └── SNCHO_vulcan_2025.yaml
├── sflux
│   ├── HD189_spectra_comparison.png
│   ├── hnu_uv_hd189.ncdf
│   ├── hnu_uv_hd189.txt
│   ├── hnu_uv_wasp39.ncdf
│   ├── hnu_uv_wasp39.txt
│   ├── read_stellar_spectra.py
│   └── WASP39_spectra.png
├── test4
│   ├── atmo
│   │   ├── in_files
│   │   │   ├── test4a.in
│   │   │   └── test4b.in
│   │   ├── output
│   │   │   ├── TEST4a_atmo_chem_neq.ncdf
│   │   │   ├── TEST4a_chem_evo.dat
│   │   │   └── TEST4b_atmo_chem_neq.ncdf
│   │   ├── atmo.x
│   │   └── chem_dummy_test4.ncdf
│   ├── comparison_plots
│   │   ├── 4a
│   │   │   ├── 4a_CH4.png
│   │   │   ├── 4a_CO.png
│   │   │   ├── 4a_CO2.png
│   │   │   ├── 4a_H2O.png
│   │   │   ├── 4a_H2S.png
│   │   │   ├── 4a_HCN.png
│   │   │   ├── 4a_NH3.png
│   │   │   └── 4a_S2.png
│   │   └── 4b
│   │       ├── 4b_CH4.png
│   │       ├── 4b_CO.png
│   │       ├── 4b_CO2.png
│   │       ├── 4b_H2O.png
│   │       ├── 4b_H2S.png
│   │       ├── 4b_HCN.png
│   │       ├── 4b_NH3.png
│   │       └── 4b_S2.png
│   └── vulcan
│       ├── cfg_files
│       │   ├── vulcan_cfg_box_test4a.py
│       │   └── vulcan_cfg_box_test4b.py
│       └── output
│           ├── plots
│           │   ├── TEST4a_vulcan.png
│           │   └── TEST4b_vulcan.png
│           ├── test4a_SNCHO.vul
│           └── test4b_SNCHO.vul
├── test5
│   ├── atmo
│   │   ├── chem
│   │   │   ├── test5a
│   │   │   │   ├── .DS_Store
│   │   │   │   ├── coeff_NASA9_ISSI_test5.dat
│   │   │   │   ├── network_param.dat
│   │   │   │   └── reactions_1.dat
│   │   │   ├── test5b
│   │   │   │   ├── coeff_NASA9_ISSI_test5.dat
│   │   │   │   ├── network_param.dat
│   │   │   │   └── reactions_1.dat
│   │   │   └── .DS_Store
│   │   ├── in_files
│   │   │   ├── test5a.in
│   │   │   └── test5b.in
│   │   ├── output
│   │   │   ├── plots
│   │   │   │   ├── 5a_chem_evo.png
│   │   │   │   └── chem_evo_5b.png
│   │   │   ├── 5a_chem_evo.dat
│   │   │   ├── 5b_chem_evo.dat
│   │   │   ├── chem_test5a.ncdf
│   │   │   └── chem_test5b.ncdf
│   │   ├── atmo.x
│   │   └── chem_dummy_test5.ncdf
│   ├── comparison_plots
│   │   ├── test5a_comparison.png
│   │   └── test5b_comparison.png
│   └── vulcan
│       ├── cfg_files
│       │   ├── vulcan_cfg_test5a.py
│       │   └── vulcan_cfg_test5b.py
│       ├── chem
│       │   ├── NASA9
│       │   │   ├── XA.txt
│       │   │   ├── XB.txt
│       │   │   ├── XC.txt
│       │   │   └── XD.txt
│       │   ├── test5a_network.txt
│       │   └── test5b_network.txt
│       └── output
│           ├── plots
│           │   ├── test5a.png
│           │   └── test5b.png
│           ├── test5a.vul
│           └── test5b.vul
├── VULCAN
│   ├── hd-189b
│   │   ├── atm
│   │   │   ├── tp_test3.txt
│   │   │   └── tp_tests1_2_6.txt
│   │   ├── output
│   │   │   ├── HD189_test1_2_6.png
│   │   │   ├── HD189_test1_2_6.vul
│   │   │   ├── HD189_test3_sulfur.png
│   │   │   ├── HD189_test3.png
│   │   │   └── HD189_test3.vul
│   │   └── vulcan_cfg_HD189b.py
│   └── wasp-39b
│       ├── atm
│       │   └── wasp39b_atmo_pt_100.txt
│       ├── output
│       │   ├── wasp39b_SNCHO1.png
│       │   └── wasp39b_SNCHO2.png
│       └── vulcan_cfg_WASP39b.py
└── README.md
```
