# Exoplanet Atmospheric Model Intercomparison

*Will Hannah · MPhys project · Supervised by Dr. Éric Hébrard, University of Exeter*

This project aims to compare ATMO with other one-dimensional atmospheric models to identify the physical assumptions causing differences in predicted exoplanet atmospheres and spectra.

I have been primarily working with the ATMO, VULCAN, and Photochem models whilst my project partner has been using the PACT and FRECKLL models. This gives us 5 models in total to compare.

Initially we were modelling the exoplanets HD 209458 b and WASP-39 b, using ATMO, VULCAN, FRECKLL, and PACT.

In May/June 2026, we began converging the model inputs including:

	- Pressure-Temperature profiles
	- Initial element abundances
	- planetary and stellar parameters
	- Began  taking a look at stellar spectra

With the aim to ensure the differences between models chemical kinetics and spectra come from the models themselves rather than their inputs.

This term, we have started converging the chemical networks, thermodynamic data, and Photochemistry across all models (as well as adding a new model to the study Photochem). 

We have also been reproducing tests from the ISSI group's previous unfinished model intercomparison study. These tests give us a systematic way of investigating the models.

So far, we have been modelling the exoplanets WASP-39 b and HD 189733 b

## Model Intercomparison Tests

## Test 2 & 3 (HD 189733 b only)

In both tests each model has the same:

	- Chemical network
	- Thermochemical data (NASA9)
	- Eddy diffusion coefficient 
	- No photochemistry
	- pressure-temperature profile

Test 2: Pressure-Temperature profile without a temperature inversion

Test 3: Pressure-Temperature profile with a temperature inversion

## Test 4 (Box model)

A 0D “box model” experiment that focuses purely on solving the chemical system from some specified initial conditions towards steady-state at a single pressure-temperature point.

This test removes any kind of vertical mixing. Testing the calculation of the reaction rate constants for a chemical network and the solution of the continuity equations.

## Test 5 (Simplified Box model)

 0D “box model” experiment, similar to Test 4 but using a highly simplified chemical network for which an analytical solution can be derived. 

The analytical solution is based on Heng (2017, section 6.3.2)

This test is for the same purpose of test 4 but the analytical solution provides a benchmark for the models to be compared to.

## Test 6 (Photochemistry)

Test 6 has the same set up as Test 2, using the same P-T profile without a temperature inversion.

However, Photochemistry is now included using converged photolysis reactions, Quantum yields, and Cross sections. 

This test uses the same:

	- Pressure-Temperature profile for each exoplanet
	- Chemical network
	- Thermochemical data
	- Photolysis reactions
	- Converged Quantum yields and cross sections
	- Only eddy diffusion is enabled (no molecular diffusion) 
	- Stellar spectra, for each exoplanet.

## Future work

Once we've completed the remaining tests, we can create synthetic spectra using the converged models to see how the differences in how each model is coded can lead to biases in these predicted spectra and how they might influence our interpretation of observed spectra.
## Repository Structure

```

├── ATMO
│   ├── hd-189b
│   │   ├── output
│   │   ├── atmo.x
│   │   ├── hd189b.in
│   │   ├── tp_test3.ncdf
│   │   └── tp_tests1_2_6.ncdf
│   ├── hd-209b
│   │   ├── output
│   │   ├── atmo.x
│   │   ├── chem_dummy.ncdf
│   │   ├── HD209.ncdf
│   │   ├── hd209b_pt_eq.in
│   │   └── hd209b.in
│   ├── tsai2025
│   │   ├── chem_tsai2025.ncdf
│   │   ├── chem_tsai2025.txt
│   │   ├── coeff9_NASA_sc.dat
│   │   ├── network_param.dat
│   │   ├── reactions_1.dat
│   │   ├── reactions_2.dat
│   │   ├── reactions_3.dat
│   │   ├── reactions_4.dat
│   │   ├── reactions_5.dat
│   │   └── reactions_6.dat
│   ├── wasp-39b
│   │   ├── output
│   │   ├── atmo.x
│   │   ├── chem_dummy.ncdf
│   │   ├── WASP39.ncdf
│   │   ├── wasp39b_pt_eq.in
│   │   └── wasp39b.in
│   └── read_atmo.py
├── compare_all_models
│   └── read_all.py
├── file-conversion
│   ├── atmo_to_vulcan_pt.py
│   ├── bt-settl_convert_to_atmo.py
│   ├── combine_nasa9.py
│   ├── convert_sflux_to_vulcan.py
│   ├── h5_to_ncdf.py
│   └── photon_to_energy_flux.py
├── Photochem
│   ├── hd-189b
│   │   ├── output_tp_test3
│   │   ├── output_tp_tests1_2_6
│   │   ├── run_hd189b.py
│   │   ├── tp_test3.txt
│   │   └── tp_tests1_2_6.txt
│   ├── wasp-39b
│   │   ├── output
│   │   ├── run_wasp39b.py
│   │   └── wasp39b_atmo_pt_100.txt
│   └── SNCHO_vulcan_2025.yaml
├── sflux
│   ├── compare_spectra.py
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
│   │   ├── output
│   │   ├── atmo.x
│   │   ├── chem_dummy_test4.ncdf
│   │   └── make_chem_dummy.py
│   ├── comparison_plots
│   │   ├── 4a
│   │   ├── 4b
│   │   └── plot_test4.py
│   ├── photochem
│   │   ├── 4a_output
│   │   ├── 4b_output
│   │   └── run_test4.py
│   └── vulcan
│       ├── cfg_files
│       └── output
├── test5
│   ├── atmo
│   │   ├── chem
│   │   ├── in_files
│   │   ├── output
│   │   ├── atmo.x
│   │   └── chem_dummy_test5.ncdf
│   ├── comparison_plots
│   │   ├── plot_test5.py
│   │   ├── test5a_comparison.png
│   │   └── test5b_comparison.png
│   ├── photochem
│   │   ├── 5a_output
│   │   ├── 5b_output
│   │   ├── chem
│   │   └── run_test5.py
│   └── vulcan
│       ├── cfg_files
│       ├── chem
│       └── output
├── test6
│   ├── atmo
│   │   ├── hd189b
│   │   ├── tsai2025
│   │   └── wasp-39b
│   ├── photochem
│   │   ├── hd189b
│   │   ├── wasp-39b
│   │   └── xsections
│   └── vulcan
│       ├── hd189b
│       └── wasp-39b
├── VULCAN
│   ├── hd-189b
│   │   ├── atm
│   │   ├── output
│   │   └── vulcan_cfg_HD189b.py
│   └── wasp-39b
│       ├── atm
│       ├── output
│       └── vulcan_cfg_WASP39b.py
└── README.md
```
