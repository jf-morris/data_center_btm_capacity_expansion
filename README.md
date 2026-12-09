# Data Center Behind-the-Meter Capacity Expansion

__December 2026 | jfmorris__

This repository contains my final project for __MIT 15.S09 Optimization of Energy Systems__, taught by Prof Andy Sun in Fall 2026. To reproduce my work, (1) ensure that you have Julia/JuMP and Jupyter installed, (2) open my Jupyter Notebook `BTM_Model_v2.ipynb`, (3) include all scenarios you wish to run in `scenarios` (comment out the test set and un-comment the full set), (4) decide if you wish to build the 3x3 regional results grid (if so, set `plot_regional_results = true`), and finally (5) run all cells. Results will save to the `outputs/` directory, and visuals will save to `figures/`. All data sources are described in the final report. Please contact me if you have questions about reproducing my work. 

Read my full report: `data_center_btm_capacity_expansion_jfmorris.pdf`

Reproduce my scenarios: `BTM_Model_v2.ipynb`. 

Examine my optimization model implementation: `helper_functions.jl` --> `build_model()`

Review my input data and parameters: `inputs/`