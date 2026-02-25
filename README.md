# Engineering Turing Patterns in a Synthetic Microbial Consortium

This repository contains the MATLAB scripts used to perform the simulations and analyses presented in the manuscript.

The code was tested with MATLAB R2022b and R2023b (Linux Mint 21.2) and is expected to run on other operating systems with compatible MATLAB versions.

---

## Repository Structure

### `range_expansion.m`
Simulates spatial dynamics during colony growth.

- Select the simulation geometry via `simtype` (`'colony'`, `'lawn'`, or `'skirt'`).
- Specify the strain configuration using `straintype`.
- Generates spatiotemporal colony patterns and saves output files automatically.

### `stability_plot.m`
Performs linear stability analysis and generates the corresponding plots.

- Choose the parameter to vary using `name` (e.g., diffusion coefficient, distinguishability, or inter-strain interaction strength).
- Produces dispersion relations and stability diagrams.

### `truecolor_colorbar.m`
Generates the custom true-color colorbar used in the study to visualize combined strain densities in simulated colony images.

---

## Usage

1. Open MATLAB and navigate to the repository directory.
2. Run `range_expansion` to simulate colony growth dynamics, or `stability_plot` to perform linear stability analysis.
3. Modify parameters directly within the scripts as needed.
4. Output figures and data files are saved automatically in the working directory.

---

## Notes

All model parameters and simulation settings can be adjusted within the respective scripts.  