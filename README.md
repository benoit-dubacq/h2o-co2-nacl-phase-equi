# H2O-CO2-NaCl phase equilibria (web app)

## Overview

A web application for calculating the composition, thermodynamic and physical properties of water (H2O), carbon dioxide (CO2), and their mixtures with or without sodium chloride (NaCl). The app computes activity coefficients, density and viscosity, and the composition of co-existing phases in H2O-CO2 and H2O-CO2-NaCl systems, including CO2 solubility in water and brine.

All calculations run in the browser (TypeScript/Vite, no server needed). Energy minimization is performed at the pressure, temperature and salinity chosen by the user, and error propagation from the uncertainty on the mixing parameters is carried out with a Monte-Carlo simulation. Results can be plotted interactively and exported to CSV, including activity coefficients, interaction parameters (Ws and alphas of the DH-ASF formalism) and NaCl dissociation.

The model originates from Dubacq et al. (2013), Geochimica et Cosmochimica Acta 110, 229-252, https://doi.org/10.1016/j.gca.2013.02.008

This web app is a port of a Fortran90 program with a web interface (2015-2025, RIP). See llms.txt for a machine-readable summary of this project.

[![DOI](https://zenodo.org/badge/github/1489919217.svg)](https://doi.org/10.5281/zenodo.25059177)

## Usage

Open the live page: https://benoit-dubacq.github.io/h2o-co2-nacl-phase-equi/

1. Choose whether pressure, temperature or salinity varies, and its range, plus fixed values for the other two variables.
2. Choose the number of calculation points (up to 20) and press RUN.
3. Plot any result column, and export the full results (all columns) to CSV.

## Running locally

git clone https://github.com/benoit-dubacq/h2o-co2-nacl-phase-equi.git

cd h2o-co2-nacl-phase-equi

npm install

npm run dev

## Project structure
```

h2o-co2-nacl-phase-equi/
├── index.html          # Page markup and explanatory text
├── src/
│   ├── main.ts         # UI, charting (Chart.js), CSV export
│   ├── fluidmin.ts     # Core model and thermodynamic functions
│   └── style.css       # Stylish styling
├── llms.txt            # Brief machine-readable summary for AI agents
├── codemeta.json       # Generated with https://codemeta.github.io
├── AUTHORS.md
├── CONTRIBUTING.md
├── CODE_OF_CONDUCT.md
└── README.md

```

## Sources and range of application (tl;dr)

Equation of state for water
- Wagner W. and Pruss A. (2002), Journal of Physical and Chemical Reference Data 31, 387-535, doi: 10.1063/1.1461829. Implemented in the gaseous and liquid fields only. See also https://iapws.org/

Equation of state for carbon dioxide
- Sterner S. and Pitzer K. (1994), Contributions to Mineralogy and Petrology 117, 362-374, doi: 10.1007/BF00307271. Implemented in the gaseous and liquid fields.

H2O-CO2-NaCl activity model
- Dubacq B., Bickle M. J. and Evans K. A. (2013), Geochimica et Cosmochimica Acta 110, 229-252, doi: 10.1016/j.gca.2013.02.008. Valid below the critical mixing curve, roughly below 300 MPa and 380 °C.

Minimization routine
- Nelder-Mead, ported from Numerical Recipes, implemented directly in TypeScript for speed in the Monte-Carlo loop.

## Contact

For questions and feedback, contact [Benoit Dubacq](https://www.isterre.fr/annuaire/pages-web-du-personnel/benoit-dubacq/), avoid nap time.
