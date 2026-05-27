# Simplified Aerosol Thermodynamics Example

This directory contains a standalone Fortran program that demonstrates a
simplified thermodynamic equilibrium calculation for the
NH3–HNO3–H2SO4–H2O system. The code is intended as an educational starting
point and is **not** a replacement for production aerosol modules.

## Building

```bash
cd $(git rev-parse --show-toplevel)/src/apps/AerosolThermo
gfortran -o aerosol_model aerosol_thermo_model.F90
```

## Running

```bash
./aerosol_model
```

The program prints the gas- and aerosol-phase concentrations in μg/m³ for a
single set of illustrative input conditions.

## Limitations

The model omits activity coefficients, Kelvin effects, solid-phase speciation
beyond ammonium nitrate, and iterative solvers for aqueous nitrate partitioning.
It therefore should be used for conceptual understanding only.
