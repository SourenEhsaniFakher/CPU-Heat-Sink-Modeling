# CPU Heat Sink Modeling and Optimization

**Numerical heat transfer | MATLAB | Finite difference method**

A MATLAB-based academic project modeling the two-dimensional temperature field of a CPU heat sink, estimating heat removal and investigating the trade-off between cooling performance and fan power consumption.

## Computational approach

- Finite-difference discretization of two-dimensional heat conduction using the original explicit and implicit formulations.
- Convective heat exchange with ambient and cooling air, including an estimated air temperature profile along the heat sink.
- Iterative convergence checks for nodal temperatures and cooling-air outlet temperature.
- Genetic algorithm (GA) design optimization for fin thickness, fin spacing and air velocity, targeting heat transfer relative to power consumption.

## Repository contents

| File | Purpose |
| --- | --- |
| [Code.m](Code.m) | Original MATLAB implementation, numerical calculations, optimization and plotting. |

## Getting started

Use MATLAB with the Global Optimization Toolbox for the genetic algorithm (`ga`). Download `Code.m`, open it in MATLAB, inspect the input geometry and thermal parameters, and run the relevant script sections in order using the MATLAB Editor.

## Expected outputs

- Temperature distribution shown as surface and contour plots.
- Cooling-air temperature profile along the heat sink.
- Calculated outlet air temperature and total heat-transfer rate (W).
- Optimization calculations for fin geometry and airflow.

## Scope and limitations

The script implements a simplified engineering heat-transfer model rather than a full three-dimensional computational fluid dynamics (CFD) analysis. Predictions depend on thermal properties, geometry, convection assumptions and numerical convergence. The original MATLAB code was inspected but not re-run for this documentation update.

**Tools:** MATLAB · Finite Difference Method · Genetic Algorithms · Heat Transfer · Thermal Management
