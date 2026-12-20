# When uniform joint stiffness misses a fatigue threshold crossing in a lattice wind turbine tower

This repository contains the input records, structural models, calculations and figure sources for the lattice tower study. Use **Data and Code** as the working directory.

- [Start with the reproduction commands](Data%20and%20Code/README.txt)
- [Software, input records and model settings](Data%20and%20Code/Software_and_Data_Guide.md)
- [Structural variations and single-level changes](Data%20and%20Code/extension/README.md)
- [Independent symmetry calculation](Data%20and%20Code/extension/Independent_orbit_verification.md)

The three decision arrays cover all 279,936 assignments for each stiffness pair. At the comparison multipliers of 1.07540, 1.07595 and 1.07595, the numbers above the screening threshold are 4,736 for the design pair, 24,936 for A24 and 16,416 for A20. The level-wise comparison tables are in [extension/results](Data%20and%20Code/extension/results).


[First crossings and load sensitivity](Data%20and%20Code/extension/family_search.md) covers the pure moments and equivalent horizontal force for each stiffness pair. The six cases include 30 discrete family brackets, the continuous uniform controls, 54 interior load positions and 72 paired calculations of finite changes in restraint. Table 4 and Figure 8 use the bracket endpoints before rounding. The [reproduction commands](Data%20and%20Code/README.txt) also cover the common-point decomposition and the independent equilibrium calculation.
