# When uniform joint stiffness misses a fatigue threshold crossing in a lattice wind turbine tower

This repository contains the input records, structural models, calculations and figure sources for the lattice tower study. Use **Data and Code** as the working directory.

- [Start with the reproduction commands](Data%20and%20Code/README.txt)
- [Software, input records and model settings](Data%20and%20Code/Software_and_Data_Guide.md)
- [Structural variations and single-level changes](Data%20and%20Code/extension/README.md)
- [Independent symmetry calculation](Data%20and%20Code/extension/Independent_orbit_verification.md)

The three decision arrays cover all 279,936 assignments for each stiffness pair. At the comparison multipliers of 1.07540, 1.07595 and 1.07595, the numbers above the screening threshold are 4,736 for the design pair, 24,936 for A24 and 16,416 for A20. The level-wise comparison tables are in [extension/results](Data%20and%20Code/extension/results).


[First crossings and load sensitivity](Data%20and%20Code/extension/family_search.md) covers the pure moments and equivalent horizontal force for each stiffness pair. The six cases include 30 discrete family brackets, the continuous uniform controls, 54 interior load positions and 72 paired calculations of finite changes in restraint. Table 4 and Figure 9 use the bracket endpoints before rounding. The [reproduction commands](Data%20and%20Code/README.txt) also cover the common-point decomposition and the independent equilibrium calculation.

The seven structural models in Table 5 and Table S24 share a span of 17 m. One is the original tower and each of the other six has a single change of 0.01 mm in diagonal wall thickness. The [crossing brackets](Data%20and%20Code/extension/results/paired_points.csv) cover the uniform sweep, six full-height layouts and eight level-wise candidates in each of 42 cases. The [common intervals](Data%20and%20Code/extension/results/windows.csv) distinguish a missed exceedance at the same load across all seven models from one at a model-specific load. Read the seven-digit layout identifiers as text to preserve leading zeros.

[Spring rotations](Data%20and%20Code/extension/results/rotation_demand.csv) compare the tower response to isolated torque with the angular spans of the local connection calculations. The [calculation guide](Data%20and%20Code/extension/README.md) describes the input spectra, restraints and output fields. Run the windows and rotation calculations from the Data and Code directory in separate new output directories.

    python -B run_article.py --mode formal --scope windows --output ../study_windows
    python -B run_article.py --mode formal --scope rotation --output ../study_rotation

[Conditional screening](Data%20and%20Code/extension/conditional_screening.md) gives the two-level observation rule and the stopping conditions in Tables 6 and 7. At s = 0.9, inspect level 4 first. For adjacent stiff lines inspect level 5 next, and for opposite stiff lines inspect level 3. Complementary pairs guarantee a pass for 46,656 layouts in each case at its own assessment load. Coverage counts labelled layouts without probability weights.

[Connection sensitivity](Data%20and%20Code/extension/connection_sensitivity.md) describes the 90 fixed-layout load brackets and the rotation bounds in Tables S26 and S27. The 475 and 675 mm arms are sensitivity assumptions. The physical spring stiffnesses stay fixed.

    python -B extension/conditional_screening.py --output ../conditional
    python -B extension/connection_sensitivity.py . ../connection_results
    python -B artwork/order_curves.py --data-root . --output ../replay_article_figures
