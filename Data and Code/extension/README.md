# Grid calculations for changes in restraint, geometry and loading

This directory contains a standalone Python implementation of a static beam calculation and a range-only nominal fatigue screen. From the Data and Code directory, with Python 3.12 and NumPy 2.3.5, run

    python -B extension/grid_extension.py --output <new-directory>

Supply a path that does not yet exist. The optional --root argument identifies the Data and Code directory after relocation. The script uses only NumPy and the Python standard library. Keep Python assertions enabled. Absolute differences below 1e-9 can arise from floating-point libraries, and tied branches can exchange order.

## Input and solution

The script reads nodes.csv, members.csv and spectra_bins.csv in mechanical_study/inputs. It reads spatial_study/results/layouts.csv for the published ratios and checks of the original nine grid states per ratio pair. It does not import the main solvers. For traceability, it prints fourth-power equivalent moment ranges in kN m, using 1e7 equivalent cycles. These diagnostics do not identify the load elevation or establish a service exposure.

The stiffness assembly uses 486 independent frame coordinates and 56 additional rotations. Each member has axial, torsional and two bending contributions. The bending terms use rotations relative to the chord. The program solves the diagonally scaled augmented equations for three unit loads and recovers normal stress at 456 ends. It samples 288 circumferential positions per end and projects onto the nearest 5-degree loading direction, with its opposite equivalent for range-only damage. The two contributions use one material point. Grouping equal ranges accelerates damage summation. At the computed maximum the program checks direct sums over all original bins at each reported load and at the crossing.

A 42-step bisection locates the grid crossing J = 0.8. The initial interval [0.5, 1.5] brackets all cases. With s = 0.8/J(1), the third- and fifth-power growth bounds give the upper estimate max(s^(1/3), s^(1/5)). The script adds 1e-9, caps this value at 1.5 and removes only points below 0.8 minus 1e-10 at the resulting upper endpoint. Monotonicity prevents these points from crossing earlier. A full-grid check at the estimated root must agree with 0.8 within 1e-10.

## State definitions

Every scenario uses three dimensionless stiffness pairs. For each pair the nine controls comprise the uniform low, arithmetic mean and high ratios, four adjacent layouts and two opposite layouts. The latter six place the higher ratio on the same two lines at every level. Each line at each level has two ordinary crossbar ends.

* Reference, Span15 and Span19 each use 44 states per pair. Alongside the nine controls, 35 states change the stiff lines at one level of the +X,+Y layout. Each of seven levels is changed in turn to each of the five other line pairs. Levels increase from 1 at 5.85 m to 7 at 76.05 m, with a spacing of 11.7 m. Every mixed layout retains four stiff and four flexible ends per level. For Span15 and Span19 the horizontal coordinates are scaled by 15/17 and 19/17. All member axes, lengths, section stiffness contributions, rigid offsets and spring scales 4EI/L are recomputed. Elevations, sections, supports, spectra and dimensionless ratios are unchanged. The absolute spring stiffness therefore changes between geometries.
* Thrust uses only the nine controls per pair. A hypothetical horizontal force at 180 m is normalized to give a unit horizontal bending moment at 81.9 m. At the 87.5 m master, the two horizontal moment components have factor 92500/98100. Unit My has accompanying Fx = 1/98100 and unit Mx has Fy = -1/98100 in reciprocal mm. Mz remains a pure unit moment. The same two spectra are used. This test neither reconstructs the original wind loads nor identifies a preferred boundary condition.
* Thin147, Thick147, Thin148, Thick148, Thin167 and Thick167 each use the nine controls per pair. One diagonal changes from 9.00 to 8.99 or 9.01 mm at fixed outer diameter. The analysis recomputes stiffness, area and section modulus. These deterministic cases are illustrative and do not represent measured tolerances.

The 585 states are linked numerical controls. The changes of span and restraint test dependence on modelling choices. They provide no new observations of structural performance, continuous-angle certificates or global optima outside the tested sets.

## Results

* results/grid_cases.csv gives one row per state. StiffLines denotes the through-height assignment. SwitchLines replaces it only at SwitchLevel, with zero for unchanged states. PerturbedMember is zero for an unmodified section. JUnit is J(1) and DyUnit and DzUnit are its common-point components at one numerical maximizer. TiedMembers lists all members within a relative tolerance of 1e-10 at unit load. J10754, J10756 and J10760 correspond to multipliers 1.0754, 1.0756 and 1.0760. CriticalLoad is the grid crossing multiplier. MaxAbsResidual is the largest absolute component of the augmented equilibrium residual under the unit inputs. IndexDiff and CrossingDiff apply only to the 27 original controls. The former is the larger of the absolute differences in J at 1 and 1.0760 from the reference file.
* results/grid_summary.csv groups the 585 rows by scenario and stiffness pair. The three uniform states are discrete controls, not a bound over the uniform interval. MinJ and MaxJ refer to unit-load extrema, First and Last to the earliest and latest grid crossings within a class. SwitchesAboveSix counts changes exceeding the six through-height mixed states at unit load by more than 1e-10. SwitchesAbove10754 counts changed layouts above 0.8 at 1.0754. Counts are zero and extrema are empty when changes were not tested.



## Single-level changes and pairwise overlap

From the data root, use two new output paths.

    python -B extension/level_changes.py --results level_search/results --output ../check_changes.csv --overlaps ../check_overlaps.csv

The input arrays contain the continuous-angle decisions at 1.07540 for Design and 1.07595 for A24 and A20MATCH (A20). The first output reproduces results/level_changes.csv. A background fixes six of the seven levels. At the remaining level, the six possible stiff pairs give 15 unordered comparisons. A flip means that only one of the two layouts has J > 0.8. The two replacement columns distinguish changes that replace one stiff line from changes that replace both. The mixed and all-exceed columns count backgrounds with one to five exceedances and with six exceedances, respectively. Each level has 46,656 backgrounds and 699,840 comparisons. Table S21 reports the counts by level.

The second output reproduces results/level_overlaps.csv for every unordered pair of levels numbered from the bottom. Its last three columns count exceedances with zero, one or two common stiff lines. The denominators are 46,656, 186,624 and 46,656, respectively. The rows for levels 4 and 5 correspond to Table 2. Each row partitions the same family of layouts.


## Continuous-angle calculations across layout families

    python -B extension/family_search.py . ../check_families
    python -B extension/continuous_controls.py --output ../check_controls --families ../check_families/family_critical.csv

Use fresh output directories. The supplied extension/results/family_critical.csv may replace the computed file in the second command. For the rotational and reflection symmetries, load transformation, angular enclosures and count definitions see [family_search.md](family_search.md).

The controls use an assembly with 486 nodal coordinates and 56 relative rotations. Each of the two actions and three stiffness pairs gives seven rows in continuous_controls.csv. Six rows represent the labelled full-height layouts. The Uniform row treats the continuous ratio interval. Reference is the pure-moment model and Thrust is the equivalent horizontal force model. The column pair LoadLower and LoadUpper brackets the first multiplier at the threshold. The upper bound on the whole domain at the lower multiplier is UpperAtLowerLoad. A material point at the upper multiplier gives AttainedAtUpperLoad, the sum of Dy and Dz. Member and end indices start at one. PhiDegrees is the circumferential angle. GridCriticalLoad refers to the 1.25° and 5° grids. GridMinusUpper is relative to the upper multiplier and AbsArchiveUpperDiff compares the reference cases with the continuous-angle calculation in the spatial study. Entries without an applicable comparison are empty.

The optional --families argument requests a second solution for each of the 30 attaining layouts. The resulting winning_layouts.csv gives bounds for each such layout, with AbsWitnessDiff denoting the absolute difference between the recovered and tabulated values. The lower endpoint for the entire family is checked by family_search.py. The numerical bounds use double precision with padding. For comparisons on other systems check the bracket overlap, the signs relative to 0.8 and agreement at a common material point. Multiple points related by symmetry may attain the same index.

For each family, Figure 8 plots one million times (ω − α)/(ω + α). Here α is the All upper multiplier and ω is the lower multiplier for the selected family. At a fixed λ strictly between these multipliers, a sufficient relative perturbation bound is the smaller of 1 − α/λ and ω/λ − 1, with the perturbation strictly below that bound. Cycle counts, fatigue curves and zero ranges are fixed.

## Finite changes in restraint

    python -B extension/finite_changes.py --output ../check_transfer

The calculations use the grid in Section S15.4. Each row of finite_changes.csv compares one target with 0000000 at TargetCritical. RefCritical is the separate crossing of 0000000. Span is in metres. The four targets are 0000300, 2333033, 2323033 and 2334133. Read layout strings as text to retain leading zeros. For each target there are three spans, two load representations and three stiffness pairs. The four layouts are held fixed when the span changes.

The governing point is that of the target. Dy0 and Dz0 refer to the reference at this point. Dy and Dz refer to the target. The horizontal direction is optimised independently in each layout. Offset is the reference maximum minus its sum at this point. DeltaJ equals DeltaDy + DeltaDz − Offset. SignedX, SignedY and SignedZ give the signed coefficients before stress factors for unit inputs normalised in N mm. The corresponding names ending in 0 give the reference values. The units are MPa per N mm. The thrust case includes the force and the reduced master moment for each horizontal input. The stress recovery row is fixed during each subtraction.

The 504 rows of level_transfer.csv give the individual level contributions DeltaX, DeltaY and DeltaZ from the changed adjoint and the reference solution in Section S15.6. Group by span, loading, stiffness pair and target. Their sums reproduce the differences between the corresponding signed coefficients. TransferErrorScaled divides the largest absolute discrepancy across the three inputs by the largest absolute coefficient over both states and the three inputs. Use the signed contribution divided by the signed total for the fractions in Section 4.7. The channel increments use the nonlinear fatigue law directly.
