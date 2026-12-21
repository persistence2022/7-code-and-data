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

For each family, Figure 9 plots one million times (ω − α)/(ω + α). Here α is the All upper multiplier and ω is the lower multiplier for the selected family. At a fixed λ strictly between these multipliers, a sufficient relative perturbation bound is the smaller of 1 − α/λ and ω/λ − 1, with the perturbation strictly below that bound. Cycle counts, fatigue curves and zero ranges are fixed.

## Finite changes in restraint

    python -B extension/finite_changes.py --output ../check_transfer

The calculations use the grid in Section S15.4. Each row of finite_changes.csv compares one target with 0000000 at TargetCritical. RefCritical is the separate crossing of 0000000. Span is in metres. The four targets are 0000300, 2333033, 2323033 and 2334133. Read layout strings as text to retain leading zeros. For each target there are three spans, two load representations and three stiffness pairs. The four layouts are held fixed when the span changes.

The governing point is that of the target. Dy0 and Dz0 refer to the reference at this point. Dy and Dz refer to the target. The horizontal direction is optimised independently in each layout. Offset is the reference maximum minus its sum at this point. DeltaJ equals DeltaDy + DeltaDz − Offset. SignedX, SignedY and SignedZ give the signed coefficients before stress factors for unit inputs normalised in N mm. The corresponding names ending in 0 give the reference values. The units are MPa per N mm. The thrust case includes the force and the reduced master moment for each horizontal input. The stress recovery row is fixed during each subtraction.

The 504 rows of level_transfer.csv give the individual level contributions DeltaX, DeltaY and DeltaZ from the changed adjoint and the reference solution in Section S15.6. Group by span, loading, stiffness pair and target. Their sums reproduce the differences between the corresponding signed coefficients. TransferErrorScaled divides the largest absolute discrepancy across the three inputs by the largest absolute coefficient over both states and the three inputs. Use the signed contribution divided by the signed total for the fractions in Section 4.7. The channel increments use the nonlinear fatigue law directly.

## Common load intervals across seven structural models

From the Data and Code directory, run one of the following two commands with a new output directory.

    python -B extension/placement_windows.py --output ../check_windows
    python -B run_article.py --mode formal --scope windows --output ../study_windows

The first command writes the four CSV files directly under ../check_windows. The second verifies the supplied inputs and places the same four files under ../study_windows/windows. Use Python 3.12 and NumPy 2.3.5 with assertions enabled. The standalone entry accepts --root to locate the data directory. It reads family_critical.csv, load_sweep.csv and continuous_controls.csv in extension/results. To replace these tables with newly calculated ones, append --families ../check_families --controls ../check_controls to the standalone command after running family_search.py and continuous_controls.py.

### Inputs and cases

The tower with a 17 m span uses nodes.csv, members.csv and spectra_bins.csv under mechanical_study/inputs with unrounded ratios from spatial_study/results/layouts.csv. Each case combines a structural model, a load representation and a stiffness pair. The baseline has changed_member = 0 and delta_mm = 0. The six other models each alter a single diagonal, 147, 148 or 167, by −0.01 or +0.01 mm from 9.00 mm at fixed outer diameter. The assembly recomputes all affected stiffness and recovery terms. These seven discrete models give no interpolation in thickness. Moment applies pure moments. Thrust replaces bending by a horizontal force and equivalent master moment, as defined above, with unchanged torque. The three pairs are Design, A24 and A20MATCH (A20 in the article).

Read word and choice as text. From bottom to top, the seven digits select the stiff lines at each level. In order, digits 0 through 5 encode (+X,+Y), (+X,−X), (+X,−Y), (+Y,−X), (+Y,−Y) and (−X,−Y). Each case includes one continuous uniform sweep, six words with a single repeated digit and the eight distinct rotations and reflections of 2333033. All eight candidates are solved separately in each model. Each candidate can establish the existence of a crossing. The earliest candidate is the earliest among the eight tested words. Only the baseline has an exhaustive search over 279,936 layouts.

### Crossing calculation

For each configuration the augmented equilibrium system has 542 coordinates. The horizontal direction is maximised analytically. The search starts at 128 circumferential angles per end on all 456 ends, at a multiplier of 1.0755 for Moment or 1.0545 for Thrust. It retains 72 end-angle pairs and refines their angles over six successive grids of 41 points. A 48-step bisection over [0.8, 1.3] targets an attained index above 0.8 + 2 × 10⁻¹⁰. A second search starts at the resulting multiplier. Direct summation over the original bins gives Dy and Dz at the selected point. For the uniform case the trial point uses the low ratio.

The lower endpoint is 4 × 10⁻⁹ below the attained upper endpoint. The continuous-angle enclosure in continuous_controls.py checks the full domain there, starting with 64 arcs at every end. Unresolved arcs are bisected. For the uniform sweep the stiffness interval is also quartered and the resolvent bound covers each subinterval. The lower-end bound must not exceed 0.8 − 10⁻¹⁰. The upper-end sum must exceed 0.8 + 10⁻¹⁰. These conditions bracket the first crossing independently of the trial point selection. Calculations use double precision with numerical padding. Near ties, the particular attaining word, member and angle can differ across numerical libraries.

### Output tables

* paired_points.csv gives 630 crossing brackets, 90 for the baseline and 540 for the six perturbed models. The columns lower and upper are load multipliers. upperJ_at_lower bounds the maximum on the domain at lower. attainedJ_at_upper is the sum of Dy and Dz at upper. Both member and end are one-based. The circumferential angle is in degrees. The word uniform denotes the entire common-ratio interval.
* paired_summary.csv gives 42 cases. For Table 5, select Moment and Design. The upper endpoints uniform, fixed_first, upper_2333033 and upper_0555255 refer to the uniform path, the earliest of the six full-height layouts, and the two specified words. The columns fixed_last, candidate_first and candidate_last are extrema of upper endpoints over their respective sets. The column choice identifies a word attaining candidate_first numerically. The two passing endpoints uniform_lower and fixed_first_lower bound the corresponding earliest crossings from below. The positive gap_minimum is fixed_first_lower minus candidate_first. The count fixed_before_uniform uses full-height upper endpoints below uniform_lower.
* The columns common_load, fixed_above and candidate_above in paired_summary.csv apply only to the pure-moment comparisons at 1.0754 for Design or 1.07595 for the two other pairs. At common_load, fixed_above counts exceedances among the six full-height layouts and candidate_above among the eight level-wise candidates. Their cells are empty for Thrust. These comparison loads play no part in the cross-model interval calculation.
* windows.csv gives six combinations of load representation and stiffness pair for Table S24. The prefix baseline refers to the unperturbed tower. The upper brackets used in drop_from_fixed_pct and drop_from_uniform_pct give 100 times one minus the ratio of the all-layout upper endpoint to the indicated restricted upper endpoint. For the range_limit_ppm column use one million times (ω − α)/(ω + α), with α = baseline_all_upper and ω = baseline_fixed_lower. This sufficient bound on a relative effective stress range perturbation concerns the baseline. It is distinct from a change in wall thickness.
* level_gaps.csv gives 54 positions from the full baseline search. The counts level4 and best_other give the number of reversals on changing level 4 and the greatest count among the six other levels. The column advantage_pairs is their difference. Multiplication by 100/699840 gives advantage_pp in percentage points. These are deterministic counts, with the same comparison denominator for every level.

### Cross-model decisions

A common missed exceedance requires one load multiplier at which the restricted check passes in every model and each model admits a level-wise exceedance. The two comparison families are the uniform interval and the six full-height layouts. For each comparison family take the minima of the lower and upper crossing endpoints over the seven models. These are min_uniform_lower, min_uniform_upper, min_fixed_lower and min_fixed_upper.

The largest upper endpoint of the same word 0555255 over all seven models is max_0555255_upper. If it lies below the minimum restricted lower endpoint, the interval between them gives a common missed exceedance, witnessed by this single word. For the uniform comparison, uniform_witness_width is the signed difference between those two endpoints, positive when this test succeeds. The pure-moment design case contains the inward-rounded interval [1.07531, 1.07546].

A nonpositive witness width alone is inconclusive. To exclude a common interval, subtract the minimum restricted upper endpoint from baseline_all_lower. A nonnegative uniform_exclusion_margin or fixed_exclusion_margin excludes a common missed exceedance for the corresponding family. At and below baseline_all_lower every baseline layout passes. Above it at least one restricted model already exceeds the threshold. This exclusion allows different candidate words in different models. The labels common_uniform_miss and common_fixed_miss are yes for an exhibited interval, no for exclusion and unresolved if neither condition holds.

## Spring rotations under isolated torque

Run either command from the Data and Code directory. Choose a new output directory.

    python -B extension/rotation_demand.py --output ../rotation_output
    python -B run_article.py --mode formal --scope rotation --output ../study_rotation

The first command writes rotation_demand.csv in ../rotation_output. The second writes it in ../study_rotation/rotation after checking the supplied files. Section S15.8 uses the six rows for the low- and high-stiffness groups in the reference tower with a 17 m span. Each stiffness pair uses the pure-moment upper crossing bound for layout 0555255 in extension/results/family_critical.csv. Import Layout as text. The model uses the same tower geometry and ratios as the interval calculation above. The local probes come from the Endpoints array of data/archived_ctj/0046_analysis_inputs.json.

Only the 2,570 occupied Mz bins enter the rotation calculation. In each group of 28 springs, the reported port maximises the absolute rotation per unit torque. Transfer_rad_per_Nmm retains its sign. Multiplying its magnitude by the load multiplier and half of a bin range gives the rotation half-range. Adding the response to the absolute bin mean gives the absolute peak. MaxHalfRange_urad and MaxAbsPeak_urad report the two maxima in microradians, each with its own governing bin. The reported bin means and ranges in kN m are unscaled. EquivalentRange4_1e7_kNm is the unscaled fourth root of the sum of the cycle-weighted fourth powers of these ranges divided by 10 million. EquivalentHalfRange4_1e7_urad applies the same transfer and multiplier to half this equivalent range.

For A24 and A20MATCH, compare the low-stiffness group with the largest symmetric MIX probe, holding the five other actions fixed, and the high-stiffness group with C5, holding the five other coordinates fixed. The comparison concerns angular extent only. ProbeHalfSpan_urad gives the positive amplitude. OuterProbeChord_Nmm_per_rad divides the change in incremental moment between the extreme states by their rotation difference. PortsBeyondSpan counts springs in the group with an absolute peak above the probe amplitude. BinsBeyondSpan and CyclesBeyondSpan count occupied bins and sum their cycle weights at the most responsive port alone. The Design pair has no corresponding local probe, so its probe fields are empty.


[Conditional screening](conditional_screening.md) covers the two observations in Section 4.9. [Connection sensitivity](connection_sensitivity.md) gives the arm and rotation calculations in Section 4.10.
