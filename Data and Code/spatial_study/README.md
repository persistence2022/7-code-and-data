# Spatial stiffness and joint placement

All calculations use the same 56 ports in the tower defined by the files in mechanical_study/inputs. Each of four column lines carries two ports on each of seven levels. The height partition groups the four lower and three upper levels. The east–west partition uses the sign of X + Y, putting the positive X and Y lines on one side and the negative X and Y lines on the other. The diagonal gives the uniform-stiffness response.

## Calculation

Run the following commands from the directory that contains run_article.m. Use a new output folder for each run.

    run_article('formal','spatial','runs/zones')
    run_article('formal','layout','runs/layouts')

Use this command in the same directory for the independent Python calculation.

    python -B run_article.py --mode formal --scope layout --output runs/layout_check

The MATLAB spatial calculation assembles the structure, recovers member forces, evaluates the fatigue index on 131,328 material points and bounds the two-dimensional parameter domain. The output directory spatial contains surfaces.csv, enclosures.csv, formal_summary.csv, common_path.csv, member_targets.csv and mechanism_states.csv. The supplied port assignments are in port_groups.json. The plotting routine also uses the model geometry.

The MATLAB layout calculation considers a design contrast and two pairs of connection stiffnesses from the central half of the numerical moment–rotation chords. Each pair defines three uniform controls and six assignments of the high ratio to two of four lines. StiffLines identifies the high-ratio lines. Rows for symmetric placements describe distinct assignments on the same tower. JUnit is the maximum at unit load. J10760 is the corresponding maximum at load multiplier 1.0760. GridPasses counts passes on the 41-level load grid.

## Files from the layout calculation

* layouts/layouts.csv gives all 27 assignments and their thresholds. layouts/uniform_bounds.csv gives the uniform intervals. Table S14 uses these cases.
* layouts/contrast.csv contains the tied-branch derivatives and finite differences for Table S15. layouts/angle_check.csv contains the angular refinements for Table S16. A zero direction step denotes analytic maximization over the loading direction.
* exchange/exchange.csv encloses the six mixed maxima at 1.0756. Attained and Upper bound each maximum from below and above.
* angles/angle_enclosures.csv bounds the uniform ratios from 0.1 to 10 at 1.0762. extended/angle_enclosures.csv covers 0.048 to 10 at 1.0760. The last GlobalAcceptedBound applies to all accepted cells once Remaining is zero. The second table is stored as extended_angles.csv in the supplied results.
* paths/contrast_paths.csv and paths/threshold_paths.csv give the signed-contrast responses and load trajectories for Figure 12. The continuous upper bound in the fourth panel comes from angles/angle_enclosures.csv.
* crossings/critical_load_intervals.csv gives one uniform interval and six mixed assignments for each stiffness pair. Each row gives the first threshold bracket [LoadLower, LoadUpper], an upper index bound at the lower load and an attained index at the upper load. EndIndex runs over two ends per member, PhiDegrees is the circumferential angle and Coverage is the accepted fraction of the angular and stiffness domain.
* crossings/critical_load_effects.csv combines assignments by class for Figure 12(e) and Table S17. Each uniform search covers the interval between LowRatio and HighRatio. Each mixed layout has the same 28 low and 28 high ratios. The percentage is 100 times the ratio of the uniform crossing to the mixed crossing minus 100. The Python check solves the augmented system at the attained points and encloses all 21 lower-load cases with a separate interpolation bound.

The file crossings/channel_exchange.csv contains the eight comparisons between adjacent and opposite assignments at each stiffness pair. The search uses the original 1.25 degree and 5 degree grids and matches maximizing rows modulo 180 degrees in loading direction. The common point and direction are identified by Member, End, Phi and Theta. The signed coefficients Ay and Az multiply the original moments before load scaling. Dy and Dz denote the range-only channel indices at multiplier 1.0756. The separate VerticalMax columns give the analytical circumferential maxima of the vertical-axis moment contribution over all member ends. Delta columns use adjacent minus opposite. VerticalSharePercent divides DeltaZ by DeltaIndex and multiplies by 100. It describes the difference between layouts. Figure 12(f) uses the design rows with Xplus+Yplus and Xplus+Xminus. Table S18 covers all three stiffness pairs.

The Python layout calculation writes decision_bands.csv for the continuous-angle crossings. It uses the latest upper crossing among the layouts that exceed the threshold and the earliest lower crossing among those that pass. The increments above unit load are percentages. Each lower limit is rounded up and each upper limit down to four decimals. To recalculate only the decision bands, run the following command from the directory containing run_article.py with a new output name.

    python -B spatial_study/decision_bands.py decision_bands.csv

In the retained results directory the tables are stored together. The Python calculation compares layout maxima, crossings, tied members, angular refinements and paths with these tables. It uses a separate continuous-angle subdivision and reports its own upper bounds and coverage. Subdivision counts depend on the enclosure.

## Positive-load ordering

The range-only comparison uses the same spectra, member laws and three pairs of end ratios. The file ordering/order_bounds.csv gives nine domains. UpperClass is the class bounded from above over complete angles. LowerClass is the class bounded from below at the witnesses retained in critical_load_intervals.csv. ScaledY and ScaledZ are the smallest transfer magnitudes including the fatigue factors across those witnesses, reduced by a relative margin of 1e-11. The multipliers share one scale and all counts stay fixed.

For each accepted cell, the comparison uses all breakpoints of its upper curve in squared load. LowerRatioExcess is the minimum ratio of the lower curve to the upper curve minus one. Evaluated and Accepted count visited cells and leaves. Coverage measures the accepted angular and stiffness area divided by the domain area. The independently assembled Python calculation uses different spatial cells, so its lower bounds can differ. Both must exceed Target on every domain. These values give conservative separations between response classes.

The file ordering/order_profiles.csv gives lower bounds at 201 points per comparison in the coordinate lambda/(1+lambda). The endpoints are the fifth-power and cubic limits. The proof uses the complete breakpoint set and does not interpolate the plotted samples. The independent results are in independent_order.csv in the Python layout output.

## Figure sources

Figures 10 and 12 in this module correspond to Figures 6 and 2 in the article, respectively.

plot_spatial_study.m generates Figure 10. plot_exchange.m generates Figure 12. plot_range_order.m generates Figure S8 from order_bounds.csv and order_profiles.csv. It takes the ordering folder and the desired figure destination as arguments. The main software and data guide gives commands for plotting the retained values. For separate output directories the four arguments of plot_exchange are the paths folder, angles folder, figure destination and crossings folder. The crossings folder supplies both the load effects and the paired channel table. If the fourth argument is omitted, the crossing table is read from the first folder.
