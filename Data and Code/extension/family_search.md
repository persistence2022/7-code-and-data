# Family crossings and changes in screening decisions

Run from the directory containing `run_article.py` in an environment with Python and NumPy. Use an empty output directory. The calculations use the tower with a 17 m span and the two marginal range spectra.

    python -B extension/family_search.py . ../check_families

The calculation reads the unrounded ratios in `spatial_study/results/layouts.csv`, the structural and spectrum records under `mechanical_study/inputs`, and the port model in `level_search/level_search.py`. Allow several minutes. Keep assertions enabled.

## Load representations and layout families

**Moment** applies the two horizontal unit moments and the vertical unit torque. **Thrust** preserves the vertical torque and replaces each horizontal moment by the actions of a force at 180 m. The horizontal actions are normalised to a unit bending moment at 81.9 m. At the 87.5 m master the force magnitude is 1/98,100 and the moment magnitude is 92,500/98,100 in the N–mm system. The x-axis moment uses negative y force and the y-axis moment uses positive x force.

Seven digits from bottom to top select the stiff column pairs, numbered from 0 to 5 in the order (+X,+Y), (+X,−X), (+X,−Y), (+Y,−X), (+Y,−Y), (−X,−Y). Read `layout` as text to preserve leading zeros. A20MATCH denotes A20. All covers 279,936 assignments. C34 and C45 require disjoint pairs on the specified levels. Adjacent and Opposite repeat one pair through the height. A rotation or reflection acts on all levels simultaneously. The maximisation over horizontal direction and the use of absolute ranges preserve these symmetries for both load representations. The code verifies membership invariance before reducing to 35,072 classes.

## Critical multipliers

In `family_critical.csv`, `lower` gives a load at which the entire indicated family passes and `upper` a load with an attained strict exceedance. The bracket width is 4 × 10⁻⁹. Each row provides an attaining layout, member, end and circumferential angle in degrees. `point_upper` uses condensed equilibrium and `direct_upper` uses the full system and direct bin summation at that point. Equivalent rotated or reflected witnesses may differ.

A matrix-order bound excludes member ends throughout the ratio box at 1.077 for Moment or 1.056 for Thrust. The count retained at that cap and the largest bound among discarded ends are `retained_ends` and `discard_bound`. Bounds at the cap cover smaller multipliers. For each class the largest applicable lower endpoint is checked. By monotonicity it covers lower endpoints of all other families containing that class. The largest such index bound in the family is `pass_bound`. The fields `layouts` and `orbits` distinguish labelled assignments and symmetry classes.

At retained ends, candidate angles establish attainable values only. The upper calculation uses absolute harmonic envelopes first, followed where necessary by 12 equal arcs and adaptive bisection. At each endpoint of an arc add the componentwise linear interpolation remainder, equal to the harmonic amplitude times the squared arc width in radians divided by eight, to the absolute transfer. The resulting chord bounds each transfer magnitude. For each bin select one of the two power branches at the mean of the two enlarged endpoint magnitudes. Either branch bounds their pointwise minimum from above. With this branch held fixed on the arc, the sum of powers of the horizontal norm and vertical magnitude is convex in the interpolated endpoint vector. Its maximum is bounded by the larger endpoint sum. All calculations use double precision, small positive padding and threshold clearances.

## Interior load positions

In `load_sweep.csv`, let a be the upper endpoint for All and b the smaller lower endpoint for Adjacent and Opposite. `multiplier` is a + s(b − a) for s = 0.1, 0.2, …, 0.9. The code searches for the earliest attained exceedance on this list. For each class with preceding positions it checks the last preceding position by angular bounds, updating the transition if a new exceedance is attained. Monotonicity resolves the other positions.

`exceeding`, `exceeding_C34` and `exceeding_C45` count labelled assignments with J > 0.8. Each restricted count has denominator 46,656. The two subsets overlap. The columns `flips_1` through `flips_7` count unordered changes at one level that reverse the classification while the other six levels stay fixed. If r of six choices exceed 0.8, exactly r(6 − r) of the 15 unordered changes reverse the decision. Each column covers 15 × 6⁶ = 699,840 comparisons. These are counts over layouts with equal weight.
