# Conditional screening with one or two known levels

Run from the Data and Code directory with Python 3.12 and NumPy 2.3.5. Choose a fresh output directory and keep assertions enabled.

    python -B extension/conditional_screening.py --output ../conditional

The optional `--root` argument points to the Data and Code directory. The script uses `family_search.py` and `level_search/level_search.py` to recalculate the decisions for the original 17 m span. Inputs include the nodes, members and marginal moment spectra in `mechanical_study/inputs` and the full-precision ratios in `spatial_study/results/layouts.csv`. The 54 loads in `extension/results/load_sweep.csv` fix the comparison positions across the two load representations and three stiffness pairs. The script recomputes the first crossings, checks the load positions and calculates the conditional counts from the structural response. See [family_search.md](family_search.md) for the angle bounds and symmetry reduction.

## Model and decisions

`Moment` denotes pure moments. `Thrust` replaces horizontal bending moments by the equivalent actions of a horizontal force while retaining torque. `Design`, `A24` and `A20MATCH` denote the design, A24 and A20 stiffness pairs. For each case, let a be the upper crossing endpoint for all layouts and b the smaller lower endpoint for the two classes of full-height layouts. The evaluation load is λ = a + s(b − a), with s = 0.1, 0.2, …, 0.9. Each case therefore has its own load scale.

Levels 1 through 7 run up the tower. Each digit identifies the two stiffer column lines at one level.

| Digit | Column lines | Geometry |
|---|---|---|
| 0 | +X, +Y | Adjacent |
| 1 | +X, −X | Opposite |
| 2 | +X, −Y | Adjacent |
| 3 | +Y, −X | Adjacent |
| 4 | +Y, −Y | Opposite |
| 5 | −X, −Y | Adjacent |

A layout exceeds the screening threshold if J > 0.8. For each symmetry class the procedure searches the nine positions for its first attained exceedance, then checks the last preceding load with an angular upper bound. Earlier loads pass by monotonicity. The decision for each of the 35,072 classes is expanded to all 279,936 labelled layouts **before** conditioning on level observations.

For k known levels, fixing their digits leaves N = 6^(7 − k) possible completions. Let r count the completions that exceed the threshold. If r = 0, all pass. If r = N, all exceed. Otherwise the group is mixed and its known digits do not determine the threshold decision. The groups partition the labelled layouts for each fixed set of levels. No probability weights or observation costs enter these counts.

## Output tables

* `conditional_screening.csv` has 1,512 rows. Each load has seven single-level and 21 two-level observations. The columns `level_1` and `level_2` give the level numbers, with a blank second level for k = 1. The table reports the total number of groups (6 or 36), completions per group, counts of groups in each decision class, and the smallest and largest r.
* `conditional_groups.csv` has 43,092 rows. The additional columns `pair_1` and `pair_2` identify the observed digits in the same order as the level columns. The fields `completions`, `passing` and `exceeding` are N, N − r and r. The field `status` distinguishes `all_pass`, `all_exceed` and `mixed`.
* `conditional_example.csv` gives the six-by-six table for pure moments, the design pair and s = 0.9. The row digit specifies level 4. Each `level_5_d` column specifies digit d at level 5. Each entry counts exceedances among 7,776 completions. The last two columns count exceedances and passes among all 46,656 completions with level 4 alone known.
* `conditional_limits.csv` brackets the earliest crossing in each of two subsets with complementary stiff pairs at levels 4 and 5. Complementary digits sum to five. In `C45_adjacent`, each of the two levels has an adjacent pair (31,104 layouts). In `C45_opposite`, both have opposite pairs (15,552 layouts). The other five levels vary freely. Import the seven-digit `layout` as text to preserve leading zeros. The indices `member` and `end` start at one and `phi_deg` is the circumferential angle in degrees. At `lower`, the angular upper bound `pass_bound` covers every layout in the subset. At `upper`, the full equilibrium solution gives the point index `attained` above 0.8. Multiple symmetry-related points can attain the same value.

For λ given by `load_at_s09`, the table reports the number of exceedances and a sufficient bound in parts per million on the relative perturbation of each effective stress range. Hold counts and fatigue curves fixed, and keep zero ranges at zero. When all completions pass, `pass_limit_ppm` is 10⁶(lower/λ − 1). Below this limit all completions still pass. When an exceedance exists, `exceed_limit_ppm` is 10⁶(1 − upper/λ). Below that limit at least one exceedance persists. A blank indicates that the corresponding test does not apply. Neither test requires that the count of exceedances remain unchanged.

## Adaptive choice of the second level

At s = 0.9, each single-level observation leaves both passing and exceeding completions. Consider a policy that observes a level i, learns the digit x and then observes one other level j. For each ordered pair i, j and first digit x, let G(i,x,j) be the set of second digits y for which every completion passes. For the common policy, take the intersection of G across the six cases **before** choosing the second level. Each case retains its own load at s = 0.9.

For a fixed first level i, the largest count of passing groups that a fixed pair of observations can establish is the maximum over j of the sum of |G(i,x,j)| over x. Allowing j to depend on x gives the sum over x of the separate maxima over j. This exchange is exact because different first digits label disjoint branches and each branch selects its second level independently. Each leaf represents 6⁵ = 7,776 labelled layouts. The criterion counts layouts that the observation policy can classify as passing after at most two observations. It assigns equal weight to each labelled layout.

The policy in the article first observes level 4. For an adjacent pair it observes level 5 next. For an opposite pair it observes level 3 next. A second digit equal to five minus the first digit establishes a pass for all completions. Any other second digit leaves a mixed group at these six assessment loads. The resulting passing set is the disjoint union of C45 with adjacent pairs and C34 with opposite pairs. The latter contains the groups with (level 3, level 4) equal to (1,4) or (4,1).

* `conditional_choices.csv` has 1,764 rows, one for each of seven first levels, six first digits, six remaining second levels and seven assessments. The assessments comprise the six individual cases and their intersection (`Common`, `All`). The field `all_pass_digits` lists the second digits in G, separated by spaces. A blank means that no second digit establishes a pass. The field `all_pass_groups` gives the size of G. The indicator `rule_branch` marks the six first-digit and second-level choices of the stated policy in each assessment.
* `conditional_coverage.csv` has 49 rows. For each assessment and first level it reports the best fixed and adaptive coverage, in groups and labelled completions. The two `rule` columns report the stated policy for first level 4 only. A maximisation over the seven first levels yields the best coverage in that assessment.
* `conditional_tree.csv` repeats the crossing and perturbation calculations for C34 with opposite pairs and for the full passing set of the policy (`adaptive`). The columns have the same meanings as in `conditional_limits.csv`. The first crossing for this fixed set bounds the load range over which the stated stopping rule remains sufficient. The comparison of coverage across policies uses only s = 0.9.


For each first level, the six possible first digits each admit six possible second levels. The calculation enumerates all 46,656 such maps and compares their best group count with the sum of the six independent branch maxima in Eq. (16). For the fixed choice, the same second level applies to all six digits. The optimality comparison uses the zero-arm model and the six loads at s = 0.9.
