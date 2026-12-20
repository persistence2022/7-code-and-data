# Independent verification of the level-wise search

Run from the root of Data and Code using Python 3.12 and NumPy 2.3.5. Supply a results folder containing summary.json, Design.npy, A24.npy and A20MATCH.npy from the exhaustive search. The last argument must be a new output file. Keep Python assertions enabled.

    python -B extension/verify_orbits_full.py . PATH_TO_RESULTS orbits_check.json

## Model and symmetry

An independent implementation assembles the 542-coordinate beam system from the nodes and member sections. Bending energy follows from the two end rotations relative to the chord of each element. The four upper nodes follow the loading master and the four bases are fixed. The same member fatigue classes, angular freedom, cyclic weights and stiffness ratios apply as in the primary comparison. This implementation does not import the primary solver.

Each seven-digit base-six word lists the two stiff lines on each level, from bottom to top. The four lines in order are +X, +Y, -X and -Y. Digits 0 through 5 encode the six unordered pairs in lexicographic order. A common rotation or reflection of all levels preserves the geometry, constraints and range-only index. In particular, reflection can reverse the sign of the axial torque, which leaves range-only damage unchanged. The script computes a canonical word under the eight symmetries of the square. The 279,936 words form 35,072 orbits of sizes 2, 4 and 8, with multiplicities 64, 64 and 34,944 respectively.

## Independent bounds

For each input direction solve the port equation t = W(g + Ct), where W has entries 1/(1 + chi_j) on the diagonal. Let l and u bound these diagonal weights. For w = (l + u)/2 solve t0 = w(g + C t0). With absolute values taken componentwise,

    |t - t0| <= (u - l)/2 |g + C t0| + u |C| |t - t0|.

The infinity norm of u |C| is below one in all three cases. The matrix I - u |C| therefore has a nonnegative inverse by the Neumann series. This gives a componentwise envelope on the port solution, propagated to the constant, sine and cosine terms of each pointwise stress coefficient. At each comparison load 448 of 456 ends have upper bounds below 0.79999. Their bounds also apply at the smaller bracket loads by monotonicity.

At each retained end the maximum over horizontal moment directions is the Euclidean norm of the two horizontal coefficients. For a harmonic f = d + a sin(phi) + b cos(phi), let A = hypot(a,b). The absolute second derivative of f squared does not exceed 2 A (|d| + 2 A). The squared horizontal norm and squared vertical coefficient are interpolated separately from their endpoint values on each arc. The radius for one squared harmonic is one eighth of the squared arc width in radians times the derivative bound. Beginning with 23 arcs, the script bisects the unresolved arcs until a sample lies more than 1e-11 above the comparison value or all arc bounds fall more than 1e-11 below it. These are double-precision checks of analytic inequalities.

## Checks and interpretation

Each orbit is evaluated before reading the primary decisions. The decisions are expanded by orbit membership and compared one by one with the stored Boolean arrays. The script also checks all orbits at each reported lower bracket load and against the stored upper bound on the maximum at each comparison load. At the upper bracket load it checks the reported witness assignment for exceedance. Its witness check at the comparison load requires an attained value above the reported lower value minus 1e-10. The recorded clearance fields are minimum numerical separations in the accepted arc and sample tests. They are conservative diagnostics and do not estimate physical uncertainties, probability or the exact distance to the threshold.

