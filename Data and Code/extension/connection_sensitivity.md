# Connection offsets and rotation demand

From the Data and Code directory, run the command below in Python 3.12 with NumPy 2.3.5. Keep assertions enabled and choose a new output directory.

    python -B extension/connection_sensitivity.py . ../connection_results

The first argument identifies the data root. The second receives two CSV files. Read layout codes as text to retain leading zeros. The calculation uses double precision. Across numerical libraries, compare the overlap of the load brackets and the signs of the margins relative to 0.8. The last digits of rotations and bounds may vary.

## Physical stiffness and effective arm

The calculation uses the original 17 m span, fixed bases, rigid top constraint, 228 members and 56 ordinary crossbar ends. Input geometry, sections and marginal spectra are in `mechanical_study/inputs`. All lengths are in mm, forces in N and stresses in MPa. The elastic and shear moduli are 206,000 and 79,000 MPa, respectively.

The physical springs remain fixed in N mm/rad throughout the offset comparison. The Design values are 0.1 and 10 times the original beam stiffness 4EI/L. A24 and A20 (A20MATCH in the data) use the central chords at the smaller step in `connection_mapping/inputs/port_matrices.csv`. The low stiffness is the reciprocal of entry (5,5) of the inverse matrix. The high stiffness is entry (5,5) of the matrix itself. These describe relaxed and constrained complementary coordinates at the same port.

The assumed rigid arm extends from each column towards the crossbar interior. Its length takes the values 0, 475 and 675 mm. The two positive lengths coincide with the fork and port distances in the local geometry. They are alternative idealisations of the effective rigid length. The original elastic crossbar length of 6010.408 mm decreases by the arm length. The displacement at the spring on the column side includes the cross product of the column rotation with the arm vector. A scalar relative rotation about the local z axis acts between this point and the elastic crossbar. Both the moment arm and the flexible length therefore change. The nominal stress calculation covers the ends of the elastic members.

## Equilibrium and critical multipliers

The program builds the beam equations directly from the tabulated nodes and members. It eliminates each relative rotation by local equilibrium before assembling the 486 independent nodal coordinates. For an element stiffness K, compatibility map B including the arm, selector e of the column-end rotation and physical spring k, the row giving the relative rotation is

    r = −(eᵀ K B) / (eᵀ K e + k).

The displacement map is B + e r. The element contributes Bᵀ K (B + e r) to the assembled stiffness. Six unit actions at the master provide both load representations. Moment uses horizontal moments and torque. Thrust replaces each unit horizontal moment with the force and moment of a horizontal force applied at 180 m, normalised at 81.9 m. The master is at 87.5 m. The force and moment factors in the N–mm system are 1/98100 and 92500/98100. The applied torque remains unchanged.

For each layout, the Euclidean norm of the two horizontal stress coefficients maximises the bending contribution over horizontal directions. Both damage terms use the same section angle. A 288-point search around each circumference followed by four local refinements supplies a candidate point. The code alternates point selection and load bisection three times. Direct summation over the input bins establishes an exceedance at the upper multiplier. A separate calculation checks all 456 ends at a multiplier lower by 4 × 10⁻⁹. Each end starts with 12 arcs. The larger endpoint magnitude plus the harmonic interpolation remainder bounds each channel on an arc. For an arc of width h in radians, each coefficient remainder is bounded by the harmonic amplitude times h²/8. The horizontal bound uses the Euclidean norm of the two remainders. The code pads these transfer bounds by a relative 10⁻¹² and an absolute 10⁻²³ MPa/(N mm), and bisects arcs until their index bounds are below 0.8 − 10⁻¹⁰.

`offset_sensitivity.csv` contains 90 rows for three stiffness pairs, two load representations, three arm lengths and five fixed layouts. The codes 0555255, 0000000 and 1111111 designate a level-wise layout, a repeated adjacent pair and a repeated opposite pair. Low and High assign the corresponding stiffness to all 56 springs. The two k columns describe the available pair. Each bracket applies to the specified layout. The last two columns give the domain bound at the lower multiplier and an attained value at the upper multiplier. The two uniform endpoints are individual controls. The continuous uniform sweep in the article applies to the original geometry.

## Rotation envelopes

`rotation_envelopes.csv` gives 12 results for layout 0555255 with zero arm length, grouped by loading, stiffness pair and spring group. Each group contains 28 ports. The All rows of `extension/results/family_critical.csv` specify the upper multiplier and the attaining material point. The chosen horizontal direction maximises the absolute normal stress from horizontal loading at that point. Its opposite gives the same absolute rotations. The code recovers relative rotations from the condensed beam solution. Probe half-spans in `extension/results/rotation_demand.csv` are available for A24 and A20. Empty entries denote the Design pair, for which no local probe is assigned.

For each channel, evaluate the absolute mean plus half the range within each occupied bin and take the largest such value across bins. Each half-range column uses the largest half-range alone. The values include the load multiplier and are in microradians. The two columns ending in `ports_outside` count exceedances of the probe magnitude under one channel at a time.

For `sum_bound_urad`, add the two absolute peak magnitudes at each port before maximising over the group. For `any_direction_bound_urad`, also maximise the absolute horizontal rotation over loading direction at each port. Both are upper bounds based on the occupied marginal bins. Estimation of a simultaneous peak would require information about the joint loading history.
