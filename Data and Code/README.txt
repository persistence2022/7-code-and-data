When uniform joint stiffness misses a fatigue threshold crossing in a lattice wind turbine tower


Reproducing the article

Extract the archive before running any command. Use the directory containing this file as the working directory. Install the dependencies in requirements.txt. Use Python 3.12 with assertions enabled and separate, new output paths outside the distribution. In these examples the parent folder must be writable. Start with the integrity check.

    python -B run_article.py --mode verify --scope all --output ../check_integrity
    python -B run_article.py --mode formal --scope layout --output ../check_layout
    python -B level_search/level_search.py . ../check_levels
    python -B extension/verify_orbits_full.py . ../check_levels ../check_orbits.json
    python -B extension/check_witness.py --summary ../check_levels/summary.json --output ../check_witness.csv
    python -B extension/pattern_counts.py --results ../check_levels --output ../check_patterns.csv
    python -B extension/level_changes.py --results ../check_levels --output ../check_changes.csv --overlaps ../check_overlaps.csv
    python -B extension/grid_extension.py --output ../check_grid
    python -B extension/family_search.py . ../check_families
    python -B extension/continuous_controls.py --output ../check_controls --families ../check_families/family_critical.csv
    python -B extension/finite_changes.py --output ../check_transfer
    python -B extension/placement_windows.py --output ../check_windows
    python -B extension/rotation_demand.py --output ../rotation_output
    python -B extension/conditional_screening.py --output ../conditional
    python -B extension/connection_sensitivity.py . ../connection_results

For Tables 6 and 7 and Section S15.9, run extension/conditional_screening.py. It expands the symmetry classes before grouping completions. The seven conditional tables in extension/results include the two-observation counts, the optimal coverage for each first level and the load brackets of the passing subsets. Use the individual assessment multiplier of each case. Details are in extension/conditional_screening.md.

For Section 4.10 and Section S15.10, run extension/connection_sensitivity.py. The file offset_sensitivity.csv covers 90 fixed-layout crossings. The file rotation_envelopes.csv gives 12 sets of rotation demands and bounds. The two assumed arm lengths change both the moment arm and the elastic member length. Keep the physical spring stiffnesses fixed. See extension/connection_sensitivity.md for the equilibrium equations and the angular bounds.

Table 4 combines the five discrete families in family_critical.csv with uniform intervals in continuous_controls.csv. The independent calculation also produces winning_layouts.csv at the 30 attaining layouts. The 54 positions in load_sweep.csv supply Table S22 and the lower panels of Figure 9. The finite_changes.csv and level_transfer.csv tables give pointwise damage differences and signed transfer changes for Section 4.7 and Table S23. In extension/README.md and extension/family_search.md, see the definitions, bounds and comparison rules. These six tables are in extension/results.

The same directory contains paired_points.csv (630 crossing brackets), paired_summary.csv (42 cases, including the seven pure-moment Design cases in Table 5), windows.csv (six cross-model comparisons in Table S24) and level_gaps.csv (54 comparisons of level 4 with the other levels). The six rows in rotation_demand.csv give the spring rotation demands for isolated torque in Section S15.8. Import word, choice and Layout as text to retain all seven digits. The two standalone commands for these five files use the supplied family search and continuous controls. The equivalent formal Python scopes windows and rotation place the respective results in subdirectories of the same names. See extension/README.md for the input dependencies, definitions and comparison rules.

The layout scope reproduces the uniform and fixed full-height comparisons in Table 1 and Sections S14.1–S14.6. Run the level-wise search, independent verification, pattern counts and grid study separately. For a shorter check, replace ../check_levels in the verification and counting commands by level_search/results to use the supplied arrays. The unified driver does not run these additional studies.

The level_search/results directory contains summary.json and three Boolean NumPy arrays. The zero-based index of each entry gives a seven-digit base-six word, padded on the left and read from bottom to top. True means a strict exceedance of 0.8 at the comparison multiplier. A20MATCH denotes A20 in the text. The three exceedance counts in design, A24 and A20 order are 4,736, 24,936 and 16,416. Compare the decisions and the brackets in Tables S19–S20. Small numerical differences and symmetry-related choices of maximiser can occur across platforms.

The files level_changes.csv and level_overlaps.csv in extension/results give the single-level comparisons in Table S21 and the counts for all 21 pairs of levels, including Table 2. The files in extension/results also provide the independent symmetry check (orbits_full.json), common-point calculations (witness.csv), layout counts (pattern_counts.csv, Table 2) and the 585 grid calculations (grid_cases.csv and grid_summary.csv, Table 3). See extension/Independent_orbit_verification.md and extension/README.md for methods, assumptions and column definitions. The input spectra are marginal counts. No synchronised time histories are included.

Figure and table crosswalk

The plotting modules use local output numbers. Use the following map when relating those labels to the article.

| Archive figure | Article figure |
|---|---|
| 12 | 3 |
| 6 | 5 |
| 9 | 6 |
| 10 | 7 |
| 2 | 8 |
| 3, 4, 5, 7, 8, 11 | S9, S10, S11, S12, S13, S14, respectively |
| S1 to S7 | S1 to S7 |
| S8 | 2 and S8, drawn from the order bounds and profiles |

The intervals for the full-height comparisons are in spatial_study/results/decision_bands.csv. The supplementary tables S1 to S18 retain their numbering. For the published graphics, the three programs below create native PowerPoint sources for Figure 1, the graphical abstract, Figure 4, panel 7(a) and Figure S15. Run from the same data directory with Microsoft PowerPoint for Windows, the Times New Roman fonts, pywin32, PyMuPDF and ReportLab. The latter packages can be installed separately using python -m pip install pywin32 PyMuPDF reportlab. The numerical studies above do not use Office.

    python -B artwork/powerpoint_artwork.py --data-root . --output ../replay_drawings
    python -B artwork/layouts.py --data-root . --output ../replay_drawings
    python -B artwork/supplementary_port.py --data-root . --output ../replay_drawings

The scripts read the supplied results inside the data root. Figure 4 uses the critical-load brackets and extension/results/grid_summary.csv as controls. The following commands apply the journal lettering to the quantitative plot layers and assemble the final vector graphics. The two input directories contain the numerical plotting layers used by the lettering scripts. Use the crosswalk above after rerunning the underlying Python or MATLAB plotting modules if regenerating these layers from scratch.

    python -B artwork/refine_main.py artwork/inputs/Main ../replay_drawings ../replay_drawings ../replay_article_figures
    python -B artwork/refine_si.py artwork/inputs/Supplementary ../replay_article_figures/Supplementary
    python -B artwork/order_curves.py --data-root . --output ../replay_article_figures
    python -B artwork/load_sensitivity.py --data-root . --output ../replay_sensitivity

Figures 2 and S8 use spatial_study/results/order_bounds.csv and order_profiles.csv. The two functions in Figure 2(a) are defined in Section 3.2. The lettering program skips S8. Figure 9 uses the article number directly. Its script reads extension/results/family_critical.csv and extension/results/load_sweep.csv and writes PDF, SVG and a 600 dpi PNG. It needs ReportLab, PyMuPDF and Times New Roman. Supply --fonts with the path to the font directory if necessary. Add Figure_S15.pdf from ../replay_drawings to ../replay_article_figures/Supplementary. A new folder for each run prevents overwriting earlier exports. The guide below describes the original modules and uses their output numbers.

COMPUTATIONAL MODULES

See Software_and_Data_Guide.md for installation, input tables, scientific settings and output fields.

COMPUTATION
MATLAB R2024b or later with the standard JVM and a valid license is required for the MATLAB implementation. Python 3.12 with the packages in requirements.txt provides a separate implementation. Install the Python dependencies using python -m pip install -r requirements.txt.

From MATLAB, add this directory to the path and execute the required mode.
run_article('verify','all','../matlab_verify')
run_article('smoke','all','../matlab_smoke')
run_article('formal','all','../matlab_formal')

Python checks the complete distribution and provides independent numerical calculations for selected scopes.
python run_article.py --mode verify --scope all --output ../python_verify
python run_article.py --mode smoke --scope mechanical --output ../python_mechanical_smoke
python -B run_article.py --mode formal --scope matched_benchmark --output ../python_matched_formal
python -B run_article.py --mode formal --scope layout --output ../python_layout
python -B run_article.py --mode formal --scope windows --output ../python_windows
python -B run_article.py --mode formal --scope rotation --output ../python_rotation

Use a new output directory for each execution. Verification checks the supplied file hashes. Smoke mode checks the calculation modules and a reduced set of cases. Formal mode executes the numerical studies for the selected scope. Follow the single-thread settings in the guide for timing. Run timing experiments without other intensive tasks.

The MATLAB all scope covers legacy, mechanical, near_threshold, matched_benchmark, spatial, tower_benchmark, connection_mapping and layout. The enhancements scope selects the last four. The Python all scope verifies file integrity. Python numerical scopes are legacy, mechanical, near_threshold, matched_benchmark, layout, windows and rotation. The two entries run independently and leave their results in the specified output directories.

INDEPENDENT NUMERICAL CHECKS
python code/independent_checks/check_bounds.py --output ../independent_bounds

This separate calculation checks 120 scalar intervals using 70-digit Decimal arithmetic and all expansion orders for 216 prescribed operators. It also distinguishes a fixed-operator remainder bound from a whole norm-ball uncertainty bound and exercises four forced fallback, domain and overflow cases. It uses the same declared kernel and retained operator matrices with independent arithmetic and direct solves.

python matched_benchmark/verify_derivative_certificate.py --out ../derivative_certificate_checks.json

This independent check evaluates 48 small-matrix cases and 4848 derivative samples, twelve scalar endpoint identities and invariance under rotations within a repeated eigenspace.

QUANTITATIVE FIGURES
python figure_sources/reproduce_figures.py --output ../replay_archive_figures

This command draws Figures 2 to 9 and S1 to S7. It uses Times New Roman fonts in C:/Windows/Fonts. The formal MATLAB scopes spatial, tower_benchmark and layout generate Figures 10, 11 and 12, respectively. The layout scope also computes the continuous critical loads in Table S17 and the channel contributions in Table S18. It checks layout ordering over all positive load multipliers under the linear range-only model and generates Figure S8. The costs plotted in Figure 11 use the recorded timing observations. To plot the published measurements, use the supplied results table as described in the guide. See the article crosswalk above for Figure 1, Figure 3 and the graphical abstract.

DATA
data/original_records contains both original workbooks with local save paths and personal file properties omitted. data/archived_ctj contains original numerical endpoint evidence, coordinate states and their source records. data/prescribed_operators contains the retained numerical matrices used by the MATLAB operator calculations. config supplies numerical parameters, spectra and operator inputs. Source extraction programs document the origin of the CTJ records. No finite-element solver installation is required to recompute the reported endpoint algebra from these extracts.

The provenance/runtime_manifest.csv maps inputs and code into the temporary calculation tree and specifies their SHA-256 values. The provenance/distribution_manifest.csv additionally covers the complete supplied package, and the mechanical, matched, spatial, tower-solver and connection modules have separate package manifests. The near-threshold module uses file_manifest.json. The distribution manifest covers the remaining scripts and results. The calculation tree is generated under the selected output directory. This mapping preserves the relative input paths expected by the scientific modules. The inputs remain unchanged during execution.

mechanical_study/inputs contains the tower nodes, members, spectra, baseline displacements, baseline forces and model parameters. protocol_single.json and protocol_family.json define the single-connection and 56-connection analyses. near_threshold_study contains the exploratory 41-load calculation and its necessary endpoint baseline. Numerical plotting tables are retained separately in figure_sources and figure_analysis_inputs because they define the published curves and the reported timing measurements. Recomputed timings depend on the execution environment. The original three-repeat timing observations for the matched-method comparison are in data/timing/matched_python_timing.csv and matched_matlab_timing.csv. matched_timing_conditions.json records their execution conditions and source identity. These observations support the method-cost comparisons in Supplementary Table S9 and are distinct from reproducible deterministic model outputs.

Moment units are N mm, stress units are MPa, and structural dimensions are mm. The nominal fatigue index, common stiffness parameter and load multiplier are dimensionless. The article and Supplementary Information define the kernels, point/direction grids, parameter sets and numerical acceptance conditions.

SOURCE INFORMATION
The source tower and fatigue methods are described by Xiong et al., Engineering Structures 302 (2024), 117314, DOI 10.1016/j.engstruct.2023.117314, and Xiong et al., Journal of Constructional Steel Research 214 (2024), 108492, DOI 10.1016/j.jcsr.2024.108492. The connection geometry and source-to-tower mapping are documented in Xiong, Fatigue Assessment and Optimization Design Methods for Ultra-High Upright Lattice Wind Turbine Towers, Sichuan University, 2025, and in the Supplementary Information. Dongfang Electric Wind Power Co., Ltd. and Goldwind Science & Technology Co., Ltd. provided data for the source study.

DEPENDENCIES
Dependency licenses and notices are supplied in third_party_licenses and THIRD_PARTY_NOTICES.txt. Commercial software binaries are not distributed.

ADDITIONAL MODULES
spatial_study uses mechanical_study/inputs for two stiffness partitions and for equal-inventory contrasts across four column lines. Its tables include the assignments, active branches, sampled paths, threshold decisions and continuous-angle enclosures. tower_solver_benchmark compares assembled and reduced solvers with a bounded port series on the same material-point grid. connection_mapping calculates the two-sided CTJ operator and the unloaded circular hollow section reference.

All worksheet streams, formulas, cell values, shared strings, styles and embedded illustrations are preserved byte for byte. Derived model inputs, algebraic connection records, computed target tables and timing observations are organized separately from data/original_records. Software versions in dependency requirements identify the actual numerical environment.


Connection records

For each of the 70 CTJ endpoints, endpoint_state.json contains the case identifier and completion flag. The numerical responses and model properties are in the associated evidence.json and metadata.json records. Digests in the source pointers and summaries identify the upstream records. Use 0337_source_manifest.json in data/archived_ctj and the manifests in provenance to verify the distributed extracts. The upstream extraction programs in code/archival_extraction require the native solver databases and external model modules. The calculations above start from the supplied endpoint extracts.
