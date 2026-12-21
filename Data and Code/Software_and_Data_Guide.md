# Software and data guide

When uniform joint stiffness misses a fatigue threshold crossing in a lattice wind turbine tower


## Reproducing the article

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

## Figure and table crosswalk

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

## Computational modules

## Requirements

The MATLAB implementation targets MATLAB R2024b with base MATLAB functions, the standard JVM and a valid MATLAB license. The recorded MATLAB environment is R2024b, version 24.2.0.2712019, PCWIN64. The JVM is used to calculate SHA-256 file identities. Additional MATLAB toolboxes are not required for the supplied numerical modules.

The independent calculations and figure scripts run with Python 3.12.16 and NumPy 2.3.5. The archived timing observations used Python 3.12.14 with NumPy 2.3.5 and OpenBLAS 0.3.30 on Windows 11 build 26200. Install the packages listed in `requirements.txt`. For the timing comparison set `OPENBLAS_NUM_THREADS=1` and `OMP_NUM_THREADS=1` before starting Python.

```text
python -m pip install -r requirements.txt
```

The plotting environment also requires ReportLab, pypdf, pypdfium2 and Pillow at the versions specified in `requirements.txt`. Quantitative Python figure generation uses the Windows Times New Roman fonts in `C:/Windows/Fonts`. MATLAB EMF export requires Windows. The accompanying Figures directory contains SVG exports with outlined lettering. The five PowerPoint sources retain editable text and geometry.

Abaqus/Standard 2025 generated the recorded unloaded short-beam reference. An installed and licensed Abaqus solver is required only to solve those reference input decks again. The connection algebra reads the supplied reference compliance data and does not require a new Abaqus solve. Commercial software binaries are not included. Dependency notices are in `THIRD_PARTY_NOTICES.txt` and `third_party_licenses`.

## Working directory and output safety

Use the directory containing `run_article.m`, `run_article.py` and this guide as the working directory. Preserve its subdirectories and file names. Run the integrity check before numerical calculations.

Choose a new output directory for every execution. The unified entries reject an existing destination so that delivered results and earlier calculations remain intact. The example destinations below are relative to the working directory. Create the parent directory ../study_runs for the examples below before running them. Change the destination name when repeating a command. Source inputs are read without modification.

The entries construct the relative input paths required by the supplied modules. Python copies numerical outputs to the selected destination and removes its temporary calculation tree after successful execution. MATLAB retains the calculation tree and generated outputs beneath the selected destination. An `article_run_summary.json` file records the selected mode, scope, environment and completion status. Logs and numerical results remain with that execution.

## Unified MATLAB workflow

Open MATLAB in this directory and execute the commands in order, inspecting each completed output before the next stage.

```matlab
addpath(pwd)
run_article('verify','all','../study_runs/matlab_verify')
run_article('smoke','all','../study_runs/matlab_smoke')
run_article('formal','all','../study_runs/matlab_formal')
```

`verify` checks distributed input and source identities without running a new numerical analysis. `smoke` runs the module checks and reduced calculations. For the tower solver benchmark, the smoke scope executes its numerical validation without timing. The spatial smoke scope checks assembly, action balance, coefficient recovery and the fatigue kernel. Connection mapping evaluates its algebraic and reference checks. `formal` runs the complete declared calculations and associated quantitative plots. The `modules` mode is also available for module-level execution.

Use a study scope in place of `all` to run only the required calculation. All scopes use the same calling convention and require a new destination.

| Scope | Analysis |
|---|---|
| `legacy` | Fixed-bin fatigue, archived transfer coefficients, local endpoint balances, strength scenarios and domain checks |
| `mechanical` | Single-connection and common 56-connection assembled-tower analyses |
| `near_threshold` | Exploratory 41-load grid and whole-stiffness-interval decisions |
| `matched_benchmark` | Matched endpoint, Taylor, derivative and combined enclosure comparisons |
| `spatial` | Height and east–west partitions with two-parameter stiffness bounds (Fig. 10) |
| `layout` | Column-line assignment, branch slopes, crossings and angle enclosures and load-independent ordering (Figs. 12 and S8, Tables S14 to S18) |
| `tower_benchmark` | Actual-tower direct and bounded solver comparisons |
| `connection_mapping` | Work-conjugate CTJ mapping and unloaded short-beam comparisons |
| `enhancements` | The `spatial`, `tower_benchmark`, `connection_mapping` and `layout` scopes |
| `all` | All supplied MATLAB studies |

For example, the following commands separate spatial analysis from tower validation and timing.

```matlab
run_article('formal','spatial','../study_runs/spatial_formal')
run_article('formal','layout','../study_runs/layout_formal')
run_article('smoke','tower_benchmark','../study_runs/tower_validation')
run_article('formal','tower_benchmark','../study_runs/tower_formal')
```

## Independent Python workflow

The Python entry verifies the complete distribution. Its numerical scopes are `legacy`, `mechanical`, `near_threshold`, `matched_benchmark`, `layout`, `windows` and `rotation`. The layout check solves the augmented structural system, evaluates the matched layouts and plotted trajectories, and bounds the continuous angles with an independent stiffness enclosure. It computes the inward-rounded intervals in decision_bands.csv from the crossing brackets. For Table S17 it verifies the 21 load brackets in spatial_study/results/critical_load_intervals.csv and the class effects in critical_load_effects.csv. For Figure 12(f) and Table S18 the Python calculation checks all 24 common-point comparisons in channel_exchange.csv by a full direction search, direct summation and independent recovery of the section harmonics.

```text
python -B run_article.py --mode verify --scope all --output ../study_runs/python_verify
python -B run_article.py --mode smoke --scope mechanical --output ../study_runs/python_mechanical_smoke
python -B run_article.py --mode formal --scope mechanical --output ../study_runs/python_mechanical_formal
python -B run_article.py --mode formal --scope near_threshold --output ../study_runs/python_near_threshold
python -B run_article.py --mode formal --scope matched_benchmark --output ../study_runs/python_matched
python -B run_article.py --mode formal --scope layout --output ../study_runs/python_layout
python -B run_article.py --mode formal --scope windows --output ../study_runs/python_windows
python -B run_article.py --mode formal --scope rotation --output ../study_runs/python_rotation
```

The unified Python entry does not execute MATLAB. Its `all`, `enhancements`, `spatial`, `tower_benchmark` and `connection_mapping` scopes support integrity verification only. Use the MATLAB entry for the corresponding full numerical studies. The connection package additionally supplies the independent algebraic Python command below.

```text
python -B connection_mapping/code/analyze_connection.py --output ../study_runs/connection_python
```

The independent scalar, operator and derivative checks have separate entries.

```text
python -B code/independent_checks/check_bounds.py --output ../study_runs/independent_bounds
python -B matched_benchmark/verify_derivative_certificate.py --out ../study_runs/derivative_certificate_checks.json
```

The first command checks 120 scalar intervals using 70-digit decimal arithmetic, all expansion orders for the 216 prescribed-operator scenarios, the fixed-operator versus whole-family distinction, and four fallback, domain or overflow cases. Its random seed is 20261014011. The derivative check evaluates 48 small-matrix cases, 4,848 derivative samples, twelve endpoint identities and invariance under rotations within a repeated eigenspace. These checks complement the MATLAB–Python comparisons recorded in the article.

## Input organization and interpretation

| Location | Contents and use |
|---|---|
| `data/original_records` | Original workbooks with the worksheet, formula, drawing and image streams preserved byte for byte |
| `data/archived_ctj` | Original endpoint evidence, coordinate states, matched references and source records |
| `data/prescribed_operators` | Retained numerical matrices for the controlled operator comparisons |
| `config` | Extracted spectra, numerical parameters and operator configuration inputs |
| `mechanical_study/inputs` | Tower nodes, members, spectra, model parameters, baseline displacements and baseline forces |
| `mechanical_study/protocol_single.json` | Single-connection calculation conditions |
| `mechanical_study/protocol_family.json` | Common 56-connection family conditions |
| `near_threshold_study` | Load-grid protocol, required baseline enclosures and calculation entries |
| `matched_benchmark/inputs` | Shared structural and spectral inputs for the matched-method comparison |
| `spatial_study/results` | Two-zone responses, column-line layouts, contrast and load paths, and angular enclosures |
| `tower_solver_benchmark` | Solver inputs, retained accuracy and timing outputs, and plotting entry |
| `connection_mapping` | Six-component connection records, short-beam reference data, input decks and analysis entries |
| `figure_sources` and `figure_analysis_inputs` | Programs and data defining published quantitative curves |

The two original workbooks are `0338_Markov_matrices.xlsx` and `0339_Tubular.xlsx`. The runtime mapping restores their module-specific names and locations when the calculation tree is assembled. Source extraction programs are retained because the extracted scientific records depend on them. The numerical prefixes in distributed file names identify these source records and their manifest entries.

In the Markov workbook, the `My` and `Mz` sheets each use cells `A3:A130` for 128 mean moments, `B2:DY2` for 128 full ranges and `B3:DY130` for the 128 by 128 count matrix. The reader resolves the named sheets through workbook relationships. All 16,640 required cells on a sheet must contain finite numerical values. Formulas, spreadsheet errors, strings and missing cells are rejected. Ranges and counts must be nonnegative. Fractional cycle weights are retained without normalization or rounding. The recorded full range is the peak-to-valley difference.

Moment means and ranges in the source workbook are in kN m. The calculation multiplies them by 10^6 to obtain N mm. Structural lengths are in mm, stresses in MPa and rotations in radians. The nominal fatigue index, normalized connection stiffness and load multiplier are dimensionless. The article defines the mathematical variables, fatigue resistance, angular grids and analysis conditions.

The formal `legacy` calculation writes `channel_signs.csv` to the output root. For each spectrum it compares the signed index with the two same-sign envelope sums, their maximum and the sum of the channelwise maxima. A shortfall counts if it exceeds 1e-12 in absolute index. The final two columns give the largest relative and absolute shortfalls of the better same-sign sum. `RelabelledPositiveEnvelope` applies the original spectrum to both negative envelope endpoints. This equals the positive-envelope result after reversing the coefficient and mean conventions together.

The four archived release labels are `D17_section_legacy`, `D17_section_plate_all_conditional`, `D17_section_plate_to_leg` and `D17_section_rigid`. Each contains the same 228 members. Join member dimensions and classes to transfer records using the combination of `CaseID` and `ElementID`, rather than row position. Four spectrum constructions per member give 3,648 member–spectrum records. Related release, spectrum and load cases retain their common source identity.

The CTJ records identify each endpoint, its matched reference, parent preload state and source. The A24 and A20MATCH families have different mesh and assembly bolt states. Amplitude variants reuse their parent assembly. These identifiers must be preserved when selecting endpoint pairs or interpreting the local action balances.

## File integrity and generated matrices

`provenance/runtime_manifest.csv` contains the distributed path, runtime path, scientific role, byte count and SHA-256 value for the inputs and source modules used to construct a calculation tree. `provenance/distribution_manifest.csv` covers the distributed files. Module-specific `package_manifest.csv` files, and the near-threshold `file_manifest.json`, identify their local dependencies. Do not rename or edit files covered by these manifests when reproducing the delivered calculation.

The controlled operator families use seeds 20261013 and 2026101303. Their generation programs retain the random-number call order. The retained CSV matrices enable direct comparison without differences from QR sign choices or numerical-library implementations. Read these full-precision matrices for the reported cross-language comparisons. The article and Supplementary Information give the scientific generation rules and comparison tolerances.

Verification reports an error if a required file is absent or its content differs from its manifest. Inspect the reported relative path and use the intact supplied input. Keep exploratory changes in a separate working copy with explicitly revised scientific configurations.

## Output tables and figures

Output tables retain computational precision. Lower and upper columns bound the target under the stated calculation conditions. Attained values come from evaluated states. Decisions apply to a specified model and parameter set. Reported counts refer to scenarios on the same structure.

The near-threshold calculation writes `load_grid_results.csv` for all 41 load multipliers. The matched-method calculation writes `comparison.csv`, `timing_repeats.csv`, `attained_reference.csv`, `retained_points.csv`, `full_grid_checks.csv` and `summary.json`. Its `BoundStatus` field distinguishes the endpoint estimate from analytic enclosure methods. The spatial calculation writes `surfaces.csv`, `enclosures.csv`, `formal_summary.csv`, `common_path.csv`, `member_targets.csv` and `mechanism_states.csv`. Module README files describe their direct entries and remaining output fields.

The supplied Python figure entry generates fifteen quantitative figures from the fixed plotting inputs.

```text
python -B figure_sources/reproduce_figures.py --output ../study_runs/quantitative_figures
```

Formal MATLAB calculations produce Figures 10 to 12. The following commands render the supplied tables directly, preserving the recorded timings for Figure 11. Run them from the directory containing this guide.

```matlab
addpath('spatial_study','tower_solver_benchmark')
plot_spatial_study('spatial_study/results','mechanical_study/inputs','../study_runs/figure10')
plot_tower_solver_benchmark('tower_solver_benchmark/results','../study_runs/figure11')
plot_exchange('spatial_study/results','spatial_study/results','../study_runs/figure12')
plot_range_order('spatial_study/results','../study_runs/figureS8')
```

The MATLAB plots include editable FIG files and vector PDF, SVG and EMF exports. See the spatial study guide for output names and their links to the main and supplementary tables. The accompanying Figures directory contains SVG exports with outlined lettering. The five PowerPoint sources retain editable text and geometry.

## Interpreting the layout and sign calculations

The MATLAB layout run writes `ordering/order_bounds.csv` and `ordering/order_profiles.csv`. The same tables are supplied in `spatial_study/results`. Compare the classes in the column order `LowerClass` over `UpperClass`. The first class supplies an attained lower curve. The second supplies an upper curve for each cell. Multiply `LowerRatioExcess` by 100 for the percentage lower bound on the excess of the first class over the second. The Python layout run writes `layout/independent_order.csv`. The two implementations use different partitions. Check each lower bound against its own `Target`, and check full coverage in both outputs.

The lower curves use witnesses from the threshold calculation. For the comparison over positive loads the stress ranges are scaled at fixed cycle counts. Both codes test the upper-curve knees in squared load. MATLAB accumulates terms on each side of a knee. Python reconstructs the lower segments directly from the occupied bins. The profiles in Figure S8 use the fifth-power limit at the left endpoint and the cubic limit at the right. Figure 12(f) uses the two channel contributions at one maximizing point. The vertical-only maximum over the circumference uses the absolute constant term plus the harmonic amplitude.

For each of the four spectrum treatments in the archived member calculations, the two moment channels can select their signs separately or use one common sign. Each channel retains its selected sign across all of its occupied bins. In the prescribed-operator tables, the cohort keys `regression` and `new_numerical_audit` identify the eight regression families and four additional families, respectively. A family contains six perturbation magnitudes and three load levels.

## Timing experiments

Run formal timing while no other intensive calculation is active. Keep the recorded method order, warm-up, repetition count and common-preparation accounting. Structural solves, recovery, fatigue evaluation and bound propagation must be compared under the same inputs and output requirements. Recomputed wall-clock measurements depend on the processor, numerical libraries and system activity.

The controlled-operator experiment uses one warm-up and five timed calls per case and method. Structural-query batches contain 17 states and are repeated five times after an untimed batch. The matched-method experiment uses one untimed full evaluation and three timed repeats with cyclic method order. Its Python timings set numerical-library thread counts to one. The tower complete-query timing uses MATLAB R2024b on an Intel Core i9-14900KF system and five rotated batches. The scientific timing definitions and observations are retained in the article and Supplementary Information.

The original matched-method timing observations are in `data/timing/matched_python_timing.csv` and `data/timing/matched_matlab_timing.csv`, with conditions in `matched_timing_conditions.json`. They support the published cost comparison and are separate from deterministic model outputs. `mechanical_study/run_mechanical_benchmark.m` provides the structural-query timing calculation. The tower benchmark module also permits validation and timing to be run separately, as described in its README.

## Optional short-beam finite-element calculation

The delivered reference data allow the algebraic CTJ calculation to run directly. To solve the three unloaded B31 short-beam meshes and extract all six tip-action responses again, use the installed Abaqus command with the supplied script.

```text
python -B connection_mapping/code/reproduce_stub.py --abaqus abaqus --output ../study_runs/stub_reference
```

Replace `abaqus` with the full executable or launcher path if it is not available on the system path. The input decks retain the 4-, 8- and 16-element meshes used in the reference comparison. Preserve the stated coordinates, action units and reference-length transport when comparing regenerated compliances.

## Sources and file organisation

The source tower and fatigue methods are described by Xiong et al., Engineering Structures 302 (2024), 117314, DOI 10.1016/j.engstruct.2023.117314, and Xiong et al., Journal of Constructional Steel Research 214 (2024), 108492, DOI 10.1016/j.jcsr.2024.108492. The connection geometry and its source-to-tower mapping are documented in Xiong, Fatigue Assessment and Optimization Design Methods for Ultra-High Upright Lattice Wind Turbine Towers, Sichuan University, 2025. Dongfang Electric Wind Power Co., Ltd. and Goldwind Science & Technology Co., Ltd. supplied data for the source study.

The original records, derived computational inputs and generated numerical outputs are organized separately. The article presents the core scientific method and findings. Supplementary Information contains detailed derivations and extended scientific evidence. This guide and the module README files contain the software-operation and data-use instructions.

## Parameter labels in stored tables

The common spring-stiffness parameter denoted by xi in the article is stored under the column name `Theta` in the common-parameter mechanical-study CSV tables. It is dimensionless and differs from the loading-direction angle. Use the article definitions when interpreting stored column names.


Connection records

For each of the 70 CTJ endpoints, endpoint_state.json contains the case identifier and completion flag. The numerical responses and model properties are in the associated evidence.json and metadata.json records. Digests in the source pointers and summaries identify the upstream records. Use 0337_source_manifest.json in data/archived_ctj and the manifests in provenance to verify the distributed extracts. The upstream extraction programs in code/archival_extraction require the native solver databases and external model modules. The calculations above start from the supplied endpoint extracts.
