# Experimentally Grounded Language Representations for Copolymer Exploration

## Overview

This repository provides the experimental data, processed representations, and Python analysis code used to evaluate language-guided materials exploration in a library of 43 crosslinked copolymers. The workflow integrates chemical structure and composition, experimentally measured time-domain NMR (TD-NMR) molecular dynamics, and solution-state NMR responses associated with copolymer–lipid interactions.

Chemical structure/composition and TD-NMR measurements constitute the explanatory representations (X) used for material selection. Solution-NMR responses (Y) are retained as independent experimental evaluation endpoints and are not used to construct the representations or select materials.

```text
Chemical structure and composition ─┬─ RDKit numeric descriptors
                                    └─ Chemical Language
                                                   ┐
TD-NMR measurements ────────────────┬─ TD-NMR numeric descriptors
                                    └─ Dynamic-State Language
                                                   ↓
                                     Material representation (X)
                                                   ↓
                                     Sequential maximin selection
                                                   ↓
Solution-NMR responses (Y) ──────────> Independent post-selection evaluation
```

## Repository structure

```text
Copolymer-lipid-interaction-study_ver.3/
├── 01_TDNMR_descriptor_extraction.ipynb
├── 02_Dynamic_State_Language.ipynb
├── 03_SolutionNMR_endpoint_generation.ipynb
├── 04_Chemical_representation.ipynb
├── 05_2_Final_exploration_analysis.ipynb
├── 05_Final_exploration_analysis_fixed.py
├── plot_Figure5_revised.py
├── Source data.zip
├── requirements
└── README.md
```

The first four notebooks generate intermediate representations and independent evaluation endpoints. The step 05 notebook is a Google Colab launcher for the accompanying full Python analysis script. The separate Figure 5 script generates the final coverage and conditional early-selection summaries from the step 05 outputs.

Extract `Source data.zip` before running the notebooks. The files listed below are the inputs and processed representations required by the workflow. Use the corrected chemical data throughout; do not mix them with earlier chemical representation outputs.

## Source data and data dictionary

### Input and reference files

| File | Description |
|---|---|
| `AddD2O_CPMG_T2_Relative_Intensity_smoothed_44copolymers.csv` | Smoothed CPMG transverse-relaxation profiles under D2O-swollen conditions, used as input to the TD-NMR descriptor extraction. The final matched library contains 43 copolymers. |
| `copolymer_composition.csv` | Copolymer identities, monomer and crosslinker identities, and composition fractions. |
| `component_smiles.csv` | Component identities and corrected molecular SMILES used in the chemical representation. |
| `roi_peak_features_with_blank_relative.csv` | Processed solution-NMR ROI features, including responses relative to the blank sample. |
| `ZG_to_FunctionalGroup_weights.csv` | Predefined ROI-to-functional-group mapping weights. |
| `06_Hierarchical_Language_Representation.csv` | Previously established within-regime standardized solution-NMR descriptors used by step 03 to obtain the independent evaluation endpoints. |

### Processed representations and independent evaluation endpoints

| File | Role |
|---|---|
| `01_TD_NMR_descriptors.csv` | Seven TD-NMR numeric descriptors (X). |
| `01_Dynamic_State_Language.csv` | Standalone Dynamic-State Language descriptions for inspection and reporting. It is also supplied to step 05 for auditing, not used as a fixed full-library language representation in the repeated benchmark. |
| `03_RDKit_Numeric_Final.csv` | Six composition-derived RDKit numeric descriptors (X). |
| `04_Chemical_Language_Sentences.csv` | Corrected chemical sentences for the 43 copolymers and the basis of the Chemical Language representation (X). |
| `05_Chemical_Language_Embedding_384D.csv` | Corrected normalized 384-dimensional Chemical Language embeddings (X). |
| `03_SolutionNMR_independent_Y.csv` | Four chemically resolved solution-NMR responses and their corresponding standardized descriptors (Y). Only the glycerol-, alkenyl-, and alkyl-chain-associated responses are used for the two Figure 5 response spaces. |

The Figure 5 summary CSVs described in the [Figure 5 source data](#figure-5-source-data) section can be retained with this archive. The complete step 05 output archive is also useful for direct figure reproduction and audit.

## Analysis workflow

### 01. TD-NMR descriptor extraction

Notebook: `01_TDNMR_descriptor_extraction.ipynb`

The TD-NMR relaxation curves are analyzed using a non-negative inverse Laplace transform with ridge regularization. The final analysis focuses on the D2O-swollen CPMG condition.

Seven descriptors characterize the experimentally measured dynamic behavior:

| Descriptor | Description |
|---|---|
| `ShortFraction` | Fraction of the relaxation-time distribution at T2 < 1 ms. |
| `MidFraction` | Fraction at 1 ms ≤ T2 < 30 ms. |
| `LongFraction` | Fraction at T2 ≥ 30 ms. |
| `Weighted_logmean_T2_ms` | Log-weighted mean T2 (ms). |
| `Width_log10T2` | Distribution width in log10(T2) space. |
| `N_detected_peaks` | Number of detected relaxation-distribution peaks. |
| `Entropy_norm` | Normalized distribution entropy. |

Main input: the smoothed CPMG profiles.

Main output: `01_TD_NMR_descriptors.csv`. The notebook also generates the ILT distributions for inspection.

### 02. Dynamic-State Language

Notebook: `02_Dynamic_State_Language.ipynb`

Dynamic-State Language is a structured description of experimentally observed molecular dynamics, expressed through four aspects:

- Relaxation-population balance
- Distribution topology
- Dynamic-state coexistence
- Dynamic heterogeneity

Input: `01_TD_NMR_descriptors.csv`.

Main output: `01_Dynamic_State_Language.csv`.

This standalone table provides representative descriptions for reporting and auditing. During the repeated exploration benchmark in step 05, the data-dependent language thresholds are fitted anew using only the 30 initial materials in each repeat. Width, peak count, and entropy thresholds are based on the 33rd and 67th percentiles of the initial subset. The resulting sentences are encoded using normalized sentence embeddings.

### 03. Independent solution-NMR evaluation endpoints

Notebook: `03_SolutionNMR_endpoint_generation.ipynb`

Solution-state NMR measurements resolve lipid-associated responses to the copolymer materials. ROI-derived responses are mapped to functional-group-associated categories using predefined mapping weights.

Required inputs:

- `roi_peak_features_with_blank_relative.csv`
- `ZG_to_FunctionalGroup_weights.csv`
- `06_Hierarchical_Language_Representation.csv`

Step 03 reconstructs the ROI-to-functional-group processing and retrieves the previously established within-regime standardized descriptors used for evaluation. The principal response variables are:

- `Glycerol_Response`
- `Alkenyl_Response`
- `AlkylChain_Response`
- `Other_Response`

Main output: `03_SolutionNMR_independent_Y.csv`.

These are independent experimental evaluation variables. Although a historical input filename includes the word “Language,” its standardized solution-NMR responses are used here only as Y and never as material-selection features.

### 04. Chemical representation

Notebook: `04_Chemical_representation.ipynb`

Inputs:

- `copolymer_composition.csv`
- `component_smiles.csv`

Two complementary representations are generated from the constituent monomers, crosslinkers, and composition fractions:

1. **RDKit numeric representation** — six descriptors: `cLogP`, `TPSA`, `Hbond` (hydrogen-bond donors plus acceptors), `RotatableBonds`, `IonicCharacter`, and `HeteroatomFraction`.
2. **Chemical Language** — structured sentences describing monomer and crosslinker identity and role, composition fractions, physicochemical properties, and physicochemical contrasts among monomers.

The sentences are encoded using `sentence-transformers/all-MiniLM-L6-v2`, with 384 dimensions and embedding normalization enabled.

Main outputs:

- `03_RDKit_Numeric_Final.csv`
- `04_Chemical_Language_Sentences.csv`
- `05_Chemical_Language_Embedding_384D.csv`

#### Corrected chemical inputs

The TRCL crosslinker SMILES was corrected for the revised analysis:

```text
C=CC(=O)N(CCNC(=O)C=C)CCNC(=O)C=C
```

The RDKit descriptors, Chemical Language sentences, and embeddings were regenerated from the corrected component structure. The repeated materials-exploration analysis was subsequently rerun across all four representations. The TD-NMR descriptors, solution-NMR evaluation endpoints, and copolymer composition data were not changed by this correction.

### 05. Final materials-exploration benchmark

Colab launcher: `05_2_Final_exploration_analysis.ipynb`

Full analysis script: `05_Final_exploration_analysis_fixed.py`

The launcher uploads the accompanying Python file and executes it using `runpy.run_path(..., run_name="__main__")`. The Python file contains the full analysis; the launcher is not an additional statistical analysis.

#### Representation conditions

| Condition | RDKit numeric | TD-NMR numeric | Chemical Language | Dynamic-State Language |
|---|:---:|:---:|:---:|:---:|
| N0 | ✓ | ✓ | — | — |
| N1 | ✓ | ✓ | ✓ | — |
| N2 | ✓ | ✓ | — | ✓ |
| N3 | ✓ | ✓ | ✓ | ✓ |

#### Repeated exploration design

- Total experimentally characterized materials: 43
- Initial materials per repeat: 30
- Held-out materials per repeat: 13
- Repeats: 200
- Random state: 42
- The same initial/holdout split is used for N0–N3 within each repeat.
- Selection is sequential maximin in the respective X representation space.

The 200 splits characterize robustness within the present finite 43-material library. They should not be interpreted as independent experimental replications or validation on previously untested polymer compositions.

#### Distance construction and material selection

Each representation block is treated separately. Numeric blocks are standardized using the 30 initial materials in each repeat. Euclidean distance matrices are calculated for numeric and language blocks, and each distance block is normalized using the median nonzero pairwise distance among the initial materials in that repeat. The normalized blocks included in a given condition are combined using their root-mean-square distance, giving equal weighting to the included blocks irrespective of dimensionality.

At each selection step, the held-out material with the largest minimum X-space distance to the already selected materials is selected. This continues until all 13 held-out materials have been selected. Solution-NMR responses do not enter this procedure.

#### Prevention of information leakage

The distinction between X and Y is maintained throughout the workflow:

- Chemical and TD-NMR representations are constructed without solution-NMR responses.
- Numeric scaling, data-dependent Dynamic-State Language thresholds, and distance-block normalization are fitted using only the initial materials in each repeat.
- The standalone Dynamic-State Language file is retained for inspection and audit; the benchmark generates repeat-specific descriptions and embeddings.
- Solution-NMR responses are used only for post-selection evaluation.

The standardized evaluation coordinates are defined using the full experimentally observed solution-NMR response space of the 43 materials, solely for retrospective assessment of coverage. They are not used for representation fitting or material selection.

#### Independent response-space coverage (Figure 5a)

Two chemically interpretable two-dimensional spaces are evaluated:

- Primary: Glycerol × Alkyl-chain
- Secondary: Glycerol × Alkenyl

At every step k (including k = 0, the initial set), coverage is calculated as:

```text
Coverage(k) = 1 − RMS nearest-selected distance / full response-space diameter
```

Distances are evaluated in the standardized solution-NMR response space. The nearest-selected distance is calculated for every material in the finite library with respect to the set selected at step k. Coverage values are bounded to the interval [0, 1].

The coverage AUC is the trapezoidal integral over k = 0 to 13, divided by 13. The revised Python script uses `numpy.trapezoid` rather than the deprecated `numpy.trapz` to retain the same integration method and support current NumPy 2.x environments.

The Figure 5a violin plots show the 200 AUC values for each representation and response space. Means are annotated; black points and vertical lines indicate medians and interquartile ranges.

#### Conditional early-selection probability (Figure 5b)

For each copolymer i and representation N, the final figure uses the conditional probability of being selected within the first five positions **given that the material was held out**:

```text
P_i(Top 5 | Holdout, N) =
    Number of repeats in which material i is selected among the first five under N
    / Number of repeats in which material i belongs to the holdout set

Delta_i = P_i(Top 5 | Holdout, N3) − P_i(Top 5 | Holdout, N0)
```

A positive delta indicates more frequent early selection with both language representations (N3), conditional on holdout membership. A negative delta indicates less frequent early selection.

All 43 materials are included for all four representations. A material that is held out but never selected among the first five has a Top-5 count of zero and a conditional probability of zero.

**Important distinction:** the step 05 intermediate file `11_Early_Top5_Selection_Probability.csv` reports `Top5_Count / 200` (an unconditional frequency across all repeats). It is not the conditional probability used in the final Figure 5b. The final conditional probabilities are generated separately using the split assignments and selection ranks.

Figure 5b(i) shows the 12 copolymers with the largest absolute values of delta. Figure 5b(ii) groups copolymer-level deltas by hydrophilic monomer, hydrophobic monomer, and crosslinker identity. Small points represent individual copolymers, and larger points and error bars indicate the arithmetic mean and sample standard deviation across the corresponding copolymers. These summaries are descriptive and do not establish that monomer identity alone determines the selection shifts.

## Reproducing the analysis

### A. Run steps 01–04 (optional when using the supplied processed files)

Download and extract `Source data.zip`. Open the notebooks in Google Colab and run them in numerical order:

1. `01_TDNMR_descriptor_extraction.ipynb`
2. `02_Dynamic_State_Language.ipynb`
3. `03_SolutionNMR_endpoint_generation.ipynb`
4. `04_Chemical_representation.ipynb`

Upload the input CSV files requested by each notebook. Retain their output CSVs with the original filenames. For step 04, use the corrected `component_smiles.csv`.

### B. Run step 05 in Google Colab

1. Download `05_Final_exploration_analysis_fixed.py`.
2. Open [the step 05 notebook in Google Colab](https://colab.research.google.com/github/MO230101/Copolymer-lipid-interaction-study_ver.3/blob/main/05_2_Final_exploration_analysis.ipynb).
3. Run the notebook code cell.
4. At the first upload prompt, select only `05_Final_exploration_analysis_fixed.py`.
5. At the second upload prompt, select the following seven CSV files from the extracted source-data archive or freshly generated outputs:

   - `01_TD_NMR_descriptors.csv`
   - `01_Dynamic_State_Language.csv`
   - `03_SolutionNMR_independent_Y.csv`
   - `03_RDKit_Numeric_Final.csv`
   - `04_Chemical_Language_Sentences.csv`
   - `05_Chemical_Language_Embedding_384D.csv`
   - `copolymer_composition.csv`

6. Wait for the 200-repeat analysis to complete and download `05_Final_exploration_analysis_output.zip`.

The full script requests input CSVs itself when executed in Colab. On a local Python environment without the Colab package, place the seven input CSVs in the working directory and run the full Python file directly.

### C. Generate the final Figure 5 and its source-data tables

The final conditional-probability analysis and Figure 5 panels are generated by `plot_Figure5_revised.py`. Extract the complete step 05 output archive into a directory (for example, `05_Final_exploration_analysis_output/`), then run:

```bash
python plot_Figure5_revised.py --input 05_Final_exploration_analysis_output --output Figure5_output
```

In Google Colab, upload the plotting script and the step 05 output ZIP, then use a separate code cell:

```python
import zipfile

with zipfile.ZipFile("05_Final_exploration_analysis_output.zip") as z:
    z.extractall("05_Final_exploration_analysis_output")

!python plot_Figure5_revised.py --input 05_Final_exploration_analysis_output --output Figure5_output
```

The plotting script reads the master table, split assignments, selection order, coverage AUC values, and AUC summary. It derives all plotted values programmatically, including zero-count combinations, conditional Top-5 probabilities, top-12 selection shifts, and monomer/crosslinker summaries. The final figure is exported in PDF and PNG formats.

## Figure 5 source data

| File | Figure / purpose |
|---|---|
| `05_Coverage_AUC.csv` | Figure 5a: all 1,600 AUC observations (200 repeats × 4 conditions × 2 response spaces); required for the violin distributions. |
| `Figure5a_AUC_summary.csv` | Figure 5a: number of observations, mean, median, SD, quartiles, minimum, and maximum. |
| `Figure5b_material_selection.csv` | Figure 5b: complete 43-material table, holdout counts, Top-5 counts and conditional probabilities under N0–N3, and N3−N0 shifts. |
| `Figure5b_i_top12.csv` | Figure 5b(i): the 12 copolymers with the largest absolute conditional selection shifts. |
| `Figure5b_ii_monomer_summary.csv` | Figure 5b(ii): number of copolymers, mean, and sample SD of shifts by monomer/crosslinker identity. |

The complete step 05 output archive contains the numerical results and audit tables used to generate these summaries. Retain the following files for transparent reproduction:

| File | Purpose |
|---|---|
| `01_Master_Analysis_Table.csv` | Combined material IDs, chemical/numeric representations, composition, and Y coordinates. |
| `02_Repeated_Splits.csv` | Initial/holdout membership for every material in every repeat. |
| `03_Selection_Order.csv` | Ranks of all 13 held-out materials under every condition and repeat. |
| `04_Coverage_Trajectories.csv` | Response-space coverage at each selection step. |
| `05_Coverage_AUC.csv` | All AUC observations underlying Figure 5a. |
| `06_Coverage_AUC_Summary.csv` | Aggregate AUC statistics used to verify the final figure. |
| `07_Paired_Statistics.csv` | Paired contrasts and associated statistical summaries. |
| `08_Factorial_Language_Effects.csv` | Factorial language-effect summaries. |
| `13_TD_Language_TrainingOnly_Rules.csv` | Data-dependent thresholds fitted on the initial 30 materials in each repeat. |
| `14_TD_DynamicState_Language_AllRepeats.csv` | Repeat-specific Dynamic-State Language descriptions. |
| `15_Block_Distance_Normalization.csv` | Repeat-specific block-distance normalization factors. |
| `18_Metadata.json` | Analysis design, representation dimensions, model, and evaluation settings. |

Additional diagnostic outputs in the archive include composition diversity, landmark coverage, an unconditional early-selection summary, and a Pareto summary. The archive can also be regenerated by running step 05. These diagnostics are distinguished from the final Figure 5 source-data tables.

## Python environment

The analysis uses Python 3 and the following principal packages:

- NumPy (2.0 or newer for `numpy.trapezoid`)
- pandas
- SciPy
- scikit-learn
- matplotlib
- RDKit
- sentence-transformers
- sentencepiece
- openpyxl

The repository includes a dependency list in `requirements` (the filename has no extension). For a local environment, install the compatible dependencies using:

```bash
python -m pip install -r requirements
```

The sentence-embedding model is `sentence-transformers/all-MiniLM-L6-v2`. The corrected chemical-representation run recorded RDKit version `2026.09.3` in its metadata. For exact replication, use the corresponding software environment and saved corrected embeddings; compare the dependency list and actual package versions before rerunning. The dependency list is not a fully pinned environment lockfile. Model or package-version differences may affect recomputed numeric values or graphical rendering.

## Citation

If you use the dataset or analysis workflow, please cite the associated publication. Publication details will be added once available.

## Contact

For questions regarding the experimental data or analysis workflow, please contact the corresponding author of the associated publication.
