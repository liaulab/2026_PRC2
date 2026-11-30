# 2026 PRC2 Submission Analysis

All code used for the analysis and figures of *Base editing charts a sequence-function atlas of Polycomb Repressive Complex 2 at amino acid resolution*.

Two notebooks reproduce every screen figure, once as static SVGs and once as interactive Plotly HTML.
Each reads the tables in `inputs/` and writes to `new_outputs/` or `new_outputs_interactive/`.

Plotting primitives come from [`be_scan`](https://github.com/liaulab/be-scan).
Everything specific to this manuscript lives in `code/`.

---

## Quick start

### Google Colab

Open either notebook and run section 1.
With `RUN_PIP_INSTALL = True` it installs the dependency set and `be_scan` into the runtime, so the environment is built from scratch on every run and nothing needs to persist between sessions.

Section 1 needs this repository present. It mounts Drive and changes into `DRIVE_FOLDER`, so point `DRIVE_FOLDER` in that cell at your copy.

Then run the notebook top to bottom.

### Locally

```bash
conda env create -f environment.yml
conda activate prc2-be-scan
jupyter lab
```

Leave `RUN_PIP_INSTALL = False` (the default) when running locally — the conda environment already provides everything. Start Jupyter from the repository root, since every path is relative to it.

---

## Notebooks

| Notebook | What it does | Reads | Writes |
|---|---|---|---|
| **`master_analysis.ipynb`** | Every static figure. Scatterplots and correlation plots, boxplots and strip plots, lollipops, K-means clustered heatmaps, stability forest and violin plots, PWES against 6WKR, the PyMOL b-factor export, pLDDT and 6WKR-resolved mapping of the hits, and the per-cluster follow-up analysis | `inputs/` | `new_outputs/` |
| **`interactive_analysis.ipynb`** | The same analyses as interactive Plotly HTML, via `be_scan.figure_plot.figure_interactive`. Feeds the `docs/` site; not for publication | `inputs/` | `new_outputs_interactive/` |

For both notebooks, section 1 sets up the environment, section 2 imports, section 3 holds the shared configuration, and each later section is one analysis.

`interactive_analysis.ipynb` ports everything except the PyMOL export, the pooled (not per-cluster) stability section and the cluster gene-composition pies. Its closing cell lists what stayed static-only and why.

Two further notebooks in `generic_structure_mapping_notebooks/` are dataset-agnostic versions of the structure mapping, for use on other screens:

| Notebook | What it does |
|---|---|
| **`bfactor_and_spheres_mapping.ipynb`** | Maps any residue-score table onto a PDB as a b-factor `.txt` export, plus hits as spheres |
| **`pwes_mapping.ipynb`** | Runs PWES clustering, its permutation significance test and the PyMOL cluster-coloring script on any score table and structure |

---

## Input tables

All inputs sit in one flat `inputs/` folder. This folder is not included in the repository until the paper is published.

| File | Sheets | Contents |
|---|---|---|
| `PRC2_Screens_Counts_Scores_ZScores.xlsx` | 4 | Counts, scores and Z-scores for every screen: `WT_Screens`, `Q575R_Screens`, `Stability_Screens`, `MTF2_Screens` |
| `PRC2_Screens_AA_Mapping.xlsx` | 2 | Scores mapped to amino-acid positions, for the PRC2 subunits and for MTF2 |
| `PRC2_Screens_KMeans_Clusters.xlsx` | 2 | K-means cluster assignments, one sheet per editor (`ABE_KMeans`, `CBE_KMeans`) |
| `PRC2_Screens_PWES_Clusters.xlsx` | 3 | PWES cluster assignments for the LOF, stability and combined sets |
| `mutation_level_data.tsv` | — | Mutation-level table behind the stability odds-ratio and enrichment analysis |
| `sgRNA_level_ABE_251112.tsv`, `sgRNA_level_CBE_251112.tsv` | — | Per-sgRNA structural features and stability predictors (domain, pLDDT, FoldX, ThermoMPNN, mCSM-PPI) with the GFP-EZH2 and GFP-EED scores |
| `EZH2.tsv`, `EED.tsv`, `SUZ12.tsv` | — | Per-residue predicted stability matrices, one row per residue and one column per substituted amino acid |
| `6wkr.pdb` | — | PRC2 cryo-EM structure used for PWES, the PyMOL export and the resolved/unresolved mapping |
| `AF-PRC2-EZH2iso2.pdb` | — | AlphaFold model of the complex, used for the pLDDT confidence of the hit residues |

---

## Expected output

`master_analysis.ipynb` writes **230 files** (211 SVG, 10 CSV, 9 TSV) to `new_outputs/`:

| Directory | Files | Contents |
|---|---:|---|
| `Scatterplots/` | 46 | Per-gene and correlation scatterplots for the WT, Q575R, stability and MTF2 screens |
| `Boxplots/` | 13 | Boxplots and strip plots |
| `Lollipops/` | 20 | Split-axis lollipops, Q575R and LOF-vs-stability |
| `ClusteredHeatmaps/` | 105 | The K = 6 clustered heatmap per editor, plus per-cluster pies, violins, forest plots, odds-ratio tables, substitution matrices and per-gene heatmaps |
| `Stability/` | 7 | Forest plots, structural-region histogram, substitution matrix, violin plot |
| `PWES/` | 31 | PWES heatmaps, clustermaps, cluster scatterplots and significance tests |
| `Mapping/` | 8 | pLDDT and 6WKR resolved/unresolved hit counts, as figures and tables |

`interactive_analysis.ipynb` writes one HTML file per figure to `new_outputs_interactive/`, in subfolders that mirror the ones above. The `docs/` site is built from these and currently holds **155 figures**.

---

## Running the analysis

To reproduce the manuscript figures:

1. **`master_analysis.ipynb`** — run top to bottom.
2. **`interactive_analysis.ipynb`** — optional, for the `docs/` site. Run top to bottom, then rebuild the site:

```bash
cd docs
python3 build_webpage.py
```

Headless, without opening Jupyter:

```bash
conda activate prc2-be-scan
jupyter nbconvert --to notebook --execute --inplace master_analysis.ipynb
```

### PyMOL export

Section 10 of `master_analysis.ipynb` writes per-residue score `.txt` files for b-factor coloring. Loading them onto the structure happens separately, inside a PyMOL session. PyMOL is not part of `environment.yml`, since it needs its own Python distribution.

---

## Repository layout

```
master_analysis.ipynb             static figures        -> new_outputs/
interactive_analysis.ipynb        interactive figures   -> new_outputs_interactive/

code/                        analysis code not in be_scan
  config.py                  every shared variable (see below)
  data_loading.py            loading and reshaping the screen workbooks and tables
  structural_enrichment.py   odds ratios, forest plots, histograms, substitution
                             matrices, quantile boxplots, violin plots
  pwes_significance.py       permutation significance test for PWES clusters
  pymol_export.py            per-residue score export for PyMOL, screen-to-6WKR
                             residue numbering, residues resolved in 6WKR

generic_structure_mapping_notebooks/
  bfactor_and_spheres_mapping.ipynb   b-factor and sphere mapping for any dataset
  pwes_mapping.ipynb                  PWES clustering for any dataset

docs/                        the interactive site
  index.html                 the page itself
  build_webpage.py           builds data/ and the manifest from new_outputs_interactive/
  plotly_json.py             Plotly JSON parsing helper used by the build
  data/                      one HTML file per interactive figure

inputs/                      raw data (added on publication)
environment.yml              dependency set
errors.md                    open issues and known limitations
```

---

## Shared variables

Everything used by more than one figure lives in **`code/config.py`**, once, and both notebooks read it from there. It is also the only file with paths, so if `inputs/` ever moves only `INPUTS_DIR` needs to change.

| Group | Holds |
|---|---|
| Paths | `inputs/`, every input file, `new_outputs/` and `new_outputs_interactive/` |
| Genes | The five PRC2 subunits (EZH2, EED, SUZ12, JARID2, AEBP2) plus MTF2 |
| Protein lengths | Per-gene sequence length for the position axes |
| Colors | Subunit, mutation-type and editor palettes |
| Timepoints | Which timepoint each screen and editor uses, and the per-comparison overrides |
| Clustering and PWES | K-means `k` and random state, the LOF/stability cutoff, PWES permutation count |

---

## System requirements

### Operating systems

| Platform | Version | Status |
|---|---|---|
| macOS | 13.5.2 (Darwin 22.6.0), Apple silicon (arm64) | Tested |
| Linux | Google Colab CPU runtime | Supported by section 1 of each notebook |
| Windows | — | Not tested but the conda environment is expected to work |

### Hardware

Analysis was run on a standard laptop with 10 cores and 16 GB of RAM. No GPU is needed.

### Software dependencies

Python 3.11, as pinned by `environment.yml`, plus:

| Package |
|---|
| numpy |
| pandas |
| scipy |
| matplotlib |
| seaborn |
| scikit-learn |
| statsmodels |
| openpyxl |
| biopython |
| biopandas |
| plotly |
| be_scan (installed from [GitHub](https://github.com/liaulab/be-scan)) |

---

## The interactive site

`docs/` is the finished site. Open `docs/index.html` in a browser to read it locally.
This is also published on its own [`Github Page`](https://liaulab.github.io/2026_PRC2/).
