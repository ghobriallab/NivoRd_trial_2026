# NivoRd — figure code

**Manuscript:** *Macrophage reprogramming, not CD8 T cell dynamics, characterizes durable disease control following PD-1 blockade in smoldering myeloma*

**Trial:** NivoRd, single-arm phase II (NCT02903381; Dana-Farber IRB 16-242).
n=8 patients with high-risk smoldering multiple myeloma treated with
nivolumab + lenalidomide + dexamethasone.

**Data:** [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.19430235.svg)](https://doi.org/10.5281/zenodo.19430235)
The associated processed data deposit on Zenodo is referenced via concept
DOI `10.5281/zenodo.19430235`, which always resolves to the latest version;
`00_download_data.py` fetches v7, record `25399060`
(DOI `10.5281/zenodo.25399060`).

**Raw sequencing data:** raw scRNA-seq reads are available through controlled
access at dbGaP under accession
[phs004906.v1.p1](https://identifiers.org/dbgap:phs004906.v1.p1).

## Setup

```bash
git clone <this-repo>
cd NivoRd_trial_2026
pip install -r requirements.txt
python 00_download_data.py        # fetches data files from Zenodo into data/
python 11_Fig1B_CD8_abundance.py  # any figure script
```

Scripts are numbered to indicate logical/execution order. Bare numeric
prefixes (`00_`, `01_`, …) mark scripts you run directly; underscore +
numeric prefixes (`_00_`, `_01_`, …) mark importable helper modules.

### Data via Google Cloud Storage (fast CI / re-analysis path)

The Zenodo bundle is also mirrored to a GCS bucket so that automated re-runs
(e.g., CI workflows and the reproducibility checker) can pull the data
without going through Zenodo's rate limits. To fetch with `gsutil`:

```bash
# Authenticate once: gcloud auth application-default login
gsutil -m cp -r gs://ghobrial-nivord-data/v3/* ./data/
```

The bucket mirrors the Zenodo v3 deposit content (concept DOI
`10.5281/zenodo.19430235`; version DOI `10.5281/zenodo.20044249`). If you do
not have GCS access, fall back to `python 00_download_data.py` which fetches
the same files via Zenodo's REST API.

By default `00_download_data.py` writes into `./data/`. Override with
`NIVO_DATA_DIR=/some/other/path python 00_download_data.py`. The same
variable is read by `_00_common.py` so figure scripts will pick up the
custom path.

The scRNA-seq h5ads (`CD138neg_immune_cells.h5ad`,
`CD138pos_tumor_cells.h5ad`) are part of the Zenodo deposit
(`25399060`), filtered to NivoRd trial cells only (Source ∈
{`Nivo`, `Nivo_post`}; external NBM / ELO reference cohorts removed
prior to deposit and available from their original published sources).
`00_download_data.py` fetches them by default along with the IMC and CSV
files; the full deposit is ~230 MB.

## Figure-to-script mapping

### Main Figure 1 — IMC

| Panel  | Script                                  | Notes                                   |
| ------ | --------------------------------------- | --------------------------------------- |
| 1A     | `10_Fig1A_placeholder.py`               | Placeholder — final schematic in BioRender |
| 1B     | `11_Fig1B_CD8_abundance.py`             | CD8 lineage % (IMC)                     |
| 1C     | `12_Fig1C_Mac_abundance.py`             | Macrophage lineage % (IMC)              |
| 1D     | `13_Fig1D_CN7.py`                       | CN7 (Mac-dominant neighborhood)         |
| 1E     | `14_Fig1E_dLogMacCD4.py`                | log Mac/CD4 dynamics                    |
| 1F     | `15_Fig1F_placeholder.py`               | Placeholder — IMC composite TIFFs       |
| 1G     | `16_Fig1G_PCPDL1.py`                    | PD-L1+ plasma cells                     |
| 1H     | `17_Fig1H_MacPDL1.py`                   | PD-L1+ macrophages                      |
| 1I     | `18_Fig1I_PDL1_coordinated.py`          | Coordinated PD-L1 increase              |

### Main Figure 2 — scRNA-seq + external validation

| Panel  | Script                                     | Notes                                   |
| ------ | ------------------------------------------ | --------------------------------------- |
| 2A     | `20_Fig2A_immune_umap.py`                  | Needs scRNA h5ads                        |
| 2B     | `21_Fig2B_pretreatment_volcano.py`         | Macrophage DGE pretreatment              |
| 2C     | `22_Fig2C_posttreatment_volcano.py`        | Macrophage DGE posttreatment             |
| 2D     | `23_Fig2D_pretreatment_GSEA.py`            | Macrophage GSEA pretreatment             |
| 2E     | `24_Fig2E_posttreatment_GSEA.py`           | Macrophage GSEA posttreatment            |
| 2F     | `25_Fig2F_CD86_ordinal.py`                 | CD86 vs DOR_ordinal                      |
| 2G/2H  | `26_Fig2GH_Zavidij.py`                     | External validation (Zavidij et al.)     |

### Supplementary

| Panel    | Script                                 | Notes                                     |
| -------- | -------------------------------------- | ----------------------------------------- |
| S1A–F    | `30_SuppFigS1_placeholder.py`          | Placeholder — clinical CONSORT/swimmer    |
| S2A      | `40_SuppFigS2A_marker_heatmap.py`      | Needs scRNA h5ads                         |
| S2B      | `41_SuppFigS2B_macrophage_umap.py`     | Needs scRNA h5ads                         |
| S2C      | `42_SuppFigS2C_imc_marker_heatmap.py`  | IMC marker × cluster heatmap               |
| S2D      | `43_SuppFigS2D_CN_composition.py`      | CN composition by lineage                 |
| S2E      | `44_SuppFigS2E_tumor_umap.py`          | Needs scRNA h5ads                         |
| S2F      | `45_SuppFigS2F_cytogenetic_heatmap.py` | Cytogenetic vs expression validation      |
| S3A      | `50_SuppFigS3A_lineage_abundances.py`  | Lineage abundance summary                 |
| S3B      | `51_SuppFigS3B_CN_abundances.py`       | CN abundance summary                      |
| S3C      | `52_SuppFigS3C_ordinal_correlates.py`  | DOR_ordinal correlations                   |
| S4A      | `60_SuppFigS4A_M1_module.py`           | M1 macrophage module score                |
| S4B      | `61_SuppFigS4B_M2_module.py`           | M2 macrophage module score                |
| S4C      | `62_SuppFigS4C_CD8_markers.py`         | CD8 activation/exhaustion dot plot        |
| S5A/B    | `70_SuppFigS5_cell_interactions.py`    | LIANA differential interactions (exploratory) |

### Helper / analysis scripts

Helper modules use a leading underscore so they are importable as
Python modules; the numeric prefix follows the underscore.

- `_00_common.py` — shared classifiers (DOR/COT/FAST), palettes, stats helpers
- `_01_data_loaders.py` — h5ad loaders with canonical patient/timepoint mapping
- `_02_boxplot.py`, `_03_volcano_helper.py`, `_04_gsea_helper.py` — plotting helpers
- `00_download_data.py` — fetches data files from Zenodo
- `01_run_dge_lmm.py` — macrophage DGE driver (pre and post)
- `02_analyze_pdl1_interaction.py` — PD-L1 supplementary analysis

## Citation

> Perron N, Foster K, Mouhieddine TH, et al. *Macrophage reprogramming, not
> CD8 T cell dynamics, characterizes durable disease control following PD-1
> blockade in smoldering myeloma.* Leukemia. 2026;40:2622-2626.
> https://doi.org/10.1038/s41375-026-03092-0

## Contact

Ghobrial Laboratory, Dana-Farber Cancer Institute. For questions, open an issue at https://github.com/GhobrialLab/NivoRd_trial_2026/issues.
