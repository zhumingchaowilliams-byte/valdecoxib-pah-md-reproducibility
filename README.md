# Reproducibility Code & Parameters Archive

**Title:** Multi-omics integration, single-cell virtual knockout, and zinc-parameterized molecular dynamics define the target-availability boundaries of plateau-water valdecoxib in hypoxic pulmonary vascular remodeling

**Authors:** Jue Xu (Northwest A&F University), Mingchao Zhu (Xizang Minzu University, mczhu@xzmu.edu.cn)

## Directory Structure

- `01_omics_and_target_screening/` — ChEMBL target curation (`01_fetch_targets.py`), rat chronic hypoxia differential expression and meta-analysis (`02`–`07`), human PAH DEGs and WGCNA (`03_disease_de_wgcna.R`), target-availability integration (`08_target_availability.R`), GeoMx spatial analysis (`10_spatial_targets.R`), single-cell pseudobulk (`13_scRNA_pseudobulk.R`), receptor PDB/Zn checks, and pose audits (`15`–`17`).
- `02_scRNA_and_virtual_knockout/` — `scTenifoldKnk` v2.0.0 virtual knockout pipeline (`02_run_ko.R`, `03_enrich.R`, `04_summarize.R`), R session logs, and run summary table (`ko_summary.tsv`).
- `03_molecular_dynamics_and_mmpbsa/` — Local and HPC GROMACS 2026.3 scripts, `.mdp` parameter files (`em`, `em_posres`, `nvt`, `npt`, `md`, `md20`, `md200`), bonded-Zn2+ topology builders, PBC correction and Zn–water scripts, and `gmx_MMPBSA` v1.5.0.3 input files (`mmpbsa.in`).
- `04_figures_and_pymol/` — Final R (`ggplot2` / `pheatmap` / `patchwork` / `cairo_pdf`) and Python plotting scripts for Figs. 1–7 and Fig. S1, plus the PyMOL 3.1.0 ray-tracing script (`render_fig6_pymol_v2_zoom.py`).

## Public Data Accessions

- **GEO:** `GSE117261` (human PAH lung microarray), `GSE159668` & `GSE8078` (rat chronic hypoxia), `GSE210248` (human PA scRNA-seq), `GSE256539` (human IPAH GeoMx DSP)
- **Bioactivity:** ChEMBL (https://www.ebi.ac.uk/chembl/)
- **RCSB PDB:** `6QNL` (CA12), `2AW1` (CA2), `3FW3` (CA4), `5IKQ` (PTGS2)

## Core Software Versions

- R 4.4.3 / 4.5.2 (`limma`, `WGCNA`, `scTenifoldKnk` v2.0.0, `scTenifoldNet` v1.4.3, `clusterProfiler`, `ggplot2`, `pheatmap`, `patchwork`, `cowplot`)
- Python 3.x (`rdkit` 2022.09.5, `numpy`, `pandas`, `scipy`, `matplotlib`, `Pillow`)
- AutoDock Vina (seeds 20260901–20260903)
- GROMACS 2026.3 (`amber99sb-ildn`, GAFF2/AM1-BCC, TIP3P)
- `gmx_MMPBSA` v1.5.0.3
- PyMOL 3.1.0

## Notes

- Literal internal server addresses have been sanitized as `<SERVER_HOST>` for public sharing.
- Released under the [MIT License](LICENSE). Citation metadata are provided in `CITATION.cff` and `.zenodo.json` for automated GitHub–Zenodo DOI archival.
