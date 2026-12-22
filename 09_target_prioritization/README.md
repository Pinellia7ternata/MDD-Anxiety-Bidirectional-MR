# Target-prioritization pipeline

This directory contains the reproducible pipeline for the manuscript
"A tiered map of druggable targets at colocalizing loci for major depressive disorder and anxiety".
It also serves the companion bidirectional-MR study; the upstream colocalization inputs in `../data/`
are shared by both.

## Run order

1. **Upstream colocalization** (companion study): `../05_colocalization/run_coloc_locus_strict.py`
   produces `../data/coloc_locus_level_strict.csv` (375 loci tested, 180 at PP.H4 > 0.5).
2. **`scripts/full_target_analysis.py`** - maps the 180 lead SNPs to the nearest GENCODE v19 gene,
   intersects with DGIdb druggability/approved-drug flags and GTEx v8 brain eGene calls, and writes
   `data/locus_target_annotation_180.csv` and `data/eqtl_matrix_12genes.json`.
3. **`scripts/make_figures.py`** - extracts the 12 x 13 q-value matrix (`data/eqtl_matrix_12genes.json`).
4. **`scripts/revision_recompute.py`** - recomputes the revision inputs: evidence-graded tiers,
   eQTL-breadth percentiles, threshold panel, near-miss pool and independent-region counts
   (`data/revision_*.csv`).
5. **`scripts/render_figures.py`** - renders Figure 2 (heatmap) from `data/eqtl_matrix_12genes.json`.
6. **`scripts/render_revision_figs.py`** - renders Figures 1, 3, 4 and 5 from `data/*` and
   `../data/coloc_locus_level_strict.csv`. All counts in figure labels are computed from the data
   tables, not hard-coded.
7. **`window_sensitivity.md`** - colocalization window caveats.

## Outputs and reproducibility

`figures/` holds the five figures (PDF and PNG) exactly as submitted with the manuscript; `md5sums.txt`
lists their checksums. Both rendering scripts use paths relative to the script (`../data`, `../figures`)
and write PDFs with a fixed metadata dictionary (`CreationDate: None`), so re-running steps 5-6
reproduces the submitted files byte-for-byte (Python 3.12; numpy 2.5.2; matplotlib 3.11.1). Output
directory defaults to `09_target_prioritization/figures/`; override with the `FIG_DIR` environment
variable. `scripts/render_figures.py` no longer produces superseded figures; Figures 1, 3, 4 and 5
come only from `scripts/render_revision_figs.py`.

## Input resources, versions and access dates

| Resource | Version / accession | URL | Accessed |
|---|---|---|---|
| PGC MDD2025 | Zenodo 10.5281/zenodo.11935052 | https://zenodo.org | 2026-12-09 |
| PGC anxiety | Nat Genet doi:10.1038/s41588-025-02485-8 | https://www.nature.com/articles/s41588-025-02485-8 | 2026-12-09 |
| GTEx v8 eQTL | GTEx_Analysis_v8_eQTL.tar | https://gtexportal.org/home/datasets | 2026-12-09 |
| DGIdb | 4.0, categories.tsv + interactions.tsv (monthly snapshot) | https://dgidb.org/data/latest/ | 2026-12-17 |
| GENCODE | v19 (hg19), gencode.v19.annotation.gtf.gz | https://ftp.ebi.ac.uk/pub/databases/gencode/ | 2026-12-17 |
| UniProt | reviewed human entries, REST API | https://rest.uniprot.org | 2026-12-17 |

Input files actually used are included under `data/` where licensing permits. The DGIdb TSVs
(1.6 MB and 12.2 MB) and GENCODE v19 GTF (38 MB) are not redistributed here to keep the repository small;
download them from the URLs above and place them in `04_TargetPrioritization/` before running step 2.

## Software

Python 3.12; numpy 2.5.2; matplotlib 3.11.1; python-docx for manuscript assembly.
No R dependency for the target-map layer.

## Licence

Code in this repository is released under the MIT License (`../LICENSE`). The derived tables and
figures in this directory are released under CC-BY-4.0 (the Zenodo record licence), except third-party
data that remain under their own terms.

## Notes

- Loci are MDD-ascertained (all 375 have P_MDD < 5e-8); the output is described as "MDD loci that
  colocalise with anxiety", not as a symmetric shared-architecture map.
- Colocalization uses a custom Wakefield-ABF implementation with a fixed prior-variance term
  (SDY = 0.01), no LD pruning, and all variants within +/-500 kb (median 2,503, max 7,812 per locus).
- Window-size sensitivity was not performed (upstream GWAS archives unavailable); see `window_sensitivity.md`.
- eQTL breadth is reported as top percentage (100 - percentile) and is explicitly not used for ranking.
