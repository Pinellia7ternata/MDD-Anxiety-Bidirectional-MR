# GitHub pending-push package — MDD-Anxiety-Bidirectional-MR

Repository: https://github.com/Pinellia7ternata/MDD-Anxiety-Bidirectional-MR
Local HEAD: a058c9982eb30518927a77bdd5c2e26ff447260e
Remote origin/main: d7bfd08662c2dcce3a8f5b2d6d0d9c966f73d247
Local commits ahead: 5

## The 5 commits to push
- a058c99 Fix figure scripts for round-5 referee: archive-corrected scripts, data-driven labels, deterministic PDF
- 94e562d Round-2 fixes: remove stale CSV/window claims, correct locus-bin counts
- 3b56fb8 Add ±100 kb neighbour-gene fields to locus annotation
- 7458858 Add target-prioritization pipeline for major revision
- 20a05ca Add target-prioritization data assets (180 loci, DGIdb/GTEx crosswalk)

## Files in this package (mirror the repository paths exactly)

| Status | Path | Bytes | MD5 |
|---|---|---:|---|
| A | `09_target_prioritization/README.md` | 4289 | `8532a72189982f8c0a74c82afeabd7f6` |
| A | `09_target_prioritization/data/eqtl_matrix_12genes.json` | 7848 | `09ab118da05f5f453545c9ba27e77341` |
| A | `09_target_prioritization/data/locus_target_annotation_180.csv` | 22872 | `9055fa2dc662e2d380c2566a44774bc1` |
| A | `09_target_prioritization/data/revision_near_miss.csv` | 585 | `f04dd027078ac549b8c6a4db982f3904` |
| A | `09_target_prioritization/data/revision_threshold_panel.csv` | 462 | `eb281e94faa3f0619c371e6b8b061e1f` |
| A | `09_target_prioritization/data/revision_tiered_targets.csv` | 1553 | `545f1594139d333692277484210098f3` |
| A | `09_target_prioritization/figures/Figure1_workflow.pdf` | 30094 | `e855fb2cc91d62f7fb3e9f776d80d988` |
| A | `09_target_prioritization/figures/Figure1_workflow.png` | 88729 | `7b900daad9c5d799eb6f14fe048ad621` |
| A | `09_target_prioritization/figures/Figure2_eQTL_heatmap.pdf` | 29876 | `344e1f38f148cfc627ce6cbc7e986a7a` |
| A | `09_target_prioritization/figures/Figure2_eQTL_heatmap.png` | 136095 | `902d73ac1f1f432674ce331a5659eeec` |
| A | `09_target_prioritization/figures/Figure3_venn.pdf` | 21331 | `121faed4278a23554048aee96a703ccb` |
| A | `09_target_prioritization/figures/Figure3_venn.png` | 164425 | `778daa673b963e3845bfa805377e2ab6` |
| A | `09_target_prioritization/figures/Figure4_breadth_percentile.pdf` | 21870 | `f7c4ec6c9bb306a42d47cf30e3041204` |
| A | `09_target_prioritization/figures/Figure4_breadth_percentile.png` | 103547 | `2de7d2b94f6842e1142fca51c1f658f6` |
| A | `09_target_prioritization/figures/Figure5_tiers.pdf` | 34037 | `e015143e0d162e1753299a5c31394dfc` |
| A | `09_target_prioritization/figures/Figure5_tiers.png` | 99107 | `42c824643cf8ba5704961a164fb14675` |
| A | `09_target_prioritization/figures/md5sums.txt` | 564 | `149369bce7b8fe995c3db14f4099cf02` |
| A | `09_target_prioritization/scripts/full_target_analysis.py` | 5269 | `f528e724e5385d7d972f4a4c12c72283` |
| A | `09_target_prioritization/scripts/make_figures.py` | 1647 | `bf76799c36f688d6d9a23262ac69eb9e` |
| A | `09_target_prioritization/scripts/render_figures.py` | 3137 | `288e020e70e2fb9d5de91fd4d9eee239` |
| A | `09_target_prioritization/scripts/render_revision_figs.py` | 7863 | `f0f0ee95786007e1f72fdfedb701e840` |
| A | `09_target_prioritization/scripts/revision_recompute.py` | 5309 | `31d18cd558a24f666a4dde2aedddda0b` |
| A | `09_target_prioritization/window_sensitivity.md` | 1732 | `e5251295a255cb6d297dbfbb9dbc9225` |
| M | `README.md` | 5912 | `555c22b3d4d0773c7afaa03c723bfd1c` |
| A | `data/eqtl_matrix_12genes.json` | 7848 | `09ab118da05f5f453545c9ba27e77341` |
| A | `data/eqtl_v8_evidence_n58.csv` | 17058 | `0fb4a86addc45a5f1cc9e4c5ac653b0d` |
| A | `data/lead_snp_eqtl_precheck.csv` | 320 | `d7bc12e61a61e8173c3955232adfa565` |
| A | `data/lead_snp_significant_eqtl_fullcheck.csv` | 926 | `e7a6fefb48980a8de3e17fb38277c6af` |

## Option A — push from the existing local clone (recommended)

```bash
cd "D:/2026年/文章/因果推断/MDD-Anxiety-Bidirectional-MR"
git push origin main
```

If authentication is cached, this publishes all 5 commits in one step.

## Option B — upload from this package (if git push is unavailable)

1. Open https://github.com/Pinellia7ternata/MDD-Anxiety-Bidirectional-MR
2. For each file in the table above, use "Add file" -> "Upload files" and place it at the exact path shown.
3. Note: `README.md` replaces the existing file; all other paths are new directories/files.
4. Commit with message: "Add target-prioritization pipeline, data assets and figures (v1.0.1)".

## Verification after pushing

```bash
git ls-remote origin refs/heads/main   # should equal the local HEAD above
```

The manuscript and cover letter now cite Zenodo v1.0.1 (doi:10.5281/zenodo.25474404) as the primary
resolvable location, so a successful push is recommended but not strictly required for the data-availability
statement to be truthful. The Zenodo snapshot contains the same files and has a published DOI.
