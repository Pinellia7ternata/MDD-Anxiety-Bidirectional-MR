# Colocalization window and caveats

## Status of window-sensitivity analysis

Window-size sensitivity was **not performed**. The upstream GWAS archives (`27061255.zip`, `31389910.zip`) referenced by `05_colocalization/run_coloc_locus_strict.py` are no longer present in the analysis environment, so the ±100 kb and ±250 kb windows could not be recomputed.

The colocalization script has a hard-coded `WINDOW = 500` constant and no command-line window option. A previously documented `--window` flag would silently re-run the ±500 kb analysis; that instruction has been removed. No per-window counts are claimed anywhere in the manuscript or supplementary material.

## Why the 48% rate is implementation-specific

1. The estimator is a custom NumPy implementation of Wakefield ABFs, not the R `coloc` package.
2. The prior-variance term is fixed at SDY = 0.01 in `r = W/(W+V)`; standard coloc.abf uses an estimated outcome SD.
3. No LD pruning is applied; all variants in the window enter the ABF sum (median 2,503, maximum 7,812 variants per locus), so correlated variants are multiply counted.
4. Loci are not independent: the 180 leads fall in 149 fixed 500-kb bins (127 fixed 1-Mb bins), or 107 clusters when merged by lead distance within 500 kb; the 102 protein-coding loci fall in 94 and 82 fixed bins, respectively. Seventeen loci lie in a contiguous MHC run (chr6:25-34 Mb).

Consequently the 180/375 = 48% colocalization rate is specific to this implementation and window, and should not be compared directly with rates from LD-pruned coloc.abf analyses. It is used here only to define a working locus set for target annotation, not as a quantitative claim about the architecture of the two disorders.
