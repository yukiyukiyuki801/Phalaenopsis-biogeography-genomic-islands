# Release validation

This is a curated research-workflow export, not a newly executed analysis.
No model fit, MCMC chain, simulation or figure was rerun for this release.

Checks completed for this release (`python scripts/check_package.py`):

- Python AST parsing of all packaged Python scripts and `bash -n` of all shell
  and batch scripts. R scripts were additionally parsed with R 4.4.1 `parse()`
  during packaging.
- Published SNP inputs: 170 individuals and 6,596 LD-pruned SNPs; the Dsuite input
  has 14,797 SNPs and 171 samples (170 + PEQ reference outgroup).
- BA3-SNPs: 18 units totalling 170 individuals; 18 × 18 pooled summaries for both
  burn-ins; Data S6 lists 306 directional and 18 self-retention rates per burn-in.
- BEAST: 94 individuals in 29 population consensuses; the four final XMLs parse
  as XML, run 100 million states, contain 30 sequences, and have 73,747 (nuclear)
  or 5,478 (plastid) sites.
- BioGeoBEARS: ten areas, 45 allowed states, maximum range size three, 100
  posterior trees per calibration, 24 models in each MCC comparison table, and
  DIVALIKEJ_ADJW selected on both MCC trees.
- ecoevolity: ten pairs, 20 distinct populations, two LGM land-bridge pairs, five
  prior configurations and ten pair alignments.
- ENM: 104 cell-thinned complex-wide records (74 PAM, 30 PAP + PSA); Table S2
  records the 103 (74; 29) retained after removing the record without climate data
  (the climate mask itself was not rerun). One selected model per data set and
  MLPE tables for the three data sets; 29 populations with island/PAIC groups.
- Locus statistics: 666, 633 and 645 nuclear loci for PAM–PAP, PAM–PSA and
  PAP–PSA, 14 PAP–PSA balancing-like loci, and 572 loci common to all comparisons.
- moments: 42 first-pass and 6 refined constant-size fits parse as JSON.
- Genealogies: 650 diploid and 501 read-phased locus trees.
- Tables S1–S15 and Supporting Data S1–S15 are present in `tables/`.
- SHA-256 checksums of all release files listed in `checksums.sha256`.

The checker does not submit jobs, install software, or fit models.

Limitations:

- Long MCMC chains, orthology inference, alignments, variant calling, ENM
  projections, resistance surfaces, simulations and statistical model fits were not
  rerun during packaging.
- Batch scripts retain institution-specific modules, partitions, log paths and some
  absolute paths (see `docs/analyses.md`); adapt these before execution.
- Large inputs and intermediate files (reads, BAM/VCF files, BA3 traces, BEAST
  merged tree files, BioGeoBEARS posterior-tree fit objects, SLiM output, climate
  and suitability rasters) are not shipped; the scripts that regenerate them are.
- Some figure scripts source a local figure-QA helper that is not redistributed.
- The export has not been tested end-to-end in a fresh environment.
