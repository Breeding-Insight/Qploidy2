---
name: qploidy2-analysis
description: "Run Qploidy2 to check ploidy and copy number (aneuploidy, segmental changes) in a population. For a VCF with GT and AD fields, one bundled script (scripts/run_qploidy.R) does standardization, HMM copy number calling, CN_reliability filtering (cutoff 0.5) and a per-sample/per-chromosome report. Also covers install, interpreting results, dosage calling and export. Reference files cover diagnostics when reliability is low, plots, HMM options (cn_grid, mixed ploidy, sex chromosomes, nQuack) and export details."
---

# Qploidy2 Analysis Workflow

## Use few steps

For a VCF with `GT` and `AD` fields, a ploidy or copy-number question needs about four steps:

1. Check that Qploidy2 is installed. If it isn't, start the install in the background (Section 0).
2. Read the dataset README and the VCF header to learn the expected ploidy, the parents and the format.
3. Run `scripts/run_qploidy.R` (Section 1). It needs no code changes.
4. Answer from its printed report (Section 2).

Don't load `qploidy2-input-prep` for such a VCF: it is needed only for array files, or for a VCF without `GT` dosages. Don't load the reference files, write inspection scripts or make plots unless Section 2 says to.

## 0. Setup

```sh
Rscript -e 'packageVersion("Qploidy2")'   # 1.27.2 or newer: skip the install
```

If it is missing or older than 1.27.2 (older versions re-standardize without leaving aneuploid segments out of the reference), install it **in the background** (it can take 5–20 min from source) and do step 2 meanwhile. Install only the `Imports`: never pass `dependencies = TRUE`, which also pulls in `Suggests` (plotly, testthat, rmarkdown…) and doubles the time.

```sh
nohup Rscript -e '
options(repos = c(CRAN = "https://cloud.r-project.org"), Ncpus = parallel::detectCores())
install.packages("pak", repos = sprintf("https://r-lib.github.io/p/pak/stable/%s/%s/%s",
                 .Platform$pkgType, R.Version()$os, R.Version()$arch))
pak::pak("Breeding-Insight/Qploidy2", upgrade = FALSE)  # parallel; binaries where available
' > install.log 2>&1 &
# If pak fails: remotes::install_github("Breeding-Insight/Qploidy2", upgrade = "never")
```

To wait for it, use one blocking loop: `until Rscript -e 'stopifnot(packageVersion("Qploidy2") >= "1.27.2")' 2>/dev/null; do sleep 15; done`. Don't use `sleep` alone.

## 1. Run the analysis (one command)

```sh
Rscript <skill_dir>/scripts/run_qploidy.R data.vcf.gz 4 qploidy_out > qploidy_out.log 2>&1
grep -v "^\s*|" qploidy_out.log | sed -n '/Samples by status/,$p'   # the report
```

Arguments: VCF, expected (or most frequent) ploidy, output folder, then two optional ones: `FALSE` to skip the second pass, and the minimum BAF markers per chromosome (default 50). The script reads the VCF and standardizes with every sample as reference. Each marker must first show all `ploidy + 1` dosage clusters (at least 3). If fewer than 50 BAF markers per chromosome remain on average, the script prints a line and re-runs the standardization with `ploidy` clusters, so one missing cluster is imputed. It does not do this for ploidy 2 or less. It runs the HMM with `cn_grid = (ploidy-2):(ploidy+2)` and masks calls with `CN_reliability < 0.5` and samples with mean `< 0.5`. It then re-standardizes with a reference that leaves out the aneuploid segments and failed samples, runs the HMM again, and writes:

| File | Content |
|---|---|
| `samples.csv` | `status` (euploid / aneuploid / segmental / undetermined), mean `CN_reliability`, `rel_sample_baf`, median depth, het rate |
| `CN_by_chromosome.csv` | `CN_mode`, `mean_CN_reliability`, `called_fraction` per sample × chromosome |
| `karyotype.csv` | `ChrCN` and deviating segments with bp coordinates (`chr6:g.30804913_80096025x5`) |
| `hmm_filtered.rds`, `hmm_unfiltered.rds` | `hmm_CN` objects for dosages, plots and export (Sections 3–4) |

Expect about 1 min for ~200 samples × 3,000 markers. The settings are for sequencing data (`min.depth = 30`). For arrays, other inputs or more than a few thousand samples, write your own script from the calls in Section 5.

## 2. Read the report and answer

The report prints the count of samples by status, the undetermined samples, and every deviating chromosome or segment with its reliability.

- **Euploid / aneuploid / segmental**: the calls passed the 0.5 cutoff. `CN_reliability` reads as the probability that a call is correct, so give it with each call. A **segment** that covers only part of a chromosome is an arm-level (segmental) change: report its coordinates, e.g. 85-192 chr6: 4 copies, then 5 from 30.8 Mb to the end. `ChrCN = NA` with a segment means less than half of the chromosome passed the filter. Report the segment, but say it is less certain.
- **Undetermined** (mean `CN_reliability` < 0.5, or `NA` when the HMM gave no result): **ignore the HMM's CN for these samples**, often a whole-sample 6x or 2x. It is not evidence of another ploidy. `rel_sample_baf` ≈ 0 means the sample's allele ratios show no peaks where the baseline ploidy puts them. Explain the cause from the columns already printed:
  - median depth well below the population → too few reads to resolve the peaks;
  - normal depth with a higher het rate → likely a mixed or contaminated sample;
  - otherwise → the baseline ploidy may differ.
  Recommend re-genotyping or flow cytometry. Don't try to prove the cause unless the user asks (no BAF model selection, Mendelian or parental checks).
- **Can all be treated as x-ploid?** Answer with the counts: euploid samples are safe; list the aneuploid and segmental ones (drop them, or drop only the affected chromosomes); undetermined samples have unknown ploidy.

Go further only if:
- **more than ~20% of samples are undetermined**: the problem is upstream (batch, wrong ploidy, standardization). Load `references/diagnostics.md`.
- **calls outside ±2 of the ploidy** are plausible (mixed-ploidy population, haploids), or the data have sex chromosomes: load `references/hmm-options.md`.
- **the user asks for figures**: load `references/plots.md`.

## 3. Dosage calling

```r
final_res <- readRDS("qploidy_out/hmm_filtered.rds")
dosages <- call_hmm_dosages(hmm_CN = final_res, n.cores = 2)
export_VCF(dosages, file = "output_CN_dosages.vcf")  # GT = dosage, PMD = its probability
```

## 4. Export

```r
write_hmm_CN(final_res, prefix = "my_project")  # by_marker, by_window, params
final_res <- read_hmm_CN("my_project_by_marker.csv.gz", "my_project_by_window.csv.gz",
                         "my_project_params.rds")
summ_sample <- summarize_cn_mode(final_res, level = "sample")
```

Batches for large outputs, full tables and MAPpoly export are in `references/export.md`.

## 5. Writing your own script (arrays, other inputs, large data)

Build `data`, `genos`, `genos.pos` with `qploidy2-input-prep`, then follow `scripts/run_qploidy.R`. The calls and their key arguments are:

```r
qploidy_std <- standardize(data = data, genos = genos, geno.pos = genos.pos,
  ploidy.standardization = 4,   # known or predominant ploidy
  threshold.n.clusters   = 5,   # ploidy + 1, at least 3 (see below)
  threshold.missing.geno = 0.9,
  min.depth = 30, max.depth = 1000,   # sequencing only; leave NULL for arrays
  n.cores = 4, out_filename = "standardization.tsv.gz", verbose = FALSE)
print(qploidy_std)   # filtering summary
qploidy_std$filters[["n.markers.end"]]   # markers with BAF
# Few BAF markers (< ~50 per chromosome) and ploidy > 2: re-run with
# threshold.n.clusters = ploidy (4), which imputes one cluster. Never below 3.

multi_esti <- hmm_estimate_CN_multi(qploidy_std, sample_ids = "all", n_cores = 4,
                                    cn_grid = 2:6)   # narrowest range you expect
filtered <- filter_hmm_CN(multi_esti, min_CN_reliability = 0.5,
                          min_mean_reliability = 0.5)

# Second pass: keep use_estimated_dosages = FALSE (default) and give no `genos`.
# It reuses the original dosages; TRUE re-derives them from BAF and can drop most markers.
re_std <- re_standardize(data = data, geno.pos = genos.pos, hmm_CN_multi = filtered,
  ploidy.standardization = 4,
  threshold.n.clusters = 4,   # same value used by standardize() above
  threshold.missing.geno = 0.9,
  min.depth = 30, max.depth = 1000, n.cores = 4, verbose = FALSE)

count_types(filtered)                                # euploid / aneuploid / segmental
summarize_cn_mode(filtered, level = "chromosome")    # CN + reliability per chromosome
karyotype_notation(filtered)                         # segments with coordinates
```

- **Reference samples** are the samples in `genos`. They set the BAF cluster centres and the per-marker mean/SD of `R` behind the z-score. Use samples of known ploidy when you have them.
- **`cn_grid`**: every extra state adds false positives. Include `0` (arrays only) or `1` only when nullisomy, haploids or LOH are expected.
- **Known batches** (plates, extraction dates, library protocols): standardize each batch separately and merge with `merge_qploidy_datas()`.
- **Large datasets**: do a first pass on 20–50 samples, or pass a vector of IDs to `sample_ids`. Print only summaries (never `by_window`, `by_marker` or `data` in full), and save objects with `saveRDS()` between steps.
- **`filter_hmm_CN()` options**: a `min_CN_reliability` above 0.9 also removes depth-only calls, keeping only BAF-supported ones. `min_post_max` filters poor HMM fits.

## Reference files (load only when Section 2 says so)

| File | Load when |
|---|---|
| `references/diagnostics.md` | Many samples undetermined: the `rel_*` columns, raw data QC, batch effects, standardization tuning, BAF model selection, re-standardization |
| `references/plots.md` | The user asks for figures: `plot_karyotype()`, `plot_cn_track()`, `compare_cn_track()`, `compare_cn_track_summary()` |
| `references/hmm-options.md` | CN outside ploidy ± 2, CN 0/1, mixed ploidy (`max_cn_dev`), sex chromosomes, small contigs, nQuack route |
| `references/export.md` | Output batches, karyotype notation details, full tables, MAPpoly export |
