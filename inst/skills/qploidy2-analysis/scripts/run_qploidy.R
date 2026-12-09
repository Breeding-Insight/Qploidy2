# Qploidy2 in one run: VCF (GT + AD) -> copy number per sample and chromosome.
#
# Usage:
#   Rscript run_qploidy.R <file.vcf[.gz]> <ploidy> <out_dir> [restandardize]
#                         [min_baf_per_chr]
#
#   ploidy         expected (or most frequent) ploidy of the population
#   restandardize  TRUE (default): second pass whose reference leaves out the
#                  aneuploid segments and failed samples of the first pass.
#                  FALSE halves the run time (large datasets, first look).
#   min_baf_per_chr  default 50. Standardization first requires all
#                  ploidy + 1 dosage clusters per marker (at least 3). If
#                  fewer BAF markers than this remain per chromosome on
#                  average, it is re-run with ploidy clusters (one cluster
#                  is imputed); not for ploidy 2 or less.
#
# Prints a short report and writes to <out_dir>:
#   samples.csv           status, mean CN_reliability, rel_sample_baf,
#                         median depth and het rate per sample
#   CN_by_chromosome.csv  CN_mode and its reliability per sample x chromosome
#   karyotype.csv         karyotype notation, deviating segments with bp
#                         coordinates (arm-level changes)
#   hmm_filtered.rds      filtered hmm_CN object (for dosages, plots, export)
#   hmm_unfiltered.rds    the same before filter_hmm_CN()

suppressMessages(library(Qploidy2))
if (packageVersion("Qploidy2") < "1.27.2")
  stop("This script needs Qploidy2 >= 1.27.2 (installed: ",
       packageVersion("Qploidy2"), "). Reinstall Qploidy2.")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: Rscript run_qploidy.R <vcf> <ploidy> <out_dir> [restandardize]")
}
vcf    <- args[1]
ploidy <- as.integer(args[2])
out    <- args[3]
restd  <- if (length(args) >= 4) as.logical(args[4]) else TRUE
min_baf_per_chr <- if (length(args) >= 5) as.numeric(args[5]) else 50
cores  <- max(1L, parallel::detectCores() - 1L)
dir.create(out, showWarnings = FALSE, recursive = TRUE)

# Inputs ------------------------------------------------------------------
data      <- qploidy_read_vcf(vcf)
genos     <- qploidy_read_vcf(vcf, geno = TRUE)
genos.pos <- qploidy_read_vcf(vcf, geno.pos = TRUE)
if (all(is.na(genos$geno))) {
  stop("The VCF has no GT dosages: call them first (qploidy2-input-prep).")
}
if (anyNA(genos.pos$MarkerName)) {
  stop("Markers without ID in the VCF: see qploidy2-input-prep.")
}

std_args <- list(
  data = data, geno.pos = genos.pos,
  ploidy.standardization = ploidy,
  threshold.n.clusters   = max(3L, ploidy + 1L),  # min dosage clusters
  threshold.missing.geno = 0.9,
  min.depth = 30, max.depth = 1000,
  n.cores = cores, verbose = FALSE
)
cn_grid <- max(1L, ploidy - 2L):(ploidy + 2L)

run_hmm <- function(std) {
  hmm_estimate_CN_multi(std, sample_ids = "all", n_cores = cores,
                        cn_grid = cn_grid)
}
mask <- function(hmm) {
  filter_hmm_CN(hmm, min_CN_reliability = 0.5, min_mean_reliability = 0.5)
}

# Pass 1: every sample is in the reference ----------------------------------
# No marker with all ploidy + 1 clusters makes standardize() stop: count it as
# 0 BAF markers so the fallback below still runs (other errors still stop)
std <- tryCatch(
  do.call(standardize, c(std_args, list(genos = genos))),
  error = function(e) {
    if (ploidy > 2 && grepl("All markers were filtered", conditionMessage(e)))
      return(NULL)
    stop(e)
  })
n_chr <- length(unique(genos.pos$Chromosome))
baf_per_chr <- if (is.null(std)) 0 else std$filters[["n.markers.end"]] / n_chr
if (ploidy > 2 && baf_per_chr < min_baf_per_chr) {
  cat(sprintf(paste0("Only %.0f BAF markers per chromosome with %d clusters:",
                     " re-running with %d clusters.\n"),
              baf_per_chr, std_args$threshold.n.clusters, ploidy))
  std_args$threshold.n.clusters <- ploidy  # >= 3, since ploidy > 2
  std <- do.call(standardize, c(std_args, list(genos = genos)))
}
print(std)
hmm   <- run_hmm(std)
final <- mask(hmm)

# Pass 2: reference = pass-1 calls at the baseline CN -----------------------
# Needs dosages left at the baseline CN (re_standardize() stops otherwise, e.g.
# when every sample failed the mean-reliability cutoff): else keep pass 1
has_ref <- any(!is.na(final$by_marker$geno) & final$by_marker$CN_call %in% ploidy)
if (restd && !has_ref) {
  cat(sprintf(paste0("No calls at CN %d passed the filters: second pass",
                     " skipped, reporting the first pass.\n"), ploidy))
}
if (restd && has_ref) {
  std   <- do.call(re_standardize, c(std_args, list(hmm_CN_multi = final)))
  hmm   <- run_hmm(std)
  final <- mask(hmm)
}
saveRDS(hmm, file.path(out, "hmm_unfiltered.rds"))
saveRDS(final, file.path(out, "hmm_filtered.rds"))

# Per sample ----------------------------------------------------------------
types <- count_types(final)
bw    <- hmm$by_window  # before masking
# Every input sample, so samples whose HMM fit failed are reported too
ids   <- sort(unique(as.character(data$SampleName)))
per_sample <- function(x, by) tapply(x, by, mean, na.rm = TRUE)[ids]
smp <- data.frame(
  Sample              = ids,
  mean_CN_reliability = per_sample(bw$CN_reliability, bw$Sample),
  rel_sample_baf      = per_sample(bw$rel_sample_baf, bw$Sample),
  median_depth        = tapply(data$R, data$SampleName, median,
                               na.rm = TRUE)[ids],
  het_rate            = per_sample(genos$geno %in% seq_len(ploidy - 1),
                                   genos$SampleName),
  row.names = NULL
)
# Undetermined unless count_types() classified it: failed HMM fits, samples
# without a classified chromosome ($unclassified) and low reliability
smp$status <- "undetermined"
smp$status[smp$Sample %in% types$euploid]   <- "euploid"
smp$status[smp$Sample %in% types$segmental] <- "segmental"
smp$status[smp$Sample %in% types$aneuploid] <- "aneuploid"
low_rel <- is.na(smp$mean_CN_reliability) | smp$mean_CN_reliability < 0.5
smp$status[smp$Sample %in% types$unclassified | low_rel] <- "undetermined"
smp <- smp[order(smp$status, smp$mean_CN_reliability), ]
write.csv(smp, file.path(out, "samples.csv"), row.names = FALSE)

# Per chromosome and segment ------------------------------------------------
chr <- summarize_cn_mode(final, level = "chromosome")
write.csv(chr, file.path(out, "CN_by_chromosome.csv"), row.names = FALSE)
kar <- karyotype_notation(final)
write.csv(kar, file.path(out, "karyotype.csv"), row.names = FALSE)

dev <- subset(kar, (!is.na(ChrCN) & ChrCN != Ploidy) |
                (!is.na(Segment) & Segment != ""))
dev <- merge(dev,
             chr[, c("Sample", "Chr", "mean_CN_reliability",
                     "called_fraction")],
             by.x = c("SampleName", "ChrID"), by.y = c("Sample", "Chr"),
             all.x = TRUE)

# Report --------------------------------------------------------------------
options(width = 200)
cat("\n== Samples by status ==\n")
print(table(smp$status))
cat("\nAll samples: median depth", median(smp$median_depth, na.rm = TRUE),
    "| median het rate", round(median(smp$het_rate, na.rm = TRUE), 3), "\n")
cat("\n== Undetermined samples (mean CN_reliability < 0.5, NA = no HMM",
    "result, or no chromosome classified) ==\n")
print(subset(smp, status == "undetermined"), digits = 3, row.names = FALSE)
cat("\n== Deviating chromosomes and segments ==\n")
print(dev, digits = 3, row.names = FALSE)
cat("\nFiles written to", normalizePath(out), "\n")
