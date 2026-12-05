#!/usr/bin/env Rscript
################################################################################
# claw-amplicon-dada2 — DADA2 engine
#
# Called by amplicon_dada2.py with one argument: a JSON config file. The Python
# wrapper owns the CLI, validation, report and reproducibility bundle; this
# script only runs DADA2 and writes tables, figures and engine.json under
# config$output_dir.
#
# Exit codes: 0 ok, 3 user-facing failure (message on stderr, prefixed
# "DADA2_SKILL_ERROR: "), anything else an unexpected R error.
################################################################################

suppressPackageStartupMessages({
  library(jsonlite)
  library(dada2)
})

fail <- function(msg) {
  message("DADA2_SKILL_ERROR: ", msg)
  quit(save = "no", status = 3)
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) fail("usage: amplicon_dada2.R <config.json>")
cfg <- fromJSON(args[1], simplifyVector = TRUE)

out <- cfg$output_dir
dir.create(file.path(out, "tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out, "figures"), recursive = TRUE, showWarnings = FALSE)

samples <- cfg$samples
fnFs <- cfg$r1
fnRs <- cfg$r2
names(fnFs) <- samples
names(fnRs) <- samples
threads <- as.integer(cfg$threads)
multithread <- if (threads > 1) threads else FALSE

engine <- list(
  R = paste(R.version$major, R.version$minor, sep = "."),
  dada2 = as.character(packageVersion("dada2"))
)

write_tsv <- function(df, path) {
  write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}

save_png <- function(plot, path, width = 8, height = 5) {
  ok <- tryCatch({
    ggplot2::ggsave(path, plot, width = width, height = height, dpi = 100)
    TRUE
  }, error = function(e) {
    message("warning: could not write ", basename(path), ": ", conditionMessage(e))
    FALSE
  })
  invisible(ok)
}

# ── Quality profile (always) ─────────────────────────────────────────────────
# Per-cycle quality summary from up to n_profile reads per file, plus read
# length distribution. Read with ShortRead's sampler so large runs stay fast.
quality_table <- function(files, direction, n_profile) {
  rows <- list()
  lens <- integer(0)
  for (f in files) {
    fq <- ShortRead::readFastq(f)
    if (length(fq) > n_profile) fq <- fq[seq_len(n_profile)]
    if (length(fq) == 0) next
    lens <- c(lens, ShortRead::width(fq))
    q <- as(Biostrings::quality(fq), "matrix")
    rows[[length(rows) + 1]] <- q
  }
  if (length(rows) == 0) return(list(table = NULL, lengths = lens))
  maxc <- max(vapply(rows, ncol, integer(1)))
  pad <- lapply(rows, function(m) {
    if (ncol(m) < maxc) m <- cbind(m, matrix(NA, nrow(m), maxc - ncol(m)))
    m
  })
  m <- do.call(rbind, pad)
  tab <- data.frame(
    direction = direction,
    cycle = seq_len(maxc),
    n_reads = colSums(!is.na(m)),
    mean_q = round(colMeans(m, na.rm = TRUE), 2),
    median_q = apply(m, 2, median, na.rm = TRUE),
    q25 = apply(m, 2, quantile, probs = 0.25, na.rm = TRUE, names = FALSE)
  )
  list(table = tab, lengths = lens)
}

qF <- quality_table(fnFs, "R1", cfg$n_profile_reads)
qR <- quality_table(fnRs, "R2", cfg$n_profile_reads)
if (is.null(qF$table) || is.null(qR$table)) fail("no reads in the input FASTQ files")
write_tsv(rbind(qF$table, qR$table), file.path(out, "tables", "quality_by_position.tsv"))

len_summary <- function(l) {
  list(n = length(l), min = min(l), median = median(l), max = max(l))
}
engine$read_lengths <- list(R1 = len_summary(qF$lengths), R2 = len_summary(qR$lengths))

# First cycle where the median quality drops below 25 (informational only; the
# researcher chooses truncation).
crash <- function(tab) {
  idx <- which(tab$median_q < 25 & tab$n_reads >= 0.5 * max(tab$n_reads))
  if (length(idx) == 0) NA_integer_ else as.integer(min(idx))
}
engine$median_q_below_25_at <- list(R1 = crash(qF$table), R2 = crash(qR$table))

save_png(plotQualityProfile(fnFs, aggregate = TRUE), file.path(out, "figures", "quality_profile_R1.png"))
save_png(plotQualityProfile(fnRs, aggregate = TRUE), file.path(out, "figures", "quality_profile_R2.png"))

if (isTRUE(cfg$profile_only)) {
  write(toJSON(engine, auto_unbox = TRUE, pretty = TRUE, na = "null"),
        file.path(out, "engine.json"))
  quit(save = "no", status = 0)
}

# ── Filter and trim ──────────────────────────────────────────────────────────
tl <- c(as.integer(cfg$trunc_len_f), as.integer(cfg$trunc_len_r))
engine$pct_reads_shorter_than_trunc_len <- list()
for (i in 1:2) {
  l <- if (i == 1) qF$lengths else qR$lengths
  if (tl[i] > 0) {
    short <- mean(l < tl[i])
    engine$pct_reads_shorter_than_trunc_len[[c("R1", "R2")[i]]] <- round(100 * short, 2)
    if (short >= 0.9) {
      fail(sprintf(paste0(
        "%.0f%% of sampled %s reads are shorter than truncLen %d (median length %d bp), ",
        "so filterAndTrim would discard them. Choose a truncation length at or ",
        "below the read length, or 0 for no truncation."),
        100 * short, c("R1", "R2")[i], tl[i], as.integer(median(l))))
    }
  }
}

filt_dir <- file.path(out, "filtered")
dir.create(filt_dir, showWarnings = FALSE)
filtFs <- file.path(filt_dir, paste0(samples, "_F_filt.fastq.gz"))
filtRs <- file.path(filt_dir, paste0(samples, "_R_filt.fastq.gz"))
names(filtFs) <- samples
names(filtRs) <- samples

ft <- filterAndTrim(fnFs, filtFs, fnRs, filtRs,
                    truncLen = tl,
                    maxEE = c(cfg$max_ee_f, cfg$max_ee_r),
                    truncQ = as.integer(cfg$trunc_q),
                    maxN = 0, rm.phix = TRUE, compress = TRUE,
                    multithread = multithread, verbose = FALSE)
track <- data.frame(sample = samples,
                    input = as.integer(ft[, "reads.in"]),
                    filtered = as.integer(ft[, "reads.out"]),
                    denoisedF = 0L, denoisedR = 0L, merged = 0L, nonchim = 0L,
                    stringsAsFactors = FALSE)

keep <- track$filtered > 0 & file.exists(filtFs) & file.exists(filtRs)
if (!any(keep)) {
  fail(paste0("no reads passed filterAndTrim in any sample (truncLen ",
              tl[1], ",", tl[2], "; maxEE ", cfg$max_ee_f, ",", cfg$max_ee_r,
              "). Relax maxEE or shorten truncLen after reviewing the quality profile."))
}
ks <- samples[keep]

# ── Learn errors, denoise, merge ─────────────────────────────────────────────
set.seed(cfg$seed)
errF <- learnErrors(filtFs[ks], multithread = multithread, randomize = FALSE,
                    nbases = cfg$learn_nbases, verbose = 0)
errR <- learnErrors(filtRs[ks], multithread = multithread, randomize = FALSE,
                    nbases = cfg$learn_nbases, verbose = 0)
save_png(plotErrors(errF, nominalQ = TRUE), file.path(out, "figures", "error_model_R1.png"), 9, 7)
save_png(plotErrors(errR, nominalQ = TRUE), file.path(out, "figures", "error_model_R2.png"), 9, 7)

pool <- switch(cfg$pool, "false" = FALSE, "true" = TRUE, "pseudo" = "pseudo")
dadaFs <- dada(filtFs[ks], err = errF, pool = pool, multithread = multithread, verbose = 0)
dadaRs <- dada(filtRs[ks], err = errR, pool = pool, multithread = multithread, verbose = 0)
# One sample returns a bare dada object, not a list.
if (inherits(dadaFs, "dada")) { dadaFs <- list(dadaFs); names(dadaFs) <- ks }
if (inherits(dadaRs, "dada")) { dadaRs <- list(dadaRs); names(dadaRs) <- ks }

mergers <- mergePairs(dadaFs, filtFs[ks], dadaRs, filtRs[ks],
                      minOverlap = as.integer(cfg$min_overlap), maxMismatch = 0,
                      verbose = FALSE)
if (is.data.frame(mergers)) { mergers <- list(mergers); names(mergers) <- ks }

getN <- function(x) sum(getUniques(x))
track$denoisedF[keep] <- vapply(dadaFs, getN, numeric(1))
track$denoisedR[keep] <- vapply(dadaRs, getN, numeric(1))
track$merged[keep] <- vapply(mergers, function(m) if (nrow(m)) sum(m$abundance) else 0, numeric(1))

if (sum(track$merged) == 0) {
  write_tsv(track, file.path(out, "tables", "read_tracking.tsv"))
  fail(paste0("no read pairs merged in any sample. The forward and reverse reads ",
              "do not overlap by at least ", cfg$min_overlap, " bases after ",
              "truncation: lengthen truncLen (see the overlap check in the report)."))
}

# ── Sequence table, length filter, chimeras ──────────────────────────────────
seqtab <- makeSequenceTable(mergers)
engine$asv_length_distribution_before_filter <- as.list(table(nchar(getSequences(seqtab))))
lmin <- cfg$asv_length_min
lmax <- cfg$asv_length_max
if (!is.null(lmin) || !is.null(lmax)) {
  w <- nchar(colnames(seqtab))
  ok <- rep(TRUE, length(w))
  if (!is.null(lmin)) ok <- ok & w >= lmin
  if (!is.null(lmax)) ok <- ok & w <= lmax
  engine$asvs_removed_by_length <- sum(!ok)
  seqtab <- seqtab[, ok, drop = FALSE]
  if (ncol(seqtab) == 0) fail("the ASV length window removed every ASV")
}
engine$asvs_before_chimera_removal <- ncol(seqtab)
seqtab.nochim <- removeBimeraDenovo(seqtab, method = "consensus",
                                    multithread = multithread, verbose = FALSE)
if (ncol(seqtab.nochim) == 0) fail("every ASV was flagged as a chimera")

# Stable ASV order: total abundance (desc), then sequence.
tot <- colSums(seqtab.nochim)
ord <- order(-tot, colnames(seqtab.nochim))
seqtab.nochim <- seqtab.nochim[, ord, drop = FALSE]
seqs <- colnames(seqtab.nochim)
width <- max(3, nchar(length(seqs)))
asv_ids <- sprintf(paste0("ASV%0", width, "d"), seq_along(seqs))

nonchim <- rowSums(seqtab.nochim)
track$nonchim[match(rownames(seqtab.nochim), track$sample)] <- as.integer(nonchim)
write_tsv(track, file.path(out, "tables", "read_tracking.tsv"))

counts <- t(seqtab.nochim)
counts_full <- matrix(0L, nrow = length(seqs), ncol = length(samples),
                      dimnames = list(asv_ids, samples))
counts_full[, colnames(counts)] <- counts
asv_tab <- data.frame(asv_id = asv_ids, counts_full, check.names = FALSE)
write_tsv(asv_tab, file.path(out, "tables", "asv_table.tsv"))

fa <- as.vector(rbind(paste0(">", asv_ids), seqs))
writeLines(fa, file.path(out, "asv_sequences.fasta"))

len_tab <- as.data.frame(table(length = nchar(seqs)), stringsAsFactors = FALSE)
names(len_tab) <- c("length_bp", "n_asvs")
write_tsv(len_tab, file.path(out, "tables", "asv_length_distribution.tsv"))

colnames(seqtab.nochim) <- seqs
saveRDS(seqtab.nochim, file.path(out, "seqtab_nochim.rds"))
engine$asvs <- length(seqs)

# ── Taxonomy ─────────────────────────────────────────────────────────────────
if (!is.null(cfg$taxonomy_ref)) {
  set.seed(cfg$seed)
  tx <- assignTaxonomy(seqs, cfg$taxonomy_ref, minBoot = as.integer(cfg$min_boot),
                       outputBootstraps = TRUE, multithread = multithread,
                       verbose = FALSE)
  taxa <- tx$tax
  boot <- tx$boot
  if (!is.null(cfg$species_ref)) {
    taxa <- addSpecies(taxa, cfg$species_ref, verbose = FALSE)
  }
  ranks <- colnames(taxa)
  tax_df <- data.frame(asv_id = asv_ids, taxa, check.names = FALSE,
                       stringsAsFactors = FALSE, row.names = NULL)
  colnames(boot) <- paste0("boot_", colnames(boot))
  tax_df <- cbind(tax_df, as.data.frame(boot, row.names = NULL))
  tax_df$sequence <- seqs
  write_tsv(tax_df, file.path(out, "tables", "taxonomy.tsv"))
  engine$taxonomy <- list(
    ranks = ranks,
    assigned = as.list(setNames(colSums(!is.na(taxa)), ranks))
  )
}

write(toJSON(engine, auto_unbox = TRUE, pretty = TRUE, na = "null"),
      file.path(out, "engine.json"))
