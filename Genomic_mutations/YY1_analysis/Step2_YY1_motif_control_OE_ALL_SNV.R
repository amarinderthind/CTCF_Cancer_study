#!/usr/bin/env Rscript
# =============================================================================
# YY1/cSCC WGS | 72-sample, ALL-SNV, trinucleotide-adjusted O/E analysis
# Version 1.0 | 2026-11-14 | YY1 continuation of corrected CTCF v2
# Genome-wide 32 pyrimidine-centred context opportunity null, hg38.
# Expected model E[s] = sum_c N[s,c] * R[c] / G[c].
# Required existing CTCF outputs: full background counts RDS + audit bundle RDS.
# No GenomExploreR/motifmatchr installation is required for this O/E step.
# Set USER CONFIGURATION paths; source this whole script in a fresh R session.
# Reads full mutation calls for overlaps; reuses saved 72x32 context counts.
# Reuses the CTCF all-SNV background; paired patient-cluster bootstrap for contrast.
# =============================================================================
suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(GenomeInfoDb)
  library(rtracklayer)
  library(Biostrings)
})

# === USER CONFIGURATION ======================================================
BASE_DIR <- "PATH/revision-human-genetics/13_nov/YY1_analysis/Step2/"
MUTATION_FILE <- file.path("13_nov/mutation_positions_summary_72_samples.csv")
META_FILE <- "PATH/Analyses/led/Genome_Mut_explorer/csCC_vcf/meta_from_iScience.csv"
YY1_BED_FILE <- "PATH/revision-human-genetics/13_nov/YY1_analysis/Step1/YY1_motif_core20.bed"
TWOBIT_FILE <- "PATH/GenomExploreR/hg38.2bit"
CTCF_RESULTS_DIR <- file.path("13_nov/Trinucleotide_analysis_CTCFbs/CTCF_trinuc_OE_72samples_ALL_SNV_results")
BACKGROUND_RDS <- file.path(CTCF_RESULTS_DIR, "CTCF_full_background_context_counts.rds")
CTCF_AUDIT_RDS <- file.path(CTCF_RESULTS_DIR, "CTCF_OE_audit_bundle.rds")
OUT_DIR <- file.path(BASE_DIR, "YY1_trinuc_OE_72samples_ALL_SNV_results")
# Only needed if the original CTCF BED has moved; otherwise read from its audit.
CTCF_BED_FILE <- NULL
RUN_INDEPENDENT_BASEWISE_COMPOSITION_CHECK <- TRUE
RUN_INDEPENDENT_EXACT_POSITION_JOIN_CHECK <- FALSE
EXPECTED_SAMPLES <- 72L
EXPECTED_YY1_WINDOWS <- 11990L
EXPECTED_YY1_BP <- 239800L
BOOTSTRAP_REPLICATES <- 10000L
BOOTSTRAP_SEED <- 20261114L
# Patient IDs are taken from the established sample naming convention.
# Edit this function if your sample IDs use a different patient identifier.
patient_id <- function(sample_id) sub("-.*$", "", sample_id)
# ============================================================================
log_msg <- function(...) message(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ...)
resolve_file <- function(path, label) {
  if (!is.null(path) && file.exists(path))
    return(normalizePath(path, mustWork = TRUE))
  if (!interactive()) stop("Set the path for ", label, " in USER CONFIGURATION.")
  message("Select ", label)
  normalizePath(file.choose(), mustWork = TRUE)
}
MUTATION_FILE <- resolve_file(MUTATION_FILE, "the complete 72-sample mutation CSV/RDS")
YY1_BED_FILE <- resolve_file(YY1_BED_FILE, "YY1_motif_core20.bed")
TWOBIT_FILE <- resolve_file(TWOBIT_FILE, "hg38.2bit")
BACKGROUND_RDS <- resolve_file(BACKGROUND_RDS, "CTCF_full_background_context_counts.rds")
if (!file.exists(CTCF_AUDIT_RDS))
  CTCF_AUDIT_RDS <- file.path(dirname(BACKGROUND_RDS), "CTCF_OE_audit_bundle.rds")
CTCF_AUDIT_RDS <- resolve_file(CTCF_AUDIT_RDS, "CTCF_OE_audit_bundle.rds")
META_FILE <- resolve_file(META_FILE, "the original sample metadata CSV")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
OUT_DIR <- normalizePath(OUT_DIR, mustWork = TRUE)

std_chr <- paste0("chr", c(1:22, "X", "Y"))
tbf <- rtracklayer::TwoBitFile(TWOBIT_FILE)
chr_len <- GenomeInfoDb::seqlengths(GenomeInfoDb::seqinfo(tbf))
if (!all(std_chr %in% names(chr_len)) || anyNA(chr_len[std_chr]))
  stop("hg38.2bit missing standard chromosome names or lengths.")

# 32 (16 C-centred + 16 T-centred) pyrimidine-oriented context classes.
CTX32 <- c("ACA", "ACC", "ACG", "ACT", "CCA", "CCC", "CCG", "CCT",
           "GCA", "GCC", "GCG", "GCT", "TCA", "TCC", "TCG", "TCT",
           "ATA", "ATC", "ATG", "ATT", "CTA", "CTC", "CTG", "CTT",
           "GTA", "GTC", "GTG", "GTT", "TTA", "TTC", "TTG", "TTT")

# === Reuse the exact CTCF background, not a newly sampled background ============
background <- readRDS(BACKGROUND_RDS)
ctcf_audit <- readRDS(CTCF_AUDIT_RDS)
if (!all(c("counts32", "context_qc", "cohort_sample_ids",
           "n_snv_full_eligible") %in% names(background)))
  stop("Background RDS is not the output of the corrected all-SNV CTCF script.")
if (!identical(ctcf_audit$settings$analysis_mode,
               "ALL_ELIGIBLE_SNVS_NO_SUBSAMPLING") ||
    !identical(ctcf_audit$settings$standard_chromosomes, std_chr))
  stop("CTCF audit has a different analysis mode or chromosome universe.")
GENOME_OPP <- ctcf_audit$opportunities$genome
counts32 <- background$counts32
if (!is.matrix(counts32) || !identical(dim(counts32), c(EXPECTED_SAMPLES, 32L)) ||
    is.null(rownames(counts32)) || anyDuplicated(rownames(counts32)) ||
    !identical(colnames(counts32), CTX32) ||
    !identical(names(GENOME_OPP), CTX32) ||
    any(!is.finite(counts32)) || any(counts32 < 0) ||
    any(counts32 != floor(counts32)) || any(!is.finite(GENOME_OPP)) ||
    any(GENOME_OPP <= 0)) stop("Invalid cached context counts/opportunities.")
samples <- rownames(counts32)
if (!setequal(samples, background$cohort_sample_ids)) stop("Cached sample IDs disagree.")
ctx_qc <- as.data.table(copy(background$context_qc))
if (!all(c("Sample", "n_eligible", "n_valid", "n_ambiguous_context",
           "n_ref_mismatch", "valid_frac") %in% names(ctx_qc)) ||
    anyDuplicated(ctx_qc$Sample) || !setequal(ctx_qc$Sample, samples))
  stop("Cached context-QC structure/sample IDs are invalid.")
ctx_qc <- ctx_qc[match(samples, Sample)]
if (anyNA(ctx_qc) || any(rowSums(counts32) != ctx_qc$n_valid) ||
    any(ctx_qc$n_eligible != ctx_qc$n_valid +
          ctx_qc$n_ambiguous_context + ctx_qc$n_ref_mismatch) ||
    any(ctx_qc$valid_frac < 0.999) || any(ctx_qc$n_valid <= 0))
  stop("Cached context QC/count consistency failed.")

# Refuse a changed mutation file or reference genome. One MD5 pass per input,
# with no per-SNV genome annotation. This can take time for a large CSV/2bit.
log_msg("Checking mutation/reference checksums against the CTCF audit")
current_md5 <- tools::md5sum(c(MUTATION_FILE, TWOBIT_FILE))
audit_hash <- function(key) {
  old_path <- ctcf_audit$source_files[[key]]
  hashes <- ctcf_audit$input_checksums_md5
  if (length(old_path) != 1L || is.null(names(hashes)))
    stop("Missing source/checksum in CTCF audit: ", key)
  normalise_old <- function(p) normalizePath(path.expand(p), mustWork = FALSE)
  ix <- which(vapply(names(hashes), normalise_old, character(1)) ==
                normalise_old(old_path))
  if (length(ix) != 1L) stop("Cannot resolve CTCF audit checksum for ", key)
  unname(hashes[ix])
}
for (key in c("mutations", "twobit")) {
  old_hash <- audit_hash(key)
  current_path <- if (key == "mutations") MUTATION_FILE else TWOBIT_FILE
  new_hash <- unname(current_md5[current_path])
  if (length(old_hash) != 1L || is.na(old_hash) || is.na(new_hash) ||
      old_hash != new_hash)
    stop("Input differs from the CTCF audit: ", key,
         ". Use the same file bytes or explicitly regenerate both analyses.")
}

# Reproduce CTCF expected counts using the cache before analysing YY1.
ctcf_sample <- as.data.table(copy(ctcf_audit$sample_oe))
if (!all(c("Sample", "observed", "expected", "n_snv") %in% names(ctcf_sample)) ||
    anyDuplicated(ctcf_sample$Sample) || !setequal(ctcf_sample$Sample, samples))
  stop("CTCF sample-level audit is incompatible with the cached background.")
ctcf_sample <- ctcf_sample[match(samples, Sample)]
ctcf_opp <- ctcf_audit$opportunities$ctcf[CTX32]
if (anyNA(ctcf_opp) || any(ctcf_opp < 0)) stop("Invalid CTCF opportunities.")
ctcf_expected <- as.numeric(counts32 %*% (ctcf_opp / GENOME_OPP[CTX32]))
if (!isTRUE(all.equal(ctcf_expected, ctcf_sample$expected, tolerance = 1e-10)) ||
    any(ctcf_sample$n_snv != rowSums(counts32)))
  stop("Reused background does not reproduce CTCF expected counts/burdens.")
ctcf_baseline_oe <- sum(ctcf_sample$observed) / sum(ctcf_expected)
if (sum(ctcf_sample$observed) != 2608 ||
    abs(sum(ctcf_expected) - 659.2415) > 0.001 ||
    abs(ctcf_baseline_oe - 3.956061) > 0.00001)
  stop("CTCF audit does not reproduce the agreed 2608/659.2415 benchmark.")
log_msg("CTCF benchmark reproduced: O/E = ", signif(ctcf_baseline_oe, 8))

# Reverse-complement only A/G-centred 3-mers, so each site maps to a pyrimidine
# at the central position. Invalid/N-containing contexts become NA.
to_ctx32 <- function(x) {
  x <- toupper(as.character(x))
  valid <- !is.na(x) & grepl("^[ACGT]{3}$", x)
  ans <- rep(NA_character_, length(x))
  if (!any(valid)) return(ans)
  v <- x[valid]
  rc <- substr(v, 2L, 2L) %in% c("A", "G")
  if (any(rc)) {
    z <- v[rc]
    v[rc] <- paste0(chartr("ACGT", "TGCA", substr(z, 3L, 3L)),
                    chartr("ACGT", "TGCA", substr(z, 2L, 2L)),
                    chartr("ACGT", "TGCA", substr(z, 1L, 1L)))
  }
  ans[valid] <- v
  ans
}

# Synthetic, non-genomic unit assertions (independent of any real-data outputs).
stopifnot(to_ctx32("AGT") == "ACT", to_ctx32("ACG") == "ACG",
          is.na(to_ctx32("ANG")),
          all(to_ctx32(CTX32) == CTX32))

# Fetch exactly one sequence per query, in supplied order. Sorting query ranges
# at the call site helps avoid twoBit import ordering surprises.
query_2bit <- function(query) {
  s <- rtracklayer::import(tbf, which = query, as = "DNAStringSet")
  if (length(s) != length(query) ||
      !identical(as.integer(Biostrings::width(s)),
                 as.integer(GenomicRanges::width(query))))
    stop("twoBit import returned unexpected count/width; stop rather than misassign contexts")
  toupper(as.character(s))
}

# Self-test for full-data count-matrix index orientation (row-major flattening).
# Prevents a silent sample/context swap in the streaming accumulator.
{
  toy_s <- c(1L, 1L, 2L, 72L)
  toy_c <- c(1L, 32L, 5L, 8L)
  toy_flat <- (toy_s - 1L) * length(CTX32) + toy_c
  toy_mat <- matrix(tabulate(toy_flat, nbins = 72L * length(CTX32)),
                    nrow = 72L, ncol = length(CTX32), byrow = TRUE)
  stopifnot(toy_mat[1L, 1L] == 1L, toy_mat[1L, 32L] == 1L,
            toy_mat[2L, 5L] == 1L, toy_mat[72L, 8L] == 1L,
            sum(toy_mat) == 4L)
}

# === 1. YY1 BED: conventional BED, first three columns are coordinates =========
log_msg("Importing YY1 motif-centred 20-bp BED")
bed <- data.table::fread(YY1_BED_FILE, header = FALSE)
if (ncol(bed) < 3L) stop("YY1 BED needs chromosome, start0, end columns.")
bed <- bed[, 1:3, with = FALSE]
setnames(bed, c("chr", "start0", "end1"))
if (anyNA(bed) || !is.numeric(bed$start0) || !is.numeric(bed$end1) ||
    any(bed$start0 < 0) || any(bed$start0 != floor(bed$start0)) ||
    any(bed$end1 != floor(bed$end1)) || any(bed$end1 - bed$start0 != 20L))
  stop("Invalid YY1 BED: each window must span exactly 20 bp.")
yy1 <- GRanges(bed$chr, IRanges::IRanges(bed$start0 + 1L, bed$end1), strand = "*")
if (length(yy1) != EXPECTED_YY1_WINDOWS)
  stop("YY1 BED differs from the reported 11,990 windows; check its provenance.")
if (!all(as.character(seqnames(yy1)) %in% std_chr))
  stop("YY1 includes chromosomes outside the CTCF null (chr1-22/X/Y).")
yy1_unique <- sort(reduce(yy1, ignore.strand = TRUE))
reg_chr <- as.character(seqnames(yy1_unique))
if (any(start(yy1_unique) < 1L) || any(end(yy1_unique) > chr_len[reg_chr]))
  stop("YY1 windows outside hg38 chromosome bounds.")
unique_bp <- sum(as.numeric(width(yy1_unique)))
if (unique_bp != EXPECTED_YY1_BP)
  stop("YY1 unique territory differs from the reported 239,800 bp.")
log_msg("YY1: ", length(yy1), " windows; ", unique_bp, " unique bp")

# Use the exact CTCF BED from its successful all-SNV run, not a package proxy.
if (is.null(CTCF_BED_FILE)) CTCF_BED_FILE <- ctcf_audit$source_files$ctcf_bed
CTCF_BED_FILE <- resolve_file(CTCF_BED_FILE, "the custom CTCF BED used in the CTCF run")
ctcf_old_hash <- audit_hash("ctcf_bed")
if (length(ctcf_old_hash) != 1L || is.na(ctcf_old_hash) ||
    unname(tools::md5sum(CTCF_BED_FILE)) != ctcf_old_hash)
  stop("Custom CTCF BED checksum differs from the CTCF audit.")
cb <- fread(CTCF_BED_FILE, header = FALSE)
ctcf_exact <- GRanges(cb[[1]], IRanges::IRanges(cb[[2]] + 1L, cb[[3]]))
ctcf_union <- reduce(ctcf_exact, ignore.strand = TRUE)
overlap_diagnostic <- data.table(
  yy1_windows = length(yy1),
  yy1_windows_overlapping_ctcf = sum(countOverlaps(yy1, ctcf_union) > 0L),
  shared_bp = sum(as.numeric(width(GenomicRanges::intersect(
    yy1_unique, ctcf_union, ignore.strand = TRUE)))))
fwrite(overlap_diagnostic, file.path(OUT_DIR, "YY1_CTCF_overlap_diagnostic.csv"))

# === 2. Exact YY1 sequence-composition opportunities ========================
log_msg("Counting 32-context opportunities at centres INSIDE YY1 regions")
reg_width <- GenomicRanges::width(yy1_unique)
reg_left <- as.integer(GenomicRanges::start(yy1_unique) > 1L)
reg_right <- as.integer(GenomicRanges::end(yy1_unique) < chr_len[reg_chr])
flanked <- yy1_unique
GenomicRanges::start(flanked) <- GenomicRanges::start(yy1_unique) - reg_left
GenomicRanges::end(flanked) <- GenomicRanges::end(yy1_unique) + reg_right
reg_seqs <- query_2bit(flanked)
reg_tri <- unlist(lapply(seq_along(reg_seqs), function(i) {
  # A 22-bp fetched sequence for a 20-bp region gives 20 centred 3-mers.
  first <- reg_left[i] + 1L
  centers <- seq.int(first, length.out = reg_width[i])
  centers <- centers[centers > 1L & centers < nchar(reg_seqs[i])]
  if (!length(centers)) return(character(0))
  substring(reg_seqs[i], centers - 1L, centers + 1L)
}), use.names = FALSE)
reg_c32 <- to_ctx32(reg_tri)
region_opp <- as.numeric(table(factor(reg_c32, levels = CTX32)))
names(region_opp) <- CTX32
reg_valid_bp <- sum(region_opp)
log_msg("YY1 opportunities: ", reg_valid_bp, " / ", unique_bp)
if (reg_valid_bp != unique_bp)
  stop("Some YY1 bases lack valid 3-mer context; inspect sequence/coordinates before O/E")

# Independent verification: look up each genomic centre as an individual 3-bp
# sequence rather than parsing flanked interval sequences.  
if (RUN_INDEPENDENT_BASEWISE_COMPOSITION_CHECK) {
  log_msg("Independent basewise YY1 composition check (", unique_bp, " centres)")
  base_chr <- rep(reg_chr, reg_width)
  base_pos <- unlist(Map(seq.int, GenomicRanges::start(yy1_unique),
                         GenomicRanges::end(yy1_unique)), use.names = FALSE)
  interior <- base_pos > 1L & base_pos < chr_len[base_chr]
  base_query <- GRanges(base_chr[interior],
    IRanges::IRanges(base_pos[interior] - 1L, base_pos[interior] + 1L))
  ord <- order(base_chr[interior], base_pos[interior])
  base_seq <- rep(NA_character_, length(base_query))
  base_seq[ord] <- query_2bit(base_query[ord])
  base_opp <- as.numeric(table(factor(to_ctx32(base_seq), levels = CTX32)))
  names(base_opp) <- CTX32
  if (!identical(unname(region_opp), unname(base_opp)))
    stop("Independent 3-bp-per-centre composition disagrees with flanked-interval method")
  log_msg("Independent basewise composition EXACTLY matches all 32 contexts")
  rm(base_chr, base_pos, interior, base_query, ord, base_seq, base_opp)
}
rm(reg_seqs, reg_tri, reg_c32, flanked)
gc()

# === 3. Load full 72-sample WGS mutation data ================================
log_msg("Loading the same full mutation file used by the CTCF analysis")
if (tolower(tools::file_ext(MUTATION_FILE)) == "rds") {
  mutation_df <- readRDS(MUTATION_FILE)
} else {
  mutation_df <- data.table::fread(
    MUTATION_FILE, select = c("CHROM", "POS", "REF", "ALT", "Sample"))
}
data.table::setDT(mutation_df)
if (!all(c("CHROM", "POS", "REF", "ALT", "Sample") %in% names(mutation_df)))
  stop("Mutation data must have CHROM,POS,REF,ALT,Sample columns")
if (!is.numeric(mutation_df$POS))
  stop("POS must be numeric (1-based genomic positions)")
required_cols <- c("CHROM", "POS", "REF", "ALT", "Sample")
if (any(vapply(required_cols, function(nm) anyNA(mutation_df[[nm]]), logical(1))))
  stop("Essential mutation columns contain NA")
if (data.table::uniqueN(mutation_df$Sample) != EXPECTED_SAMPLES)
  stop("Expected exactly 72 unique sample IDs in mutation input")
log_msg("Loaded ", nrow(mutation_df), " records across 72 samples")

# Verify all sample IDs exist in the original metadata (not just the number 72).
{
  if (is.null(META_FILE) || !file.exists(META_FILE))
    stop("META_FILE must exist to verify cohort identity.")
  meta <- data.table::fread(META_FILE)
  if (!all(c("sample_id", "Group") %in% names(meta)))
    stop("Metadata must contain sample_id and Group columns")
  ids <- sort(unique(mutation_df$Sample))
  if (anyDuplicated(meta$sample_id)) stop("Duplicate sample IDs in metadata")
  absent <- setdiff(ids, meta$sample_id)
  if (length(absent)) stop("Mutation sample IDs absent from metadata: ", paste(absent, collapse = ", "))
  meta_in <- meta[match(ids, meta$sample_id)]
  if (anyNA(meta_in$Group)) stop("Missing cohort labels for analysis samples")
  log_msg("Metadata cohort breakdown: ",
          paste(names(table(meta_in$Group)), as.integer(table(meta_in$Group)), collapse = "; "))
  data.table::fwrite(meta_in, file.path(OUT_DIR, "analysis_samples_metadata.csv"))
  rm(meta, meta_in, ids, absent)
}


# Eligible SNVs: standard hg38 chr1-22,X,Y, valid REF/ALT ACGT,
# non-identical alleles, and a full +/-1 context within chromosome boundaries.
# The final context counts and full burden use exactly the same REF-validated
# eligibility rule. Edge/alternate-contig filtering is applied here.
log_msg("Filtering eligible genome-wide SNVs (logical vector, no 47M GRanges)")
ref <- toupper(mutation_df$REF)
alt <- toupper(mutation_df$ALT)
mut_chr <- mutation_df$CHROM
mut_pos <- mutation_df$POS
is_snv <- !is.na(mut_pos) & mut_chr %in% std_chr &
  mut_pos > 1 & mut_pos < unname(chr_len[mut_chr]) &
  ref %in% c("A", "C", "G", "T") &
  alt %in% c("A", "C", "G", "T") & ref != alt &
  nchar(ref) == 1L & nchar(alt) == 1L
is_snv[is.na(is_snv)] <- FALSE
rm(ref, alt, mut_chr, mut_pos)
log_msg("Eligible SNVs: ", sum(is_snv), " ; excluded: ", sum(!is_snv))
full_counts <- mutation_df[is_snv, .(n_snv = .N), by = Sample]
setorder(full_counts, Sample)

if (nrow(full_counts) != EXPECTED_SAMPLES)
  stop("Incorrect number of samples")

if (any(full_counts$n_snv == 0L))
  stop("Some samples have no eligible SNVs")

# === 4. Full-data observed YY1 overlap (no full GRanges conversion) ==========
log_msg("Counting observed YY1-overlapping SNVs from FULL mutation data")
yy1_dt <- data.table::data.table(
  chr = reg_chr,
  start = GenomicRanges::start(yy1_unique),
  end = GenomicRanges::end(yy1_unique))

# which=TRUE returns rows of mutation_df matching ANY reduced YY1 interval.
observed_idx <- mutation_df[yy1_dt,
  on = .(CHROM = chr, POS >= start, POS <= end),
  nomatch = 0L, which = TRUE]
observed_idx <- sort(unique(observed_idx[is_snv[observed_idx]]))
yy1_hits <- mutation_df[observed_idx, .(CHROM, POS, REF, ALT, Sample)]
yy1_hits[, `:=`(REF = toupper(REF), ALT = toupper(ALT))]

# Unique biological variant calls by chr/pos/REF/ALT/sample, not duplicated CSV rows.
dup_n <- nrow(yy1_hits) - uniqueN(yy1_hits, by = c("Sample", "CHROM", "POS", "REF", "ALT"))
if (dup_n > 0L) {
  warning(dup_n, " duplicated same-sample YY1 variant rows; counting each variant once")
  yy1_hits <- unique(yy1_hits, by = c("Sample", "CHROM", "POS", "REF", "ALT"))
}

# Independent within-hit check: every selected variant overlaps the YY1 union.
hit_gr <- GRanges(yy1_hits$CHROM, IRanges::IRanges(yy1_hits$POS, width = 1L))
if (any(GenomicRanges::countOverlaps(hit_gr, yy1_unique,
                                      ignore.strand = TRUE) != 1L))
  stop("Observed hit does not belong to exactly one reduced YY1 interval")

# Ensure REF allele of ALL observed YY1 hits matches hg38 at the exact base.
if (nrow(yy1_hits) > 0L) {
  ord <- order(yy1_hits$CHROM, yy1_hits$POS)
  ref_seq <- rep(NA_character_, nrow(yy1_hits))
  ref_seq[ord] <- query_2bit(hit_gr[ord])
  n_bad_ref <- sum(is.na(ref_seq) | ref_seq != yy1_hits$REF)
  if (n_bad_ref > 0L) stop(n_bad_ref, " YY1-hit REF alleles disagree with hg38")
}
log_msg("Observed YY1 SNVs: ", nrow(yy1_hits), "; duplicate input rows: ", dup_n,
        "; samples with >=1: ", data.table::uniqueN(yy1_hits$Sample))

# Optional expensive true independent numerator count: expand all unique YY1
# bases and exact-join them against the FULL mutation table.
if (RUN_INDEPENDENT_EXACT_POSITION_JOIN_CHECK) {
  log_msg("Independent exact-position join check against full mutation table")
  positions_dt <- data.table::data.table(
    CHROM = rep(reg_chr, reg_width),
    POS = unlist(Map(seq.int, GenomicRanges::start(yy1_unique),
                     GenomicRanges::end(yy1_unique)), use.names = FALSE))
  exact_idx <- mutation_df[positions_dt, on = .(CHROM, POS),
                           nomatch = 0L, which = TRUE]
  exact_idx <- sort(unique(exact_idx[is_snv[exact_idx]]))
  if (!identical(observed_idx, exact_idx))
    stop("Independent exact-position and interval overlap joins disagree")
  log_msg("Exact-position join matches interval join")
  rm(positions_dt, exact_idx)
}

yy1_obs <- yy1_hits[, .(observed = .N), by = Sample]
summary_dt <- merge(full_counts, yy1_obs, by = "Sample", all.x = TRUE)
summary_dt[is.na(observed), observed := 0L]
setorder(summary_dt, Sample)
stopifnot(nrow(summary_dt) == 72L,
          sum(summary_dt$observed) == nrow(yy1_hits))
log_msg("Samples with zero observed YY1 SNVs: ",
        sum(summary_dt$observed == 0L))

# === 5. Reuse validated ALL-SNV background; do not reannotate 47M contexts ======
# Sample joins are explicit; cached matrix order must never be inferred from CSV.
summary_dt <- summary_dt[match(samples, Sample)]
if (anyNA(summary_dt$Sample) || !identical(summary_dt$Sample, samples))
  stop("Mutation input and background sample IDs disagree.")
cache_eligible <- as.data.table(copy(background$n_snv_full_eligible))
if (anyDuplicated(cache_eligible$Sample) ||
    !setequal(cache_eligible$Sample, samples)) stop("Invalid cached eligible counts.")
cache_eligible <- cache_eligible[match(samples, Sample)]
if (any(summary_dt$n_snv != cache_eligible$n_snv) ||
    any(summary_dt$n_snv != ctx_qc$n_eligible))
  stop("Current eligible mutation counts differ from the CTCF background.")
n_context_valid <- setNames(as.numeric(rowSums(counts32)), samples)
n_nonacgt <- setNames(as.numeric(ctx_qc$n_ambiguous_context), samples)
n_ref_mismatch <- setNames(as.numeric(ctx_qc$n_ref_mismatch), samples)
log_msg("Reused all-SNV context counts for all 72 samples; no subsampling/reannotation.")

# === 6. Expected SNVs under genome-wide 32-context null =====================
# Each context count is the FULL observed genome-wide number of mutations of
# that trinucleotide type. E[s] = sum_c counts32[s,c] * R[c]/G[c].
# This differs from the sampled version ONLY when context validity matters.
relative_opportunities <- region_opp[CTX32] / GENOME_OPP[CTX32]
summary_dt[, `:=`(n_snv_initial = n_snv, n_snv = as.numeric(n_context_valid))]
summary_dt[, expected := as.numeric(counts32 %*% relative_opportunities)]

# Independent arithmetic calculation, without matrix multiplication.
expected_loop <- vapply(seq_len(nrow(summary_dt)), function(i)
  sum(counts32[i, ] * relative_opportunities), numeric(1))
if (!isTRUE(all.equal(summary_dt$expected, unname(expected_loop),
                      tolerance = 1e-12)))
  stop("Matrix and loop expected-count implementations disagree")
if (anyNA(summary_dt$expected) || any(summary_dt$expected <= 0))
  stop("Non-positive or missing expected count")

# Ensure every retained observed YY1 hit belongs to the validated background:
# all observed REF bases were checked above; now check these calls have full
# ACGT flanking sequence (the YY1 opportunity test guarantees this).
# Input-row duplication in the reused background is documented in analysis_notes.txt.
summary_dt[, oe_ratio := observed / expected]
summary_dt[, `:=`(poisson_lo = NA_real_, poisson_hi = NA_real_,
                   poisson_p = NA_real_)]
for (i in seq_len(nrow(summary_dt))) {
  pt <- stats::poisson.test(summary_dt$observed[i], T = summary_dt$expected[i])
  data.table::set(summary_dt, i = i,
    j = c("poisson_lo", "poisson_hi", "poisson_p"),
    value = list(pt$conf.int[1], pt$conf.int[2], pt$p.value))
}
summary_dt[, poisson_fdr_72 := stats::p.adjust(poisson_p, method = "BH")]
observed_total <- sum(summary_dt$observed)
expected_total <- sum(summary_dt$expected)
pooled_pt <- stats::poisson.test(observed_total, T = expected_total)
pooled <- data.frame(
  n_samples = nrow(summary_dt), region_bp = unique_bp,
  valid_region_context_bp = reg_valid_bp,
  observed = observed_total, expected = expected_total,
  pooled_oe = observed_total / expected_total,
  conditional_poisson_ci_lo = pooled_pt$conf.int[1],
  conditional_poisson_ci_hi = pooled_pt$conf.int[2],
  conditional_poisson_p = pooled_pt$p.value,
  full_data_context_valid = sum(n_context_valid),
  full_data_context_excluded = sum(n_nonacgt) + sum(n_ref_mismatch))

# === 7. Save small, reproducible audit outputs ===============================
log_msg("Saving output to ", normalizePath(OUT_DIR))
data.table::fwrite(summary_dt, file.path(OUT_DIR, "YY1_sample_level_OE.csv"))
data.table::fwrite(pooled, file.path(OUT_DIR, "YY1_pooled_OE.csv"))
data.table::fwrite(yy1_hits, file.path(OUT_DIR, "YY1_observed_hits_deduplicated.csv"))
data.table::fwrite(ctx_qc, file.path(OUT_DIR, "YY1_context_QC_by_sample.csv"))
data.table::fwrite(data.table::data.table(
  context = CTX32,
  yy1_opportunities = as.numeric(region_opp[CTX32]),
  hg38_genome_opportunities = as.numeric(GENOME_OPP[CTX32]),
  yy1_to_genome_ratio = as.numeric(relative_opportunities)),
  file.path(OUT_DIR, "YY1_context_opportunities.csv"))
data.table::fwrite(data.table::data.table(
  Sample = rep(samples, each = length(CTX32)),
  context = rep(CTX32, times = length(samples)),
  genomewide_snv_count = as.vector(t(counts32))),
  file.path(OUT_DIR, "YY1_background_context_counts.csv"))
saveRDS(list(
  counts32 = counts32, context_qc = ctx_qc,
  cohort_sample_ids = samples,
  n_snv_full_eligible = full_counts),
  file.path(OUT_DIR, "YY1_full_background_context_counts.rds"))
saveRDS(list(
  settings = list(analysis_mode = "ALL_ELIGIBLE_SNVS_NO_SUBSAMPLING",
                  background_mode = "REUSED_VALIDATED_CTCF_ALL_SNV_COUNTS",
                  standard_chromosomes = std_chr, model = "32-context genome-wide"),
  source_files = list(background = BACKGROUND_RDS, ctcf_audit = CTCF_AUDIT_RDS,
                      mutations = normalizePath(MUTATION_FILE),
                      yy1_bed = normalizePath(YY1_BED_FILE),
                      twobit = normalizePath(TWOBIT_FILE)),
  input_checksums_md5 = c(current_md5, tools::md5sum(
    c(YY1_BED_FILE, BACKGROUND_RDS, CTCF_AUDIT_RDS, CTCF_BED_FILE))),
  sample_oe = summary_dt, pooled_oe = pooled,
  opportunities = list(yy1 = region_opp, genome = GENOME_OPP),
  context_qc = ctx_qc, session = utils::sessionInfo()),
  file.path(OUT_DIR, "YY1_OE_audit_bundle.rds"))
print(pooled, digits = 6, row.names = FALSE)
log_msg("FINISHED: ", observed_total, " observed; ",
        round(expected_total, 4), " expected; pooled O/E=",
        round(observed_total / expected_total, 5))


 
# === 8. Paired CTCF/YY1 comparison and patient-cluster uncertainty ==============
# Primary contrast = ratio of pooled O/E values; not mean per-sample ratios.
# Bootstrap both arms together, sampling patients and retaining all tumours
# from each sampled patient. This keeps matched P1/M1 samples together.
paired <- data.table(
  Sample = samples, Patient = patient_id(samples),
  n_snv = as.numeric(n_context_valid),
  CTCF_observed = ctcf_sample$observed, CTCF_expected = ctcf_sample$expected,
  YY1_observed = summary_dt$observed, YY1_expected = summary_dt$expected)
if (anyNA(paired$Patient) || any(paired$Patient == "")) stop("Missing patient IDs.")
paired[, `:=`(CTCF_oe = CTCF_observed / CTCF_expected,
               YY1_oe = YY1_observed / YY1_expected)]
patients <- paired[, .(
  n_tumours = .N,
  CTCF_observed = sum(CTCF_observed), CTCF_expected = sum(CTCF_expected),
  YY1_observed = sum(YY1_observed), YY1_expected = sum(YY1_expected)), by = Patient]
if (nrow(patients) != 59L || sum(patients$n_tumours == 2L) != 13L ||
    any(patients$n_tumours > 2L))
  stop("Patient grouping differs from 59 patients / 13 matched pairs; inspect patient_id().")
if (sum(paired$YY1_observed) == 0L)
  stop("No YY1 hits: individual outputs saved, but O/E contrast is undefined.")
ctcf_oe <- sum(paired$CTCF_observed) / sum(paired$CTCF_expected)
yy1_oe <- sum(paired$YY1_observed) / sum(paired$YY1_expected)
contrast <- ctcf_oe / yy1_oe

set.seed(BOOTSTRAP_SEED)
boot <- matrix(NA_real_, nrow = BOOTSTRAP_REPLICATES, ncol = 3L,
               dimnames = list(NULL, c("CTCF_oe", "YY1_oe", "CTCF_to_YY1_oe_ratio")))
for (b in seq_len(BOOTSTRAP_REPLICATES)) {
  ix <- sample.int(nrow(patients), size = nrow(patients), replace = TRUE)
  p <- patients[ix]
  c_oe <- sum(p$CTCF_observed) / sum(p$CTCF_expected)
  y_oe <- sum(p$YY1_observed) / sum(p$YY1_expected)
  boot[b, ] <- c(c_oe, y_oe, if (y_oe > 0) c_oe / y_oe else NA_real_)
}
# Undefined contrasts (zero YY1 observations) are reported, never discarded.
if (any(!is.finite(boot))) {
  fwrite(as.data.table(boot), file.path(OUT_DIR, "CTCF_YY1_patient_cluster_bootstrap.csv"))
  stop("Undefined bootstrap ratios; raw replicates saved. Do not quote a CI after dropping them.")
}
ci <- apply(boot, 2L, stats::quantile, probs = c(0.025, 0.975), names = FALSE)
comparison <- data.table(
  n_tumours = nrow(paired), n_patients = nrow(patients),
  n_matched_patients = sum(patients$n_tumours == 2L),
  CTCF_observed = sum(paired$CTCF_observed),
  CTCF_expected = sum(paired$CTCF_expected),
  YY1_observed = sum(paired$YY1_observed),
  YY1_expected = sum(paired$YY1_expected),
  CTCF_pooled_oe = ctcf_oe, YY1_pooled_oe = yy1_oe,
  CTCF_to_YY1_oe_ratio = contrast,
  CTCF_cluster_ci_lo = ci[1, 1], CTCF_cluster_ci_hi = ci[2, 1],
  YY1_cluster_ci_lo = ci[1, 2], YY1_cluster_ci_hi = ci[2, 2],
  ratio_cluster_ci_lo = ci[1, 3], ratio_cluster_ci_hi = ci[2, 3],
  bootstrap_replicates = BOOTSTRAP_REPLICATES, bootstrap_seed = BOOTSTRAP_SEED)

# Influence diagnostic: omit one patient at a time, keeping both arms paired.
loo <- copy(patients[, .(Patient)])
loo[, CTCF_oe_without_patient :=
  (sum(patients$CTCF_observed) - patients$CTCF_observed) /
  (sum(patients$CTCF_expected) - patients$CTCF_expected)]
loo[, YY1_oe_without_patient :=
  (sum(patients$YY1_observed) - patients$YY1_observed) /
  (sum(patients$YY1_expected) - patients$YY1_expected)]
loo[, contrast_without_patient := CTCF_oe_without_patient / YY1_oe_without_patient]
fwrite(paired, file.path(OUT_DIR, "CTCF_YY1_paired_sample_OE.csv"))
fwrite(patients, file.path(OUT_DIR, "CTCF_YY1_patient_totals.csv"))
fwrite(comparison, file.path(OUT_DIR, "CTCF_YY1_comparison_summary.csv"))
fwrite(as.data.table(boot), file.path(OUT_DIR, "CTCF_YY1_patient_cluster_bootstrap.csv"))
fwrite(loo, file.path(OUT_DIR, "CTCF_YY1_patient_leave_one_out.csv"))
saveRDS(list(summary = comparison, paired = paired, patients = patients,
             bootstrap = boot, leave_one_out = loo, overlap = overlap_diagnostic,
             session = sessionInfo()),
        file.path(OUT_DIR, "CTCF_YY1_comparison_audit.rds"))

pdf(file.path(OUT_DIR, "CTCF_YY1_pooled_OE.pdf"), width = 6, height = 5)
x <- c(1, 2)
y <- c(ctcf_oe, yy1_oe)
plot(x, y, xlim = c(0.5, 2.5), ylim = range(c(0, 1, ci[, 1:2])),
     xaxt = "n", xlab = "", ylab = "Pooled observed / expected", pch = 19,
     main = "CTCF and motif-centred YY1", col = c("#2166AC", "#B35806"))
axis(1, at = x, labels = c("CTCF", "YY1 motif control"))
arrows(x, ci[1, 1:2], x, ci[2, 1:2], angle = 90, code = 3, length = 0.06)
abline(h = 1, lty = 2, col = "grey50")
mtext("95% patient-cluster percentile bootstrap intervals", side = 3, cex = 0.8)
dev.off()

writeLines(c(
  "YY1 O/E uses the same all-SNV 32-context background as the validated CTCF run.",
  "The script reproduces the CTCF benchmark before calculating the YY1 contrast.",
  "Poisson intervals in YY1 outputs are conditional on the expected counts;",
  "they do not account for patient dependence or variation among sites.",
  "The comparison uses ratio-of-sums O/E for each arm and their ratio.",
  "Uncertainty uses paired patient-cluster resampling (59 patients, 13 pairs).",
  "Percentile bootstrap intervals describe between-patient sampling variability;",
  "they do not model uncertainty in the motif selection or genome opportunities.",
  "The control matches window width and adjusts 32 trinucleotide contexts.",
  "It does not match cell type, occupancy, chromatin, mappability or local repair.",
  "This is a conditional descriptive comparison, not evidence of driver activity.",
  "The original CTCF v2 background counts input rows, while target hits are deduplicated.",
  "This script preserves that baseline; upstream duplicated calls outside target",
  "regions, if present, require a consistent correction of both analyses."
), file.path(OUT_DIR, "analysis_notes.txt"))
print(comparison, digits = 7)
log_msg("COMPARISON FINISHED. Paste CTCF_YY1_comparison_summary.csv for interpretation.")
