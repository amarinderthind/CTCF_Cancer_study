#!/usr/bin/env Rscript
# =============================================================================
# CTCF/cSCC WGS | 72-sample, ALL-SNV, trinucleotide-adjusted O/E analysis
# Version 2.0 | 2026-11-13 | replaces sampled and Inf-based variants
# Genome-wide 32 pyrimidine-centred context opportunity null, hg38.
# All eligible SNVs read in batches, with 72x32 context counts accumulated.
# No full 47M GRanges; no duplicate full-size sampled_df; no bootstrap needed.
#  
# =============================================================================
suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(GenomeInfoDb)
  library(rtracklayer)
  library(Biostrings)
})

# === USER CONFIGURATION ======================================================
# Use the COMPLETE unfiltered-by-region 72-sample mutation CSV or equivalent RDS.
# Do not use GenomExploreR_filtered_20260405.maf (region-overlap only).
MUTATION_FILE  <- "PATH/mutation_positions_summary_72_samples.csv"
META_FILE <- "PATH/meta_from_iScience.csv"
# Set META_FILE <- NULL to skip cohort-ID verification; not recommended.

CTCF_BED_FILE <- "PATH/motifs_with_loops_sorted_hg38_1806.bed"
#CTCF_BED_FILE <- NULL # e.g. "/path/to/motifs_with_loops_sorted_hg38_1806.bed"
TWOBIT_FILE <- "PATH/hg38.2bit"
OUT_DIR <- "CTCF_trinuc_OE_72samples_ALL_SNV_results"
CONTEXT_BATCH_SIZE <- 50000L
RUN_INDEPENDENT_BASEWISE_COMPOSITION_CHECK <- TRUE  # ~33,740 3-bp queries
VERIFY_GENOME_OPPORTUNITIES_FROM_LOCAL_2BIT <- TRUE # set TRUE for final provenance audit
RUN_INDEPENDENT_EXACT_POSITION_JOIN_CHECK <- TRUE  # optional: costly on 47M rows
MIN_CONTEXT_RESOLVED_FRAC <- 0.999  # full-data QC must be stronger than sampled QC
MIN_REF_CONCORDANCE <- 0.999
FAIL_ON_ANY_INVALID_CONTEXT <- FALSE  # record exclusions; stop if QC falls below threshold
VERIFY_METADATA_SAMPLE_IDS <- TRUE
EXPECTED_SAMPLES <- 72L
# ==========================================================================

if (is.null(MUTATION_FILE)) MUTATION_FILE <- file.choose()
if (is.null(CTCF_BED_FILE)) CTCF_BED_FILE <- file.choose()
stopifnot(file.exists(MUTATION_FILE), file.exists(CTCF_BED_FILE),
          file.exists(TWOBIT_FILE))
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
log_msg <- function(...) message(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ...)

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

# Reference vector taken from the earlier standalone GenomExploreR-adapted
# trinucleotide_functions.R (UCSC hg38.2bit, chr1-22/X/Y; N triplets omitted).
# IMPORTANT: verify this vector independently if the local assembly differs.
GENOME_OPP <- c(
  ACA=118979126, ACC=67570313, ACG=15223074, ACT=94878296,
  CCA=107623050, CCC=76184735, CCG=16256192, CCT=103602850,
  GCA=84644548, GCC=68971897, GCG=14099738, GCT=81748035,
  TCA=115560401, TCC=90939864, TCG=13223693, TCT=131045030,
  ATA=120520554, ATC=78635286, ATG=107414345, ATT=145878815,
  CTA=75624931, CTC=99041342, CTG=118831161, CTT=117776663,
  GTA=66145065, GTC=55203307, GTG=88579328, GTT=86723104,
  TTA=120507118, TTC=117889146, TTG=111982290, TTT=226333875
)
stopifnot(identical(names(GENOME_OPP), CTX32),
          sum(GENOME_OPP) == 2937637172, all(GENOME_OPP > 0))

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

# Optional expensive provenance check: recompute ALL 32 genomic opportunity
# counts chromosome-by-chromosome from the SAME local 2bit, using a second
# algorithm (Biostrings::trinucleotideFrequency). For final  
# verification, enable once and archive the output. Unlike the target-region
# calculation, this counts complete chromosomes and then collapses their 64
# raw ACGT 3-mers to the same 32 pyrimidine-centred classes.
if (VERIFY_GENOME_OPPORTUNITIES_FROM_LOCAL_2BIT) {
  log_msg("Verifying hard-coded genome opportunities against local hg38.2bit")
  genome_recount <- setNames(numeric(length(CTX32)), CTX32)
  for (chrom in std_chr) {
    log_msg("  recounting ", chrom)
    chrom_gr <- GRanges(chrom, IRanges::IRanges(1L, chr_len[[chrom]]))
    chrom_seq <- rtracklayer::import(tbf, which = chrom_gr,
                                     as = "DNAStringSet")[[1L]]
    freq64 <- Biostrings::trinucleotideFrequency(chrom_seq, as.prob = FALSE)
    ok64 <- grepl("^[ACGT]{3}$", names(freq64))
    bins <- to_ctx32(names(freq64)[ok64])
    chrom_counts32 <- tapply(as.numeric(freq64[ok64]),
                              factor(bins, levels = CTX32), sum)
    chrom_counts32[is.na(chrom_counts32)] <- 0
    genome_recount <- genome_recount + as.numeric(chrom_counts32)
    rm(chrom_gr, chrom_seq, freq64, bins, chrom_counts32)
    gc(verbose = FALSE)
  }
  if (!isTRUE(all.equal(unname(genome_recount), unname(GENOME_OPP),
                        tolerance = 0)))
    stop("LOCAL 2bit genome opportunities differ from hard-coded vector")
  log_msg("All 32 genome-wide opportunities EXACTLY match local hg38.2bit")
  data.table::fwrite(data.table::data.table(context = CTX32,
    genome_opportunities = genome_recount),
    file.path(OUT_DIR, "verified_genome_opportunities.csv"))
}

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

# === 1. Exact CTCF intervals and unique genome territory =====================
log_msg("Importing CTCF BED (custom 6 columns, NOT conventional BED6)")
bed <- data.table::fread(CTCF_BED_FILE, header = FALSE,
                          col.names = c("chr", "start0", "end1", "strand",
                                        "motif_type", "loop_id"))
if (ncol(bed) != 6L || anyNA(bed) || any(bed$end1 <= bed$start0))
  stop("BED format/coordinates invalid")
ctcf <- GenomicRanges::GRanges(
  seqnames = bed$chr,
  ranges = IRanges::IRanges(start = bed$start0 + 1L, end = bed$end1),
  strand = bed$strand,
  motif_type = bed$motif_type, loop_id = bed$loop_id)
if (length(ctcf) != 1806L || any(GenomicRanges::width(ctcf) != 20L) ||
    length(unique(ctcf$loop_id)) != 903L)
  stop("CTCF BED does not match 1,806 20bp anchors / 903 loops")
if (!all(as.character(GenomicRanges::seqnames(ctcf)) %in% std_chr))
  stop("CTCF intervals include nonstandard chromosomes")
ctcf_unique <- sort(GenomicRanges::reduce(ctcf, ignore.strand = TRUE))
reg_chr <- as.character(GenomicRanges::seqnames(ctcf_unique))
if (any(GenomicRanges::start(ctcf_unique) < 1L) ||
    any(GenomicRanges::end(ctcf_unique) > chr_len[reg_chr]))
  stop("CTCF intervals outside hg38 chromosome bounds")
unique_bp <- sum(as.numeric(GenomicRanges::width(ctcf_unique)))
log_msg("CTCF: ", length(ctcf), " intervals, ", length(ctcf_unique),
        " disjoint runs, ", unique_bp, " unique bp")
if (unique_bp != 33740L)
  warning("CTCF unique territory is not 33,740 bp; investigate BED provenance")

# === 2. Exact CTCF sequence-composition opportunities ========================
log_msg("Counting 32-context opportunities at centres INSIDE CTCF regions")
reg_width <- GenomicRanges::width(ctcf_unique)
reg_left <- as.integer(GenomicRanges::start(ctcf_unique) > 1L)
reg_right <- as.integer(GenomicRanges::end(ctcf_unique) < chr_len[reg_chr])
flanked <- ctcf_unique
GenomicRanges::start(flanked) <- GenomicRanges::start(ctcf_unique) - reg_left
GenomicRanges::end(flanked) <- GenomicRanges::end(ctcf_unique) + reg_right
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
log_msg("CTCF opportunities: ", reg_valid_bp, " / ", unique_bp)
if (reg_valid_bp != unique_bp)
  stop("Some CTCF bases lack valid 3-mer context; inspect sequence/coordinates before O/E")

# Independent verification: look up each genomic centre as an individual 3-bp
# sequence rather than parsing flanked interval sequences.  
if (RUN_INDEPENDENT_BASEWISE_COMPOSITION_CHECK) {
  log_msg("Independent basewise CTCF composition check (", unique_bp, " centres)")
  base_chr <- rep(reg_chr, reg_width)
  base_pos <- unlist(Map(seq.int, GenomicRanges::start(ctcf_unique),
                         GenomicRanges::end(ctcf_unique)), use.names = FALSE)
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
log_msg("Loading mutation data; RDS strongly preferred for 47M-row input")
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
if (VERIFY_METADATA_SAMPLE_IDS) {
  if (is.null(META_FILE) || !file.exists(META_FILE))
    stop("META_FILE must exist to verify cohort identity; or explicitly set VERIFY_METADATA_SAMPLE_IDS <- FALSE")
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

# === 4. Full-data observed CTCF overlap (no full GRanges conversion) ==========
log_msg("Counting observed CTCF-overlapping SNVs from FULL mutation data")
ctcf_dt <- data.table::data.table(
  chr = reg_chr,
  start = GenomicRanges::start(ctcf_unique),
  end = GenomicRanges::end(ctcf_unique))
# which=TRUE returns rows of mutation_df matching ANY reduced CTCF interval.
observed_idx <- mutation_df[ctcf_dt,
  on = .(CHROM = chr, POS >= start, POS <= end),
  nomatch = 0L, which = TRUE]
observed_idx <- sort(unique(observed_idx[is_snv[observed_idx]]))
ctcf_hits <- mutation_df[observed_idx, .(CHROM, POS, REF, ALT, Sample)]
ctcf_hits[, `:=`(REF = toupper(REF), ALT = toupper(ALT))]
# Unique biological variant calls by chr/pos/REF/ALT/sample, not duplicated CSV rows.
dup_n <- nrow(ctcf_hits) - uniqueN(ctcf_hits, by = c("Sample", "CHROM", "POS", "REF", "ALT"))
if (dup_n > 0L) {
  warning(dup_n, " duplicated same-sample CTCF variant rows; counting each variant once")
  ctcf_hits <- unique(ctcf_hits, by = c("Sample", "CHROM", "POS", "REF", "ALT"))
}
# Independent within-hit check: every selected variant overlaps the CTCF union.
hit_gr <- GRanges(ctcf_hits$CHROM, IRanges::IRanges(ctcf_hits$POS, width = 1L))
if (any(GenomicRanges::countOverlaps(hit_gr, ctcf_unique,
                                      ignore.strand = TRUE) != 1L))
  stop("Observed hit does not belong to exactly one reduced CTCF interval")

# Ensure REF allele of ALL observed CTCF hits matches hg38 at the exact base.
if (nrow(ctcf_hits) > 0L) {
  ord <- order(ctcf_hits$CHROM, ctcf_hits$POS)
  ref_seq <- rep(NA_character_, nrow(ctcf_hits))
  ref_seq[ord] <- query_2bit(hit_gr[ord])
  n_bad_ref <- sum(is.na(ref_seq) | ref_seq != ctcf_hits$REF)
  if (n_bad_ref > 0L) stop(n_bad_ref, " CTCF-hit REF alleles disagree with hg38")
}
log_msg("Observed CTCF SNVs: ", nrow(ctcf_hits), "; duplicate input rows: ", dup_n,
        "; samples with >=1: ", data.table::uniqueN(ctcf_hits$Sample))

# Optional expensive true independent numerator count: expand all unique CTCF
# bases (33,740 positions) and exact-join them against the FULL mutation table.
if (RUN_INDEPENDENT_EXACT_POSITION_JOIN_CHECK) {
  log_msg("Independent exact-position join check against full mutation table")
  positions_dt <- data.table::data.table(
    CHROM = rep(reg_chr, reg_width),
    POS = unlist(Map(seq.int, GenomicRanges::start(ctcf_unique),
                     GenomicRanges::end(ctcf_unique)), use.names = FALSE))
  exact_idx <- mutation_df[positions_dt, on = .(CHROM, POS),
                           nomatch = 0L, which = TRUE]
  exact_idx <- sort(unique(exact_idx[is_snv[exact_idx]]))
  if (!identical(observed_idx, exact_idx))
    stop("Independent exact-position and interval overlap joins disagree")
  log_msg("Exact-position join matches interval join")
  rm(positions_dt, exact_idx)
}

ctcf_obs <- ctcf_hits[, .(observed = .N), by = Sample]
summary_dt <- merge(full_counts, ctcf_obs, by = "Sample", all.x = TRUE)
summary_dt[is.na(observed), observed := 0L]
setorder(summary_dt, Sample)
stopifnot(nrow(summary_dt) == 72L,
          sum(summary_dt$observed) == nrow(ctcf_hits))
log_msg("Samples with zero observed CTCF SNVs: ",
        sum(summary_dt$observed == 0L))

# === 5. STREAM ALL genome-wide SNVs, accumulate only 72 x 32 counts =======
# Do NOT create sampled_df, assign 47M context strings, or create a full GRanges.
# Count full eligible and valid-context SNVs per sample. The validated count
# is used in E, so invalid contexts cannot inflate the expected background.
log_msg("Full-data mode: annotating ALL eligible SNVs; no subsampling")
samples <- summary_dt$Sample
counts32 <- matrix(0, nrow = length(samples), ncol = length(CTX32),
                   dimnames = list(samples, CTX32))
n_context_valid <- setNames(numeric(length(samples)), samples)
n_eligible <- setNames(numeric(length(samples)), samples)
n_nonacgt <- setNames(numeric(length(samples)), samples)
n_ref_mismatch <- setNames(numeric(length(samples)), samples)

for (lo in seq.int(1, nrow(mutation_df), by = CONTEXT_BATCH_SIZE)) {
  hi <- min(nrow(mutation_df), lo + CONTEXT_BATCH_SIZE - 1)
  ids <- seq.int(lo, hi)
  eligible_ids <- ids[is_snv[ids]]
  if (length(eligible_ids)) {
    b <- mutation_df[eligible_ids, .(CHROM, POS, REF, Sample)]
    sample_ix <- match(b$Sample, samples)
    if (anyNA(sample_ix)) stop("Sample ID mismatch during context extraction")
    n_eligible <- n_eligible + tabulate(sample_ix, nbins = length(samples))

    gr3 <- GenomicRanges::GRanges(
      seqnames = b$CHROM,
      ranges = IRanges::IRanges(start = b$POS - 1L, end = b$POS + 1L))
    ord <- order(b$CHROM, b$POS)
    tri <- rep(NA_character_, nrow(b))
    tri[ord] <- query_2bit(gr3[ord])
    acgt <- !is.na(tri) & grepl("^[ACGT]{3}$", tri)
    match_ref <- acgt & substr(tri, 2L, 2L) == toupper(b$REF)

    n_nonacgt <- n_nonacgt + tabulate(sample_ix[!acgt], nbins = length(samples))
    n_ref_mismatch <- n_ref_mismatch + tabulate(
      sample_ix[acgt & !match_ref], nbins = length(samples))
    if (any(match_ref)) {
      ctx <- to_ctx32(tri[match_ref])
      if (anyNA(ctx)) stop("Unexpected missing 32-context after reference validation")
      flat <- (sample_ix[match_ref] - 1L) * length(CTX32) + match(ctx, CTX32)
      counts32 <- counts32 + matrix(
        tabulate(flat, nbins = length(samples) * length(CTX32)),
        nrow = length(samples), ncol = length(CTX32), byrow = TRUE)
      n_context_valid <- n_context_valid + tabulate(
        sample_ix[match_ref], nbins = length(samples))
    }
    rm(b, sample_ix, gr3, ord, tri, acgt, match_ref)
  }
  if (hi == nrow(mutation_df) || floor((lo - 1) / 1000000) != floor((hi - 1) / 1000000)) {
    log_msg("  input records processed: ", hi, "/", nrow(mutation_df),
            "; context-valid SNVs: ", sum(n_context_valid))
  }
}

# Check that the input eligibility count is recovered exactly by streamed batches.
stopifnot(all(n_eligible == summary_dt$n_snv),
          all(rowSums(counts32) == n_context_valid),
          all(n_eligible == n_context_valid + n_nonacgt + n_ref_mismatch))
if (any(n_context_valid == 0)) stop("Sample with no valid reference-matched contexts")
ctx_qc <- data.table::data.table(
  Sample = samples, n_eligible = as.numeric(n_eligible),
  n_valid = as.numeric(n_context_valid),
  n_ambiguous_context = as.numeric(n_nonacgt),
  n_ref_mismatch = as.numeric(n_ref_mismatch),
  valid_frac = as.numeric(n_context_valid / n_eligible))
context_success <- sum(n_context_valid) / sum(n_eligible)
ref_concordance <- if ((sum(n_eligible) - sum(n_nonacgt)) > 0)
  sum(n_context_valid) / (sum(n_eligible) - sum(n_nonacgt)) else 0
log_msg("Context success: ", round(100 * context_success, 5),
        "%; REF concordance among ACGT contexts: ", round(100 * ref_concordance, 5), "%")
log_msg("Excluded due to N context: ", sum(n_nonacgt),
        "; REF-hg38 mismatch: ", sum(n_ref_mismatch))
if (FAIL_ON_ANY_INVALID_CONTEXT && (sum(n_nonacgt) + sum(n_ref_mismatch) > 0))
  stop("Full data has invalid context records; inspect CTCF_context_QC_by_sample.csv")
if (context_success < MIN_CONTEXT_RESOLVED_FRAC ||
    ref_concordance < MIN_REF_CONCORDANCE ||
    any(ctx_qc$valid_frac < MIN_CONTEXT_RESOLVED_FRAC))
  stop("Full-data context QC below thresholds; investigate before O/E")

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

# Ensure every retained observed CTCF hit belongs to the validated background:
# all observed REF bases were checked above; now check these calls have full
# ACGT flanking sequence (the CTCF opportunity test guarantees this).
# A duplicate outside CTCF can still affect the genome-wide burden; see README.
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
data.table::fwrite(summary_dt, file.path(OUT_DIR, "CTCF_sample_level_OE.csv"))
data.table::fwrite(pooled, file.path(OUT_DIR, "CTCF_pooled_OE.csv"))
data.table::fwrite(ctcf_hits, file.path(OUT_DIR, "CTCF_observed_hits_deduplicated.csv"))
data.table::fwrite(ctx_qc, file.path(OUT_DIR, "CTCF_context_QC_by_sample.csv"))
data.table::fwrite(data.table::data.table(
  context = CTX32,
  ctcf_opportunities = as.numeric(region_opp[CTX32]),
  hg38_genome_opportunities = as.numeric(GENOME_OPP[CTX32]),
  ctcf_to_genome_ratio = as.numeric(relative_opportunities)),
  file.path(OUT_DIR, "CTCF_context_opportunities.csv"))
data.table::fwrite(data.table::data.table(
  Sample = rep(samples, each = length(CTX32)),
  context = rep(CTX32, times = length(samples)),
  genomewide_snv_count = as.vector(t(counts32))),
  file.path(OUT_DIR, "CTCF_background_context_counts.csv"))
saveRDS(list(
  counts32 = counts32, context_qc = ctx_qc,
  cohort_sample_ids = samples,
  n_snv_full_eligible = full_counts),
  file.path(OUT_DIR, "CTCF_full_background_context_counts.rds"))
saveRDS(list(
  settings = list(analysis_mode = "ALL_ELIGIBLE_SNVS_NO_SUBSAMPLING",
                  context_batch_size = CONTEXT_BATCH_SIZE,
                  strict_fail_on_invalid_context = FAIL_ON_ANY_INVALID_CONTEXT,
                  standard_chromosomes = std_chr, model = "32-context genome-wide"),
  source_files = list(mutations = normalizePath(MUTATION_FILE),
                      ctcf_bed = normalizePath(CTCF_BED_FILE),
                      twobit = normalizePath(TWOBIT_FILE)),
  input_checksums_md5 = tools::md5sum(c(MUTATION_FILE, CTCF_BED_FILE, TWOBIT_FILE)),
  sample_oe = summary_dt, pooled_oe = pooled,
  opportunities = list(ctcf = region_opp, genome = GENOME_OPP),
  context_qc = ctx_qc, session = utils::sessionInfo()),
  file.path(OUT_DIR, "CTCF_OE_audit_bundle.rds"))
print(pooled, digits = 6, row.names = FALSE)
log_msg("FINISHED: ", observed_total, " observed; ",
        round(expected_total, 4), " expected; pooled O/E=",
        round(observed_total / expected_total, 5))
log_msg("Compare to previous 10k/sample O/E=3.9599 and assess limitations")

 