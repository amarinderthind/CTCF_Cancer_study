## =============================================================================
## make_YY1_motif_bed.R  motif-centred YY1 control for the CTCF/TAD revision
## =============================================================================
## PURPOSE: The existing YY1 control arm is a 20 bp window at the PEAK
## CENTRE, which is a proxy for the binding footprint. CTCFbs, by contrast, IS
## the PWM-selected motif.  Script scans YY1 peaks for the actual YY1 motif and
## emitting a motif-centred 20 bp set.
##
## RUN ONCE. The output BED is kept alongside this script and loaded by
## trinucleotide.R as a region set. Do NOT compute O/E here — O/E is only
## comparable when observed and expected come from the same mutation universe
## and the same per-context rate, which only the main script has.
##
## KEEP BOTH ARMS. YY1_EP_anchors_core20 (peak centre) stays in the analysis.
## If the two agree, the CTCFbs contrast does not depend on how the control
## window is defined.
##
## NAMING. Call this set the "motif-centred YY1 peak control", not "YY1 peak control".
## REQUIRE_CONTAINED is FALSE by design (see Settings), so a minority of the 20 bp
## windows can extend past the ChIP peak boundary. 
##
## OUTPUT:
##   YY1_motif_core20.bed         <- load this in trinucleotide.R
##   YY1_motif_scan_diagnostics.txt  <- numbers for Methods and the response
## =============================================================================

library(GenomicRanges)
library(Biostrings)
library(rtracklayer)
library(motifmatchr)      # MOODS-based; no external MEME install required
library(TFBSTools)
library(JASPAR2020)
library(GenomExploreR)    # only to pull the SAME peak set the analysis uses
library(digest)           # peak-set fingerprint (see .peak_fingerprint below)

## Start from the installed GenomExploreR dataset; do not rebuild the ENCODE union.
 
OUTPUT_DIR <- "YY1_analysis"
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
OUTPUT_DIR <- normalizePath(OUTPUT_DIR, mustWork = TRUE)
SOURCE_REGION_KEY <- "yy1_ep_anchors"
PACKAGE_VERSION <- as.character(utils::packageVersion("GenomExploreR"))
PACKAGE_REFERENCE <- "GenomExploreR; see saved package citation and DESCRIPTION"

## The distributed regions are a union of ENCODE YY1 ChIP-seq peaks.
## The internal name EP_anchors does not establish enhancer-promoter contacts.
## No assumptions are made about which cached ENCODE files built this release.

## ── Settings ─────────────────────────────────────────────────────────────────
TWOBIT_PATH <- "org.R-project.R/R/GenomExploreR/hg38.2bit"
JASPAR_ID   <- "MA0095.2"   # YY1. Print the matrix name below and CHECK it.
P_CUTOFF    <- 5e-05        # MOODS p-value threshold; state this in Methods
BG_MODEL    <- "subject"    # SCORING background: nucleotide composition taken
                            # from the peaks themselves, not a uniform model.
                            # This is what MOODS thresholds against.

## PWM construction. These are TFBSTools::toPWM() defaults, pinned explicitly
## because they are NOT inert. motifmatchr:::convert_pwm() re-normalises a
## log2probratio matrix as  as.matrix(pwm) - (log2(bg(pwm)) - log2(bg_freqs)),
## i.e. it converts FROM the background stored on the PWMatrix TO the subject
## background chosen by BG_MODEL. If bg(pwm) does not match the background the
## profile was actually built with, every score is shifted by a constant that
## no downstream check would catch. Pinning both makes the conversion auditable
## and gives Methods a number to quote. Two backgrounds are in play and they
## are different things: PWM_BG is the reference for the matrix, BG_MODEL is
## the background scores are computed against.


PWM_TYPE        <- "log2probratio"
PWM_PSEUDOCOUNT <- 0.8
PWM_BG          <- c(A = 0.25, C = 0.25, G = 0.25, T = 0.25)

CORE_WIDTH  <- 20L          # must equal CORE_WIDTH in trinucleotide.R

## Restrict to the chromosomes calc_trinuc_composition() keeps, so the scanned
## peak set and the set the expected counts are computed over cannot diverge.
STD_CHR     <- paste0("chr", c(1:22, "X", "Y", "M"))

## CONTAINMENT: PREDEFINED ANALYSIS RULE, committed before the O/E rerun.
##
## FALSE: a motif-centred 20 bp core is kept even where it extends past its
## source peak boundary. The rationale is parity with CTCFbs, not indifference.
## The CTCFbs arm is a 20 bp window centred on a 19 bp PWM motif and likewise
## carries flanking sequence; the comparison the manuscript makes is between
## matched 20 bp windows anchored on independently identified TF motifs, not a
## claim that 20 bp equals either protein's biochemical footprint. Dropping
## spilled cores would filter the control on peak width, a property correlated
## with ChIP signal strength and so would introduce exactly the selection the
## motif arm exists to avoid.
##
## Set TRUE to enforce containment instead; the run then STOPS rather than
## silently emitting a different set. The rule is fixed here in advance so the
## data cannot decide it. The spill rate is reported either way, that number,
## not the flag, is what tells a reviewer what the control represents.
REQUIRE_CONTAINED <- FALSE

## Descriptive overlap between the emitted cores and the CTCFbs analysis set.
 
CTCF_OVERLAP_CHECK <- TRUE

## ── Null models ──────────────────────────────────────────────────────────────
## Two diagnostics that were previously computed by hand outside the script and
## therefore were not reproducible. Both are MEASURED nulls, deliberately, in
## place of analytic ones.
##
## Why measured: an analytic chance-hit rate (positions x 2 strands x P_CUTOFF)
## assumes the p-value threshold is calibrated against the sequence being
## scanned. It is not. MOODS calibrates against an iid background, BG_MODEL is
## "subject" so that background is taken from GC-rich, CpG-island-associated YY1
## anchor sequence, and real genomic sequence is not iid, it carries
## dinucleotide structure the iid model does not. The analytic rate can be wrong
## in either direction and must not be quoted as a false-positive fraction.
##
## Neither null feeds back into motif selection. They are reported only.
NULL_SEED       <- 20260824L
RUN_MOTIF_NULL  <- TRUE   # column-shuffled PWMs rescanned over the same peaks
N_PWM_NULL      <- 20L
RUN_OFFSET_NULL <- TRUE   # uniform motif placement within the same peaks
N_OFFSET_NULL   <- 10000L

OUT_BED     <- file.path(OUTPUT_DIR, "YY1_motif_core20.bed")
OUT_DIAG    <- file.path(OUTPUT_DIR, "YY1_motif_scan_diagnostics.txt")
OUT_RDS     <- file.path(OUTPUT_DIR, "YY1_motif_scan.rds")
OUT_SOURCE  <- file.path(OUTPUT_DIR, "YY1_GenomExploreR_source_peaks.bed")
OUT_METHODS <- file.path(OUTPUT_DIR, "YY1_motif_control_methods.txt")

stopifnot(file.exists(TWOBIT_PATH))

## ── Peak-set fingerprint ─────────────────────────────────────────────────────
## The whole design rests on the motif arm and the peak-centre arm being two
## views of ONE peak set. "Both call load_predefined_regions('yy1_ep_anchors')"
## is an assertion about code, not about data: a package update between this
## script and the rerun would break the identity without changing a line here.
## This records the coordinates themselves. Mirrors the .fp_regions() idiom in
## trinucleotide.R Section 1g so the two can be compared directly.
.peak_fingerprint <- function(gr) {
  ## Strand is stripped BEFORE sorting, and that ordering matters: sort() on a
  ## GRanges orders by seqnames, then STRAND, then start. `peaks` here already
  ## carries strand "*", but region_list[["YY1_EP_anchors"]] in trinucleotide.R
  ## is loaded without that step, so on a stranded object the sort order would
  ## differ, the coordinate string would differ, and the sha1 would mismatch on
  ## coordinates that are in fact identical. That failure would read as a
  ## peak-set mismatch when it is only a convention mismatch, which is the worst
  ## kind of false alarm for a check whose whole job is to be trusted. Stripping
  ## inside the function makes it strand-agnostic for any caller; it is a no-op
  ## for the two calls here, so the recorded sha1 values are unchanged.
  GenomicRanges::strand(gr) <- "*"
  gr  <- sort(gr)
  red <- GenomicRanges::reduce(gr, ignore.strand = TRUE)
  list(n_intervals = length(gr),
       total_bp    = sum(as.numeric(GenomicRanges::width(gr))),
       n_reduced   = length(red),
       reduced_bp  = sum(as.numeric(GenomicRanges::width(red))),
       seqlevels   = sort(unique(as.character(GenomicRanges::seqnames(gr)))),
       sha1        = digest::digest(
         paste(as.character(GenomicRanges::seqnames(gr)),
               GenomicRanges::start(gr), GenomicRanges::end(gr),
               sep = ":", collapse = "|"), algo = "sha1"))
}

## ── 1. The SAME peaks the existing control arm uses ──────────────────────────
## Pulling from the package rather than re-downloading guarantees the motif arm
## and the peak-centre arm are two views of ONE peak set. If they came from
## different files, any difference between them would be uninterpretable.

 
peaks <- GenomExploreR::load_predefined_regions(SOURCE_REGION_KEY)
if (!methods::is(peaks, "GRanges") || length(peaks) == 0L)
  stop("The installed package did not return a non-empty GRanges YY1 set.")
## Record the release and source coordinates adopted by this run.
writeLines(capture.output(utils::packageDescription("GenomExploreR")),
           file.path(OUTPUT_DIR, "GenomExploreR_package_description.txt"))
writeLines(capture.output(print(utils::citation("GenomExploreR"))),
           file.path(OUTPUT_DIR, "GenomExploreR_citation.txt"))

## Strand is dropped here, not for tidiness: calc_trinuc_composition() and
## calc_trinuc_oe() both call reduce(gr) WITHOUT ignore.strand, so a mixed-
## strand set would leave +/- copies of the same locus unmerged and double-count
## its bp. With strand "*" that cannot happen. Same reason CTCFbs is handled
## this way downstream.
strand(peaks) <- "*"
peaks <- sort(peaks)

## Fingerprint the peak set AS LOADED, before any filtering, so the recorded
## value is directly comparable to region_list[["YY1_EP_anchors"]] in the main
## script. A second fingerprint is taken after filtering (Section 3) — the two
## answer different questions and both are needed. RAW proves the two YY1 arms
## come from one peak set; SCANNED records the population the motif arm actually
## represents, which is what the hit rate is a fraction OF.
FP_PEAKS_RAW <- .peak_fingerprint(peaks)
.source_out <- peaks
mcols(.source_out) <- NULL
rtracklayer::export(.source_out, OUT_SOURCE, format = "BED")
SOURCE_PROVENANCE <- list(
  package = "GenomExploreR", version = PACKAGE_VERSION,
  region_key = SOURCE_REGION_KEY, assembly = "GRCh38/hg38",
  definition = "Package-distributed union of ENCODE YY1 ChIP-seq peaks",
  reference = PACKAGE_REFERENCE, fingerprint = FP_PEAKS_RAW,
  adopted_source_bed = OUT_SOURCE,
  encode_accessions = "Not asserted; using the package-distributed dataset"
)
message("YY1 peaks as loaded: ", FP_PEAKS_RAW$n_intervals, " intervals, ",
        format(FP_PEAKS_RAW$total_bp, big.mark = ","), " bp, sha1 ",
        substr(FP_PEAKS_RAW$sha1, 1, 12))

## Non-standard contigs: getSeq() on the 2bit fails outright for a seqlevel it
## does not carry, and calc_trinuc_composition() drops these anyway, so keeping
## them would put the motif arm and the expected counts on different universes.
.off_std <- !(as.character(seqnames(peaks)) %in% STD_CHR)
if (any(.off_std)) {
  message("  ", sum(.off_std), " peaks on non-standard contigs dropped (",
          paste(sort(unique(as.character(seqnames(peaks))[.off_std])),
                collapse = ", "), ")")
  peaks <- peaks[!.off_std]
}
if (!length(peaks)) stop("No peaks remain after chromosome filtering.")

message("YY1 peaks scanned: ", length(peaks), " intervals, mean width ",
        round(mean(width(peaks)), 1), " bp")

## ── 2. Motif ─────────────────────────────────────────────────────────────────
pfm <- TFBSTools::getMatrixByID(JASPAR2020, JASPAR_ID)
message("Motif: ", TFBSTools::ID(pfm), " / ", TFBSTools::name(pfm),
        "  width ", ncol(TFBSTools::Matrix(pfm)), " bp")
if (!grepl("YY1", TFBSTools::name(pfm), ignore.case = TRUE))
  stop("JASPAR_ID ", JASPAR_ID, " is '", TFBSTools::name(pfm),
       "', not YY1. Check the accession before continuing.")
## Both arguments pinned — see PWM_BG in Settings for why bg is load-bearing.
## Note toPWM()'s PFMatrix method defaults bg to NULL and then silently falls
## back to bg(pfm), whatever JASPAR happens to ship for this accession; passing
## it explicitly is what makes the value knowable from the script alone.
pwm <- TFBSTools::toPWM(pfm, type = PWM_TYPE,
                        pseudocounts = PWM_PSEUDOCOUNT, bg = PWM_BG)

## Assert the matrix carries the background we think it does, because this is
## precisely the value motifmatchr will normalise away.
if (!isTRUE(all.equal(TFBSTools::bg(pwm)[names(PWM_BG)], PWM_BG,
                      tolerance = 1e-12)))
  stop("bg(pwm) is not PWM_BG — motifmatchr would convert from the wrong ",
       "reference background and shift every score.")
message("PWM: type ", PWM_TYPE, ", pseudocount ", PWM_PSEUDOCOUNT,
        ", reference bg ", paste(names(PWM_BG), PWM_BG, sep = "=",
                                 collapse = " "),
        "; scored against bg = '", BG_MODEL, "'")

## ── 3. Scan ──────────────────────────────────────────────────────────────────
tbf  <- rtracklayer::TwoBitFile(TWOBIT_PATH)
seqs <- Biostrings::getSeq(tbf, peaks)

## Peaks containing N cannot be scored reliably. Count and drop them.
.n_amb <- sum(Biostrings::vcountPattern("N", seqs) > 0)
if (.n_amb > 0L) message("  ", .n_amb, " peaks contain N and are dropped")
.keep  <- Biostrings::vcountPattern("N", seqs) == 0
peaks  <- peaks[.keep]; seqs <- seqs[.keep]

## The set the motif arm actually represents: post contig-filter, post N-drop.
if (!length(peaks)) stop("No unambiguous peak sequences remain.")
FP_PEAKS_SCANNED <- .peak_fingerprint(peaks)

## The denominator of the hit rate, stated rather than implied. motifmatchr
## scans both strands — its hits carry a `strand` column — hence the x2.
.motif_w                  <- ncol(TFBSTools::Matrix(pfm))
.total_scan_bp            <- sum(as.numeric(width(seqs)))
.total_candidate_positions <- sum(pmax(as.numeric(width(seqs)) - .motif_w + 1, 0)) * 2
message("  scanning ", format(.total_scan_bp, big.mark = ","), " bp = ",
        format(.total_candidate_positions, big.mark = ",", scientific = FALSE),
        " candidate motif positions (both strands)")

hits <- motifmatchr::matchMotifs(pwm, seqs, out = "positions",
                                 bg = BG_MODEL, p.cutoff = P_CUTOFF)[[1]]

## ── 3b. Motif-hit null: column-shuffled PWMs over the SAME sequences ─────────
## What this measures: how often a matrix of IDENTICAL width, per-column
## information content and base composition — but with the columns in the wrong
## ORDER, so it encodes no real sequence pattern — calls a YY1 peak positive
## under identical settings. Holding the sequences, the background model and
## p.cutoff fixed is the point: it is the only way to price in the GC-rich,
## non-iid composition of these peaks, which an analytic rate cannot.
##
## WHAT IT IS NOT: an FDR. It is not conditioned on the YY1 motif, so it does
## not estimate what fraction of the observed hits are false. Report it as an
## enrichment over an equal-complexity matrix and word it that way.
.pwm_null_frac <- NULL
.obs_hit_frac  <- mean(lengths(hits) > 0)
if (RUN_MOTIF_NULL) {
  message("-- Motif-hit null: ", N_PWM_NULL, " column-shuffled PWMs --")
  set.seed(NULL_SEED)
  .pwm_mat <- TFBSTools::Matrix(pwm)

  ## Permuting the columns of the CONVERTED PWM is identical to converting a
  ## column-permuted PFM — toPWM() treats each column independently given
  ## pseudocounts and bg, so the two operations commute (checked with
  ## all.equal). Permuting post-conversion guarantees every null matrix got
  ## exactly the per-column treatment the real matrix got.
  .null_pwms <- lapply(seq_len(N_PWM_NULL), function(b)
    TFBSTools::PWMatrix(ID = paste0("shuffle", b), name = paste0("shuffle", b),
                        strand = "*", bg = PWM_BG,
                        pseudocounts = PWM_PSEUDOCOUNT,
                        profileMatrix = .pwm_mat[, sample.int(ncol(.pwm_mat)),
                                                 drop = FALSE]))

  ## ONE call, not N. Sequence conversion and subject-background estimation are
  ## shared across motifs inside matchMotifs(), and out = "matches" returns a
  ## sparse seqs x motifs logical instead of every hit position.
  .null_se <- motifmatchr::matchMotifs(
    do.call(TFBSTools::PWMatrixList, .null_pwms), seqs,
    out = "matches", bg = BG_MODEL, p.cutoff = P_CUTOFF)
  .pwm_null_frac <- colMeans(as.matrix(motifmatchr::motifMatches(.null_se)))

  .pwm_null_p <- (1 + sum(.pwm_null_frac >= .obs_hit_frac)) / (N_PWM_NULL + 1)
  message("  observed positive fraction : ",
          round(100 * .obs_hit_frac, 1), "%")
  message("  shuffled-PWM null          : mean ",
          round(100 * mean(.pwm_null_frac), 2), "%, range ",
          round(100 * min(.pwm_null_frac), 2), "-",
          round(100 * max(.pwm_null_frac), 2), "%")
  message("  enrichment over null       : ",
          round(.obs_hit_frac / mean(.pwm_null_frac), 2), "x  (empirical p = ",
          signif(.pwm_null_p, 3), ")")
}

## ── 4. Best hit per peak, mapped back to genomic coordinates ─────────────────
.n_hits <- lengths(hits)
message("Peaks with >=1 motif hit: ", sum(.n_hits > 0), " / ", length(peaks),
        "  (", round(100 * mean(.n_hits > 0), 1), "%)")

## matchMotifs(out = "positions") on a DNAStringSet returns an IRangesList, so
## each element is an IRanges in PEAK-LOCAL coordinates with strand and score in
## its mcols — NOT a GRanges. strand(h) has no method for IRanges and errors;
## the value lives in mcols(h)$strand.
.idx <- which(.n_hits > 0)
if (!length(.idx)) stop("No qualifying YY1 motifs found; no control BED emitted.")
best <- do.call(rbind, lapply(.idx, function(i) {
  h  <- hits[[i]]
  hm <- S4Vectors::mcols(h)
  j  <- which.max(hm$score)
  data.frame(peak_i     = i,
             gstart     = start(peaks)[i] + start(h)[j] - 1L,
             gend       = start(peaks)[i] + end(h)[j]   - 1L,
             score      = hm$score[j],
             mstrand    = as.character(hm$strand[j]),
             stringsAsFactors = FALSE)
}))

motif_gr <- GRanges(seqnames = seqnames(peaks)[best$peak_i],
                    ranges   = IRanges(best$gstart, best$gend),
                    strand   = "*")          # strand deliberately dropped:
                                             # every downstream step in
                                             # trinucleotide.R is strand-
                                             # agnostic, and getSeq() would
                                             # reverse-complement minus-strand
                                             # ranges and break the reference-
                                             # allele assertion.
mcols(motif_gr)$score       <- best$score
mcols(motif_gr)$motif_strand <- best$mstrand  # retained for the record only

## ── 5. Resize to the matched core ────────────────────────────────────────────
## Centring belongs HERE, not in trinucleotide.R's MATCH_CONTROL_WIDTH block:
## that block hardcodes four region names and would not touch a custom set, and
## the scan is the only step that knows where the motif centre actually is.
if (any(width(motif_gr) > CORE_WIDTH))
  stop("Motif is wider than CORE_WIDTH — resize would truncate, not centre.")
core_gr <- GenomicRanges::resize(motif_gr, width = CORE_WIDTH, fix = "center")
## A window may cross a peak edge, but must not cross an assembly edge.
.chrom_sizes <- GenomeInfoDb::seqlengths(GenomeInfoDb::seqinfo(tbf))
.core_sizes <- unname(.chrom_sizes[as.character(seqnames(core_gr))])
if (anyNA(.core_sizes) || any(start(core_gr) < 1L) ||
    any(end(core_gr) > .core_sizes))
  stop("A motif-centred core is outside the reference assembly bounds.")

## Containment. trinucleotide.R Correction 18 STOPS when a control interval is
## narrower than CORE_WIDTH, because there resize(fix = "center") is applied to
## the peak itself and an extended window would no longer be a peak-centre
## control at all. Here the anchor is the motif, so spilling past the peak edge
## is a different event with a different meaning, and the rule is the
## REQUIRE_CONTAINED flag set in Settings rather than an unconditional stop.
.parent    <- peaks[best$peak_i]
.contained <- start(core_gr) >= start(.parent) &
              end(core_gr)   <= end(.parent)

message("  cores fully inside their source peak: ",
        sum(.contained), " / ", length(core_gr),
        " (", round(100 * mean(.contained), 1), "%)")

## How far outside, not just how many — a 1 bp overhang and a 9 bp overhang are
## different claims about what the control contains.
.spill <- pmax(start(.parent) - start(core_gr), 0L) +
          pmax(end(core_gr)   - end(.parent),   0L)
if (any(!.contained))
  message("  spill among the ", sum(!.contained), " non-contained cores: ",
          "median ", stats::median(.spill[!.contained]), " bp, max ",
          max(.spill), " bp of ", CORE_WIDTH)

if (REQUIRE_CONTAINED && !all(.contained)) {
  stop(sum(!.contained),
       " motif-centred 20-bp cores extend beyond their source YY1 peaks ",
       "under REQUIRE_CONTAINED=TRUE.")
}

## ── 5b. The footprint the ANALYSIS will actually see ─────────────────────────
## Every consumer of this set reduces it first:
##   calc_mut_density()          region_bp = sum(width(reduce(gr)))
##   calc_trinuc_composition()   gr <- reduce(gr) before getSeq()   -> EXPECTED
##   calc_trinuc_oe()            gr <- reduce(gr) before findOverlaps -> OBSERVED
## Observed and expected therefore rest on the same reduced intervals, so the
## O/E ratio is not biased by cores that overlap — and because reduce() leaves
## disjoint ranges, the un-uniqued queryHits() inside calc_trinuc_oe() cannot
## double-count a width-1 mutation either.
##
## What DOES change is the denominator: adjacent or nested YY1 peaks can yield
## cores that touch or overlap, and those merge. Quote the reduced numbers in
## Methods — n x CORE_WIDTH is not the bp the analysis used.
.core_red  <- GenomicRanges::reduce(core_gr, ignore.strand = TRUE)
.dup_cores <- sum(duplicated(paste(as.character(seqnames(core_gr)),
                                   start(core_gr), end(core_gr))))
message("  emitted cores: ", length(core_gr), " (", .dup_cores,
        " exact duplicates from nested peaks)")
message("  after reduce(): ", length(.core_red), " intervals, ",
        format(sum(as.numeric(width(.core_red))), big.mark = ","),
        " bp (naive n x ", CORE_WIDTH, " = ",
        format(length(core_gr) * CORE_WIDTH, big.mark = ","), ")")

## ── 5c. Overlap with the CTCFbs analysis set ─────────────────────────────────
## Descriptive only. A YY1 motif core sitting inside a CTCF binding site is not
## by itself evidence for or against anything: YY1 and CTCF co-occupy many
## regulatory elements, so some overlap is the expected biology rather than a
## defect in the control, and the direction any residual overlap would push the
## O/E contrast depends on assumptions this script cannot test. Report the
## number, state that the arms are not disjoint, and — if a reviewer presses —
## the recomputation on the non-overlapping subset is a one-line filter.
.ctcf_ov_n <- NA_integer_
if (CTCF_OVERLAP_CHECK) {
  .ctcf_gr <- tryCatch(load_ctcfbs(), error = function(e) NULL)
  if (is.null(.ctcf_gr)) {
    message("  CTCFbs overlap check skipped: load_ctcfbs() unavailable")
  } else {
    .ctcf_ov_n <- sum(GenomicRanges::countOverlaps(
      core_gr, .ctcf_gr, ignore.strand = TRUE) > 0L)
    message("  cores overlapping the CTCFbs set: ", .ctcf_ov_n, " / ",
            length(core_gr), " (", round(100 * .ctcf_ov_n / length(core_gr), 1),
            "%)")
  }
}

## ── 6. THE DIAGNOSTIC THAT MATTERS ───────────────────────────────────────────
## Distance from peak centre to motif centre. This retrospectively validates —
## or refutes — the peak-centre proxy used by the existing control arm, and by
## extension the Section 9b conclusion that control values are conservative
## lower bounds.
##
## Summarise offsets from this run; do not embed results from earlier runs.
.pk_mid  <- (start(.parent) + end(.parent)) %/% 2L
.mo_mid  <- (start(motif_gr) + end(motif_gr)) %/% 2L
.offset  <- .mo_mid - .pk_mid

.obs_med_abs <- stats::median(abs(.offset))
.obs_w10     <- mean(abs(.offset) <= 10)


## Width stratification is descriptive; repeated quantiles are collapsed.
.width_breaks <- unique(as.numeric(stats::quantile(width(.parent), 0:4/4)))
if (length(.width_breaks) == 1L)
  .width_breaks <- .width_breaks + c(-0.5, 0.5)
.w_bin      <- cut(width(.parent), .width_breaks,
                   include.lowest = TRUE)
.off_by_w   <- tapply(.offset, .w_bin, stats::median)
.absoff_by_w <- tapply(abs(.offset), .w_bin, stats::median)
.n_by_w     <- table(.w_bin)

## ── 6b. Offset null: uniform motif placement within the SAME peaks ───────────
## A raw median |offset| is uninterpretable on its own — it scales with peak
## width. Against a uniform-placement null it becomes a statement about central
## enrichment. This runs IN the script so the number is reproducible; it was
## previously computed by hand, which it should not have been.
##
## Three things this null gets right and a naive version does not:
##   1. It draws a motif START uniformly over [start, end - motif_w + 1], so
##      every simulated motif FITS inside its peak, exactly as a real hit does.
##      Sampling an arbitrary base would let motifs hang off the peak edge and
##      would inflate the null spread.
##   2. It reuses the SAME (start + end) %/% 2L midpoint arithmetic as the
##      observed offsets. Integer division puts an even-width interval's centre
##      half a base low, so peak-width parity perturbs the offset by up to 1 bp.
##      Irrelevant to a median in the tens of bp; NOT irrelevant to the
##      "within +/- 10 bp" statistic, where a 1 bp convention mismatch moves
##      cases across the boundary being counted.
##   3. It is vectorised over peaks. The obvious per-peak sample() inside the
##      replicate loop is ~1e8 R-level calls and runs for hours.
##
## Known asymmetry, not modelled: each observed offset is the BEST of k >= 1
## hits in its peak, whereas the null draws a single placement. Stated here
## rather than corrected for.
.off_null_med <- NULL
.off_null_w10 <- NULL
if (RUN_OFFSET_NULL) {
  message("-- Offset null: ", N_OFFSET_NULL, " uniform-placement replicates --")
  set.seed(NULL_SEED)
  .n_par    <- length(.parent)
  .span     <- pmax(width(.parent) - .motif_w + 1L, 1L)  # placeable starts
  .par_st   <- start(.parent)
  .off_null_med <- numeric(N_OFFSET_NULL)
  .off_null_w10 <- numeric(N_OFFSET_NULL)
  for (b in seq_len(N_OFFSET_NULL)) {
    .ns  <- .par_st + as.integer(stats::runif(.n_par) * .span)  # motif start
    .nmm <- (.ns + (.ns + .motif_w - 1L)) %/% 2L                # same convention
    .no  <- .nmm - .pk_mid
    .off_null_med[b] <- stats::median(abs(.no))
    .off_null_w10[b] <- mean(abs(.no) <= 10)
  }
  .off_p_med <- (1 + sum(.off_null_med <= .obs_med_abs)) / (N_OFFSET_NULL + 1)
  .off_p_w10 <- (1 + sum(.off_null_w10 >= .obs_w10))     / (N_OFFSET_NULL + 1)
  message("  median |offset| : observed ", .obs_med_abs, " bp vs null ",
          round(mean(.off_null_med), 1), " bp  (",
          round(.obs_med_abs / mean(.off_null_med), 2), "x, empirical p = ",
          signif(.off_p_med, 3), ")")
  message("  within +/-10 bp : observed ", round(100 * .obs_w10, 1),
          "% vs null ", round(100 * mean(.off_null_w10), 1), "%  (empirical p = ",
          signif(.off_p_w10, 3), ")")
}

## ── 6c. Best-hit score distribution ──────────────────────────────────────────
## REPORTED ONLY. p < P_CUTOFF is and remains the sole eligibility rule. Do not
## introduce a score cutoff after seeing this distribution — a threshold chosen
## with the yield in view is not a prespecified rule and cannot be defended as
## one.
.score_q <- stats::quantile(best$score, c(.05, .25, .5, .75, .95))

diag_lines <- c(
  paste0("YY1 motif scan — ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste0("Set name        : motif-centred YY1 peak control"),
  paste0("Peak source     : GenomExploreR::load_predefined_regions('", SOURCE_REGION_KEY, "')"),
  paste0("Package version : ", PACKAGE_VERSION),
  "Source meaning  : package-distributed ENCODE YY1 ChIP-seq peak union",
  "Interaction data: no enhancer-promoter contacts inferred by this script",
  paste0("Source snapshot : ", OUT_SOURCE),
  "",
  "PEAK-SET FINGERPRINT (as loaded, before contig filtering).",
  "To compare, source .peak_fingerprint() from this script and run it on",
  "region_list[['YY1_EP_anchors']] in trinucleotide.R. The function strips",
  "strand internally before sorting, which it must: sort() on a GRanges orders",
  "by seqnames then STRAND then start, so a stranded object would sort into a",
  "different order and mismatch on identical coordinates.",
  "If the sha1 differs, the two YY1 arms are no longer demonstrably derived from",
  "the same peak set, and their robustness comparison cannot be interpreted",
  "until the discrepancy is resolved. (This bears on the cross-arm claim, not on",
  "the validity of either arm's own O/E.)",
  paste0("  intervals       : ", FP_PEAKS_RAW$n_intervals),
  paste0("  total bp        : ", format(FP_PEAKS_RAW$total_bp, big.mark = ",")),
  paste0("  reduced bp      : ", format(FP_PEAKS_RAW$reduced_bp, big.mark = ","),
         "  (", FP_PEAKS_RAW$n_reduced, " intervals)"),
  paste0("  sha1(coords)    : ", FP_PEAKS_RAW$sha1),
  paste0("  GenomExploreR   : ", as.character(utils::packageVersion("GenomExploreR"))),
  "",
  "SET ACTUALLY SCANNED (after contig filter and N removal). This, not the raw",
  "set above, is the population the hit rate below is a fraction OF.",
  paste0("  intervals       : ", FP_PEAKS_SCANNED$n_intervals),
  paste0("  total bp        : ", format(FP_PEAKS_SCANNED$total_bp, big.mark = ",")),
  paste0("  sha1(coords)    : ", FP_PEAKS_SCANNED$sha1),
  "",
  paste0("Motif           : ", TFBSTools::ID(pfm), " / ", TFBSTools::name(pfm),
         " (", ncol(TFBSTools::Matrix(pfm)), " bp)"),
  paste0("PWM             : ", PWM_TYPE, ", pseudocount ", PWM_PSEUDOCOUNT,
         ", reference bg ",
         paste(names(PWM_BG), PWM_BG, sep = "=", collapse = " ")),
  paste0("Scanner         : motifmatchr ",
         as.character(utils::packageVersion("motifmatchr")),
         " / MOODS, scoring bg = ", BG_MODEL, ", p < ", P_CUTOFF),
  paste0("JASPAR2020      : ", as.character(utils::packageVersion("JASPAR2020"))),
  paste0("Peaks scanned   : ", length(peaks),
         "  (", .n_amb, " dropped for N)"),
  paste0("Sequence scanned: ", format(.total_scan_bp, big.mark = ","), " bp = ",
         format(.total_candidate_positions, big.mark = ",",
                scientific = FALSE), " candidate positions (both strands)"),
  paste0("Peaks with hit  : ", sum(.n_hits > 0), " (",
         round(100 * mean(.n_hits > 0), 1), "%)   <- STATE THIS IN METHODS"),
  paste0("Core width      : ", CORE_WIDTH, " bp, centred on the best hit"),
  "",
  "MOTIF-HIT NULL (column-shuffled PWMs, same sequences, same bg and p.cutoff).",
  "A column shuffle keeps the motif's width, per-column information content and",
  "base composition and destroys only the ORDER, so the null is 'how often does",
  "a matrix of equal complexity call a YY1 peak positive here?'. Holding the",
  "real peak sequences fixed is the point: it prices in their GC-rich, non-iid",
  "composition, which an analytic positions x 2 x p calculation cannot.",
  "THIS IS NOT AN FDR. It is not conditioned on the YY1 motif, so it does not",
  "estimate what fraction of the observed hits are false. Quote it as an",
  "enrichment over an equal-complexity matrix and nothing more.",
  if (is.null(.pwm_null_frac)) "  (not run: RUN_MOTIF_NULL = FALSE)" else
    paste0("  shuffles        : ", N_PWM_NULL, ", seed ", NULL_SEED),
  if (is.null(.pwm_null_frac)) NULL else
    paste0("  observed        : ", round(100 * .obs_hit_frac, 1), "%"),
  if (is.null(.pwm_null_frac)) NULL else
    paste0("  null            : mean ", round(100 * mean(.pwm_null_frac), 2),
           "%, range ", round(100 * min(.pwm_null_frac), 2), "-",
           round(100 * max(.pwm_null_frac), 2), "%"),
  if (is.null(.pwm_null_frac)) NULL else
    paste0("  enrichment      : ",
           round(.obs_hit_frac / mean(.pwm_null_frac), 2), "x   (empirical p = ",
           signif(.pwm_null_p, 3), ")"),
  "",
  "BEST-HIT SCORE DISTRIBUTION (reported only — p < P_CUTOFF remains the SOLE",
  "eligibility rule; do not add a score cutoff after seeing this):",
  paste0("  5% / 25% / 50% / 75% / 95% : ",
         paste(round(.score_q, 2), collapse = " / ")),
  "",
  paste0("CONTAINMENT (REQUIRE_CONTAINED = ", REQUIRE_CONTAINED,
         ", set in advance of the O/E rerun):"),
  paste0("  cores inside their source peak : ", sum(.contained), " / ",
         length(core_gr), " (", round(100 * mean(.contained), 1), "%)"),
  paste0("  spill, non-contained cores     : ",
         if (any(!.contained))
           paste0("median ", stats::median(.spill[!.contained]), " bp, max ",
                  max(.spill), " bp of ", CORE_WIDTH)
         else "none"),
  "  Cores are kept regardless of spill, for parity with CTCFbs: that arm is",
  "  also a 20 bp window centred on a shorter PWM motif and also carries",
  "  flanking sequence. The comparison is between matched 20 bp windows",
  "  anchored on independently identified TF motifs. Report the spill rate and",
  "  call the set a MOTIF-CENTRED YY1 PEAK CONTROL, not a YY1 peak control.",
  "",
  "FOOTPRINT THE ANALYSIS USES (all consumers call reduce() first):",
  paste0("  emitted cores   : ", length(core_gr), "  (", .dup_cores,
         " exact duplicates from nested peaks)"),
  paste0("  after reduce()  : ", length(.core_red), " intervals, ",
         format(sum(as.numeric(width(.core_red))), big.mark = ","), " bp"),
  paste0("  naive n x ", CORE_WIDTH, "   : ",
         format(length(core_gr) * CORE_WIDTH, big.mark = ","),
         "  <- do NOT quote this one"),
  paste0("  CTCFbs overlap  : ",
         if (is.na(.ctcf_ov_n)) "not checked" else
           paste0(.ctcf_ov_n, " / ", length(core_gr), " cores (",
                  round(100 * .ctcf_ov_n / length(core_gr), 1), "%)")),
  "  The two arms are not disjoint. YY1 and CTCF co-occupy many regulatory",
  "  elements, so overlap at this level is unremarkable in itself; it is",
  "  reported so the reader knows the sets are not independent. Which way any",
  "  residual overlap would move the O/E contrast is not determined by this",
  "  number alone. If asked, recompute on the non-overlapping subset.",
  "",
  "Peak-centre to motif-centre offset (bp):",
  paste0("  median |offset| : ", .obs_med_abs),
  paste0("  IQR             : ",
         paste(stats::quantile(.offset, c(.25, .75)), collapse = " to ")),
  paste0("  within +/-10 bp : ", round(100 * .obs_w10, 1), "%"),
  "",
  "OFFSET BY PEAK WIDTH (quantile bins; descriptive):",
  paste0("  bins        : ", paste(names(.n_by_w), collapse = " | ")),
  paste0("  n peaks     : ", paste(as.integer(.n_by_w), collapse = " | ")),
  paste0("  median off  : ", paste(round(.off_by_w, 1), collapse = " | ")),
  paste0("  median |off|: ", paste(round(.absoff_by_w, 1), collapse = " | ")),
  "",
  "BEST-OF-K CHECK (number of hits per source union region):",
  paste0("  median |offset| by k: ", paste(
    names(tapply(abs(.offset), .n_hits[.idx], stats::median)),
    tapply(abs(.offset), .n_hits[.idx], stats::median),
    sep = "=", collapse = "; ")),
  "",
  "OFFSET NULL (motif placed uniformly at random within the SAME peak, motif",
  "constrained to fit, identical %/% 2L midpoint arithmetic). A raw median",
  "|offset| scales with peak width and means nothing alone; against this null it",
  "becomes a statement about central enrichment.",
  if (is.null(.off_null_med)) "  (not run: RUN_OFFSET_NULL = FALSE)" else
    paste0("  replicates      : ", N_OFFSET_NULL, ", seed ", NULL_SEED),
  if (is.null(.off_null_med)) NULL else
    paste0("  median |offset| : observed ", .obs_med_abs, " vs null ",
           round(mean(.off_null_med), 1), " bp  (",
           round(.obs_med_abs / mean(.off_null_med), 2), "x, empirical p = ",
           signif(.off_p_med, 3), ")"),
  if (is.null(.off_null_med)) NULL else
    paste0("  within +/-10 bp : observed ", round(100 * .obs_w10, 1),
           "% vs null ", round(100 * mean(.off_null_w10), 1),
           "%  (empirical p = ", signif(.off_p_w10, 3), ")"),
  "  Note: each observed offset is the BEST of k >= 1 hits in its peak; the null",
  "  draws a single placement. Stated, not corrected for.",
  "",
  "INTERPRETATION: offsets describe how the midpoint of a source union region",
  "approximates a motif location. They do not establish equivalent O/E or",
  "validate a mutation model. Report the motif-positive fraction and compare",
  "motif-centred and peak-centred controls using the same all-SNV baseline.",
  "The motif-positive subset is sequence-selected; ChIP signal strength is",
  "not measured by this scan. Union regions may combine several source peaks.")

writeLines(diag_lines, OUT_DIAG)
cat(paste(diag_lines, collapse = "\n"), "\n")

## ── 7. Write ─────────────────────────────────────────────────────────────────
core_out <- core_gr
mcols(core_out) <- NULL           # BED stays minimal; scores kept in the RDS
rtracklayer::export(core_out, OUT_BED, format = "BED")
saveRDS(list(source_provenance = SOURCE_PROVENANCE,
             source_peaks = peaks,
             core        = core_gr,
             motif       = motif_gr,
             offset      = .offset,
             contained   = .contained,
             spill       = .spill,
             fp_peaks    = FP_PEAKS_RAW,
             fp_peaks_scanned = FP_PEAKS_SCANNED,
             fp_cores    = .peak_fingerprint(core_gr),
             ctcf_ov_n   = .ctcf_ov_n,
             motif_w     = .motif_w,
             total_scan_bp             = .total_scan_bp,
             total_candidate_positions = .total_candidate_positions,
             score_q     = .score_q,
             pwm_null_frac = .pwm_null_frac,
             offset_null = if (is.null(.off_null_med)) NULL else
               list(median_abs = .off_null_med, within10 = .off_null_w10,
                    obs_median_abs = .obs_med_abs, obs_within10 = .obs_w10,
                    p_median = .off_p_med, p_within10 = .off_p_w10),
             params      = list(id                = JASPAR_ID,
                                p                 = P_CUTOFF,
                                bg_scoring        = BG_MODEL,
                                pwm_type          = PWM_TYPE,
                                pwm_pseudocount   = PWM_PSEUDOCOUNT,
                                pwm_bg            = PWM_BG,
                                core_width        = CORE_WIDTH,
                                require_contained = REQUIRE_CONTAINED,
                                std_chr           = STD_CHR,
                                null_seed         = NULL_SEED,
                                n_pwm_null        = if (RUN_MOTIF_NULL) N_PWM_NULL else 0L,
                                n_offset_null     = if (RUN_OFFSET_NULL) N_OFFSET_NULL else 0L),
             versions    = list(
               GenomExploreR = as.character(utils::packageVersion("GenomExploreR")),
               motifmatchr   = as.character(utils::packageVersion("motifmatchr")),
               TFBSTools     = as.character(utils::packageVersion("TFBSTools")),
               JASPAR2020    = as.character(utils::packageVersion("JASPAR2020")))),
        OUT_RDS)

message("\nWrote ", OUT_BED, " (", length(core_out), " intervals) and ", OUT_DIAG)
message("Next: calculate YY1 O/E with the corrected all-SNV CTCF framework, ",
        "using the same 72 samples, background context counts, genome ",
        "opportunities and chromosome universe. Recompute the YY1 region ",
        "opportunities from the strand-agnostic union of these cores.")

methods_text <- sprintf(paste0(
  "YY1 control regions were obtained from the ENCODE YY1 ChIP-seq peak union ",
  "distributed with GenomExploreR version %s (region key: %s; GRCh38/hg38). ",
  "The package dataset was adopted directly without rebuilding the ENCODE union. ",
  "After chromosome filtering and exclusion of N-containing sequences, ",
  "%d source union regions were scanned on both strands using JASPAR2020 ",
  "YY1 matrix %s and motifmatchr/MOODS (p.cutoff = %g; background = %s; ",
  "PWM pseudocount = %g; uniform PWM reference background). ",
  "The highest-scoring qualifying hit per source union region was selected, ",
  "and a %d-bp window was centred on each selected motif. ",
  "This produced %d windows from %.2f%% of scanned regions. ",
  "Containment within the parent union region was %s; %d windows extended ",
  "past a parent boundary. All emitted windows lay within reference bounds. ",
  "Merging windows without regard to strand yielded %d intervals spanning %s bp. ",
  "These windows are motif-centred YY1 controls; no enhancer-promoter ",
  "interactions were established by this procedure. ",
  "Package citation details and the source coordinate fingerprint accompany ",
  "the analysis. These statements describe control construction, not O/E results."),
  PACKAGE_VERSION, SOURCE_REGION_KEY, length(peaks), JASPAR_ID, P_CUTOFF,
  BG_MODEL, PWM_PSEUDOCOUNT, CORE_WIDTH, length(core_gr),
  100 * mean(.n_hits > 0),
  if (REQUIRE_CONTAINED) "required" else "not required",
  sum(!.contained), length(.core_red),
  format(sum(as.numeric(width(.core_red))), scientific = FALSE, trim = TRUE))
writeLines(methods_text, OUT_METHODS)
writeLines(capture.output(sessionInfo()), file.path(OUTPUT_DIR, "sessionInfo.txt"))
message("Methods wording: ", OUT_METHODS)
