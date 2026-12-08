#!/usr/bin/env Rscript

# Figure 4. Mutation density within CTCF binding sites overlapping
# CDS, lncRNA, promoter and UTR annotations in 72 cSCC tumours.
#
# Mutation definition follows  :
#   - One input row is one mutation event in one tumour.
#   - Each event is represented by its 1-based POS.
#   - No variant-type filtering or deduplication is applied.
# If Figure 4 should describe SNVs only, supply the verified SNV-only input.

getwd()
setwd("/Users/athi2150/Documents/revision-human-genetics/figure4")

suppressPackageStartupMessages({
  library(GenomicRanges)
  library(readr)
  library(ggplot2)
})

# ----------------------------------------------------------------------
# 1. Inputs and settings
# ----------------------------------------------------------------------

ctcf_file <- "Trinucleotide_analysis_CTCFbs/motifs_with_loops_sorted_hg38_1806.bed"
mutation_file <- "mutation_positions_summary_72_samples.csv"

feature_files <- c(
  CDS      = "CDS_regions_hg38_Dragon.bed",
  LncRNA   = "LongNC_regions_hg38_Dragon.bed",
  Promoter = "promoters_regions_hg38_Dragon.bed",
  UTR3     = "3utr_regions_hg38_Dragon.bed",
  UTR5     = "5utr_regions_hg38_Dragon.bed"
)


patient_file <- "meta_from_iScience.csv"

output_dir <- "Figure4_CTCF_overlap_density"
expected_samples <- 72L
chunk_size <- 500000L
bootstrap_iterations <- 10000L

input_files <- c(ctcf_file, feature_files, mutation_file, patient_file)
missing_files <- input_files[!file.exists(input_files)]
if (length(missing_files)) {
  stop("Missing input file(s): ", paste(missing_files, collapse = ", "))
}

# ----------------------------------------------------------------------
# 2. Read BED coordinates
# ----------------------------------------------------------------------

# Standard BED: [start0, end0), with a zero-based start.
# GRanges:      [start1, end1], with a one-based start.
#
# Only the first three columns are needed here. In particular, the CTCF
# file has custom columns 4–6, which are not standard BED6 fields.

read_bed_ranges <- function(path) {
  bed <- read.table(
    path,
    header = FALSE,
    sep = "\t",
    quote = "",
    comment.char = "#",
    stringsAsFactors = FALSE,
    colClasses = "character"
  )
  
  if (ncol(bed) < 3L || nrow(bed) == 0L) {
    stop("Expected a non-empty BED file with at least three columns: ", path)
  }
  
  chrom <- bed[[1L]]
  if (anyNA(chrom) || any(!nzchar(chrom)) ||
      any(!grepl("^[0-9]+$", bed[[2L]])) ||
      any(!grepl("^[0-9]+$", bed[[3L]]))) {
    stop("Invalid chromosome or non-integer BED coordinates in: ", path)
  }
  
  start0 <- as.integer(bed[[2L]])
  end0 <- as.integer(bed[[3L]])
  
  if (anyNA(start0) || anyNA(end0) || any(end0 < start0)) {
    stop("Missing coordinates or end before start in: ", path)
  }
  
  keep <- end0 > start0
  if (any(!keep)) {
    message(basename(path), ": skipping ", sum(!keep),
            " zero-width BED intervals; retaining ", sum(keep), " intervals.")
  }
  
  GRanges(
    seqnames = chrom[keep],
    ranges = IRanges(start = start0[keep] + 1L, end = end0[keep])
  )
}

ctcf_input <- read_bed_ranges(ctcf_file)

if (length(ctcf_input) != 1806L || any(width(ctcf_input) != 20L)) {
  stop("Expected 1,806 CTCF anchor entries, each 20 bp. Check the BED file and coordinates.")
}

# Distinct motif coordinates are used for reporting motif counts.
# The union of motif bases is used for calculating genomic territory.
motifs <- unique(ctcf_input)
ctcf_union <- reduce(motifs, ignore.strand = TRUE)
ctcf_bp <- sum(width(ctcf_union))

if (ctcf_bp != 33740L) {
  stop("Expected 33,740 unique CTCF bp for this anchor BED; obtained ", ctcf_bp)
}

annotations <- lapply(feature_files, read_bed_ranges)

# Detect common chromosome naming mismatches before taking intersections.
ctcf_chrom <- unique(as.character(seqnames(motifs)))
for (name in names(annotations)) {
  annotation_chrom <- unique(as.character(seqnames(annotations[[name]])))
  if (!length(intersect(ctcf_chrom, annotation_chrom))) {
    stop("No common chromosome names between CTCF and ", name,
         ". Check chromosome naming and genome build.")
  }
}

features <- list(
  CDS_CTCFbs      = annotations$CDS,
  LncRNA_CTCFbs   = annotations$LncRNA,
  Promoter_CTCFbs = annotations$Promoter,
  UTR_CTCFbs      = c(annotations$UTR3, annotations$UTR5)
)
features <- lapply(features, reduce, ignore.strand = TRUE)

# ----------------------------------------------------------------------
# 3. Build the five Figure 4 categories
# ----------------------------------------------------------------------

# For annotated categories, include only bases shared by the motif and
# the annotation. Reduce within category so overlapping transcripts or
# duplicate anchors cannot inflate either the denominator or event count.
regions <- lapply(features, function(feature) {
  GenomicRanges::intersect(ctcf_union, feature, ignore.strand = TRUE)
})

# Preserve the original CTCFbs_Only definition: the entire motif must be
# free of all four annotation classes to enter this category.
all_features <- reduce(do.call(c, unname(features)), ignore.strand = TRUE)
only_motifs <- motifs[
  !overlapsAny(motifs, all_features, ignore.strand = TRUE)
]
regions$CTCFbs_Only <- reduce(only_motifs, ignore.strand = TRUE)

category_order <- c(
  "CDS_CTCFbs", "CTCFbs_Only", "LncRNA_CTCFbs",
  "Promoter_CTCFbs", "UTR_CTCFbs"
)
regions <- regions[category_order]

motif_counts <- vapply(features, function(feature) {
  sum(overlapsAny(motifs, feature, ignore.strand = TRUE))
}, integer(1))
motif_counts["CTCFbs_Only"] <- length(only_motifs)

region_summary <- data.frame(
  Region = category_order,
  Distinct_CTCF_motifs = unname(motif_counts[category_order]),
  Disjoint_intervals = unname(vapply(regions, length, integer(1))),
  Unique_bp = unname(vapply(regions, function(x) sum(width(x)), numeric(1))),
  stringsAsFactors = FALSE
)

# A category with zero bp has undefined density. A tumour with zero
# mutations in a category of positive width has density zero.
print(region_summary, row.names = FALSE)

# ----------------------------------------------------------------------
# 4. Count mutation events in chunks
# ----------------------------------------------------------------------

# Collect sample IDs from ALL input rows, before filtering to CTCF hits.
# Each mutation row can count once per category. An event legitimately
# contributes to two annotated categories if its base belongs to both.
samples_seen <- character()
mutation_chrom_seen <- character()
chunk_counts <- list()
n_input_rows <- 0
n_anchor_events <- 0

count_chunk <- function(x, pos) {
  if (nrow(problems(x)) > 0L) {
    stop("Mutation CSV parsing problem in chunk beginning at row ", pos)
  }
  if (anyNA(x$Sample) || any(!nzchar(x$Sample)) ||
      anyNA(x$CHROM) || any(!nzchar(x$CHROM)) ||
      anyNA(x$POS) || any(x$POS < 1L)) {
    stop("Missing sample, invalid chromosome or invalid POS near row ", pos)
  }
  
  samples_seen <<- union(samples_seen, unique(x$Sample))
  mutation_chrom_seen <<- union(mutation_chrom_seen, unique(x$CHROM))
  n_input_rows <<- n_input_rows + nrow(x)
  
  # Chromosomes without assayed motifs cannot contribute a hit.
  take <- x$CHROM %in% ctcf_chrom
  if (!any(take)) return(invisible(NULL))
  
  variants <- GRanges(
    seqnames = x$CHROM[take],
    ranges = IRanges(start = x$POS[take], width = 1L)
  )
  in_anchor <- overlapsAny(variants, ctcf_union, ignore.strand = TRUE)
  if (!any(in_anchor)) return(invisible(NULL))
  
  anchor_variants <- variants[in_anchor]
  anchor_samples <- x$Sample[take][in_anchor]
  n_anchor_events <<- n_anchor_events + length(anchor_variants)
  
  ids <- unique(anchor_samples)
  sample_index <- match(anchor_samples, ids)
  
  # Rows are samples; columns are categories. tabulate() retains zeros.
  counts <- matrix(
    0L, nrow = length(ids), ncol = length(regions),
    dimnames = list(ids, names(regions))
  )
  
  for (name in names(regions)) {
    hit <- overlapsAny(anchor_variants, regions[[name]], ignore.strand = TRUE)
    counts[, name] <- tabulate(sample_index[hit], nbins = length(ids))
  }
  
  chunk_counts[[length(chunk_counts) + 1L]] <<- counts
  invisible(NULL)
}

required_columns <- c("CHROM", "POS", "Sample")
csv_header <- names(read_csv(mutation_file, n_max = 0, show_col_types = FALSE))
if (!all(required_columns %in% csv_header)) {
  stop("Mutation CSV must contain CHROM, POS and Sample columns.")
}

read_csv_chunked(
  file = mutation_file,
  callback = SideEffectChunkCallback$new(count_chunk),
  chunk_size = chunk_size,
  col_types = cols_only(
    CHROM = col_character(),
    POS = col_integer(),
    Sample = col_character()
  ),
  progress = interactive()
)

sample_ids <- sort(samples_seen)
if (length(sample_ids) != expected_samples) {
  stop("Expected 72 samples in the full mutation CSV; found ", length(sample_ids))
}
if (!length(intersect(ctcf_chrom, mutation_chrom_seen))) {
  stop("Mutation CSV and CTCF BED have no chromosome names in common.")
}
if (n_anchor_events == 0) {
  stop("No mutation rows overlap any CTCF motif. Check build, coordinates and input.")
}

# Initialise all 72 x 5 cells, including samples without any CTCF hit.
count_matrix <- matrix(
  0L,
  nrow = length(sample_ids),
  ncol = length(category_order),
  dimnames = list(sample_ids, category_order)
)

for (counts in chunk_counts) {
  ids <- rownames(counts)
  count_matrix[ids, ] <- count_matrix[ids, , drop = FALSE] + counts
}

message("Mutation rows read: ", format(n_input_rows, big.mark = ","))
message("Rows overlapping the union of all CTCF motifs: ", n_anchor_events)
message("Tumours included in every category: ", length(sample_ids))

# ----------------------------------------------------------------------
# 5. Calculate tumour-level densities and the category summary
# ----------------------------------------------------------------------

# Matrix columns and the repeated category labels use the same order.
sample_density <- data.frame(
  SampleID = rep(sample_ids, times = length(category_order)),
  Region = rep(category_order, each = length(sample_ids)),
  Mutation_count = as.vector(count_matrix),
  Unique_bp = rep(region_summary$Unique_bp, each = length(sample_ids)),
  stringsAsFactors = FALSE
)

sample_density$Density_per_Mb <- with(
  sample_density,
  ifelse(Unique_bp > 0, Mutation_count * 1e6 / Unique_bp, NA_real_)
)

density_matrix <- sweep(
  count_matrix, 2,
  ifelse(region_summary$Unique_bp > 0, region_summary$Unique_bp, NA_real_),
  FUN = "/"
) * 1e6

region_summary$Tumours <- length(sample_ids)
region_summary$Tumours_with_mutation <- unname(colSums(count_matrix > 0L))
region_summary$Total_mutations <- unname(colSums(count_matrix))
region_summary$Median_density_per_Mb <- unname(apply(density_matrix, 2, median))
region_summary$Mean_density_per_Mb <- unname(colMeans(density_matrix))

stopifnot(
  nrow(sample_density) == 72L * 5L,
  !anyDuplicated(sample_density[c("SampleID", "Region")]),
  all(table(sample_density$Region) == 72L),
  all(region_summary$Total_mutations <= n_anchor_events)
)

# ----------------------------------------------------------------------
# 6. Optional 95% patient-bootstrap intervals for mean tumour density
# ----------------------------------------------------------------------

if (!is.null(patient_file)) {
  patient_map <- read_csv(
    patient_file,
    col_types = cols_only(sample_id = col_character(), PatientID = col_character()),
    show_col_types = FALSE
  )
  if (!all(c("sample_id", "PatientID") %in% names(patient_map))) {
    stop("Patient map must contain SampleID and PatientID.")
  }
  
  patient_map <- patient_map[patient_map$sample_id %in% sample_ids, ]
  if (anyDuplicated(patient_map$sample_id) ||
      !setequal(patient_map$sample_id, sample_ids) ||
      anyNA(patient_map$PatientID) || any(!nzchar(patient_map$PatientID))) {
    stop("Each of the 72 tumours must map to exactly one nonempty PatientID.")
  }
  
  patient_id <- patient_map$PatientID[match(sample_ids, patient_map$sample_id)]
  rows_by_patient <- unname(split(seq_along(sample_ids), patient_id))
  n_patients <- length(rows_by_patient)
  
  # Resample patients with replacement and retain every tumour from each
  # selected patient. The statistic is the mean across resampled tumours.
  set.seed(20261125)
  boot_means <- replicate(bootstrap_iterations, {
    draw <- sample.int(n_patients, size = n_patients, replace = TRUE)
    rows <- unlist(rows_by_patient[draw], use.names = FALSE)
    colMeans(density_matrix[rows, , drop = FALSE])
  })
  
  # Leave undefined-density categories as NA.
  ci <- matrix(NA_real_, nrow = length(category_order), ncol = 2L)
  for (j in which(region_summary$Unique_bp > 0)) {
    ci[j, ] <- quantile(boot_means[j, ], c(0.025, 0.975), names = FALSE)
  }
  
  region_summary$Mean_density_CI95_low <- ci[, 1L]
  region_summary$Mean_density_CI95_high <- ci[, 2L]
  message("Bootstrap completed using ", n_patients, " patients.")
} else {
  message("No patient map supplied. Mean-density confidence intervals omitted.")
}

# ----------------------------------------------------------------------
# 7. Plot and export
# ----------------------------------------------------------------------

# Axis labels give the exact event totals. A zero-bp category is labelled
# explicitly because its density is undefined and has no plotted points.
display_names <- c(
  CDS_CTCFbs      = "CDS",
  CTCFbs_Only     = "CTCFbs only",
  LncRNA_CTCFbs   = "lncRNA",
  Promoter_CTCFbs = "Promoter",
  UTR_CTCFbs      = "UTR"
)

axis_labels <- setNames(
  paste0(
    display_names[category_order],
    "\nMutations: ", region_summary$Total_mutations,
    ifelse(region_summary$Unique_bp == 0, "\n(0 bp)", "")
  ),
  category_order
)

sample_density$Region <- factor(sample_density$Region, levels = category_order)
plot_data <- sample_density[is.finite(sample_density$Density_per_Mb), ]

figure4 <- ggplot(plot_data, aes(x = Region, y = Density_per_Mb, fill = Region)) +
  geom_boxplot(width = 0.60, outlier.shape = NA, alpha = 0.65) +
  geom_point(
    position = position_jitter(width = 0.15, height = 0, seed = 42),
    size = 1.5, alpha = 0.48
  ) +
  scale_x_discrete(limits = category_order, labels = axis_labels, drop = FALSE) +
  scale_y_continuous(
    limits = c(0, NA),
    expand = expansion(mult = c(0.02, 0.07))
  ) +
  labs(x = NULL, y = "Mutation density (mutations/Mb per tumour)") +
  guides(fill = "none") +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(colour = "black"))

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

write_csv(sample_density, file.path(output_dir, "Figure4_per_tumour.csv"))
write_csv(region_summary, file.path(output_dir, "Figure4_region_summary.csv"))

ggsave(
  file.path(output_dir, "Figure4_CTCF_overlap_density.png"),
  plot = figure4, width = 7.2, height = 4.5, units = "in",
  dpi = 400, bg = "white"
)
ggsave(
  file.path(output_dir, "Figure4_CTCF_overlap_density.pdf"),
  plot = figure4, width = 7.2, height = 4.5, units = "in", bg = "white"
)

print(region_summary, row.names = FALSE)
message("Outputs written to: ", normalizePath(output_dir))

figure4