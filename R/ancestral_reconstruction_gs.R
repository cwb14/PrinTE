#!/usr/bin/env Rscript

# ancestral_reconstruction_gs.R
## Ancestral genome size (add --label_nodes to print node numbers on the tree).
# Rscript R/ancestral_reconstruction_gs.R --suffix .fa --newick subset.nwk --out ancestral_genome_size --highlight Atha,Chis
#
## Ancestral LTR-RT size.
# Rscript R/ancestral_reconstruction_gs.R --suffix _ltr.ltrharvest.full_length.dedup.fa.rexdb-plant.cls.lib.fa --newick subset.nwk --abrev abrev.tsv --out ancestral_ltrrt_size --legend_title "Intact LTR-RT Size (Mb)"
#
## Peek at the PDF (rerun with --label_nodes) to find the nodes you are interested in. Say 20.
## Ancestral LTR-RT or genome size of node 20.
# cat ancestral_genome_size.ancestral_genome_sizes.tsv | awk '$1 == 20' | cut -f 6
#
# Flexible ancestral genome size reconstruction from FASTA files + Newick tree.
#
# Key behavior:
#   - Taxon IDs (prefix/abbreviations) are inferred directly from the Newick tip labels.
#   - FASTA files are looked for in the SAME directory as the --newick file,
#     with filenames constructed as:  <newick_dir>/<tip_label><suffix>
#
# Options:
#   --suffix        Filename suffix appended to each tip label to locate FASTA files (required)
#   --newick        Newick tree file (required)
#   --abrev         OPTIONAL TSV mapping abbreviations -> full names (2 columns)
#   --out           OPTIONAL output stem for files (default: "ancestral_genome_size")
#   --res           OPTIONAL contMap resolution (default: 200)
#   --label_nodes   OPTIONAL flag: add internal node numbers to the output PDF (default: off)
#   --node_cex      OPTIONAL: size of node-number labels (default: 0.65)
#   --node_adj      OPTIONAL: comma-separated adj for node labels (default: 1.2,-0.2)
#   --legend_title  OPTIONAL: title above the color bar (default: "Genome Size (Mb)")
#   --bar_unit      OPTIONAL: unit named in "Bar length = N <unit>" (default: "million years")
#   --highlight     OPTIONAL: TIP1,TIP2 (tip labels as plotted, after --abrev): mark their
#                   most recent common ancestor with a blue circle
#
# Notes:
# - Genome size is computed from a samtools faidx index (.fai): the sum of the
#   sequence-length column (col 2). If a "<fasta>.fai" already exists it is
#   reused; otherwise it is created once with `samtools faidx`. This is far
#   faster than scanning the FASTA in R. Requires `samtools` on PATH.
# - If --abrev is provided:
#     * FASTA reading uses the original tree tip labels (abbreviations) to locate files.
#     * Reconstruction/plotting uses full names (tree tips are relabeled after sizes are read).
# - Tip labels in the tree must be unique.

suppressPackageStartupMessages({
  library(ape)
  library(phytools)
  library(optparse)
})

# ----------------------------- CLI -----------------------------------------

option_list <- list(
  make_option(c("--suffix"), type = "character", default = NULL,
              help = "Suffix appended to each Newick tip label to form FASTA filename (required). Example: .genome.fa",
              metavar = "SUFFIX"),
  make_option(c("--newick"), type = "character", default = NULL,
              help = "Newick tree file path (required). Example: subset.nwk",
              metavar = "FILE"),
  make_option(c("--abrev"), type = "character", default = NULL,
              help = "Optional TSV mapping: abbreviation<TAB>full_name (2 columns).",
              metavar = "FILE"),
  make_option(c("--out"), type = "character", default = "ancestral_genome_size",
              help = "Output stem for files (default: ancestral_genome_size).",
              metavar = "STEM"),
  make_option(c("--res"), type = "integer", default = 200,
              help = "contMap resolution (default: 200).",
              metavar = "INT"),
  make_option(c("--label_nodes"), action = "store_true", default = FALSE,
              help = "If set, draw internal node numbers on the contMap PDF."),
  make_option(c("--node_cex"), type = "double", default = 0.65,
              help = "Size (cex) of node-number labels when --label_nodes is set (default: 0.65).",
              metavar = "FLOAT"),
  make_option(c("--node_adj"), type = "character", default = "1.2,-0.2",
              help = "Comma-separated adj for node labels (x,y). Default: 1.2,-0.2",
              metavar = "X,Y"),
  make_option(c("--legend_title"), type = "character", default = "Genome Size (Mb)",
              help = "Title above the color bar (default: 'Genome Size (Mb)').",
              metavar = "TEXT"),
  make_option(c("--bar_unit"), type = "character", default = "million years",
              help = "Unit in the 'Bar length = N <unit>' legend line (default: 'million years').",
              metavar = "TEXT"),
  make_option(c("--highlight"), type = "character", default = NULL,
              help = "TIP1,TIP2: circle the most recent common ancestor of these two tips (labels as plotted, after --abrev).",
              metavar = "TIP1,TIP2")
)

opt <- parse_args(OptionParser(option_list = option_list))

if (is.null(opt$suffix) || is.null(opt$newick)) {
  cat("\nERROR: --suffix and --newick are required.\n\n")
  cat("Example:\n")
  cat("  Rscript ancestral_reconstruction_gs.R --suffix .genome.fa --newick subset.nwk --abrev abrev.tsv\n\n")
  quit(status = 1)
}

if (!file.exists(opt$newick)) stop(paste("Newick file not found:", opt$newick))

# ------------------------- helpers -----------------------------------------

read_abbrev_tsv <- function(path) {
  x <- read.table(path, sep = "\t", header = FALSE, quote = "", comment.char = "",
                  stringsAsFactors = FALSE, fill = TRUE)
  if (ncol(x) < 2) stop("--abrev file must have at least 2 tab-separated columns: abrev<TAB>full_name")
  ab <- trimws(x[[1]])
  full <- trimws(x[[2]])
  if (any(ab == "" | full == "")) stop("--abrev has empty abbreviation or full-name entries.")
  stats::setNames(full, ab)
}

# Genome size in bp via samtools faidx: sum of the .fai sequence-length column.
# Reuses an existing "<fasta>.fai" if present; otherwise builds it once.
calc_genome_size_bp <- function(fasta_file) {
  if (!file.exists(fasta_file)) stop(paste("FASTA file not found:", fasta_file))

  fai_file <- paste0(fasta_file, ".fai")

  if (!file.exists(fai_file)) {
    out <- suppressWarnings(system2("samtools",
                                    args   = c("faidx", shQuote(fasta_file)),
                                    stdout = TRUE, stderr = TRUE))
    st <- attr(out, "status")
    if (!is.null(st) && st != 0) {
      stop(paste0("samtools faidx failed for ", fasta_file, ":\n",
                  paste(out, collapse = "\n")))
    }
    if (!file.exists(fai_file)) {
      stop(paste("samtools faidx did not produce expected index:", fai_file))
    }
  }

  fai <- read.table(fai_file, sep = "\t", header = FALSE, quote = "",
                    comment.char = "", stringsAsFactors = FALSE)
  if (ncol(fai) < 2) stop(paste("Malformed .fai (need >=2 columns):", fai_file))
  if (nrow(fai) == 0) stop(paste("Empty .fai index:", fai_file))

  # as.numeric (double) avoids 32-bit integer overflow on large genomes.
  sum(as.numeric(fai[[2]]))
}

# Get descendant tip names for a node
get_desc_tip_names <- function(tree, node) {
  all_desc <- phytools::getDescendants(tree, node)
  tip_idx <- all_desc[all_desc <= length(tree$tip.label)]
  tree$tip.label[tip_idx]
}

# Parse "x,y" into numeric length-2 vector
parse_adj <- function(adj_string) {
  parts <- strsplit(adj_string, ",", fixed = TRUE)[[1]]
  parts <- trimws(parts)
  if (length(parts) != 2) stop("--node_adj must be two comma-separated numbers, e.g. 1.2,-0.2")
  out <- suppressWarnings(as.numeric(parts))
  if (any(is.na(out))) stop("--node_adj must be numeric, e.g. 1.2,-0.2")
  out
}

# -------------------------- read tree --------------------------------------

tree <- read.tree(opt$newick)
cat("Read tree:", opt$newick, "\n")
cat("Tips:", length(tree$tip.label), " | Internal nodes:", tree$Nnode, "\n\n")

if (any(duplicated(tree$tip.label))) {
  dups <- unique(tree$tip.label[duplicated(tree$tip.label)])
  cat("ERROR: Duplicate tip labels detected:\n")
  print(dups)
  stop("Tip labels must be unique so genome sizes can be mapped unambiguously.")
}

cat("Tip labels in tree:\n")
print(tree$tip.label)
cat("\n")

# Keep original labels for file lookup (even if we later relabel to full names)
tip_labels_for_files <- tree$tip.label

# --------------------- compute genome sizes --------------------------------

cat("Computing genome sizes from FASTA files...\n")

# FASTA files are expected in the same directory as the Newick tree file.
fasta_dir <- dirname(opt$newick)
cat("Looking for FASTA files in: ", fasta_dir, "\n", sep = "")

# Fail fast if samtools is missing (used to build/read .fai indices).
if (Sys.which("samtools") == "") {
  stop(paste("samtools not found on PATH. samtools is required to index",
             "FASTA files (e.g. `mamba install -c bioconda samtools`)."))
}

genome_bp <- numeric(length(tip_labels_for_files))
names(genome_bp) <- tip_labels_for_files

for (p in tip_labels_for_files) {
  fasta_file <- file.path(fasta_dir, paste0(p, opt$suffix))
  reused <- file.exists(paste0(fasta_file, ".fai"))
  bp <- calc_genome_size_bp(fasta_file)
  genome_bp[p] <- bp
  cat("  ", p, " -> ", fasta_file,
      if (reused) " [reused .fai]" else " [built .fai]",
      " : ", bp, " bp\n", sep = "")
}
cat("\n")

# --------------------- optional abbreviation mapping -----------------------

if (!is.null(opt$abrev)) {
  if (!file.exists(opt$abrev)) stop(paste("Abbrev TSV not found:", opt$abrev))
  abbr_to_full <- read_abbrev_tsv(opt$abrev)

  tree_tips <- tree$tip.label

  if (!all(tree_tips %in% names(abbr_to_full))) {
    missing <- setdiff(tree_tips, names(abbr_to_full))
    cat("ERROR: Some tree tips are not present in the abbreviation column of --abrev:\n")
    print(missing)
    stop("abrev.tsv must include a mapping for every tip label in the Newick.")
  }

  cat("Relabeling tree tips using --abrev (abbrev -> full name).\n")

  tree$tip.label <- unname(abbr_to_full[tree$tip.label])
  names(genome_bp) <- unname(abbr_to_full[names(genome_bp)])

  cat("\nTip labels after relabeling:\n")
  print(tree$tip.label)
  cat("\n")

  if (any(duplicated(tree$tip.label))) {
    dups <- unique(tree$tip.label[duplicated(tree$tip.label)])
    cat("ERROR: Duplicate full names after relabeling:\n")
    print(dups)
    stop("Full names must be unique after mapping; otherwise tips collide.")
  }
}

# --------------------- check --highlight against the tip labels as plotted --

highlight_pair <- NULL
if (!is.null(opt$highlight)) {
  highlight_pair <- trimws(strsplit(opt$highlight, ",", fixed = TRUE)[[1]])
  if (length(highlight_pair) != 2) stop("--highlight must be two comma-separated tip labels, e.g. Atha,Chis")
  if (highlight_pair[1] == highlight_pair[2]) stop("--highlight needs two different tips, got the same tip twice: ", highlight_pair[1])
  not_found <- setdiff(highlight_pair, tree$tip.label)
  if (length(not_found) > 0) {
    stop(paste0("--highlight tip(s) not in the tree: ", paste(not_found, collapse = ", "),
                ". Tip labels as plotted: ", paste(tree$tip.label, collapse = ", ")))
  }
}

# --------------------- match genome sizes to (possibly relabeled) tree tips -

if (!all(tree$tip.label %in% names(genome_bp))) {
  missing <- setdiff(tree$tip.label, names(genome_bp))
  cat("ERROR: Some tip labels in the tree do not have genome sizes.\n")
  cat("Missing tips:\n")
  print(missing)
  cat("\nAvailable genome_bp names:\n")
  print(names(genome_bp))
  cat("\n")
  stop("Tip labels in the tree do not match genome-size names.")
}

genome_bp <- genome_bp[tree$tip.label]

cat("Genome sizes (bp) in tree order:\n")
print(genome_bp)
cat("\n")

# --------------------- reconstruct on log10 scale --------------------------

genome_log <- log10(genome_bp)
anc <- fastAnc(tree, genome_log, vars = TRUE, CI = TRUE)

cat("Ancestral states (log10):\n")
print(anc$ace)
cat("\nVariances:\n")
print(anc$var)
cat("\n95% CI (log10):\n")
print(anc$CI95)
cat("\n")

# --------------------- back-transform + representative tips ----------------

node_ids <- as.integer(names(anc$ace))

res <- data.frame(
  node                = node_ids,
  representative_tips = NA_character_,
  log10_est           = anc$ace,
  log10_CI_lower      = anc$CI95[, 1],
  log10_CI_upper      = anc$CI95[, 2],
  bp_est              = 10^anc$ace,
  bp_CI_lower         = 10^anc$CI95[, 1],
  bp_CI_upper         = 10^anc$CI95[, 2],
  row.names           = NULL
)

res <- res[order(res$node), ]

rep_tips <- character(nrow(res))
for (i in seq_len(nrow(res))) {
  n <- res$node[i]
  tips <- get_desc_tip_names(tree, n)

  if (length(tips) >= 2) {
    rep_tips[i] <- paste0("(", tips[1], ", ", tips[2], ")")
  } else if (length(tips) == 1) {
    rep_tips[i] <- paste0("(", tips[1], ")")
  } else {
    rep_tips[i] <- "(?)"
  }
}
res$representative_tips <- rep_tips

res <- res[, c("node", "representative_tips",
               "log10_est", "log10_CI_lower", "log10_CI_upper",
               "bp_est", "bp_CI_lower", "bp_CI_upper")]

cat("Back-transformed ancestral genome sizes (bp) with 95% CI:\n")
print(res)
cat("\n")

# Write TSV
tsv_file <- paste0(opt$out, ".ancestral_genome_sizes.tsv")
write.table(res, file = tsv_file, sep = "\t", quote = FALSE, row.names = FALSE)
cat("Table written to ", tsv_file, "\n\n", sep = "")

# --------------------- contMap on bp scale ---------------------------------

cat("Generating contMap for genome size (bp)...\n")
anc_bp <- 10^anc$ace

cont_obj <- contMap(
  tree,
  x          = genome_bp,
  anc.states = anc_bp,
  method     = "user",
  plot       = FALSE,
  res        = opt$res
)

pdf_file <- paste0(opt$out, ".contMap.pdf")
pdf(pdf_file, width = 7, height = 4)

# longest root-to-tip distance (tree "height") in branch-length units
tree_height <- max(phytools::nodeHeights(cont_obj$tree)[, 2])
# the bar's length: the tree height to the nearest whole number, or for a tree under 1
# tall to one significant digit (0.34 -> 0.3)
tree_height_legend <- if (tree_height >= 1) as.integer(round(tree_height)) else signif(tree_height, 1)

# Draw the tree only; the color bar legend is drawn below with sizes in Mb.
# BAR_DROP: how far below the phytools default position the bar sits.
# LAB_OFF / SUB_OFF: gap of the labels above / the length line below the bar.
BAR_DROP <- 0.30
LAB_OFF  <- 0.32
SUB_OFF  <- 0.32

n_tip <- length(cont_obj$tree$tip.label)
bar_x <- 0
bar_y <- 1 - 0.08 * (n_tip - 1) - BAR_DROP

# ylim: the paper's lower limit reserves the space phytools uses for its own
# legend. It is lowered further (to 0.6 below the bar) whenever that leaves no
# room for the line of text under the bar, which is the case for trees of fewer
# than about 24 tips.
plot(
  cont_obj,
  legend     = FALSE,
  fsize      = 0.8,
  outline    = FALSE,
  underscore = TRUE,
  ylim       = c(min(1 - 0.12 * (n_tip - 1), bar_y - 0.6), n_tip)
)

# Color bar legend: end values in whole Mb with thousands separators.
mb_fmt <- function(v) formatC(as.integer(round(v / 1e6)),
                              big.mark = ",", format = "d")
lo_lab <- mb_fmt(cont_obj$lims[1])
hi_lab <- mb_fmt(cont_obj$lims[2])

add.color.bar(
  leg      = tree_height_legend,
  cols     = cont_obj$cols,
  title    = "",
  subtitle = "",
  lims     = NULL,
  prompt   = FALSE,
  x        = bar_x,
  y        = bar_y,
  fsize    = 0.85,
  outline  = FALSE
)

text(x = bar_x + tree_height_legend / 2, y = bar_y, opt$legend_title,
     pos = 3, offset = LAB_OFF, cex = 0.85)
text(x = bar_x,                      y = bar_y, lo_lab,
     pos = 3, offset = LAB_OFF, cex = 0.85)
text(x = bar_x + tree_height_legend, y = bar_y, hi_lab,
     pos = 3, offset = LAB_OFF, cex = 0.85)
text(x = bar_x + tree_height_legend / 2, y = bar_y,
     paste0("Bar length = ", tree_height_legend, " ", opt$bar_unit),
     pos = 1, offset = SUB_OFF, cex = 0.85)

# ---- OPTIONAL: circle the common ancestor of two tips (checked above) ----
if (!is.null(highlight_pair)) {
  nodelabels(
    node = ape::getMRCA(cont_obj$tree, highlight_pair),
    pch  = 21,
    cex  = 1.3,
    bg   = "#4477AA",
    col  = "black",
    lwd  = 1.0
  )
}

# ---- OPTIONAL: node numbers on the plot ----
if (isTRUE(opt$label_nodes)) {
  adj_xy <- parse_adj(opt$node_adj)

  n_tips <- length(cont_obj$tree$tip.label)
  n_nodes <- cont_obj$tree$Nnode
  internal_nodes <- (n_tips + 1):(n_tips + n_nodes)

  # Draw internal node numbers
  nodelabels(
    text  = internal_nodes,
    node  = internal_nodes,
    frame = "none",
    cex   = opt$node_cex,
    adj   = adj_xy
  )

  # Also add a small note so you remember the scheme
  mtext("Internal node numbers shown", side = 1, line = 2, cex = 0.7)
}

dev.off()

cat("Contour map phylogeny written to ", pdf_file, "\n", sep = "")
cat("Done.\n")
