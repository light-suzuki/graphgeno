## make_figures.R — example: graphical genotypes of a (synthetic) F2 population
##
## Run from the repository root:  Rscript examples/f2_example/make_figures.R
## Output: examples/f2_example/figures/*.png (600 dpi) and *.pdf, plus *_values.tsv
##         (exactly what was drawn) and *_layout.tsv (text positions for the overlap check).
##
## Edit the settings block below; the drawing code lives in R/graphgeno.R.

source(file.path("R", "graphgeno.R"))
DATA <- file.path("examples", "f2_example", "data")
OUT <- file.path("examples", "f2_example", "figures")

## ------------------------------------------------------------------ settings
STYLE <- gg_style(width = 14, pt = 7, digits = 2)   # width (cm), text size (pt), Mb decimals; see gg_style()

CODES <- list(                              # genotype codes in the data -> legend label and colour
  A   = list(label = "Line-A",       fill = "#8DB4E2"),
  B   = list(label = "Line-B",       fill = "#FFD966"),
  H   = list(label = "Heterozygous", fill = "#FFFFFF"),
  "-" = list(label = "Missing",      fill = "#D9D9D9")
)

TRAITS <- list(                             # phenotype columns on the right
  list(column = "trait",  header = "Pod wall\nlayer", type = "mark", positive = "1", width = 1.35),
  list(column = "flower", header = "Flower\nposition", type = "text",
       labels = c(t = "Terminal", a = "Axillary"), width = 1.45)
)

MARKERS <- c(sprintf("M%02d", 1:12))        # columns to draw (sorted by position automatically)
GENE <- list(column = "GENE", label = "GeneX")   # boxed candidate-gene column
INTERVAL <- c("M07", "M09")                 # flanking markers of the candidate interval
PER_PAGE <- 40                              # rows per page for the whole population

## ------------------------------------------------------------------ data
mk <- gg_read(file.path(DATA, "markers.tsv"))
geno <- gg_read(file.path(DATA, "genotypes.tsv"))
par <- gg_read(file.path(DATA, "parents.tsv"))
chr <- gg_read(file.path(DATA, "chromosomes.tsv"))
chrom_len <- as.numeric(chr$length[chr$chrom == "Chr3"])
interval_bp <- as.numeric(mk$pos[match(INTERVAL, mk$id)])

draw <- function(d, name, columns = MARKERS, highlight = NULL, style = STYLE, traits = TRAITS, ...) {
  r <- graph_genotype(d, mk, columns, CODES, file.path(OUT, name), parents = par, traits = traits,
                      interval = interval_bp, highlight = highlight, chrom_label = "Chr3",
                      chrom_length = chrom_len, style = style, ...)
  cat(sprintf("%-24s %4.1f x %5.2f cm  overlaps: %d\n", name, r$size_cm[1], r$size_cm[2], nrow(r$overlaps)))
  invisible(r)
}

## 1) recombinants inside the marker span: plants whose two flanking markers differ
flank <- geno[, INTERVAL]
rec <- geno[flank[[1]] != flank[[2]] & flank[[1]] != "-" & flank[[2]] != "-", ]
draw(head(rec, 12), "recombinants")

## 2) the candidate gene with plants whose phenotype disagrees with the recessive model
expected <- ifelse(geno$GENE == "B", "0", "1")
odd <- geno[geno$trait != expected, ]
draw(odd, "gene_discordant", columns = c(MARKERS, "GENE"), highlight = GENE, bold = odd$sample)

## 3) the whole population, split into pages
pages <- gg_paginate(geno, PER_PAGE)
for (p in seq_along(pages))
  draw(pages[[p]], sprintf("all_F2_%dof%d", p, length(pages)), columns = c(MARKERS, "GENE"),
       highlight = GENE, style = modifyList(STYLE, list(pitch = 0.34)))

## 4) one genotype change between three called markers. Omit missing calls,
## unchanged triples and changes on both sides of the middle marker.
LOCUS <- list(markers = INTERVAL, label = "QtlX")
PRESENCE <- c("Present", "Absent")
split_blocks <- function(d) {
  called <- Reduce("&", lapply(d[c("M07", "M08", "M09")], function(x) x %in% c("A", "B", "H")))
  left <- d$M07 != d$M08
  right <- d$M08 != d$M09
  list(left = d[called & left & !right, ], right = d[called & !left & right, ])
}
groups <- split_blocks(geno)
blocks <- rbind(groups$left, groups$right)
block_panel <- draw(blocks, "locus_blocks", traits = TRAITS[1], locus = LOCUS, axis_label = "Demo v1\n(Mb)",
                    break_after = nrow(groups$left), mark_legend = PRESENCE, bold = c("F2-31", "F2-64"))

## 5) a synthetic variant at the GENE marker, with two phenotype columns.
with_variant <- rbind(rec, odd[!odd$sample %in% rec$sample, ])
variant_panel <- draw(with_variant, "locus_variant", columns = c(MARKERS, "GENE"), locus = LOCUS,
                      variant = list(column = "GENE", label = "Variant X"),
                      axis_label = "Demo v1\n(Mb)", mark_legend = PRESENCE, bold = odd$sample,
                      style = gg_style(width = 14, digits = 3, label_gap = 0.4))
