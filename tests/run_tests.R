## run_tests.R — base-R tests (no testthat). Run from the repository root:  Rscript tests/run_tests.R
source(file.path("R", "graphgeno.R"))
fails <- 0
check <- function(ok, what) {
  cat(if (isTRUE(ok)) "ok   " else "FAIL ", what, "\n", sep = "")
  if (!isTRUE(ok)) fails <<- fails + 1
}

## labels
check(identical(deparse(gg_row_label("F2-13")), deparse(quote(F[2] * "-13"))), "F2-13 -> subscript")
check(identical(deparse(gg_row_label("F₃-7")), deparse(quote(F[3] * "-7"))), "unicode subscript F₃-7")
check(identical(deparse(gg_row_label("Line-A")), deparse(quote("Line-A"))), "plain label untouched")
check(identical(deparse(gg_row_label("F2-5", bold = TRUE, suffix = "*")), deparse(quote(bold(F[2] * "-5*")))), "bold + suffix")

## label spreading keeps order, gap and bounds
x <- gg_spread(c(1, 1.1, 1.15, 5), 0.36, 0, 6)
check(all(diff(x) >= 0.36 - 1e-9) && min(x) >= 0 && max(x) <= 6, "gg_spread gap and bounds")

## overlap test: two rotated boxes
box <- function(cx, cy, w, h, a) {
  dx <- c(-w, w, w, -w) / 2; dy <- c(-h, -h, h, h) / 2; t <- a * pi / 180
  list(x = cx + dx * cos(t) - dy * sin(t), y = cy + dx * sin(t) + dy * cos(t))
}
mk_layout <- function(...) do.call(rbind, lapply(list(...), function(b)
  data.frame(kind = "text", label = "t", x1 = b$x[1], y1 = b$y[1], x2 = b$x[2], y2 = b$y[2],
             x3 = b$x[3], y3 = b$y[3], x4 = b$x[4], y4 = b$y[4])))
check(nrow(gg_overlaps(mk_layout(box(0, 0, 1, 0.1, 55), box(0.3, 0, 1, 0.1, 55)))) == 0,
      "parallel rotated labels side by side do not overlap")
check(nrow(gg_overlaps(mk_layout(box(0, 0, 1, 0.1, 0), box(0.2, 0.02, 1, 0.1, 0)))) == 1, "overlapping boxes found")

## the example builds, draws exactly the input and has no overlaps
if (!file.exists(file.path("examples", "f2_example", "data", "genotypes.tsv"))) source(file.path("tools", "simulate_f2.R"))
res <- new.env()
withCallingHandlers(sys.source(file.path("examples", "f2_example", "make_figures.R"), envir = res),
                    warning = function(w) { check(FALSE, conditionMessage(w)); invokeRestart("muffleWarning") })
figs <- list.files(file.path("examples", "f2_example", "figures"), "\\.png$")
check(length(figs) >= 4, sprintf("example wrote %d PNG figures", length(figs)))
check(all(file.exists(file.path("examples", "f2_example", "figures", sub("png$", "pdf", figs)))), "a PDF for every PNG")
geno <- gg_read(file.path("examples", "f2_example", "data", "genotypes.tsv"))
drawn <- do.call(rbind, lapply(list.files(file.path("examples", "f2_example", "figures"), "^all_F2_.*_values\\.tsv$", full.names = TRUE),
                               function(f) gg_read(f)))
drawn <- drawn[!drawn$sample %in% c("Line-A", "Line-B"), ]
cols <- c(sprintf("M%02d", 1:12), "GENE", "trait", "flower")
check(nrow(drawn) == nrow(geno) && all(as.matrix(drawn[, cols]) == as.matrix(geno[match(drawn$sample, geno$sample), cols])),
      "all_F2 pages draw every plant with the input values")

## Framed markers and the variant keep physical and equally spaced positions separate.
b <- res$block_panel
v <- res$variant_panel
check(identical(b$values$sample, c(res$par$sample, res$blocks$sample)) &&
      identical(v$values$sample, c(res$par$sample, res$with_variant$sample)) &&
      !anyDuplicated(v$values$sample), "row breaks and variant panels keep one row per plant")
left <- b$values[3:5, ]
right <- b$values[6:16, ]
check(nrow(b$values) == 16 && identical(left$sample, c("F2-31", "F2-81", "F2-90")) &&
      all(left$M07 != left$M08 & left$M08 == left$M09) &&
      all(right$M07 == right$M08 & right$M08 != right$M09) &&
      all(as.matrix(b$values[3:16, res$MARKERS]) ==
          as.matrix(geno[match(b$values$sample[3:16], geno$sample), res$MARKERS])),
      "three plants change on the left of M08 and eleven on the right, with unchanged calls")
challenge <- data.frame(sample = 1:8, M07 = c("A", "A", "A", "A", "A", "A", "-", "A"),
                        M08 = c("B", "A", "-", NA, "H", "A", "B", "A"),
                        M09 = c("B", "B", "B", "B", "B", "A", "B", "-"))
parts <- res$split_blocks(challenge)
check(identical(parts$left$sample, 1L) && identical(parts$right$sample, 2L),
      "missing calls, unchanged triples and changes on both sides are excluded")
check(all(c("Present", "Absent", "Demo v1 (Mb)") %in% b$layout$label) &&
      !"flower" %in% names(b$values) && all(c("flower", "trait") %in% names(v$values)),
      "the two examples have one and two phenotype columns respectively")
for (name in c("locus_blocks", "locus_variant")) {
  panel <- if (name == "locus_blocks") b else v
  m <- panel$markers
  check(identical(m$id[m$locus_edge], c("M07", "M09")) &&
        all(abs(head(m$right_cm, -1) - (head(m$centre_cm, -1) + tail(m$centre_cm, -1)) / 2) < 1e-9) &&
        all(abs(m$left_cm + m$right_cm - 2 * m$centre_cm) < 1e-9),
        paste(name, "frame and marker centres agree with colour boundaries"))
  audit <- read.delim(file.path(res$OUT, paste0(name, "_markers.tsv")))
  check(isTRUE(all.equal(m, audit)) &&
        identical(gg_read(file.path(res$OUT, paste0(name, "_values.tsv"))), panel$values),
        paste(name, "marker and plant receipts match the plot"))
}
diamonds <- head(v$layout[v$layout$kind == "symbol", ], 3)
xcm <- (diamonds$x1 + diamonds$x2) * 2.54 / 2
site <- v$markers[v$markers$variant, ]
pixel_cm <- 2.54 / res$STYLE$res  # raster devices round the page dimensions to whole pixels
check(identical(site$id, "GENE") && site$bp == 71250000 &&
      abs(xcm[1] - site$axis_cm) < pixel_cm && abs(xcm[2] - site$centre_cm) < pixel_cm &&
      diamonds$y1[1] == diamonds$y1[3] && all(c("71.250", "Variant X") %in% v$layout$label),
      "diamonds mark the physical position, plotted column and axis-level legend")

## Synthetic stress case. Eight of 15 markers are 10 to 50 kb apart.
dense_mk <- data.frame(id = sprintf("D%02d", 1:15), chrom = "Chr4",
                       pos = 1000 * c(69600, 70000, 70500, 71000, 71050, 71090, 71120,
                                      71140, 71150, 71175, 71210, 71600, 72000, 72500, 73000))
dense_calls <- data.frame(sample = paste0("F2-", 1:5), trait = c(1, 0, 1, 0, 1),
                          flower = c("t", "a", "t", "t", "a"))
for (i in seq_len(15))
  dense_calls[[dense_mk$id[i]]] <- c("A", "B", "H")[1 + ((i + 1:5) %/% (2:6)) %% 3]
dense <- graph_genotype(dense_calls, dense_mk[15:1, ], rev(dense_mk$id), res$CODES,
                        file.path(tempdir(), "dense"), parents = res$par, traits = res$TRAITS,
                        locus = list(markers = c("D05", "D11"), label = "QtlY"),
                        variant = list(column = "D09", label = "Variant Y"),
                        chrom_label = "Chr4", chrom_length = 180e6, axis_label = "Demo v1\n(Mb)",
                        mark_legend = c("Present", "Absent"))
dm <- dense$markers
expected_axis <- min(dm$centre_cm) + (dense_mk$pos - min(dense_mk$pos)) /
                 diff(range(dense_mk$pos)) * diff(range(dm$centre_cm))
check(!nrow(dense$overlaps) && all(diff(dm$label_cm) >= gg_style()$label_gap - 1e-8) &&
      all(sprintf("%.3f", dm$bp / 1e6) %in% dense$layout$label),
      "the 15 angled labels are distinct at three decimals even in a dense cluster")
check(identical(dm$id, dense_mk$id) && identical(dm$chrom, dense_mk$chrom) &&
      identical(dm$bp, dense_mk$pos) && all(abs(dm$axis_cm - expected_axis) < 1e-9) &&
      all(abs(diff(dm$centre_cm) - diff(dm$centre_cm)[1]) < 1e-9) &&
      all(as.matrix(dense$values[-(1:2), dm$id]) == as.matrix(dense_calls[dm$id])),
      "spreading the labels changes neither the physical scale nor the marker calls")

## bad input is refused
bad <- geno[1:3, ]; bad$M01[1] <- "X"
err <- tryCatch({ graph_genotype(bad, gg_read(file.path("examples", "f2_example", "data", "markers.tsv")), "M01",
                                 list(A = list(label = "A", fill = "red")), tempfile(), formats = "png"); "" },
                error = function(e) conditionMessage(e))
check(grepl("not in `codes`", err), "unknown genotype code is an error")

## Numeric codes and factors must select by name even when their levels are reversed.
mk <- data.frame(id = c("a", "parent"), pos = factor(c("12000000", "2000000")))
tiny <- function(markers = mk, ...) {
  graph_genotype(data.frame(sample = 42, a = 0, parent = factor("1"), trait = 0),
                 markers, c("a", "parent"),
                 list("1" = list(label = "one", fill = "red"), "0" = list(label = "zero", fill = "blue")),
                 tempfile(), formats = "pdf", parents = data.frame(sample = factor("P"), code = factor("0")),
                 traits = list(list(column = "trait", type = "text", header = "Trait", labels = c("0" = "absent"))),
                 ...)
}
small <- tiny()
check(identical(names(small$values), c("sample", "parent", "a", "trait")) &&
      identical(small$values$parent, c("0", "1")) && identical(small$values$a, c("0", "0")),
      "numeric and factor codes use names and preserve the marker named parent")
check(all(c("2.000", "12.000", "absent") %in% small$layout$label), "factor coordinates and numeric trait labels")
check(inherits(try(tiny(rbind(mk, mk[1, ])), silent = TRUE), "try-error"), "duplicate marker position rejected")
check(inherits(try(tiny(transform(mk, pos = c(NA, 1))), silent = TRUE), "try-error"), "missing marker position rejected")
pair <- list(markers = c("a", "parent"), label = "QtlX")
frame <- tiny(locus = pair, bold_parents = FALSE)
check(identical(frame$markers$id, c("parent", "a")) && all(frame$markers$locus_edge) &&
      !any(grepl("bold", frame$layout$label)), "frame follows position order and parents can use normal weight")
invalid <- function(...) inherits(try(tiny(...), silent = TRUE), "try-error")
check(invalid(markers = transform(mk, chrom = c("1", "2"))),
      "the default physical axis rejects markers on different chromosomes")
check(invalid(locus = pair, interval = c(1, 2)) && invalid(locus = list(markers = c("a", "a"), label = "X")) &&
      invalid(locus = list(markers = c("absent", "a"), label = "X")) &&
      invalid(locus = pair, markers = transform(mk, chrom = c("1", "2"))),
      "inconsistent, identical, absent and cross-chromosome frame endpoints rejected")
check(invalid(variant = list(column = "absent", label = "V")) && invalid(mark_legend = c("yes", "no")),
      "a variant needs a displayed column and a mark legend needs a mark trait")
check(invalid(break_after = 1) && invalid(break_after = 0) && invalid(break_after = "P") &&
      invalid(break_after = 0.5), "row breaks exclude parents, invalid indices and the final plant")
split_panel <- function(after) {
  graph_genotype(data.frame(sample = letters[1:4], a = c("A", "B", "B", "A")), mk, "a",
                 list(A = list(label = "one", fill = "red"), B = list(label = "two", fill = "blue")),
                 tempfile(), formats = "pdf", parents = data.frame(sample = "P", code = "A"),
                 break_after = after, receipt = FALSE)
}
by_id <- split_panel(c("c", "a"))
by_row <- split_panel(c(1, 3))
check(identical(by_id$layout, by_row$layout) &&
      abs(by_id$size_cm["height"] - split_panel(NULL)$size_cm["height"] -
          2 * gg_style()$pitch * gg_style()$block_gap) < 1e-9,
      "multiple breaks by plant name and row number give identical spacing")
before <- dev.cur()
check(inherits(try(tiny(highlight = list(column = "absent")), silent = TRUE), "try-error") &&
      identical(before, dev.cur()), "drawing failure closes the figure device")

## Receipt files must preserve field boundaries, including quoted text.
receipt_file <- tempfile()
quoted <- data.frame(sample = c("F2-1", "F2-2"), a = c("A", "B"), parent = c("B", "A"),
                     trait = c("Top\nSide", 'A\t"B"'))
receipt <- graph_genotype(quoted, mk, c("a", "parent"),
                          list(A = list(label = "one", fill = "red"), B = list(label = "two", fill = "blue")),
                          receipt_file, formats = "pdf", style = gg_style(pitch = 0.7),
                          traits = list(list(column = "trait", type = "text", header = 'A "trait"', width = 3)))
check(identical(gg_read(paste0(receipt_file, "_values.tsv")), receipt$values),
      "values TSV preserves embedded newlines, tabs and double quotes")
check(identical(gg_read(paste0(receipt_file, "_layout.tsv"))$label, receipt$layout$label),
      "layout TSV preserves quoted labels")

cat(if (fails == 0) "\nall tests passed\n" else sprintf("\n%d test(s) failed\n", fails))
quit(status = if (fails == 0) 0 else 1)
