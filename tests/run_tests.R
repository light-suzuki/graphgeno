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

## bad input is refused
bad <- geno[1:3, ]; bad$M01[1] <- "X"
err <- tryCatch({ graph_genotype(bad, gg_read(file.path("examples", "f2_example", "data", "markers.tsv")), "M01",
                                 list(A = list(label = "A", fill = "red")), tempfile(), formats = "png"); "" },
                error = function(e) conditionMessage(e))
check(grepl("not in `codes`", err), "unknown genotype code is an error")

cat(if (fails == 0) "\nall tests passed\n" else sprintf("\n%d test(s) failed\n", fails))
quit(status = if (fails == 0) 0 else 1)
