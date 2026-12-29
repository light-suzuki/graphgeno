## graphgeno.R — graphical genotype figures in base R (no extra packages)
##
## Draws the classic map-based-cloning figure:
##   chromosome overview with the zoomed range  ->  physical-position axis (Mb)
##   -> leader lines to evenly spaced marker columns -> one bar per plant
##   (parents first) -> phenotype columns on the right -> legend.
##
## Usage:  source("R/graphgeno.R"); graph_genotype(...)   (see examples/)
## All lengths are in cm on the printed page; the origin is the top-left corner
## and y grows downwards.

## ------------------------------------------------------------------ style
gg_style <- function(...) {
  s <- list(
    font = if (.Platform$OS.type == "windows") "Arial" else "sans",
    pt = 7,                    # base text size in points on paper
    ink = "#222222",
    grey = "#8C8C8C",          # zoom and leader lines
    red = "#D7191C",           # zoomed range, candidate interval, positive phenotype
    edge = "#4A6180",          # border of genotype cells
    lwd = 0.8,                 # thin lines (R lwd 1 = 0.75 pt)
    width = 14,                # figure width (cm)
    label_width = 1.55,        # room for row labels left of the bars (cm)
    trait_width = 1.4,         # default width of one phenotype column (cm)
    pitch = 0.36,              # row spacing (cm)
    bar = 0.62,                # bar height as a fraction of pitch
    parent_gap = 0.45,         # extra gap after the parent rows, as a fraction of pitch
    block_gap = 0.75,          # extra gap at each requested row break, in pitches
    guide = "#8493A3",         # marker centres in a locus figure
    label_angle = 55,          # rotation of the Mb labels
    label_gap = 0.36,          # minimum horizontal spacing of Mb labels (cm)
    digits = 3,                # decimals of the Mb labels
    res = 600                  # PNG resolution (dpi)
  )
  mod <- list(...)
  s[names(mod)] <- mod
  s
}

## ------------------------------------------------------------------ input helpers
gg_read <- function(path) {
  read.delim(path, colClasses = "character", fileEncoding = "UTF-8-BOM", check.names = FALSE,
             na.strings = c("", "NA"))
}

## split a data.frame of plants into pages of at most n rows
gg_paginate <- function(d, n) {
  if (nrow(d) == 0) return(list(d))
  split(d, ceiling(seq_len(nrow(d)) / n))
}

## generation labels: "F2-13" or "F₂-13" -> F[2]*"-13" (subscript), optional bold and suffix
gg_row_label <- function(s, bold = FALSE, suffix = "") {
  sub_digits <- c("₀" = "0", "₁" = "1", "₂" = "2", "₃" = "3", "₄" = "4",
                  "₅" = "5", "₆" = "6", "₇" = "7", "₈" = "8", "₉" = "9")
  z <- s
  for (k in names(sub_digits)) z <- gsub(k, sub_digits[[k]], z, fixed = TRUE)
  m <- regmatches(z, regexec("^F([0-9]+)(.*)$", z))[[1]]
  e <- if (length(m) == 3 && (grepl("^F[₀-₉]", s) || grepl("^F[0-9]+[-_ ]", z))) {
    g <- as.numeric(m[2]); rest <- paste0(m[3], suffix)   # numeric: the subscript stays regular inside bold()
    bquote(F[.(g)] * .(rest))
  } else {
    bquote(.(paste0(s, suffix)))
  }
  if (bold) bquote(bold(.(e))) else e
}

## spread label positions so neighbours are at least `gap` apart, inside [left, right]
gg_spread <- function(xs, gap, left, right) {
  lx <- xs
  for (it in 1:500) {
    moved <- FALSE
    if (length(lx) > 1) for (j in 2:length(lx)) if (lx[j] - lx[j - 1] < gap - 1e-9) {
      d <- (gap - (lx[j] - lx[j - 1])) / 2
      lx[j - 1] <- lx[j - 1] - d; lx[j] <- lx[j] + d; moved <- TRUE
    }
    if (lx[1] < left) { lx <- lx + left - lx[1]; moved <- TRUE }
    if (lx[length(lx)] > right) { lx <- lx - (lx[length(lx)] - right); moved <- TRUE }
    if (!moved) break
  }
  lx
}

## ------------------------------------------------------------------ main
## genotypes : data.frame, one row per plant: `sample`, one column per marker, phenotype columns
## markers   : data.frame with `id`, `pos` (bp); `chrom` optional
## columns   : marker ids to draw (sorted by position automatically)
## codes     : named list, genotype code -> list(label = , fill = ); order = legend order
## parents   : data.frame with `sample`, `code` (genotype code filled in every column) and
##             phenotype columns; drawn first. NULL for none.
## traits    : list of phenotype columns, each
##               list(column = , header = , type = "mark", positive = c(...))   circle / cross
##               list(column = , header = , type = "text", labels = c(value = "Label", ...))
##             optional `width` (cm)
## interval  : c(start, end) in bp, drawn in red on the Mb axis
## highlight : list(column = , label = , italic = TRUE): boxed column, e.g. the candidate gene
## chrom_label, chrom_length : name and length (bp) of the chromosome in the overview
## bold      : samples whose labels are bold; suffix: named list sample -> suffix (e.g. " ‡")
## dagger    : marker ids whose Mb label gets a dagger
## file      : output path without extension; writes .png and .pdf
## receipt   : TRUE writes <file>_values.tsv (what was drawn) and <file>_layout.tsv
## locus     : list(markers = c("left", "right"), label = "QtlX") frames two marker centres
## variant   : list(column = "marker", label = "Variant", colour = "#763CAB")
## break_after: sample names or row numbers in genotypes (excluding the parents)
## mark_legend: labels for the red circle and black cross, in that order
graph_genotype <- function(genotypes, markers, columns, codes, file,
                           parents = NULL, traits = list(), interval = NULL, highlight = NULL,
                           chrom_label = "", chrom_length = NULL, bold = character(),
                           suffix = list(), dagger = character(), style = gg_style(),
                           receipt = TRUE, formats = c("png", "pdf"),
                           locus = NULL, variant = NULL, break_after = NULL,
                           axis_label = "Mb", mark_legend = NULL, bold_parents = TRUE) {
  S <- style
  stopifnot(is.data.frame(genotypes), "sample" %in% names(genotypes))
  if (!is.null(parents)) stopifnot(is.data.frame(parents), all(c("sample", "code") %in% names(parents)))
  columns <- as.character(columns)
  if (!length(columns)) stop("no marker columns")
  if (anyNA(columns) || any(!nzchar(columns)) || anyDuplicated(columns) ||
      anyDuplicated(markers$id[markers$id %in% columns]) ||
      anyDuplicated(names(genotypes)[names(genotypes) %in% columns]))
    stop("selected marker ids must be nonempty and unique")
  positions <- if (is.factor(markers$pos)) as.character(markers$pos) else markers$pos
  pos_all <- setNames(as.numeric(positions), markers$id)
  miss <- setdiff(columns, names(pos_all))
  if (length(miss)) stop("markers without a position: ", paste(miss, collapse = ", "))
  miss <- setdiff(columns, names(genotypes))
  if (length(miss)) stop("marker columns missing from genotypes: ", paste(miss, collapse = ", "))
  cols <- columns[order(pos_all[columns])]
  pos <- pos_all[cols]
  if (any(!is.finite(pos) | pos < 0)) stop("invalid marker position")
  guides <- !is.null(locus) || !is.null(variant)
  if ("chrom" %in% names(markers)) {
    chromosomes <- as.character(markers$chrom[match(cols, markers$id)])
    if (length(unique(chromosomes[!is.na(chromosomes) & nzchar(chromosomes)])) > 1)
      stop("select markers from one chromosome per physical axis")
  }
  edges <- integer()
  var_j <- integer()
  valid_label <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
  if (!valid_label(axis_label)) stop("axis_label must be a nonempty string")
  if (!is.null(locus)) {
    if (!is.null(highlight)) stop("choose a locus frame or a single highlight column")
    edges <- sort(match(locus$markers, cols), na.last = TRUE)
    if (length(edges) != 2 || anyNA(edges) || pos[edges[1]] == pos[edges[2]] ||
        !valid_label(locus$label))
      stop("locus requires a label and two displayed markers at distinct positions")
    if (!is.null(interval) && !identical(sort(as.numeric(interval)), as.numeric(pos[edges])))
      stop("interval must match the locus markers")
    interval <- pos[edges]
  }
  if (!is.null(variant)) {
    var_j <- match(variant$column, cols)
    if (length(var_j) != 1 || is.na(var_j) || !valid_label(variant$label))
      stop("variant requires a displayed marker column and a label")
    if (is.null(variant$colour)) variant$colour <- "#763CAB"
  }
  if (!is.null(mark_legend) &&
      (!is.character(mark_legend) || length(mark_legend) != 2 || !all(vapply(mark_legend, valid_label, logical(1))) ||
       !any(vapply(traits, function(t) identical(t$type, "mark"), logical(1)))))
    stop("mark_legend requires a mark trait and two labels (circle, cross)")

  ## rows: parents first
  tcols <- vapply(traits, function(t) t$column, "")
  ## Codes, sample ids and phenotype keys are names, even when read as numbers or factors.
  take <- function(d, i, col) if (col %in% names(d)) as.character(d[[col]][i]) else NA_character_
  rows <- list()
  if (!is.null(parents)) for (i in seq_len(nrow(parents))) {
    r <- c(list(sample = take(parents, i, "sample")),
           setNames(as.list(rep(take(parents, i, "code"), length(cols))), cols),
           setNames(lapply(tcols, function(cc) take(parents, i, cc)), tcols))
    rows[[length(rows) + 1]] <- r
  }
  for (i in seq_len(nrow(genotypes))) {
    r <- c(list(sample = take(genotypes, i, "sample")),
           setNames(lapply(cols, function(cc) take(genotypes, i, cc)), cols),
           setNames(lapply(tcols, function(cc) take(genotypes, i, cc)), tcols))
    rows[[length(rows) + 1]] <- r
  }
  if (!length(rows)) stop("no samples to draw")
  R <- do.call(rbind, lapply(rows, function(r) as.data.frame(r, check.names = FALSE, stringsAsFactors = FALSE)))
  if (anyNA(R$sample) || any(!nzchar(R$sample))) stop("missing sample id")
  bad <- setdiff(unique(na.omit(unlist(R[cols]))), names(codes))
  if (length(bad)) stop("genotype codes not in `codes`: ", paste(bad, collapse = ", "))
  npar <- if (is.null(parents)) 0L else nrow(parents)
  n <- nrow(R); k <- length(cols)
  cuts <- integer()
  if (length(break_after)) {
    ids <- as.character(genotypes$sample)
    if (is.character(break_after)) {
      if (anyDuplicated(ids)) stop("break_after by name requires unique sample ids")
      cuts <- match(break_after, ids)
    } else if (is.numeric(break_after)) cuts <- break_after
    if (!length(cuts) || any(!is.finite(cuts)) || any(cuts != floor(cuts)) ||
        any(cuts < 1 | cuts >= length(ids)) || anyDuplicated(cuts))
      stop("break_after must identify distinct rows before the final plant")
    cuts <- sort(npar + cuts)
  }

  ## horizontal layout (cm)
  W <- S$width
  tw <- vapply(traits, function(t) if (is.null(t$width)) S$trait_width else t$width, 0)
  x0 <- S$label_width
  x1 <- W - sum(tw) - (if (length(tw)) 0.2 else 0.1)
  if (!is.null(variant)) x1 <- min(x1, W - 0.6 - nchar(variant$label, type = "width") * S$pt * 0.022)
  if (x1 <= x0 || (guides && (k - 1) * S$label_gap > x1 - x0 + 0.15))
    stop("increase the figure width or select fewer marker columns")
  cw <- (x1 - x0) / k
  col_x <- x0 + (seq_len(k) - 0.5) * cw
  ph_x <- x1 + 0.1 + cumsum(tw) - tw / 2
  lo <- min(pos); hi <- max(pos)
  tick_x <- if (k == 1) col_x else col_x[1] + (pos - lo) / max(hi - lo, 1) * (col_x[k] - col_x[1])
  lab_x <- gg_spread(tick_x, S$label_gap, x0 - 0.25, x1 - 0.1)

  ## vertical layout (cm, downwards)
  pitch <- S$pitch
  y_chr <- 0.62; y_zoom <- 1.02; y_axis <- 2.55; y_hdr <- 3.25
  y0 <- y_hdr + 0.28 + pitch / 2
  ys <- y0 + (seq_len(n) - 1) * pitch + ifelse(seq_len(n) > npar & npar > 0, pitch * S$parent_gap, 0)
  if (length(cuts)) ys <- ys + findInterval(seq_len(n) - 1, cuts) * pitch * S$block_gap
  y_last <- ys[n] + pitch / 2
  y_leg <- y_last + (if (!is.null(highlight) || !is.null(locus)) 0.62 else 0.32) + 0.12
  H <- y_leg + 0.28

  ## recording of text boxes (device inches) for the overlap check
  LOG <- new.env(); LOG$on <- FALSE; LOG$rows <- list()
  to_in <- function(x, y) c(grconvertX(x, "user", "inches"), grconvertY(y, "user", "inches"))
  rec <- function(kind, label, xs, ys_) if (LOG$on)   # four corners, in drawing order
    LOG$rows[[length(LOG$rows) + 1]] <- data.frame(kind = kind, label = label,
      x1 = xs[1], y1 = ys_[1], x2 = xs[2], y2 = ys_[2], x3 = xs[3], y3 = ys_[3], x4 = xs[4], y4 = ys_[4])
  lab_str <- function(l) gsub("[\t\n]", " ", if (is.language(l) || is.expression(l)) paste(deparse(l), collapse = "") else as.character(l))
  tx <- function(x, y, lab, adj = c(0.5, 0.5), srt = 0, cex = 1, font = 1, col = S$ink) {
    text(x, y, lab, adj = adj, srt = srt, cex = cex, font = font, col = col, family = S$font)
    if (LOG$on) {
      w <- strwidth(lab, "inches", cex = cex, font = font, family = S$font)
      h <- strheight(lab, "inches", cex = cex, font = font, family = S$font)
      d <- 0.25 * h
      lx <- c(-adj[1] * w, (1 - adj[1]) * w); ly <- c(-adj[2] * h - d, (1 - adj[2]) * h)
      cx <- c(lx[1], lx[2], lx[2], lx[1]); cy <- c(ly[1], ly[1], ly[2], ly[2])
      a <- srt * pi / 180; p <- to_in(x, y)
      rec("text", lab_str(lab), p[1] + cx * cos(a) - cy * sin(a), p[2] + cx * sin(a) + cy * cos(a))
    }
  }
  sg <- function(x0_, y0_, x1_, y1_, col = S$grey, lwd = S$lwd) segments(x0_, y0_, x1_, y1_, col = col, lwd = lwd, lend = 1)
  pl <- function(x, y, ...) for (i in seq_len(length(x) - 1)) sg(x[i], y[i], x[i + 1], y[i + 1], ...)
  mark <- function(x, y, pch, col, cex, lwd = 1) {
    points(x, y, pch = pch, col = col, cex = cex, lwd = lwd)
    if (LOG$on) { p <- to_in(x, y); r <- 0.035 * cex; rec("symbol", "", p[1] + c(-r, r, r, -r), p[2] + c(-r, -r, r, r)) }
  }

  draw <- function() {
    par(mar = c(0, 0, 0, 0), oma = c(0, 0, 0, 0), xpd = NA, family = S$font, ps = S$pt, lend = 1)
    plot.new(); plot.window(xlim = c(0, W), ylim = c(H, 0), xaxs = "i", yaxs = "i")

    ## 1) chromosome overview and the zoomed range
    if (!is.null(chrom_length)) {
      cx <- function(bp) x0 + bp / chrom_length * (x1 - x0)
      r <- 0.13; th <- seq(pi / 2, 3 * pi / 2, length.out = 30)
      polygon(c(x0 + r + r * cos(th), x1 - r - r * cos(rev(th))), c(y_chr - r * sin(th), y_chr - r * sin(rev(th))),
              col = "white", border = "#333333", lwd = S$lwd)
      rx0 <- cx(lo); rx1 <- max(cx(hi), cx(lo) + 0.08)
      rect(rx0, y_chr - 0.125, rx1, y_chr + 0.125, col = S$red, border = NA)
      if (nzchar(chrom_label)) tx(x0 - 0.12, y_chr, chrom_label, adj = c(1, 0.5), font = 2, cex = 8 / 7)
      sx <- min(max((rx0 + rx1) / 2, x0 + 0.6), x1 - 0.6)
      tx(sx, y_chr - 0.2, sprintf("%.1f Mb", (hi - lo) / 1e6), adj = c(0.5, 0))
      sg(c(rx0, rx1), y_chr + 0.13, c(x0, x1), y_zoom)
    }

    ## 2) physical axis, marker ticks, candidate interval, leader lines
    sg(x0, y_axis, x1, y_axis, col = "black", lwd = 1.5)
    tx(x0 - 0.12, y_axis, axis_label, adj = c(1, 0.5))
    if (!is.null(interval)) {
      b <- sort(as.numeric(interval))
      bx <- if (k == 1) rep(tick_x, 2) else col_x[1] + (pmin(pmax(b, lo), hi) - lo) / max(hi - lo, 1) * (col_x[k] - col_x[1])
      segments(bx[1], y_axis, bx[2], y_axis, col = S$red, lwd = 4.3, lend = 1)
    }
    for (j in seq_len(k)) {
      t <- tick_x[j]; l <- lab_x[j]
      segments(t, y_axis - 0.08, t, y_axis + 0.08, col = "black", lwd = 1)
      pl(c(t, t, l, l), c(y_axis - 0.08, y_axis - 0.16, y_axis - 0.40, y_axis - 0.46))
      lab <- formatC(pos[j] / 1e6, format = "f", digits = S$digits)
      if (cols[j] %in% dagger) lab <- paste0(lab, "†")
      is_hl <- (!is.null(highlight) && cols[j] == highlight$column) || j %in% var_j
      tx(l - 0.03, y_axis - 0.5, lab, adj = c(0, 0.5), srt = S$label_angle, font = if (is_hl) 2 else 1)
      if (!j %in% c(edges, var_j))
        pl(c(t, t, col_x[j], col_x[j]), c(y_axis + 0.08, y_axis + 0.2, y_hdr - 0.16, y_hdr))
    }

    ## 3) genotype bars
    bh <- pitch * S$bar
    for (i in seq_len(n)) {
      for (j in seq_len(k)) {
        v <- R[i, cols[j]]
        fill <- if (is.na(v)) "white" else codes[[v]]$fill
        rect(x0 + (j - 1) * cw, ys[i] - bh / 2, x0 + j * cw, ys[i] + bh / 2,
             col = fill, border = if (guides) NA else S$edge, lwd = 0.55)
      }
      if (guides) rect(x0, ys[i] - bh / 2, x1, ys[i] + bh / 2, border = S$edge, lwd = 0.55)
    }
    if (guides) {
      ## The change in colour is half way between marker centres. Vertical
      ## lines and the two sides of the locus frame pass through the centres.
      centres <- col_x[!seq_along(col_x) %in% edges]
      if (length(centres)) sg(centres, y_hdr, centres, y_last, col = S$guide, lwd = 0.45)
    }
    if (!is.null(locus)) {
      for (j in edges)
        pl(c(tick_x[j], tick_x[j], col_x[j], col_x[j]),
           c(y_axis, y_axis + 0.2, y_hdr - 0.16, y_last), col = "black", lwd = 1.6)
      sg(col_x[edges[1]], ys[1] - pitch / 2, col_x[edges[2]], ys[1] - pitch / 2,
         col = "black", lwd = 1.6)
      sg(col_x[edges[1]], y_last, col_x[edges[2]], y_last, col = "black", lwd = 1.6)
      tx(mean(col_x[edges]), y_last + 0.1,
         as.expression(bquote(italic(.(locus$label)) ~ "locus")), adj = c(0.5, 1))
    }
    if (!is.null(variant)) {
      diamond <- function(x, y) mark(x, y, 18, variant$colour, cex = 1.45)
      pl(c(tick_x[var_j], tick_x[var_j], col_x[var_j], col_x[var_j]),
         c(y_axis, y_axis + 0.2, y_hdr - 0.16, y_hdr), col = variant$colour, lwd = 1.1)
      diamond(tick_x[var_j], y_axis)
      diamond(col_x[var_j], y_hdr)
      x_text <- W - 0.15 - strwidth(variant$label, "user", family = S$font)
      if (x_text - 0.32 < x1) stop("shorten the variant label or increase the right margin")
      diamond(x_text - 0.2, y_axis)
      tx(x_text, y_axis, variant$label, adj = c(0, 0.5))
    }
    if (!is.null(highlight)) {
      j <- match(highlight$column, cols)
      if (is.na(j)) stop("highlight column not among `columns`")
      top <- ys[1] - pitch / 2; bot <- y_last
      rect(x0 + (j - 1) * cw, top, x0 + j * cw, bot, border = "#222222", lwd = 1.6, col = NA)
      lab <- if (isFALSE(highlight$italic)) highlight$label else as.expression(bquote(italic(.(highlight$label))))
      tx(col_x[j], bot + 0.1, lab, adj = c(0.5, 1))
    }

    ## 4) phenotype columns
    for (h in seq_along(traits)) {
      t <- traits[[h]]
      tx(ph_x[h], ys[1] - pitch / 2 - 0.1, t$header, adj = c(0.5, 0))
      for (i in seq_len(n)) {
        v <- R[[t$column]][i]
        if (is.na(v)) next
        if (identical(t$type, "mark")) {
          if (v %in% t$positive) mark(ph_x[h], ys[i], 1, S$red, cex = 1.45) else mark(ph_x[h], ys[i], 4, S$ink, cex = 1.1)
        } else {
          tx(ph_x[h], ys[i], if (!is.null(t$labels) && v %in% names(t$labels)) t$labels[[v]] else v)
        }
      }
    }

    ## row labels (parents and listed samples in bold)
    for (i in seq_len(n)) {
      s <- R$sample[i]
      sfx <- if (!is.null(suffix[[s]])) suffix[[s]] else ""
      tx(x0 - 0.12, ys[i], as.expression(gg_row_label(s, bold = (bold_parents && i <= npar) || s %in% bold,
                                                    suffix = sfx)), adj = c(1, 0.5))
    }

    ## 5) legend (codes in the order given)
    items <- c(vapply(codes, function(z) z$label, ""), mark_legend)
    wd <- strwidth(items, "user", cex = 1, family = S$font)
    sw <- 0.42; sp <- 0.1; sep <- 0.5
    if (!is.null(mark_legend)) {
      sep <- min(sep, (W - 0.3 - sum(sw + sp + wd)) / (length(items) - 1))
      if (sep < 0.15) stop("increase the figure width or shorten the legend labels")
    }
    tot <- sum(sw + sp + wd) + sep * (length(items) - 1)
    x <- (if (!is.null(mark_legend)) W else x0 + x1) / 2 - tot / 2
    for (q in seq_along(items)) {
      if (q <= length(codes))
        rect(x, y_leg - 0.1, x + sw, y_leg + 0.1, col = codes[[q]]$fill, border = S$edge, lwd = 0.55)
      else if (q == length(codes) + 1)
        mark(x + sw / 2, y_leg, 1, S$red, cex = 1.45)
      else
        mark(x + sw / 2, y_leg, 4, S$ink, cex = 1.1)
      tx(x + sw + sp, y_leg, items[[q]], adj = c(0, 0.5))
      x <- x + sw + sp + wd[q] + sep
    }
  }

  dir.create(dirname(file), showWarnings = FALSE, recursive = TRUE)
  layout <- NULL
  for (dev in formats) {
    f <- paste0(file, ".", dev)
    if (dev == "png") png(f, width = W, height = H, units = "cm", res = S$res, type = "cairo",
                          family = S$font, pointsize = S$pt, bg = "white")
    else if (dev == "pdf") cairo_pdf(f, width = W / 2.54, height = H / 2.54, family = S$font, pointsize = S$pt, bg = "white")
    else stop("unknown format: ", dev)
    LOG$on <- is.null(layout); LOG$rows <- list()
    tryCatch(draw(), finally = dev.off())
    if (LOG$on) layout <- do.call(rbind, LOG$rows)
  }
  overlaps <- gg_overlaps(layout)
  if (guides) {
    positions <- data.frame(id = cols, bp = unname(pos), axis_cm = unname(tick_x), label_cm = unname(lab_x),
                            left_cm = col_x - cw / 2, centre_cm = col_x, right_cm = col_x + cw / 2,
                            locus_edge = seq_len(k) %in% edges, variant = seq_len(k) %in% var_j)
    if ("chrom" %in% names(markers)) positions$chrom <- chromosomes
  }
  if (receipt) {
    write_receipt <- function(data, suffix, na = "NA") {
      needs_quotes <- function(x) any(grepl('[\t\r\n"]', x))
      quote <- needs_quotes(names(data)) || any(vapply(data, needs_quotes, logical(1)))
      write.table(data, paste0(file, suffix), sep = "\t", quote = quote, qmethod = "double",
                  row.names = FALSE, na = na, fileEncoding = "UTF-8")
    }
    write_receipt(R[, c("sample", cols, tcols)], "_values.tsv", na = "")
    write_receipt(layout, "_layout.tsv")
    if (guides) write_receipt(positions, "_markers.tsv")
  }
  if (nrow(overlaps)) warning(sprintf("%s: %d overlapping text/symbol pairs (see return value $overlaps)",
                                      basename(file), nrow(overlaps)), call. = FALSE)
  result <- list(values = R[, c("sample", cols, tcols)], layout = layout, overlaps = overlaps,
                 size_cm = c(width = W, height = H))
  if (guides) result$markers <- positions
  invisible(result)
}

## pairs of recorded text/symbol boxes (rotated rectangles) that overlap by more than `tol` inches.
## Separating-axis test on the edge normals of both rectangles.
gg_overlaps <- function(layout, tol = 0.004) {
  empty <- data.frame(a = character(), b = character())
  if (is.null(layout) || nrow(layout) < 2) return(empty)
  P <- lapply(seq_len(nrow(layout)), function(i) with(layout[i, ], cbind(c(x1, x2, x3, x4), c(y1, y2, y3, y4))))
  axes <- function(p) { e <- p[c(2, 3), ] - p[c(1, 2), ]; cbind(-e[, 2], e[, 1]) / sqrt(rowSums(e^2)) }
  out <- list()
  for (i in 1:(length(P) - 1)) for (j in (i + 1):length(P)) {
    a <- P[[i]]; b <- P[[j]]
    if (max(a[, 1]) < min(b[, 1]) || max(b[, 1]) < min(a[, 1]) || max(a[, 2]) < min(b[, 2]) || max(b[, 2]) < min(a[, 2])) next
    sep <- FALSE
    for (ax in list(axes(a), axes(b))) for (q in 1:2) {
      pa <- a %*% ax[q, ]; pb <- b %*% ax[q, ]
      if (min(max(pa), max(pb)) - max(min(pa), min(pb)) <= tol) { sep <- TRUE; break }
    }
    if (!sep) out[[length(out) + 1]] <- data.frame(a = layout$label[i], b = layout$label[j])
  }
  if (length(out)) do.call(rbind, out) else empty
}
