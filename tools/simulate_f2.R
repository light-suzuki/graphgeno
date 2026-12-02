## simulate_f2.R — writes the synthetic example data in examples/f2_example/data/
## An F2 of 120 plants from Line-A x Line-B, 12 markers plus one candidate-gene marker
## on a made-up 320 Mb chromosome, and two phenotypes controlled by the candidate gene.
## Nothing here comes from real plants.
##
## Run from the repository root:  Rscript tools/simulate_f2.R

set.seed(20261202)
out <- file.path("examples", "f2_example", "data")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

CHROM_LEN <- 320e6
pos <- c(41.2, 48.9, 55.3, 60.1, 63.8, 66.0, 68.4, 70.2, 73.9, 77.5, 84.6, 93.7) * 1e6
markers <- data.frame(id = sprintf("M%02d", seq_along(pos)), chrom = "Chr3", pos = round(pos))
gene <- data.frame(id = "GENE", chrom = "Chr3", pos = 71.25e6)          # candidate gene
allm <- rbind(markers, gene)
allm <- allm[order(allm$pos), ]
CM_PER_MB <- 1.0                                                          # recombination rate
N <- 120

## one gamete = a walk along the markers with Haldane crossovers; 1 = Line-A allele, 0 = Line-B
gamete <- function() {
  a <- rbinom(1, 1, 0.5)
  out <- integer(nrow(allm)); out[1] <- a
  for (j in 2:nrow(allm)) {
    d <- (allm$pos[j] - allm$pos[j - 1]) / 1e6 * CM_PER_MB / 100
    r <- 0.5 * (1 - exp(-2 * d))
    if (runif(1) < r) a <- 1 - a
    out[j] <- a
  }
  out
}
g <- t(replicate(N, gamete() + gamete()))                                # 2 = A/A, 1 = H, 0 = B/B
colnames(g) <- allm$id
code <- matrix(c("B", "H", "A")[g + 1], nrow = N, dimnames = dimnames(g))

## phenotypes: the Line-B allele of GENE is recessive and removes the "trait" (pod wall layer)
##             and makes flowers axillary with 85 % penetrance; 2 % scoring errors
gb <- g[, "GENE"] == 0
trait <- ifelse(gb, "0", "1")
flip <- runif(N) < 0.02
trait[flip] <- ifelse(trait[flip] == "1", "0", "1")
flower <- ifelse(gb & runif(N) < 0.85, "a", "t")

## about 1.5 % of marker calls missing (never the gene marker)
mk <- markers$id
miss <- matrix(runif(N * length(mk)) < 0.015, nrow = N)
code[, mk][miss] <- "-"

geno <- data.frame(sample = sprintf("F2-%d", seq_len(N)), code[, allm$id], trait = trait, flower = flower,
                   check.names = FALSE)
parents <- data.frame(sample = c("Line-A", "Line-B"), code = c("A", "B"), trait = c("1", "0"), flower = c("t", "a"))

w <- function(d, f) write.table(d, file.path(out, f), sep = "\t", quote = FALSE, row.names = FALSE, fileEncoding = "UTF-8")
w(allm, "markers.tsv"); w(geno, "genotypes.tsv"); w(parents, "parents.tsv")
writeLines(c("chrom\tlength", sprintf("Chr3\t%d", CHROM_LEN)), file.path(out, "chromosomes.tsv"))
cat("wrote", N, "plants x", nrow(allm), "markers to", out, "\n")
