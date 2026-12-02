# graphgeno

Graphical genotype figures for map-based cloning, in **base R only** (no packages to install).

マップベースクローニングの「グラフ遺伝子型」の図を、**素の R だけ**で描きます。追加パッケージは要りません。

![example](docs/example_gene_discordant.png)

One figure shows, from top to bottom:

1. the whole chromosome with the zoomed range in red,
2. the physical axis (Mb) with every marker, the candidate interval in red, and labels that never overlap,
3. leader lines from the true positions to evenly spaced marker columns,
4. one bar per plant (parents first), coloured by genotype,
5. an optional boxed column for the candidate gene,
6. phenotype columns on the right (circle / cross, or text),
7. the legend.

図の上から：染色体全体と拡大範囲 → 物理位置の軸（Mb）と候補区間 → 等間隔の列への引き出し線 → 個体ごとの遺伝子型（親系統が先頭）→ 候補遺伝子の枠 → 右側の表現型（〇×・文字）→ 凡例。

## Quick start

```sh
Rscript tools/simulate_f2.R              # synthetic example data (already in the repo)
Rscript examples/f2_example/make_figures.R
Rscript tests/run_tests.R
```

Figures are written to `examples/f2_example/figures/` as PNG (600 dpi) and PDF, 14 cm wide.

## Your own data

Three tab-separated files (UTF-8):

| file | columns |
|---|---|
| markers | `id`, `pos` (bp); `chrom` optional |
| genotypes | `sample`, one column per marker id, any phenotype columns |
| parents | `sample`, `code` (the genotype code to paint in every column), phenotype columns |

Genotype codes are free (`A`/`B`/`H`/`-`, parent names, …); list each one in `codes` with a legend label and a colour.
Copy `examples/f2_example/make_figures.R` and edit its settings block, or call the function directly:

```r
source("R/graphgeno.R")
graph_genotype(
  genotypes, markers, columns = c("M01", "M02", "GENE"),
  codes = list(A = list(label = "Line-A", fill = "#8DB4E2"), B = list(label = "Line-B", fill = "#FFD966"),
               H = list(label = "Heterozygous", fill = "#FFFFFF"), "-" = list(label = "Missing", fill = "#D9D9D9")),
  file = "figures/my_figure",
  parents = parents,
  traits = list(list(column = "trait", header = "Pod wall\nlayer", type = "mark", positive = "1"),
                list(column = "flower", header = "Flower\nposition", type = "text", labels = c(t = "Terminal", a = "Axillary"))),
  interval = c(68.4e6, 73.9e6), highlight = list(column = "GENE", label = "GeneX"),
  chrom_label = "Chr3", chrom_length = 320e6,
  bold = "F2-104", suffix = list("F2-111" = " ‡"), dagger = "M07"
)
```

- Sample names such as `F2-13` or `F₂-13` get a subscript generation number.
- `gg_paginate(genotypes, 40)` splits a population into pages.
- `gg_style(width = , pt = , pitch = , digits = , font = , ...)` changes the look; all lengths are in cm.

## Checks

Every call returns, and by default writes next to the figure,

- `<name>_values.tsv` — exactly the genotypes and phenotypes that were drawn, for checking against the source data;
- `<name>_layout.tsv` — the rotated box of every text and symbol; overlapping pairs are reported as a warning and in `$overlaps`.

## License

MIT
