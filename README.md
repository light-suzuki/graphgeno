# graphgeno

Graphical genotype figures for map-based cloning, in **base R only** (no packages to install).

マップベースクローニングの「グラフ遺伝子型」の図を、**素の R だけ**で描きます。追加パッケージは要りません。

![example](docs/example_gene_discordant.png)

One figure shows, from top to bottom:

1. the whole chromosome with the zoomed range in red,
2. the physical axis (Mb) with marker ticks, a red candidate interval and spaced labels,
3. leader lines from the true positions to evenly spaced marker columns,
4. one bar per plant (parents first), coloured by genotype,
5. an optional box around one gene column or between two flanking markers,
6. phenotype columns on the right (circle / cross, or text),
7. the legend.

上段には染色体全体と拡大範囲を示します。中央の目盛りから、下段の各マーカーへ線を引きます。親系統と各個体の遺伝子型を色分けし、右側に表現型を記号や文字で示します。

## Quick start

```sh
Rscript tools/simulate_f2.R              # synthetic example data (already in the repo)
Rscript examples/f2_example/make_figures.R
Rscript tests/run_tests.R
```

Figures are written to `examples/f2_example/figures/` as PNG (600 dpi) and PDF, 14 cm wide.

## Locus figures / 候補区間を囲む図

同梱の作例はすべて合成データです。展開したフォルダーを作業ディレクトリにして
`Rscript examples/f2_example/make_figures.R` を実行すると、個体別の図7枚をPNGとPDFで保存します。

### Two blocks of plants / 個体を上下に分ける

![Two parents and 14 plants in two blocks, with the interval from M07 to M09 framed](docs/example_locus_blocks.png)

上段の3個体はM07とM08で型が異なり、M08とM09の型が一致します。下段の11個体はM07とM08の型が一致し、M08とM09で異なります。右端の○と×は、莢壁の層の有無を示します。

この作例では、3か所ともA、B、Hのいずれかに判定できた個体を選びました。M08などに欠測がある個体、3か所が同じ型の個体、両区間で型が変わる個体は含めていません。
`break_after = 3` で、親を除く3個体目の下に空きを入れます。各段の中では入力順を保ち、F₂-31とF₂-64を太字で示します。区切りは個体名でも指定でき、複数の位置に入れることもできます。

### A variant and two traits / 変異位置と2形質

![Purple diamonds connect the variant at 71.250 Mb to its genotype column beside two phenotype columns](docs/example_locus_variant.png)

下のコードは、同梱の表から変異位置を示す図を描きます。続けて実行できるよう、作例で使う設定を最初に読み込みます。
紫のひし形は、物理地図上の71.250 Mbと、対応する遺伝子型の列を示します。
候補区間の枠はM07とM09の中心を通ります。色の境界は隣り合う列の中間に置きます。組換え位置を塩基単位で推定したものではありません。

```r
source("examples/f2_example/make_figures.R")
figure <- graph_genotype(
  with_variant, mk, c(MARKERS, "GENE"), CODES, file.path(OUT, "my_locus"),
  parents = par, traits = TRAITS, chrom_label = "Chr3", chrom_length = chrom_len,
  axis_label = "Demo v1\n(Mb)", locus = list(markers = c("M07", "M09"), label = "QtlX"),
  variant = list(column = "GENE", label = "Variant X"),
  mark_legend = c("Present", "Absent"), bold = odd$sample,
  style = gg_style(width = 14, digits = 3, label_gap = 0.4)
)
figure$markers
figure$overlaps
```

- `locus` derives the red interval from the two marker positions. Use `highlight` for a single boxed column instead. If you also pass `interval`, its endpoints must agree with `locus`.
- `variant` links the physical site to the selected column. Use `colour` inside the list to change the diamond and line colour.
- `break_after` takes plant row numbers or unique sample names, excluding parents. Set the gap in row pitches with `gg_style(block_gap = 0.75)`.
- `bold` lists sample names. Set `bold_parents = FALSE` for normal-weight parent names. `mark_legend` names the circle and cross in that order.
- Markers on a single axis must come from one chromosome. When `chrom` is supplied, conflicting chromosome names are rejected. For long axis titles, increase `gg_style(label_width = 2.5)`.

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
- `<name>_layout.tsv` — the bounding boxes of labels and symbols. The function warns about overlapping pairs and returns them in `$overlaps`.

For a `locus` or `variant` figure, `<name>_markers.tsv` and `$markers` record each marker's bp position, physical tick, label guide, column boundaries and centre. Distances in cm are measured from the left edge of the figure. Spreading labels leaves the physical positions intact.

図の内容は `_values.tsv` と元の表を照合して確認できます。改行、タブ、二重引用符を含む表は `gg_read()` で読み込めます。
ラベルが重なる場合は `$overlaps` を確認し、`gg_style()` の `width`、`label_gap` または `pitch` を増やしてください。

## License

MIT
