# Scoring

Compare annotators on the same reads (Kraken2 vs Kaiju) and import a small custom scorer.

```bash
bash examples/scoring/pipeline.sh
```

![scores](figures/initial_scores.png)

![F1](figures/initial_F1.png)

[multiqc/multiqc_report.html](multiqc/multiqc_report.html)

`count_annotations.py` writes `counts_scores/file_counts.tsv` and `counts_scores/scores.csv` (`sample_id`, `metric`, `value`). A repeat package reads `scores.csv` into `summary/results_long.csv` and `summary/statistics.csv`. The TSV stays in each child directory.

`run/initial_annotations_plots/quality_scores.csv` is a harvested legacy table, not a fresh check of the current scorer. No seed or package version is stored in it. Its `f1` column matches `accuracy` (closed-set TP/N); `opal_f1` is a different, older profile number. New reports use `schema=read-quality-v1` and do not recalculate this file.

## Render saved scores

To try the plots without running the pipeline, copy the small [saved score
fixture](saved/initial_annotations_plots/) to a temporary directory. These
numbers illustrate the layout, not measured tool performance.

```bash
out=$(mktemp -d)
cp -r examples/scoring/saved/initial_annotations_plots "$out/"
samovar score render --output-dir "$out" --stage initial --style altair opal cnsplots
```

The command reads three CSVs once and prints nine paths under
`initial_annotations_plots/views/`. Each style has a separate page for read
quality (`quality_scores`), profile quality (`profile_quality_scores`) and
rank-aware binning (`binning_scores`). For example:

| Profile page | Display |
| --- | --- |
| `altair/profile_quality_scores-1.html` | Interactive dots |
| `opal/profile_quality_scores-1.html` | Heatmap with values; uses Altair, not the external OPAL scorer |
| `cnsplots/profile_quality_scores-1.png` | Static figure |

The two samples `01` and `1` stay distinct. The missing profile score for
sample `1` appears as `NA`, not the measured zero in the read quality plot.
The HTML pages load Vega libraries from a CDN. For an offline figure use PNG.

![Example of an OPAL-style profile page](../../data/img/plots/profile-score-view.png)

For your own run, replace `"$out"` with its directory. Choose `initial`,
`regenerated` or `reprofiled` as the stage. Only available, current score
families are drawn, with up to 24 rows per page. Rendering preserves the CSVs
and does not run scoring. To save a preference, use `viz: {style: opal}`
or `viz: {style: [altair, cnsplots]}` in the scoring YAML. The command-line
`--style` overrides `--config FILE` or the run's saved scoring YAML. Without
a preference SAMOVAR tries Altair first. The corresponding option on
`prepare`, `score annotators` and `score profiles` is `--viz-style`.
