# Scoring

Compare annotators on the same reads (Kraken2 vs Kaiju) and import a small custom scorer.

```bash
bash examples/scoring/pipeline.sh
```

![scores](figures/initial_scores.png)

![F1](figures/initial_F1.png)

[multiqc/multiqc_report.html](multiqc/multiqc_report.html)

`count_annotations.py` writes `counts_scores/file_counts.tsv` and `counts_scores/scores.csv` (`sample_id`, `metric`, `value`). A repeat package reads `scores.csv` into `summary/results_long.csv` and `summary/statistics.csv`. The TSV stays in each child directory.

`run/initial_annotations_plots/quality_scores.csv` is a harvested legacy table, not a fresh check of the current scorer. No seed or package version is stored in it. Its `f1` column matches `accuracy` (closed-set TP/N); `opal_f1` is a different, older profile number. New reports use `schema=read-quality-v2` and do not recalculate this file.

## One score table, three styles

Run this from the repository root with a fresh output directory:

```bash
samovar score annotators --annotation-dir data/test_annotations \
    --output-dir plots --rank none --full --threads 1 \
    --viz-style altair opal cnsplots
```

All three views use the same `plots/quality_scores.csv` (`read-quality-v2`).
[Altair HTML](figures/style_scores.html) is the default when installed. Download
and open it in a browser with access to the Vega CDN. Below are reduced previews
of the two static outputs from the same run.

| OPAL style (`scores.opal.png`) | cnsplots (`scores.png`) |
| --- | --- |
| ![OPAL-style scores](figures/style_scores.opal.png) | ![cnsplots scores](figures/style_scores.png) |

Use `viz: {style: [altair, opal, cnsplots]}` in a run config for the same
selection. This does not enable external OPAL scoring. Profile plots use the
separate `profile_quality_scores.csv` (`profile-v2`); each bar identifies the
method, sample and ground truth within the stage. An undefined F1 does not hide
other metrics. Repeat summaries retain their own confidence intervals.
