# Logistic abundance correction

Default `samovar prepare` export: Annotation → abundance-like tables with a
per-taxon logistic recall correction (single annotators and the ensemble).

Train on regenerated annotations (`taxID_*` + `true` / `taxID_true`), apply when
leaving Annotation: if taxon `t` is recovered at 98%, predicted counts for `t`
are divided by 0.98.

```bash
bash examples/logistic-correction/pipeline.sh
```

The comparison reuses completed annotations and the existing trained model. It
fits per-taxon recall on regenerated annotations and evaluates raw and corrected
profiles against initial per-read truth. Regenerated truth is never substituted
for missing initial truth.

`comparison.csv`, `comparison_L1.png` and `comparison_R2.png` use the canonical
profile scorer on classified relative abundances, averaged over shared samples.
Positive `delta_L1` / `delta_R2` means the correction is closer to initial truth;
a correction is not guaranteed to improve held-out data. Undefined R² stays NaN.

`SAMOVAR_TOY=1` uses the toy Kraken2/Kaiju indexes. If `examples_outdir/realistic`
already has annotations, the script reuses that run and only rewrites exports.

```bash
samovar score correction --output-dir RUN --dest figures
samovar prepare --output_dir RUN --export logistic   # default
samovar prepare --output_dir RUN --export none       # raw counts
samovar prepare --output_dir RUN --no-export         # skip the stage

samovar tools import -n logistic_correction \
  --exec-path examples/logistic-correction/logistic_corrector.py \
  --type export --pytest
```

![scores](figures/comparison_L1.png)

![r-squared](figures/comparison_R2.png)

Generally, while the taxonomy efficiency corrections helps to re-estimate abundances of the dominant taxa, it introduces errors in the rare taxa abundances
