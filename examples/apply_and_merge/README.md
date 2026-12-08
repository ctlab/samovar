# Apply a held-out sample, then merge it back

Generate three training toy samples and one independent holdout, train on the three (`samovar exec`), run `samovar apply --full` on the held-out sample, then merge the two runs in both modes and `samovar exec` (checkpoints pick the next stage).

```bash
bash examples/apply_and_merge/pipeline.sh
```

| Directory | What it is |
|-----------|------------|
| `run/train` | `samovar generate` (3 samples) → prepare (toy Kraken2 + Kaiju) → exec |
| `run/holdout` | independent `samovar generate` (1 sample, separate seed) |
| `run/applied` | `samovar apply --full` of the holdout using models from `train` |
| `run/merged_initial` | `samovar merge --mode initial` then exec (abundance → regen → ML) |
| `run/merged_regenerated` | `samovar merge --mode regenerated` then exec (viz regenerated → reprofile) |

Each generated run keeps its own manifest and provenance. Merge assigns distinct output names when parent sample names overlap. Downstream exec does not take `--startpoint`: merge writes checkpoints so unfinished stages run.
