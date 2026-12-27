# SAMOVAR <img src="data/img/logos/logo_stable.png" align="right" width="100" alt="SAMOVAR logo">

[![ITMO](https://raw.githubusercontent.com/aimclub/open-source-ops/43bb283758b43d75ec1df0a6bb4ae3eb20066323/badges/ITMO_badge.svg)](https://itmo.ru/)
[![Installation](https://github.com/ctlab/samovar/actions/workflows/python-package.yml/badge.svg?branch=0.17%2B)](https://github.com/ctlab/samovar/actions/workflows/python-package.yml)
[![License](https://img.shields.io/github/license/ctlab/samovar)](LICENSE.md)

**SAMOVAR helps you choose a metagenomic classifier or reference database for your sample. It can also combine predictions from several classifiers.**

SAMOVAR uses the initial predictions to estimate which organisms are present and in what proportions. It simulates reads from this community and runs the same classifiers again. The known origins of the simulated reads let SAMOVAR score each classifier and train an ensemble to classify the original reads.

[![SAMOVAR uses simulated reads with known origins to evaluate classifiers and train an ensemble for the original sample.](data/img/samovar-workflow.png)](data/img/samovar-workflow.svg)

## Installation

```bash
git clone --branch 0.17+ https://github.com/ctlab/samovar.git
cd samovar
conda env create -f environment.yml
conda activate samovar
./install.sh ask
```

The [installer](https://github.com/ctlab/samovar/wiki/How-to-install) offers to set up Kraken 2 and Kaiju and run a [small test](examples/smoketest/).

## Quick start

Put your FASTQ files in `reads/` and replace the paths below with your [classifier databases](https://github.com/ctlab/samovar/wiki/Built-in-annotators).

```bash
samovar prepare --input_dir reads --output_dir samovar_out \
    --kraken2-test "kraken2 /path/to/kraken2_db" \
    --kaiju-test "kaiju /path/to/kaiju_db"
samovar exec --output_dir samovar_out
samovar summary samovar_out
```

`samovar_out/summary.md` shows the latest attempt, saved results and timings
without rerunning scoring. For a standalone log, `samovar summary saved.log`
writes `saved.log.summary.md`. Snakemake rule errors and elapsed times link
to the original lines. A rule error alone does not establish a checkpoint
failure; without a recorded outcome the checkpoint is `unavailable`.

Find the [ensemble predictions](https://github.com/ctlab/samovar/wiki/Reprofiling) in `samovar_out/reprofiled_annotations/`.

[Examples](examples/README.md) · [Pipeline](https://github.com/ctlab/samovar/wiki/Pipeline) · [Scoring](https://github.com/ctlab/samovar/wiki/How-we-score) · [Adding tools](https://github.com/ctlab/samovar/wiki/Custom-tools-import) · [Wiki](https://github.com/ctlab/samovar/wiki)
