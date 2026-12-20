# SAMOVAR <img src="data/img/logos/logo_stable.png" align="right" width="150" alt="SAMOVAR logo">
### Metagenomic ensemble taxonomic annotation, cross-validation, and ML re-profiling

[![ITMO](https://raw.githubusercontent.com/aimclub/open-source-ops/43bb283758b43d75ec1df0a6bb4ae3eb20066323/badges/ITMO_badge.svg)](https://itmo.ru/)
[![conda](https://github.com/ctlab/samovar/actions/workflows/python-package.yml/badge.svg?branch=main)](https://github.com/ctlab/samovar/actions/workflows/python-package.yml?label=conda)
[![stability testing](https://img.shields.io/github/actions/workflow/status/ctlab/samovar/full-integration.yml?label=stability)](https://github.com/ctlab/samovar/actions/workflows/full-integration.yml)
[![version](https://img.shields.io/badge/version-0.17-blue)](pyproject.toml)
[![license](https://img.shields.io/github/license/ctlab/samovar)](LICENSE.md)
[![conda](https://img.shields.io/badge/conda-environment.yml-44A833?logo=anaconda&logoColor=white)](environment.yml)

In metagenomics, we often do not know which tool to use (or, which is much worse - know because they are SOTA). SAMOVAR team try to solve this problem with the automated benchmark based on the real inputed data to include in the model selection process information about the real community properties

Metagenomic classifiers disagree. SAMOVAR treats **multiple annotators as an ensemble**: it runs them on the same reads, cross-validates calls, regenerates in-silico communities from those calls, and trains a supervised **re-profiler** (SAMOVAR) that combines the tools.

What does the tool do? It gets the metagenome input & taxonomy profiling tools and SAMOVAR that (regenerate artficial metagenomes, evaluate & combine the tools).

We strongly recommend to understand [SAMOVAR main concepts](https://github.com/ctlab/samovar/wiki) before the installation & usage, because the workflow is large & depends on a lot of other different tools

## Installation

Python 3.10+; **conda is recommended**.

```bash
git clone --branch main https://github.com/ctlab/samovar
cd samovar
conda env create -f environment.yml
conda activate samovar
chmod +x install.sh
./install.sh full ask
```


`install.sh` may ask you some questions, like e-mail for the NCBI API. If you use `ask` mode, it will also try to import all supported tools with your guides. The first prompt is short (`conda ENV EXEC`, `base EXEC`, or `no`). A failed import asks again with a full example and does not move on. `./install.sh full ask` then launches the program (`--help`, `-h`, `--version`, or with no arguments) and keeps it when there is output; `--no-check` skips that launch.

Some tools are optional but are required for some actions. Install them all with:

```bash
./install.sh full
```

Already-installed extras are reused and written into the install config. More details: [installation wiki](https://github.com/ctlab/samovar/wiki/How-to-install).

The tool main config layout is described in [config wiki](https://github.com/ctlab/samovar/wiki/Configs-&-data).

### Harness

Simply install the new portable SAMOVAR analysis bundle into your current project or ask agent to just do it:

```bash
bash /path/to/samovar/skills_install.sh --ide auto
```

Use `--ide codex`, `cursor`, or `claude` if your IDE terminal is not detected.

## Ensemble annotation

Workflow:

1. Annotate real or ISS-simulated reads with every configured tool.
2. Cross-validate per-read taxIDs across tools and score known read/fragment truth
   with rank-aware binning metrics. Score sample profiles separately: presence
   precision/recall/F1/Jaccard and, for quantitative truth, R²/L1/Bray–Curtis.
   Requested pre-simulation abundance and realized read composition remain
   separate references.
3. Re-simulate a community from the annotation table (annotation2iss).
4. Re-annotate the synthetic reads and train a RandomForest reprofiler (`workflow/ML.py`; AdaBoost only with `--reprofiler adaboost` or `ensemble`; `--gpu` uses cuML on CUDA for RandomForest and logistic regression) that maps tool votes → corrected taxID.

```mermaid
%%{init: {'theme': 'base', 'themeVariables': { 'fontSize': '16px', 'fontFamily': 'arial', 'primaryColor': '#fff', 'primaryTextColor': '#000', 'primaryBorderColor': '#000', 'lineColor': '#000', 'secondaryColor': '#fff', 'tertiaryColor': '#fff'}}}%%
graph TD
    subgraph Input
        A1[FastQ / ISS genomes]
        A3[Annotator configs]
    end

    subgraph Ensemble
        A1 --> C[Initial annotation]
        A3 --> C
        C --> CV[Cross-validation]
        C --> E[Metagenome regeneration]
        E --> F[Re-annotation]
    end

    subgraph Re-profiling
        C --> ML[Train ensemble]
        F --> ML
        F --> R
        ML --> R[SAMOVAR results]
    end
```

Each stage have built-in & custom options. Their usage & integration approaches ar described in the [tool wiki](https://github.com/ctlab/samovar/wiki/Custom-tools-import).

## Brief Usage

```bash
# Generate metagenome (skip for running SAMOVAR on real data as ensemble)
samovar generate \
    --genome_dir $SAMOVAR/data/test_genomes/meta \
    --host_genome $SAMOVAR/data/test_genomes/host/9606.fna \ # optional
    --output_dir samovar_out
# -> output: bash script for the in silico generated metagenome

# Prepare workflow & scripts, create generation config
samovar prepare \
    --output_dir samovar_out \
    --kraken2-test "kraken2 $DB_KRAKEN2" \ # format: --NAME "type database_path"
    --kaiju-test "kaiju $DB_KAIJU"
# -> output: bash script for the downstream pipeline

# Do SAMOVARing (resumes from `.log/checkpoints`; `--redo` reruns every step)
samovar exec --output_dir samovar_out
# -> pipeline execution

# MultiQC report: optional
# samovar multiqc --output_dir samovar_out -- --export --interactive
# -> interactive multiqc report
```

With `--qc fastp`, SAMOVAR supplies the read outputs. Do not pass `-o`/`--out1`,
`-O`/`--out2`, or write side FASTQs in the trimmed reads directory. An `ERROR:` diagnostic
fails QC even if fastp exits with status zero. For a suspect older run, use a
fresh output directory: existing FASTQs are not revalidated by this check.

### Adding a generated library

Start with `samovar generate --generation A`, then `prepare` and `exec` in the
same output directory. To add a library, use the generation command with a
new name, for example `--generation B`, and run `exec` again. SAMOVAR keeps
A's source FASTQ and updates the generated manifest, pool membership,
annotations and counts. Repeating A with identical settings reuses it;
changing its settings requires a different name. An explicitly selected
external manifest remains the input, even when a library is generated.

For runs prepared before 0.17.4, repeat the original `prepare` command with
the same inputs and pool settings before adding a library. If publication
of the manifest was interrupted after generation, rerun `exec` to recover
it from complete named libraries.

### Pipeline builder

Use `samovar wizard --interactive` for terminal prompts, or write a local
browser editor with `samovar wizard --web plan.html`. The page works offline.
Add annotators and advance through checkpoints, then download the recipe.
Review it and run `sh build-plan.sh` on the SAMOVAR host to create the plan.
The web preview shows checkpoint order and annotator branches. The standard
planner and Snakemake resolve optional rules and file dependencies at runtime.

A scripted example using a version 1 reads manifest follows.

```bash
samovar wizard --manifest reads.tsv --run result --save plan \
  --link visit=S1,S2 --hybrid S1 short illumina --hybrid S1 long ont \
  --annotator kraken2-test "kraken2 toy" --through combine_initial
cat plan/run.sh
sh plan/run.sh
samovar wizard --add-annotator --run result --save extension \
  --annotator kaiju-test "kaiju toy -v"
```

Choose installed indexes compatible with your libraries. Use `--reads DIR`
instead of a manifest for a simple FASTQ directory. Each `--link` assigns a
pool of samples for annotation. Together the pools must cover every sample
exactly once. Hybrid assignments apply to the stated sample and library
in the plan copy of the manifest. The tool's imported capability and the
existing planner determine routing. The wizard never imports tools or
launches the plan. Use trusted specifications and keep the plan directory
in place when running or extending it. An extension inherits the saved
checkpoint window and resource settings.

### Best-hit fragment annotators

Use the optional Bowtie 2 and BLAST+ adapters through the existing custom
annotator interface. Prepare an index prefix named `index` in each database
directory and a headerless `taxids.tsv` with exactly two tab-separated fields
per row, reference ID and positive taxid. Include every reference once.
Match the SAM RNAME or BLAST sseqid exactly. Preserve subject identifiers when
building a BLAST database. Supply full paths or register the native executables
`bowtie2` and `blastn` in the active SAMOVAR installation.

```bash
samovar tools import -n btbin -t annotator --exec-path "$PWD/src/annotators/btbin.sh" --db-path "$BT_DB" --pytest
samovar tools import -n blastbin -t annotator --exec-path "$PWD/src/annotators/blastbin.sh" --db-path "$BLAST_DB" --pytest
samovar prepare --input_dir reads --output_dir run --endpoint combine_initial \
  --btbin-test "btbin $BT_DB" --blastbin-test "blastbin $BLAST_DB"
samovar exec --output_dir run
```

The executable template calls `custom.sh -p NAME "$@"`. It accepts FASTQ
`-i R1`, optional `-I R2`, `-d DB`, `-o OUT` and `-t THREADS`. The router loads
the configured interpreter and tool environments via `samovar _runtime-env`.
`SAMOVAR_CONFIG` selects the installation. Tool resolution uses the native key,
independent of the wrapper name. An executable must return nonzero on failure.
Output is one TSV row per fragment with seq, taxID and taxID_confidence.
Sample identity stays with the per-sample file. No extra native flags are accepted.

Bowtie 2 runs its end-to-end search with `-a`, reporting native AS values.
BLASTN uses its native megablast task and E-value cutoff 10 (verify the installed
version with `blastn -help`). The target limit is at least 500 and at least
the number of mapped references. The best reported HSP bit score wins.
Both use sequence-only queries with opaque IDs. No additional score cutoff
is applied. Only returned hits compete. Cross-taxon ties abstain, same-taxon
ties agree. Mates are searched independently. Either one supported mate or two
agreeing mates resolve a fragment. A tied mate or conflicting calls yield 0.
A sole decisive alignment supplies its raw score. Two agreeing mates have no
joint native score, so confidence stays empty. Neither native scale is calibrated.
All reported alignments can require substantial temporary disk space.

See the [Bowtie 2 manual](https://bowtie-bio.sourceforge.net/bowtie2/manual.shtml)
and [BLAST+ command-line options](https://www.ncbi.nlm.nih.gov/books/NBK279684/).

### Experimental reverse annotation with Kraken 2 and Bracken

For fixed-length single-end FASTQ, import the optional executable from this
checkout. Configure Kraken 2 and Bracken's est_abundance.py in SAMOVAR.
Use a single Kraken 2 index retaining seqid2taxid.map, taxonomy/nodes.dmp
and database<L>mers.kmer_distrib from that build for the exact read length L.
All reference taxIDs must be species. Strain aggregation and paired calls
require different likelihoods. Keep these files together and verify build
provenance before use. Matching IDs alone cannot detect a stale distribution.

```bash
samovar tools import -n kbmap -t annotator --exec-path "$PWD/src/annotators/kraken_bracken.sh" --db-path "$DB" --pytest
samovar prepare --input_dir reads --output_dir run --endpoint combine_initial --kbmap-test "kbmap $DB"
samovar exec --output_dir run
```

The standard custom TSV contains seq, taxID_kraken and taxID_bracken. CAT
prefixes each call with its tool instance. The two calls share evidence.
Do not count them as independent votes. For each nonzero observed Kraken
label y and species s, the plug-in weight is Bracken new_est_reads(s)
times the fraction of indexed windows from s assigned to y. The optional
--minimum sets the Bracken support threshold (1 in this adapter).
Return the unique species of greatest positive weight, or 0 for ties,
unclassified reads, absent mappings and zero support. For example, two
species with estimates 30 and 10 and fractions 1/4 and 1/2 yield normalized
weights 0.6 and 0.4. Every occurrence of y in this sample gets the same call.

Alongside the raw custom output the adapter writes .kraken.tsv, .kraken.report,
.bracken.tsv and .posterior.tsv. The last file gives the mapping and normalized
winning weight, blank on abstention. This sample-dependent quantity is
uncalibrated and stays outside native confidence columns. The abundance
estimate includes the query reads. Evaluate against raw Kraken and an
abundance-only rule with source labels hidden during prediction.
See [Bracken's estimator](https://github.com/jenniferlu717/Bracken/blob/master/src/est_abundance.py).

### Per-output confidence

An annotator supplies its own score in the TSV next to each named output.
The following two predictions have different confidence fields and scales.

```tsv
seq	taxID_A	taxID_A_confidence	taxID_B	taxID_B_confidence
r1	562	238	561	0.71
r2	4932	217	4893	0.82
```

Check a custom adapter before registering it with
`samovar tools import --type annotator --name demo --exec-path /path/to/adapter.py --flags=--emit-score --pytest`
if it uses `--emit-score`. For a native executable named `kaiju` or `kraken2`,
use the matching tool name and pass `--db-path /path/to/index` to the contract
test. Include `--flags=-v` when importing verbose Kaiju or select verbose
output at run time with `--kaiju-test "kaiju NAME -v"` where NAME is the
registered index.

* Kaiju verbose output binds its fourth field to the assigned taxID. For example,
  the combined column is `taxID_kaiju_0_confidence`. The unscaled score depends
  on the search mode. The hit list has no separate confidence per alternative.
* Plain Kaiju and standard numeric or named Kraken 2 outputs supply no native
  per-call score. The Kraken 2 confidence threshold, read lengths and k-mer
  evidence never fill that field.
* Each explicit taxonomic or feature output may have its own finite numeric
  score. Leave missing cells empty. Zero is observed. These values do not
  add votes. Only use a probability or percent scale with documented calibration
  when explicitly configuring confidence-based consensus.

### Reconciling NCBI releases in a combined annotation table

Use a separate, new CSV or TSV. Bind each taxonomic prediction column to
the NCBI dump used to build that annotator's index. Give the target dump
explicitly. An example with two different source releases follows.

```bash
samovar convert --from annotation --to annotation -i calls.csv -o aligned.csv \
  --source-taxdump taxID_kaiju_0=dumps/kaiju \
  --source-taxdump taxID_kraken2_1=dumps/kraken2 --taxdump dumps/target \
  --taxdump-history forward.json
```

Supply an independently reviewed forward NCBI crosswalk as JSON. Example
with abbreviated SHA-256 values for one source follows.

```json
{"schema":"ncbi-forward-v1","evidence":"release history accession and revision",
 "target_sha256":"abcd…","sources":{"1234…":{"11":"17","12":"12"}}}
```

The sources object is keyed by the SHA-256 of each raw nodes.dmp. Include
only verified old-to-new string IDs, including verified unchanged IDs. Omit
reused or uncertain IDs. The target digest hashes each filename in ASCII
followed by its raw bytes, in order merged.dmp, delnodes.dmp, nodes.dmp.
Prepare these pins from trusted snapshots. The manifest is the trust boundary.
The converter checks it against the files and target merge chains. It cannot
authenticate evidence or recover intervening deletions from endpoints alone.

Source IDs must be active in their declared nodes.dmp. The target needs
nodes.dmp, merged.dmp and delnodes.dmp. SAMOVAR follows target merge chains
and checks terminal membership. It never guesses from names or ancestors.
Unresolved, deleted or conflicting IDs produce a nonzero exit and only
`aligned.csv.taxdump.tsv`. This dictionary records input column, source and
target labels and file fingerprints, old and new IDs, ranks, status and
counts. Each observed mapping is cached for the run. Review rank changes
before scoring. A matching numeric ID alone cannot rule out historical reuse.
Only use compatible NCBI releases and verify the source of each index.

Identity, truth, features and confidence fields are copied verbatim as cell
values. Truth must be independently aligned to the chosen reference before
scoring. This explicit conversion leaves pipeline runs, profile units, indexes
and installation settings unchanged.


### Score views

By default, SAMOVAR draws one set of score figures: interactive dots with
`altair` (HTML), or `cnsplots` (PNG) if Altair is absent. `opal` draws an
annotated heatmap using Altair, so it requires the same package. Set
`viz: {style: cnsplots}` or `viz: {style: [altair, opal]}` in the YAML passed
to `prepare`. The CLI override `--viz-style altair opal` works on `prepare`,
`score annotators` and `score profiles`. Repeated names are ignored. The
requested styles share a single numerical result; F1 and Spearman heatmaps
in `--viz-full` and TableScore panels are shared by format (HTML or PNG).
While new table candidates await scoring, `.table_candidates/table_selection.json`
records generation status. Redraw and MultiQC use the last published score,
not that provisional status. For staged regeneration, the first run can
seed working CSVs. After scoring, subsequent candidates stay separate until
their winner CSVs, selection and numerical reports publish together. If a
write fails, retry scoring after correcting the problem; the previous
published files are restored. A direct, unscored single-method call cannot
overwrite a published result. Use staged generation followed by scoring or a
fresh output directory. For legacy runs without identifiable table names,
use a fresh directory rather than guessing which CSVs belong to the run. An explicit style overrides legacy TableScore backend choices. Automatic
rendering tries Altair, OPAL-style, then cnsplots. Explicit requests report
incomplete exports without discarding successful pages or score tables. Instead of the former
`scores.png`, `scores.html` and `profile_scores.png` use the paginated
`views/<style>/` files below. To export PNGs for a paper use `cnsplots`.
`style: opal` does **not** enable external OPAL scoring
(`viz.opal`). Each metric uses its own scale; compare values within a column,
not colours between columns. `NA` is not zero.

To redraw a completed stage without changing scores, checkpoints or repeat
summaries, run:

```bash
samovar score render --output-dir samovar_out --stage initial --style altair opal
# samovar_out/initial_annotations_plots/views/opal/quality_scores-1.html
# samovar_out/initial_annotations_plots/views/opal/profile_quality_scores-1.html
# samovar_out/initial_annotations_plots/views/opal/binning_scores-1.html
```

Only families with saved scores are drawn (24 rows per page). Other stages:
`regenerated` and `reprofiled`. Without `--style`, the command uses `viz.style`
from `--config FILE` or the saved scoring YAML, falling back to Altair. HTML
uses the Vega libraries from a CDN. Manual exports leave other styles intact. Re-scoring
replaces prior pages for the affected families; preparing an already scored
stage with a new style redraws saved scores, without repeating scoring. When a scoring step has
no new data, an existing CSV is retained for inspection but `score render`
skips it until refreshed (`.csv.stale` marker). If marking an unchanged
CSV fails, scoring returns an error. Do not redraw that stage until scoring
succeeds: without the marker, a previous CSV cannot be distinguished from
a fresh one.

The standard score views cover read quality, profile quality and rank-aware
binning. The following example shows two samples from the bundled toy data;
it illustrates the layout, not a comparison benchmark.

![OPAL-style profile scores, initial stage](data/img/plots/profile-score-view.png)

### Saved run summary

```bash
samovar summary samovar_out
samovar summary 'samovar_out/.log/exec/<attempt-id>/events.tsv'
samovar summary saved-exec.log
```

The directory and journal forms write `samovar_out/summary.md` for the latest
attempt or the selected attempt, respectively. A stand-alone log gets
`<log-name>.summary.md` alongside it. The report uses saved results and timings;
it does not rerun scoring.

`exec` appends checkpoint outcomes and exit codes to the journal. Stdout and
stderr go directly to the caller. `skipped` means a skip was recorded;
`unavailable` means an outcome or error detail was not saved. Older logs show
explicit checkpoint markers only; run `prepare` again to enable checkpoint
events in future executions.

## R package

The optional R generator (`samovar_boil`) lives on the **[`r-package`](https://github.com/ctlab/samovar/tree/r-package)** branch and is **not** part of this tree. Install it with `./install.sh R-package` (requires R + remotes). That command requires the declared samovaR release, currently 1.0.1, and reinstalls an older package such as 1.0.0. It writes a small R driver into `~/.config/samovar/` that only calls exported `samovaR` functions. Generation with an older package stops and names the required version. Then set `regeneration_mode: samovar`.

## References

BibTeX for built-in tools lives in [`cite/`](cite/citations.json) (`cite/*.bib`). Refresh after install with `./install.sh --rebuild-citations 1` if needed (default) or `python -m samovar.citations rebuild`. 

Do not forget to cite every annotator used in the ensemble.

*SAMOVAR itself is now approaching the publication, but have no valid citation.*
