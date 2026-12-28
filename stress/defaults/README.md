# Defaults before independent comparisons

These scripts analyze archived calls or count tables and produce a proposed work plan. No production settings, databases or run directories are changed. They require Python 3.11+, NumPy, pandas and SciPy. Tested with Python 3.13, NumPy 2.5.3, pandas 3.0.5 and SciPy 1.18.1. Run from the checkout rooted at the SAMOVAR 0.18 release, with a new output directory for each analysis.

```bash
python stress/defaults/check.py
python stress/defaults/plan.py prerequisites.csv
python stress/defaults/design.py contrasts.csv
# ARCHIVE is the revision 03 supplementary/data directory, outside Git.
python stress/defaults/pilot.py "$ARCHIVE" pilot
python stress/defaults/diagnostics.py "$ARCHIVE" checks
```

The dependency graph records the study links verified in Vikunja on 2026-12-28. Historical prerequisites outside the study are omitted. It never writes to the tracker. Use the requires column as prerequisites, not the layer number as a global barrier. Related pairs share data or controls. Parent cards 136 and 1299 are completion checkpoints. The tracker remains authoritative for changing completion status. Card 91 is a research context. Unsolved items are outside this graph.

## Order and experimental units

1. **design** — keep the estimands and split safeguards in [the independent protocol](../ds/independent_validation.md). Lock a separate defaults study before seeing confirmation labels. Pin the version, labels, ranks, unknown mass, database manifests and settings. The protocol was written for 0.17.34. Log the change to 0.18 and revisit eligibility before reusing any code. Prior examples are exploratory.
2. **rounding** — verify rescaling on sparse tables. For a positive total and nonempty input, all counts must be nonnegative and total the requested mass after publication. Quarantine failing cells. Run other arms in parallel.
3. **panel** — build small development blocks separate from transfer and final comparison. Use independent source communities as blocks. Keep related assemblies, individuals and technical repeats together. Each block contains the same original fragments across candidate parameters. Record real fragment counts, generator truth, aligned fraction, nearest database ANI, shared accessions, homologous coverage, sample composition, QC retention and training rows. Artificial regeneration identity is a separate intervention. Do not equate closest-reference ANI with a substitution probability.
4. **screening** — vary one focal setting across levels in each context. Use the candidate list to estimate cost and remove infeasible combinations before submission. The 840 rows describe contrasts, not scheduled jobs. Contexts change one modifier relative to a 100-taxon, long-tailed, two-tool, two-database design. Use repeated panels for different tool identities. One annotator with multiple indexes is a valid experiment. Compare source-column weighting with equal weight per distinct tool. Replicated columns are a dependence control. Where a mode ignores a parameter, test invariance and avoid fictitious replicates.
5. **joint** — 1,120 proposed cells for limit × richness × composition × depth × sources × database count × proximity. Reuse initial annotations. Count requested taxa, accepted genomes, actual taxa, post-QC fragments and training support separately. A value of uncapped is a design label. Translate through the selected release and check resource limits first.
6. **budgets** — 144 cells crossing depth, number of communities and CAT prefix. Split total depth across 1, 4 or 16 communities with a compatible table generator. Concatenation requires one community. Draw nested prefixes from realized eligible rows only, preserving fragment identity. Flag infeasible budgets and use the same test set within each block.
7. **policy** — compare fixed, observable rule, small inner search, and explicit user input. Choose using development data. Test once on disjoint transfer blocks (1337), then lock **freeze** for the separate comparisons and the CAMI protocol. Do not use any of those labels for tuning. **paper** requires the paired estimates, failures, negative examples and resource accounting. A missing external comparison narrows claims.

The matrices do not prescribe biological material or universal ANI bands. Before Slurm, specify the accessions, split identifiers, ANI and alignment-fraction boundaries, error models, QC recipes, valid software combinations, resource ceilings and replicate counts in a versioned manifest. Choose sample sizes from between-community variance and a predeclared precision target, not fragment count. Reject incomplete blocks explicitly. Schedule only selected cells on CTLab. Measure cold indexing, cold and warm execution, CPU time, memory, storage and failures separately.

## Estimation

For species or genus separately, let W be the number of incorrect assignments and U the number of abstentions among N original fragments. Fit errors with partial pooling by taxon and community, with separate models for U/N and W/(N−U). A smoothed binary event rate is (k+0.5)/(n+1). For n=0 mark no evidence. Correct yield is (N−U−W)/N. Also report conditional precision, supported taxon mass, false positives, L1 on matched profile units and costs.

For each focal setting x use a main response f(x) and prespecified interactions f(x) × z with modifiers z. Include community effects, rank and domain, plus separate indicators for missing reference and failed alignment. For positive budgets compare a saturating curve with a constant and a development-only lookup or spline. Quantify prediction error and calibration by leaving out whole source blocks and database families. A misspecified curve may not define a plateau. Estimate paired uncertainty at block level. Report all attempts and use simultaneous bounds for a searched tail.

| Card | Working mechanism and falsification |
|---|---|
| 648 | Compare weighted column mixtures with equal taxon weights and preserved samples. Predict changes in off-target mass and sample distortion at fixed realized depth. Reject a pooled policy if it loses rare taxa or masks sample structure. |
| 649 | For iid draws with weight w, occurrence probability is 1−(1−w)^D. With deterministic allocation use observed counts instead. For B sampled rows use the exact finite-population law below. Estimate residual dependence across technical repeats. |
| 650 | Top-K membership uses the rank of estimated abundance. Estimate inclusion frequency over paired resamples. Model the size filter separately with the observed genome size acceptance indicator. Compare lost mass versus per-taxon support under both fixed D and fixed D/K. |
| 651 | Expected counts are proportional to column fractions. Test conservation and nonnegativity before measuring profile bias. Compare abundance correctors downstream at identical calls. Changing export alone must leave fragment decisions unchanged. |
| 653 | Compare the conditional call-error curves versus length within simulator at fixed fragments and then fixed bases. Test length × database proximity and simulator × technology. Do not assume one nucleotide-error model applies to protein search. |
| 655 | Compare empirical joint hit probability with 1−product(1−p_j) within sample and taxon. A duplicated source should add no independent evidence. Fit time as startup + serial work + parallel work/threads + contention. Check identities and calls for invariance. |
| 656 | Evaluate precision and retained coverage across thresholds. Check tree-count stability by repeated fits. Importance on/off should change reporting cost only. Compare full curves with nested holdout loss. |
| 660 | At fixed input, yield = retention × conditional correctness. Cross initial and generated QC. Decompose the joint effect by the paired difference Y11−Y10−Y01+Y00. Count removed fragments in the original denominator and report failures by taxon. |

The pilot reconstructs the source and pooled caps with release functions. Numeric taxid order resolves equal counts for this reconstruction only. It simulates no FASTQ and assumes identity reference mapping. For an eligible table of N rows, taxon count m and prefix B, support is 1−choose(N−m,B)/choose(N,B). An exact ID can be absent while the genus is represented. The prefix calculation assumes uniform sampling without replacement. It does not describe stratified training or error reduction by itself.

## Pilot observations and exclusions

- On the archived four-caller table, 9 of 16 non-host exact IDs survived weighted allocation at K=16 and 14 at K=100. Candidate sources and their indexes differed. This is a label-support diagnostic.
- Only three non-host taxids recurred across samples. On those taxa the leave-one-sample-out error estimate had mean absolute error 0.0156 for the same taxon versus 0.3644 pooled across taxa. Both use half-count smoothing. The same 3,670 fragments were assessed by four callers. The estimate uses labeled historical data and cannot establish transfer from regeneration to initial reads.
- On 200 synthetic count cells, 400 draws per cell gave a maximum absolute discrepancy of 0.00343 or less in weighted support. The simulation tests the occupancy calculation only. Tiny tail events can have zero empirical variance.
- On 384 archived categorical fits, mean absolute sensitivity error on repeat seeds was 0.0183 for the bounded curve, 0.0470 for the constant and 0.0153 for the empirical budget means. The curve is not the best predictor. The one-point criterion comes only from the earlier CAT stress test.
- On 35 equal-mass controls, 15 violated the rescaling contract in 0.18. With 200 input rows and target 150, scale correction made one cell −49. Omitting nonpositive rows exported 199. The largest-remainder comparison conserved all targets. This concerns the rescale branch, not ordinary weighted concatenation.

None of these observations selects a production default. No large runs are initiated by the scripts.

## Conditional budget pilot

Run `python stress/defaults/adaptive.py results`. The inputs are simulated count panels, with four samples and three callers per block. No reads, private cohorts or production model are used. The four shapes start from equal, inverse rank, inverse square rank or lognormal weights followed by sample-specific perturbations. Each caller can abstain or report a spurious ID. This is a simplified error channel. It omits alignment, reference selection, phylogeny and errors into other true taxa.

Use 80 development and 40 held-out community blocks. All three depths of any one block stay together. The 12 observed features summarize log depth and its spread, assigned fraction, observed richness, mean Shannon entropy, dispersion of entropy between samples and across callers within sample, effective richness, concentration, variance of nonzero relative abundances, between-sample composition variance and mean caller deviation from the sample centroid. Fit standardization only on development blocks. The empirical predictor averages seven nearest development panels per setting. Compare against a common curve and the same predictor using only observed richness and depth. Treat this as a check within the generating families. Single-sample deployments and novel profile families require separate validation.

For true composition p and capped weights w, Q = sum over taxa of p_i times [1 − (1 − w_i)^D]. This is expected mass represented in D iid draws. It is not the fraction of taxa recovered, SAMOVAR sensitivity, or the exact allocation used in the CLI. Keep a setting unless another has at least as high predicted Q and uses no larger K or D with a strict reduction in one. The two budgets are proxies. A deployment needs measured time, memory, false positives and profile error. Do not select a loss margin until after the pilot and before independent evaluation.

On held-out blocks, mean absolute prediction error was 2.98 percentage points versus 12.04 for the common curve and 3.43 for the two-feature model. The latter difference had a descriptive paired block bootstrap interval of −0.49 to +1.42 points (10,000 resamples, seed 42). Retaining 87.3% of choices limits savings. In ten additional paired scenarios, the same 100 IDs and caller error laws were reused across distributions. At K=20 and D=2,000, represented mass averaged 27.35% under near-equal weights and 95.93% under strong dominance. This contrast favors measuring rare-taxon recall alongside mass.

## Table-stage and ISS pilots (649 and 650)

Use the installed SAMOVAR environment in this checkout. From the repository root, set PYTHONPATH to its src directory. Run table_grid.py OUTPUT SEED separately for seeds 1 through 5 in fresh directories on Slurm. Each seed produces 432 cells. Four composition families share error probabilities and perturbations within richness and seed. Observed counts for three simulated callers and four samples are supplied to stage_regenerate_tables. No evaluation labels are supplied to the regenerator. At each setting the table uses the release's concat_weighted implementation with explicit cap and depth. The endpoint is count allocation before FASTA selection. Rare recall means the fraction of the lowest fifth of source taxa represented by a positive count. L1 includes wrong labels. Prefix mass assumes uniform sampling without replacement from allocated counts. These diagnostics cannot establish classification accuracy or effective ISS memory limits.

Slurm 23544 completed all 2,160 cells. At 100 source taxa, a depth of one million and nearly even abundances, raising K from 100 to 300 moved rare representation from 75% to 100%, while mean L1 worsened from 0.224 to 0.351. With strong dominance and the same K values the corresponding proportions were 13% and 42%. At 300 source taxa with K=300, mean represented source IDs were 199.4, 204.225 and 204.225 at depths 10k, 100k and 1M over the four distributions and two input depths. Repeated settings share inputs. These are development observations, not independent evidence for a new default.

For the separate CLI smoke test, submit iss_grid.sh OUTPUT_PARENT FASTQ_DIRECTORY with two cores and an array indexed 0–8. Select a private runtime configuration per job with root set to this checkout and the existing ISS installation. The directory is a prepare fixture only. Regeneration starts from fixed counts of 600, 350 and 50 for three bundled test references. verify_iss.py RUN checks CLI arguments, both Hydra stage settings, the table, reference IDs, library plan and every paired FASTQ header. The synthetic abundance column is supplied manually. Slurm arrays 23539 and 23574 used this design with per-job config copies. Their verification ran as separate jobs. The size cap controls new reference downloads, so the 1 versus 100 MB contrast with cached fixtures is a negative control.

## From allocation to refitting

Run policy.py ROOT with the concatenated summary rows in ROOT/all.csv. It excludes the test seed (and optionally the composition family) from scaling, neighbor selection and pooled tuning. Each predictor minimizes mean table L1 on the training neighbors at one million allocations. The oracle uses the evaluation labels and only bounds the grid. Check rare-label representation before interpreting an improvement in L1.

On Slurm, run bash stress/defaults/recall.sh NEW_OUTPUT RUN... with verified ISS run paths, absolute paths and the same environment as iss_grid.sh. It stages symlinks in a fresh directory, then uses the initial annotation route on regenerated pairs so that the original files and checkpoints stay untouched. Each ISS parent name must be unique after removing hyphens. Use toy databases registered under kraken2 and kaiju. Run python stress/defaults/refit.py NEW_OUTPUT/out/initial_annotations/combined_annotation_table.csv SCORES.csv --audit VERIFIED.jsonl ... --panel A.csv B.csv with JSON lines from verify_iss.py and the two archived initial CATs from the three-label control. This is a fixture-specific regression test. It checks vote and priority totals on that pair of panels. The training input is limited to the two calls, the target and a constant group. Each fit is timed once. The repeated fit time in the result rows must never be summed.

Run size_gate.py on an isolated worker with loopback access. The disposable HTTP server serves only synthetic gzip bytes, with no external data request. It exercises the raw fetcher with stubbed assembly lookup and isolated storage. Run orders.py HISTORY with the archived four-calls.csv and four-map.tsv for the exploratory historical comparison. Selection of priorities on all samples is optimistic. Do not mix the historical tie policy with the current consensus API.

## Paired defaults study 06

The prespecified settings and endpoints are in [panel06.md](panel06.md).
Use a fresh scratch directory ROOT and the configured Kraken 2 installation
including kraken2-build. Use the repository root as the working directory,
export PYTHONPATH=$PWD/src, select its installation through SAMOVAR_CONFIG,
and set BLAS and OpenMP thread counts to one. Run these steps through Slurm.
Use one CPU and 10 GiB per array element. Leave submission concurrency subject
to the scheduler quota.

1. Run python stress/defaults/panel06.py ROOT build for array indexes 0-5.
2. Run python stress/defaults/panel06.py ROOT run for indexes 0-15.
   Run python stress/defaults/compare06.py ROOT ROOT/dev --development.
3. After successful verification run the same trial command for indexes
   16-95 and python stress/defaults/compare06.py ROOT ROOT/summary.
   To change tolerances use a new output directory and --limits 0.01 0.02 0.05
   in accuracy, L1 and rare representation order. Keep the locked results.
4. For historical replay extract src and pyproject.toml from dc68418 into
   ROOT, then run PYTHONPATH=ROOT/src python stress/defaults/bridge06.py ROOT.
   Use absolute paths. Run size_gate.py for the isolated file size checks.
5. Run check06.py for decision checks and check.py for the existing defaults
   tests. Preserve failed job IDs, Slurm accounting, version pins and manifests.

The original block-0 build probed 700 pairs per index after construction.
All remaining builds used the same build function. All-zero and root calls
count as abstentions. Training rows across arms reuse the same per-label
prefixes. Do not sum those budgets as independent observations. Per-arm CPU
and elapsed time include assembling a subset, training, prediction and scoring.
Per-row peak RSS is cumulative within a job. Compare full job RSS separately.

After each comparison export the Slurm batch accounting as resources.psv
next to decisions.csv using sacct -P and the fields JobID, State, Elapsed,
ExitCode, MaxRSS, TotalCPU, AllocCPUS. Run audit06.py ROOT with the same
development switch for provenance, cost and stratum tables. Its Slurm job
ID mapping documents this specific execution. Remap the job IDs for a fresh
submission. The first parser trial 24166 was rejected, since it did not
distinguish root and background labels. It contributes no data.
