# SAMOVAR methods

This project-level overview describes methods present in the current source tree. It is distinct from the run-specific `methods.md`, `methods.tex`, and `methods.tsv` generated from the tools selected by `samovar prepare` / `samovar methods`; those files record a particular run.

## Pipeline and data boundaries

A typical supervised workflow annotates initial reads, derives abundance tables, generates candidate training tables and simulated reads, annotates those reads with known truth, trains a read-level reprofiler, and applies it to the initial annotations. Independent sample-level profiles and their correction are separate from per-read predictions. Optional assembly/MAG and comparison stages use their own contracts. The configuration and artifacts of a run establish which stages actually ran.

SAMOVAR keeps taxonomic calls, features, confidence, profiles, and truth distinct. Per-read identity is `seq`; taxonomic outputs use `taxID_*`, and numeric features use `feat_*`. Regenerated `true` labels are supervised targets, not predictors. Missing truth is not a measured zero and is not copied into SAMOVAR predictions. Sample profiles retain typed metadata such as taxonomy, rank, unit, basis, and normalization. Imported tools implement the corresponding stage contracts; their registration does not redefine those data semantics.

## Read-level scoring

For true label `t` and predicted label `c`, let `n[t,c]` be the number of reads in that cell of the confusion matrix, and let `N = sum(t,c) n[t,c]`. Exact per-read accuracy is

`accuracy = sum_t n[t,t] / N`.

The historical per-read score named `f1` is closed-set accuracy, not macro-F1. Standard macro, support-weighted, and micro precision/recall/F1 are also available. Macro-F1 gives each taxon equal weight; weighted F1 weights by true support; micro-F1 aggregates decisions. Feature columns are not taxonomic votes. When usable truth is absent, truth-dependent scores are unavailable rather than zero.

## Sample-profile scoring

For presence profiles, let `P` and `R` be the sets of taxa with positive predicted and reference abundance. The implementation reports precision `|P ∩ R| / |P|`, recall `|P ∩ R| / |R|`, F1 `2|P ∩ R| / (|P| + |R|)`, and Jaccard `|P ∩ R| / |P ∪ R|`.

For compatible quantitative profiles represented as fractions `p_i` and `r_i`, it reports

- `L1 = sum_i |p_i - r_i|`
- `Bray-Curtis = sum_i |p_i - r_i| / sum_i (p_i + r_i)`
- `R² = 1 - sum_i (p_i-r_i)² / sum_i (r_i-mean(r))²`

Profiles are aligned and validated for compatible metadata before scoring. Undefined denominators, zero-variance truth, missing truth, and presence-only truth remain unavailable with reasons; quantitative metrics are not inferred from presence data. Unclassified quantitative mass is retained where required, while unresolved labels are not silently assigned another taxon.

## Read-level re-profiling

Built-in classifiers train on regenerated annotations with `true` as target and exclude `seq` and `true` from predictors. Numeric and categorical feature preprocessing is saved with the model and reused at prediction, including chunked prediction. Predictions include a taxid and confidence.

The default `rfc2` is an 80-tree random forest with minimum class support one and a confidence refusal threshold of 2/3; refused predictions are taxid `0` with a reason. It uses cuML/CUDA when supported and otherwise CPU. `random_forest` uses 100 trees; `adaboost` uses 100 estimators; explicit `ensemble` fits both and selects the higher hold-out accuracy; `linear` is logistic regression. The default is not `ensemble`. Some built-in prediction paths apply unanimous non-zero taxonomic-vote precedence; `rfc2` applies its abstention rule instead. Imported models should not be assumed to implement either built-in policy. No usable trained model means no SAMOVAR prediction.

## Community and table regeneration

Implemented table-generation options include direct preservation, bootstrap, VAE, GLM, CAMISIM table generation, optional samovaR, and imported generators. They do not share a single statistical model: `direct` preserves source tables, while generative modes synthesize tables according to their own methods. Table sample counts and read depth are different quantities.

Read simulation uses the selected simulator, references, library configuration, and seed. Those run-specific values and artifacts—not this overview—establish the exact generation procedure used.

## Sample-level profile correction

Profile correction is separate from read-level re-profiling. `profile_ratio` estimates per-profiler, per-taxon truth-to-prediction abundance factors on regenerated profiles and applies them to initial profiles. `profile_joint` fits non-negative weights across independent profiles against regenerated quantitative truth. It cannot create a taxon absent from every input profile; its coefficients are not confidence estimates. Both require compatible profile inputs and preserve model metadata.

## Assembly and MAG identity

The assembly annotator composes assembler, gene-caller, binner, QC/combination, taxonomy, alignment, quantification, and read-assignment contracts. `homology` uses tetranucleotide composition to match MAGs across runs; this is not ANI. `map-initial` maps reads to a frozen initial MAG reference. MAG labels establish identity only within their catalog; labels from independent catalogs are not equivalent by name alone.

## Scope

`CONSTITUTION.md` records agreed target behavior and explicitly is not proof that every capability is implemented. Check current source, contracts, tests, and `DESIGN_GATES.md` before claiming a gated or proposed method is available. The generated per-run methods report is authoritative for the tools and citations selected in an individual run.
