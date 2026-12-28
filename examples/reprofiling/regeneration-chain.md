# Regeneration-chain inference — experimental model

Select `--reprofiler regeneration_chain` during `samovar prepare`.
RFC2 remains the default. Each observation represents one fragment. Permuting FASTQ rows
or reordering the same named outputs must leave inference unchanged.

## Two observation processes

Let c identify source annotator, database version, generation mode, library,
taxonomy and rank. Let X be the vector of observed initial calls and H the
unknown original taxon. A source component of X contributes to the requested
abundance of taxon x. A regeneration event draws a reference g from
R(g | x,c), whose known actual taxon is z(g). Its simulated fragments yield
joint calls Y with distribution T(Y | z(g),c). Within a context this gives

    P(g,z,Y | x,c) = R(g | x,c) 1[z = z(g)] T(Y | z,c).

Fit R from distinct selection events, counting a shared selection once.
Fit T from labeled regenerated fragments. A reference serving a million
fragments remains one selection event. Condition on the regeneration design.
It cannot estimate the initial prior from the design frequencies alone.
An evaluation label on an initial fragment is never an input.

For initial reads, assume that the conditional call distribution transfers
within the specified context. Given a separately declared prior π,

    P(H=h | X=v,c) = π(h) T(v | h,c) / Σ_k π(k) T(v | k,c).

The selection kernel explains the reference design and the support for T.
Multiplying this posterior by R(g | x,c) for the same initial call would
reuse evidence. When calls differ systematically by genome, retain a
genome-specific T and require an independent mixture over genomes given h
before transferring it. Without such support, abstain.

A joint observation preserves correlated tool outputs. A repeated copy of
one output supplies no extra likelihood. Zero means explicit unclassified.
Fit only complete joint observations. Abstain on any missing output.
Abstain for all-missing or all-zero calls, an unseen pattern, an unsupported
context, a tied maximum or a posterior below the declared acceptance limit.
An unseen true taxon cannot be identified from these channels alone.

## Two-state check

For a fixed context and two possible joint patterns v and w, suppose labeled
counts are (8,2) for actual A and (2,8) for actual B. With independent
Dirichlet(1,1) row priors, the posterior mean likelihoods for v are 9/12
and 3/12. For equal initial class priors the posterior for v is (3/4,1/4).
For w it is (1/4,3/4). With three v and one w the expected profile is
(2.5,1.5) fragments, or (5/8,3/8). Hard calls at a 0.7 cutoff give
(3,1). At 0.8 all four calls abstain. Retain the posterior and report
hard-call coverage separately. Patterns lacking posterior support contribute
to an explicit unknown bin, keeping the total fragment count intact.

The conditional likelihood of v for A has variance 9×3/(12²×13).
Separately, suppose four independently selected references for request A
had actual taxa A,A,A,B. Under a Beta(1,1) prior the correspondence rate
has posterior Beta(4,2), variance 4×2/(6²×7). Extra reads from those same
references may reduce emission uncertainty but cannot increase the number
of independent selections. With only one selected genome mark generalization
to other genomes as unverified. These two variances concern different
quantities and must never be added as if they were posterior variances of H.

## Model and outputs

Fit one regeneration design per model. The regenerated CAT must retain the
sample, library, requested read identifier and actual truth. The adjacent
`regenerated/.regeneration.json` supplies reference provenance and design.
The saved model retains the source and simulated template information.
Each request has one observed selection. Its identity probability has a
Beta(1,1) prior updated with that single match or mismatch in
`model.correspondence`. This does not estimate a distribution of possible
alternative genomes.

For each actual taxon h, maximize support only over the observed joint
patterns. With counts n(h,v), total N(h) and K distinct patterns, the
likelihood is proportional to the product of T(v|h)^n(h,v). The estimate
is the Dirichlet posterior mean (n(h,v)+1)/(N(h)+K). The CLI uses equal
class priors. Python callers can supply a normalized positive prior to
`RegenerationChain.fit`. Identical channels leave only prior odds.
A single supported class cannot resolve a classification.

Apply requires the same ordered tool configuration, including database paths
(except thread counts), library ID and read technology. File inputs require
the run configuration. An in-place change to a database at the same path
cannot be detected from its path. Keep databases immutable.

`trained_model.joblib` stores the schema, sparse counts, context, prior and
selection evidence. Per fragment, `SAMOVAR_posterior` stores probabilities
and `SAMOVAR_emission_variance` stores the conditional likelihood variances.
`chain/profile.tsv` reports expected and hard counts per sample with taxid
0 for unknown mass. Rejected calls with a valid posterior still contribute
to expected counts. Training holds the regenerated table in memory.
Prediction streams CSV chunks, but posterior computation and output grow
linearly with the number of supported taxa per fragment.

Run `python -m pytest tests/test_regeneration_chain.py` for the two-state
calculation, context checks and saved model replay. These checks do not
establish calibration or transfer to new communities.
