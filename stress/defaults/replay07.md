## Replaying series 07 on CTLab

Use a fresh output directory W, the 0.18.1 experimental checkout and the
series 06 work directory P. Run from the repository root with its configured
environment. Submit all steps through Slurm. Pin the Python numerical
libraries to one thread. Use a single task, one CPU for the transfer job,
and sufficient node-local temporary space for two copies of the index files
and the generated pairs. Thread controls require 12 CPUs. The table below
gives script arguments after stress/defaults/. Repeat the rows over the
specified array indices i. Wait for all prerequisites and inspect exit
status before consuming outputs.

| Stage | Script and positional arguments | Inputs and notes |
|---|---|---|
| Table controls | modes07.py P W now | Repeat with old and source tree at dc68418 on PYTHONPATH. |
| CPU | speed07.py READS TOY_DB W/speed-now.csv | Existing one-million-pair ISS fixture, toy Kraken and Kaiju. Repeat on older tree. |
| Public CLI | cli07.sh W INPUT ISS | Slurm array 0–11. Use the existing input fixture and PE library. The ISS and ART controls need external simulators. Use separate output paths for retries. |
| Settings and QC | control07.py W now 0 1 4, then control07.py W full 0 1 2 3 4 5 | Set SAMOVAR_CLI_ARRAY to the current array ID (archived value 24569). Length-only replay uses length07.sh with p set to P. |
| Development | grid07.py W build i, then grid07.py W run i | Build 0–11 before cells 0–71. Save all cell outputs. |
| Development checks | control07.py W correct, history07.sh | Historical model uses p=P, w=W. Use the prior source tree only for the historical step. |
| Policy | choice07.py W W/selection | Compare policy.json with policy07.json. Optional final arguments are three nonnegative margins in the documented order. |
| Sensitivity | saturation07.py W, representation07.py W | Generate saturation.csv and representation.csv. |
| Reference inventory | lineages07.sh, catalog07.py W | Set w=W. The processed reference store, taxonomy and local software must be available. Check versioned labels and digests before comparison. |
| Source screen | origins07.py W scan i, then origins07.py W join | i=0–11. Native overlap uses origins07.py W native DBROOT. |
| Freeze source roles | reserve07.py W, then reserve07.py W i, then reserve07.py W check | i=0–11. Use reserved/catalog.csv for source labels. The index masks remain unchanged. |
| Build masks | catalog07.py W i | Use eight CPUs per build, i=0,1 for masked indexes and 2 for the intact control. Verify seqid maps. |
| Transfer | transfer07.py W c6 c7 c9 c10 c11 i | i=0–5, 30 GB per task. Supply CLI case directory names relative to W in array-index order. |
| Sensitivity | breadth07.py W i | Run only after corresponding transfer job i. Use 26 GB per task. |
| Verification | labels07.py W, audit07.py W W/results | Add Slurm accounting in W/accounting.tsv before audit. Use a new results directory. |

Do not reuse development observations as an independent validation set.
A change to the catalog, taxdump, simulation or model requires a new series.
Precomputed reports in the manuscript bundle allow table verification without
any local sequence store. The historical sources are needed only for controls.
