# Decisions on operating defaults · 29 December 2026

This is the disposition of the audit, not a release changing scientific
defaults. The software column refers to the experimental checkout at
dace19f. The study column describes the settings to freeze for the next
comparison. The two settings that change together in the study are a
candidate pair. Do not assign their joint effect to either parameter alone.

| Item | Software | Study decision and basis |
|---|---|---|
| 648 · regeneration | concat_weighted | Keep for one compatible pooled community. Mean Bray–Curtis error to the pooled input was 0.00114. Use direct when separate profiles are required. |
| 649 · depth | 1,000,000 pairs | Explicit 100,000 per training community together with cap 200. Mean loss 0.390 points against 300/1M in Series 07. 300/10k missed two limits. |
| 650 · breadth | max_genomes 100 | Explicit 200. At 140 sources with full coverage, mean retained parents at fixed depth increased from 99.75 to 139.50. Increasing the cap cannot recover absent references. This is a label limit before reference selection. |
| 651 · rescaling | off | Keep off. Weighted allocation already sums to the requested depth. Treat export correction separately. |
| 653 · reads | ISS, nominal 150 nt | Keep simulator profiles. Record observed mate lengths. An ISS HiSeq request for 150 produced 126. A fixed synthetic library used for tool comparison is a separate input control. |
| 654 · simulation truth | parse-genome | Keep actual resolved source and one label per paired fragment. Missing simulated truth invalidates the run. |
| 655 · callers and scheduling | one core, generic ceiling eight | Declare each caller and its database. Request cores per Slurm job. Per-tool ceilings and available RAM still apply. The 50k test covered only two callers and cannot select a universal panel. |
| 656 · model | RFC2, 80 trees, threshold 2/3, built-in importance | Keep. Removing abstention increased off-source calls. Use a single CPU for fitting and seed 42. No selection from importances. |
| 657 · reporting | scores only, OPAL off, show_top and metrics_sample zero | Retain complete numerical results. Do not tune on a displayed subset. |
| 658 · RAM | automatic fraction 0.85 unless overridden | Keep. A Slurm allocation and the largest resident index bound concurrency. Report MaxRSS separately from tool time. |
| 660 · QC | empty initial and generated filters | Matched, unfiltered pairs here. Filtering changes composition when quality depends on taxon. Use retained pairs for truth after any future QC. |
| 661 · export | logistic | No export correction in the comparison. It improved only 122/144 caller-by-setting profiles and is distinct from initial calls. Pin rank, basis and taxonomy before applying it. |
| 662 and 139 · storage | reuse and compression on, configured location | Keep. Pin local source digests and taxdump. Build separate study indexes, leaving shared releases unchanged. |

## Guard and limits

[Series 06](panel06.md) and [Series 07](panel07.md) supply the paired
experiments. Refer to [the signed-off limits](policy07.json) for the frozen
07 experiment only. Neither its failed 300/10k candidate nor the successful
mean at 200/100k validates an automatic policy. In the 12 transfer settings
330–632 labels appeared and all required explicit entry. At 200/100k, one
uniform bacterial profile lost 1.055 percentage points and added 0.0209 to
L1. Use the higher budget as a sensitivity check when the allowable loss is
smaller. The reference scripts and configuration preserve the operational
checks for 654, 657, 658, 661, 662 and 139. These are engineering constraints,
not fresh comparisons claiming scientific optimality.
