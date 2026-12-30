# Selecting a classifier and recovering a community

The Series 10 majority tests remain unchanged. The two analyses below
have different targets. The first selects one of six programs by expected
correct species assignments per original pair. The second returns species
presence and genome-equivalent fractions. The 32 released communities
motivated the changes. Twelve further communities were scored after the
choices had been frozen. All use the same 1,997-species collection. The
older five-native-index panel has four independent groups, each observed
under two abundance profiles. Its results are kept separate.

## Audit of the released panel

Replaying the installed Metax 0.9.23-beta Illumina settings on the same
SAM files reproduced every classification and profile. At minimum identity
0.97, 60,241 pairs aligned and 30,034 were classified, including 29,945
correct calls. At 0.90 there were 59,237 correct calls and 186 errors,
up from 89. This retrospective change is excluded from all six-way fits.
BLASTN uses the unique highest sum of best mate bit scores by species.
The independent parser recovered all 64,000 decisions. One mate alone
supported 10,258 assignments. Requiring two concordant unique winners
reduced the number correct from 62,054 to 50,588.

Restricting RFC2 to conflicts lost 191 correct calls against voting on
shared indexes and gained 676 on the native panel. Non-conflicts kept
the original vote. A separate rule retained single or unanimous projected
labels and abstained on zero resolved labels. Removing Metax upstream
changed 64,640 training slots out of 3.2 million. Including Metax raised
vote sensitivity by 0.086 points and lowered full RFC2 sensitivity by
1.342 points. Host controls use identical predictions in both denominators.

## Transfer

The selector estimates sensitivity as observed species resolution times
smoothed precision at the closest regenerated resolution vector. It found
a tied or sole leader in 28/32 released and 11/12 fresh communities.
On fresh samples, observed resolution alone gave the same losses, averaging
0.0042 percentage points. Ranking by accuracy on 6,000 unmodified pairs
matched 1/12. Each sample has 2,000 test pairs. The four regenerated
template identities use the same species counts and positions. These
are substitution simulations with full species coverage.

On the fresh panel, matched RFC2 gave mean presence F1 0.9918 and mean
genome-equivalent R squared 0.9891. Voting gave 0.9734 and 0.9779.
Isotonic calibration reduced mean Brier loss from 0.00580 to 0.00561
on mixed-model proposals but slightly reduced both profile metrics.
A threshold of 0.999 produced empty profiles in two fresh and five
released communities. Empty profiles score zero for F1. Their R squared
and Bray–Curtis are undefined. Conditional differences have no interval.
No production behavior or default has changed.

## Records and order of execution

Use the evaluation code with the archived Series 08–10 inputs. Paths are
set externally. The source panel lives under z, the native panel under v
and the new outputs under h. See design11.md and transfer11.md for the
two protocols. For each new arm set v to its own working directory when
using the common run09.sh, calls09.py and fit09.py stages.

1. metax11.py and audit11.py replay and audit the original calls.
   ablation11.py and host11.py create the five-program and host controls.
   rank11.py scores base, native, drop and host using the original v.
2. fresh11.py separates simulation from allocation. augment11.py writes
   four training strata. calibrate11.py saves choices and hashes with no
   query labels. release11.py verifies the ledger and scores the held-out
   calls in another job. The freeze/release job pairs were 27900/27904
   and 27901/27906. split.csv.gz reconstructs the deterministic splits.
   Codes 0, 1 and 2 mean unused, fitted and internal validation. Calibration
   positions are held out across all four strata. Recoding reuses the
   mixture split. equal11.py is an exploratory equal-row control.
3. profile11.py divides pair counts by genome length before normalization.
   Native depth profiles are normalized directly. transfer11.py checks
   unmodified regeneration on previous libraries. summary11.py saves
   paired contrasts and 10,000 stratified bootstrap draws summarized by
   their pointwise percentile limits. Native shapes are averaged within
   groups first. These intervals are descriptive without selection or
   multiplicity correction. Only the original two primary sign tests use
   Holm correction. See panel10.md.
4. resources11.py combines the scheduler export and binary receipts.
   Job costs include setup, program times are nested. Reused inputs have
   no duplicate job. Staged scratch bytes are known copies only. Peak
   scratch usage is missing where no high-water mark was collected.
   Read/write volume never substitutes for peak occupancy. replay11.py
   independently checks all 144,000 calls across three panels while
   separating model fitting and application. Exclude replay jobs from
   analysis costs. package11.py exports decisions, scores, timing, hashes
   and splits for the article without raw reads or alignments.
