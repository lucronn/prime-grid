# Narrower width bounds from the earlier sieve

## Protocol before extracting any subinterval · December 21, 2026

The eight [coarse widths](gfn_wave_shared.md#prefix-survival-floors)
vary by up to 257,370 bits inside the first group and
by 44,661 to 138,846 thereafter. Even 50,000 recovered bits
per paid job would save about 16 T4-years of direct cost
and roughly 235 jobs through the inverse-height model.
Test narrower groups without redoing the 46-bit sieve.
At a few M4 seconds for one 40-bit replay this is worth
testing. Retain all previous facts about the candidates
and the [all-row calibration](gfn_wave_final.md#conditioning-on-the-final-screen).
Do not claim any new physical labels.

* Split each old measured 46-bit group into 32 slices at
  cumulative floors \(m=m_0+\lfloor j(m_1-m_0)/32\rfloor\)
  for \(1\le j\le32\). If the 40-bit group ends at
  rank c and has \(m_1\) cumulative 46-bit survivors,
  upper-bound the product at 46-bit rank m by the product
  at 40-bit rank \(c-m_1+m\). Reproduce the earlier
  sorted 40-bit digest, archive just the 256 endpoints
  and check the eight boundaries. Compare subdivision
  counts 1, 4, 16 and 32. Use the same 32-way endpoints
  for the coarser cases. Check all tiny configurations,
  include sharpness, and seek failure of linear rank
  interpolation between survivors.
* Reuse the eight positive-excess witness events at the
  same sixteen-tail debit. Write \(u_i=-\log b_i\) for
  the old ten-place floors. For intermediate m use the
  upper bound on average negative log survival
  \[
   u(m)=\min\{1.216,\ .61167+
     \min_i (u_i-.61167)\max(1,m_i/m)\}.
  \]
  Verify the base lies below half of both earlier upper
  masses combined plus the full quarter and log remainder.
  Bound each row by the base plus a nonnegative excess
  whose sum over every \(m_i\)-set is at most
  \(m_i(u_i-.61167)\). Test interpolation by exhaustive
  subsets of small nonnegative arrays. Round rates down
  to ten places, reproducing the original witness rates.
* Keep the previous 17 offsets, earlier unrounded score
  targets, both densities, valuation caps, incident
  weights, shared width price and padded checkpoint
  calculation. Search within 800 jobs of the respective
  coarse caps, checking both adjacent scores. At the
  passing cap price the least expensive passing offset.
  Add one T4-day over the previous three days for the
  extra grouping, its receipts and independent replay.
  Retain the complete screen, retries, proof and audit.
  Require the coarse schedule to reproduce and both fine
  schedules at 32 subdivisions to save at least 15 T4-years
  apiece. Separate the direct price reduction at the
  earlier paid quota from the effect of reducing that
  quota. Compare independent pricing and integer widths.
  Restrict the conclusion to this schedule and model.

## Two bounds from one earlier list

The [40-bit replay](gfn_shift_four.md#inventory-and-the-shared-calculation)
produced the archived digest on 3,717,087 distinct sorted
products. Take the first 3.6 million as before. The [eight
46-bit counts](gfn_wave_transfer.md#measured-removals) include
3,129,803 unresolved survivors. If the mth such product
is at earlier rank r, the \(m_1-m\) survivors still needed
by rank c require that many distinct later positions.
Therefore
\[
                  r\le c-(m_1-m).
\]
This is sharp if all losses in the group occur before
the requested rank. Ranks are one-based. At the 256
[archived endpoints](gfn_wave_quantile.txt), each row
of the file corresponds to one old group. Its digest is
3214cc23807e2a86dbf873e98914850d625966e7342af0af911b6fdf49659da6.
Charge the mth ranked 46-bit survivor the conservative
credit \(B-1-\lfloor2^{23}\log_2(16D)\rfloor\) at the
earlier upper product D, with \(B=333192839\). Smaller
ranks in this slice receive the same credit. The first
and last credits are 898,489 and 118,580 bits. No new
46-bit joins are required. A campaign assigns the groups
when the ordered census is available.

For the [survival witnesses](gfn_wave_shared.md#prefix-survival-floors)
let \(H_1,H_2,J\) denote the verified upper masses and
\(R=1/(2(2^{22}-1))\). Write \(f_{jr}\) for the true
compatible fraction in region j on row r. The negative
log survival of the row is at most
\[
 L_r=(H_1+H_2)/2+J+R+\sum_{j=1}^2 H_j(f_{jr}-1/2)_+ .
\]
The replay checks \(.61167<(H_1+H_2)/2+J+R\) and
\(H_1+H_2+J+R<1.216\). Each \(L_r-.61167\) is nonnegative.
On the previous simultaneous events, for any \(m_i\)
rows its sum is at most \(m_i(-\log b_i-.61167)\),
by the positive-part proof before Jensen. For a smaller
set add arbitrary rows to reach \(m_i\). For a larger
set apply the same bound to its \(m_i\) largest excesses.
This proves the formula in the protocol for every m
simultaneously without new sample tails. In particular
no assumption about the distribution of 46-bit removals
within a slice is needed. The first 13,585 rows have
a conservative .3006252274 floor. The old eight rates
are reproduced exactly.

## Repriced checkpoints

Use the [shared budget and delivery inequality](gfn_wave_shared.md#delivery-after-substitution)
at the finer widths. The increasing virtual costs,
320-million-step vacancy allowance, six upper valuation
caps and dummy domination still hold. Take the same
17 offsets per quota, maximizing score to bracket the
crossing and minimizing cost over passing offsets there.
The comparison is local in the integer cap. Net of
the additional day, at the new chosen offset and the
old cap the arithmetic saving is 14.791062 / 14.935905
T4-years. The same-quota scores are .5001362678867675 /
.5001362181738523. Reducing the paid counts then saves
a further 15.368394 / 15.437295. The same 79-bit
marginals enter both effects.

| Subdivisions per group | Nominal cap | Nominal T4-years | .99 cap | .99 T4-years |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 1,569,989 | 112,759.192304 | 1,585,854 | 113,882.749193 |
| 4 | 1,569,820 | 112,735.669226 | 1,585,684 | 113,859.053884 |
| 16 | 1,569,779 | 112,729.992791 | 1,585,643 | 113,853.343313 |
| 32 | **1,569,772** | **112,729.032848** | **1,585,636** | **113,852.375993** |

| At 32 subdivisions | Nominal | .99 density |
| --- | ---: | ---: |
| Earlier required score | .500088250030704 | .500088407581535 |
| Best at preceding cap | .5000880488406883 | .5000883160503968 |
| Best at crossing, offset −.75 | .5000882701317765 | .5000885351200546 |
| Cheapest passing offset | −.50 | −.25 |
| Selected score | .5000882500666299 | .5000884633236025 |
| Expected missing jobs ceiling | 3.016484 | 3.373550 |
| Width credit | 825,148,097,280 | 828,444,956,368 |
| Extra plain blocks upper | 8,196,297 | 8,245,653 |
| Retry starts | 3,127,114 | 3,158,640 |
| Slow allowance | 1,009,842 | 1,018,656 |
| Initial T4-years | 109,914.471527 | 111,025.939858 |
| Retries | 1,177.881634 | 1,189.756448 |
| Fixed | 119.125625 | 119.125625 |
| Screening and prior days | 1,517.543111 | 1,517.543111 |
| Further grouping and selection days | 4 | 4 |
| Net saving, T4-years | **30.159456** | **30.373200** |
| Saved, percent | .026747 | .026671 |
| Speedup | 1.00026754× | 1.00026678× |

The nominal crossing has only \(3.59\cdot10^{-11}\)
spare probability against the earlier target. These
are conditional prices including the earlier proof,
independent replay, fixed audit and recovery reserves
at the replicated cooperative step rates. No new empirical
hazard estimate. The [opposite rank calculation](gfn_wave_ceiling.md#merged-interval-proof-and-remaining-scope)
bounds the remaining gain from still more width groups.

## Checks and reproduction

The [driver](gfn_wave_quantile.py) checked 4,097 tiny
rank cases, including 1,013 equalities. Linear interpolation
failed on 367. All 37,665 nonnegative subset comparisons
passed. MPFR directed lengths agreed with [independent
Decimal logarithms](gfn_wave_quantile_audit.py). That audit
used the equivalent ceiling on remaining ranks, adjacent
witnesses for the excess, a cumulative sum of disjoint
widths, and differences of the checkpoint distribution.
It reproduced both coarse prices and both fine quotas,
scores and savings, using the archived 256 products and
common incident functions. All 256 widths sum to
119,039,208, and the ten-place rates scaled by \(10^{10}\)
sum to 1,367,662,749,047 in the audit.

A first replay stopped when the interval comparison
tried to distinguish an unchanged witness from itself.
Using the exact old decimal on each flat segment resolves
the equality. The low-priority 40-bit extraction took
3.52 M4 CPU / 3.71 elapsed seconds, peak 295,649,280 bytes.
The two price attempts used 3.35 CPU / 3.44 elapsed
seconds, peak 78,413,824 bytes. The audit used .88 CPU /
.89 elapsed, peak 75,186,176 bytes. No GPU or cloud work.
Drop the census flag to use only the archived endpoints.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_wave_quantile.py --census
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_wave_quantile_audit.py
~~~
