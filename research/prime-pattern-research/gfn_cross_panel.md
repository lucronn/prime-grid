# Does a favorable early order profile transfer to later moduli?

## Protocol · December 21, 2026

The [order panel](gfn_order_panel.md) uses one
unresolved sector per prime modulus q. A row
that rarely falls into these sectors might also
avoid those at larger q if the finite range of
D induces persistent correlations. Under fresh
independent residue coordinates the expected
gain after an identical direct screen is zero.
Test the finite-range alternative with no fitting.

* For \(B=2^sD,\ N=B^L+1,\ L=2^j\), give every
  method the direct screen at the **first 44**
  primes \(q=2Lk+1\). With r the odd part of k,
  the sector flag is \(B^{Lr}=-1\bmod q\). For
  \(r>1\) add \(\log(r/(r-1))\) rounded to the
  nearest multiple of \(2^{-30}\) on that flag.
  Take the **lowest** sums. A flag at r = 1
  would have failed the common screen. This is
  the old local log penalty before observing the
  common direct result. Keep all earlier survivors
  eligible, including ones scoring poorly.
* Use every odd D from 32,769 to 49,151 at
  (s,j) = (22,4) and 49,153 to 65,535 at (24,5).
  These are disjoint from the two [preceding
  phase sets](gfn_phase_rank.md) and [sign
  sets](gfn_witness_rank.md). Reserve (20,6).
  Verify every new survivor by the deterministic
  Proth order criterion and replay every positive
  with a second power. Validate the order flags
  against direct powers on a prefix. Compare
  with extending the common sieve by the next
  44 eligible primes on the same D. Charge
  selected powers, replay, feature and screen
  preparation and report discarded-label cost.
* For physical screening use all 105,634 archived
  four-prime products at (53,22), taking only
  the 92,048 common survivors through 32 bits.
  Reuse of the phase archive makes this exploratory.
  Target survival through 44 bits. Recheck digest,
  direct exclusions and common mask. Use 40 bits
  as the additional direct control. Recompute
  the real score from prime-axis tables, compare
  to naive powers, and use a random permutation
  of the assignment of axis signatures to odd
  primes as a negative control. Freeze the
  assignment across q. Reuse only archived marks
  for measuring the two survival outcomes.
  Keep the separate variable-shift archive and
  the ordinary-D sample for future transfer.
* Ties use a common uniform order drawn by NumPy
  PCG64 with seed 20261221454+j. Use its first
  random vector for ties and random ranking, then
  its permutation for the archive control. Form
  consecutive groups of 256 eligible D, merging
  a last group smaller than 128 with its predecessor.
  In each group take floor of 30% on each arm,
  leaving any unfilled slots idle. Include the
  lower-D size control. Freeze selections before
  labeling or comparing hits. Primary lift divides
  hits by the exact mean in matched uniform samples.
  Use 9,999 within-group shuffles via hypergeometric
  draws, then 9,999 paired group bootstrap draws.
  On the physical archive also remove every axis
  in turn, keeping selections fixed and recomputing
  the null expectation at the retained group sizes
  and quotas. Row-level shuffles are diagnostics
  given the shared prime axes.
* Require 1.10× on **both** prime sets and 1.02×
  on physical survival, one-sided p below .025
  and 95% lower limit above one on each. Require
  at least the deeper screen's hit count on both
  prime sets and higher yield than the permuted
  axis control with every deletion lift above one
  on the archive. Any failure retires the rule.
  Use single-thread M4, no new cloud or device run.
* A separate raw-input check by the agent found
  quadratic signatures unique by the first 32
  prime moduli. Reproduce the signature counts,
  derive the rank and complete-period covariance
  restrictions, and check the latter by small
  exhaustive examples. These checks use no labels.
  Unrestricted lookup on this finite list is
  outside the frozen experiment.

## No transfer between the screened and later moduli

The order profile lost to both ordinary screening
and random selection on the two fresh prime sets.
At the target size its measured survival lift was
.99876×. Retire the rule. The [replay](gfn_cross_panel.py)
confirmed all three results with the same fixed
integer weights and no training.

| (s,j) | Common / deeper survivors | Positive | Slots | Order / random / deeper / size hits | Expected | Lift and 95% interval | Shuffle p |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| (22,4) | 3,914 / 3,604 | 151 | 1,163 | 40 / 47 / 55 / 42 | 44.878 | .891 [.703, 1.107] | .8351 |
| (24,5) | 3,552 / 3,255 | 75 | 1,055 | 16 / 23 / 24 / 21 | 22.272 | .718 [.421, 1.025] | .9618 |
| (53,22), 44-bit survival | 92,048 / 74,589 | 67,920 | 27,327 | 20,139 / 20,226 / 24,900 / 20,138 | 20,163.922 | .99876 [.99309, 1.00435] | .6694 |

The lower-D control uses the first quota in each
stratum. The 15, 14 and 360 strata gave central
shuffled ranges of 34–56, 15–30 and 20,044–20,284.
Prime recall was 26.49% and 21.33%, leaving 111
and 59 primes unselected. On the archive the
order list retained 29.65% of deeper survivors,
missing 47,781. Permuting the 160 constituent
prime assignments gave 20,112 survivors.
Removing one constituent everywhere while holding
selection fixed gave lift .996911–1.000262,
above one in only three of 160 deletions.

The common and deeper cutoff primes were 5,569
and 11,969, then 11,393 and 25,153 respectively.
All 226 small positives passed the independent
Python power after the [GMP order decision](gfn_witness_choice.md).
An agent used the two products of 44 primes
for the eligibility tests, Decimal weights and
FLINT primality on all 4,978 distinct selected
inputs across the arms. GMP confirmed all 151
positives found in that union. A separate agent
reproduced the archive selection, direct
exclusions, placebo and all control yields.
The common mask matched the 32-bit cut on the
[archived marks](gfn_bases.md), including direct
powers for all 37,714 recorded exclusions through
44. The 67,920 survivors have no primality
classification from these screens.

### Complete periods and unique quadratic signatures

Under the uniform model, conditional on passing
one earlier direct check, the unresolved sector
has fraction \(L(r-1)/(q-L)\). This varies across
q. For unrestricted odd D over a complete period
of any finite set of odd primes, multiplication
by \(2^s\) is invertible and the coordinates are
independent by CRT. Conditioning on early passes
still leaves later coordinates uniform. The same
argument applies to *any* selector measurable
only from those early residues. Our quartets
are a highly restricted finite support.

For \(q\equiv1\bmod2^{23}\), quadratic reciprocity
and \((2/q)=1\) give
\[
 (B/q)=\prod_{p\mid D}(q/p)
\]
on squarefree D. The four constituent signs thus
combine by XOR in binary encoding. The 160-column
incidence differences have rank 159 over the
binary field, the entire even subspace. The
44-bit signature differences have rank 44.
The first run compared the literal representatives
of minus one at different moduli. Its guard
stopped the archive check. Comparing the signs
after normalization gave agreement in every case.

| Initial sign bits | Distinct raw signatures | Largest group |
| ---: | ---: | ---: |
| 16 | 52,610 | 10 |
| 24 | 105,307 | 3 |
| 30 | 105,628 | 2 |
| 31 | 105,633 | 2 |
| 32 | 105,634 | 1 |
| 44 | 105,634 | 1 |

An unrestricted fitted function on 32 signs
can encode an arbitrary answer for every raw
quartet. That much resolution does not establish
out-of-sample predictive power. For example, a
later quadratic sign is an affine function of
the first 44 on the raw list exactly when its
160 axis bits are in their span enlarged by the
all-ones vector. This follows by taking differences
and using the one-dimensional orthogonal complement.
The affine constant must be zero since all
quartets have even weight.

There is a second null over the **later modulus**.
Take k uniformly through a complete period with
fixed parity and \(q=1+2Lk\) coprime to the 160
axis primes. Then the 160 signs of q on those
primes are independent fair bits. The affine
condition has probability \(2^{-115}\). For
distinct four-element subsets D and E their
sign monomials have zero covariance since the
symmetric difference is nonempty. Thus a fixed
m-row subset has variance \(1/(4m)\) for its
fraction satisfying the required quadratic
sign \((-1)^k\). The driver checked orthogonality
of all 35 four-element monomials on seven axes
over all 128 sign vectors. Higher products can
be dependent when every axis occurs evenly.
These results assume uniform unit classes and
do not assert equidistribution of the finite
prime band. The sign is only a necessary condition
for a hit at a prime q.

### Costs and reproduction

For the physical list, the [implementation](gfn_cross_panel.py)
raises each constituent and the shift once per
modulus, then combines the four table entries.
Reducing after each multiplication fits uint64
because \(q<2^{32}\). The first 128 surviving
scores in every set matched direct powers.
The two small sets cost .293324 and 1.581451
CPU seconds to label in full including .093149
and .307498 for positive replay. The order
profile and selection added .028391, .023803
and .031394 seconds respectively.

| (s,j) | Order / random / deeper / size CPU seconds | Order / deeper seconds per hit | Discarded order labels, seconds |
| --- | ---: | ---: | ---: |
| (22,4) | .149336 / .125434 / .148306 / .123103 | .003733 / .002696 | .209500 |
| (24,5) | .489135 / .497602 / .517339 / .479703 | .030571 / .021556 | 1.140767 |
| Archive | .157481 / .129318 / .130075 / .126849 | .00000782 / .00000522 | 0 |

The archive times include rebuilding the common
mask. The deeper arm accesses prepaid marks.
The original through-44 computation reported
3.45033 seconds. No new physical primality test.
SHA-256 in order for the two little-endian uint32
(D, flag) arrays and the three sorted uint32
arrays of D selected by the order score

~~~text
f0c4b433e62b17bd38fabdc4d75268c7ecd98031e906f90012c58025d63fb861
19454f697d95f5c588a9cfa69c6272b5d5e05d5b60e3505830afceaa0aad7144
084f1046ee853552dfab13c665b99a9449f1259bd1779c94e337fb4454f2277f
9723820bc394a3a9db1fb4cc42d7f175b1200153fa3f48ceb142ce5450ad9eaa
f37bd726e4df8557798cf6cfb54d286be64a06b978900b12689dccee228e4240
~~~

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_cross_panel.py
~~~

Two low-priority M4 invocations including the
guard stop used 5.31 CPU and 5.52 wall seconds,
peak RSS 169,558,016 bytes. The independent
small and physical evaluations used 2.36 and
.44 CPU seconds. Initial fingerprint and rank
checks used .49 and .16 CPU seconds. No new
GPU or cloud work. Retain [the mixed reference](gfn_witness_budget.md)
and [pooled sensitivities](gfn_coded_live.md#matched-cost-results).
Next exploit multiplicative structure directly
by constructing a complete two-list family
with enough distinct inputs for shared screening.
