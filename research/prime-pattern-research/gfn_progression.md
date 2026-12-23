# Whole-grid high-band screening on the shift-four list

## Protocol, December 21, 2026

Test whether one parallel join for every admissible q on
the [old shift-four list](gfn_shift_four.md) can replace
the projected charge carried over from two independent
bases. The [new list](gfn_shift_seven.md) lost its gain
at the matched phase difference. Keep the old 3,600,000
ascending bases, all eight price prefixes, 79-bit
comparison, updated original step and boundary prices.
Seek a real reduction in full tests at equal modeled odds
through deeper screening, retaining all supply, proof,
recovery, verification and fixed charges.

* Verify the nested supply floors .466 times 79/b for
  b from 79 to 86, conditional on the existing prescribed
  signs and independent higher lifts. Use 1,048,576
  harmonic proposals with Python Random seed 20261224113,
  exponents 16 through 61, and PCG64 20261224114 for
  16 ranks per retained k and ascending prefix. Each
  prime position has unconditional proposal probability
  1/(46k). Use that same factor 46 for each nested
  upper mass. Require the .521 sign threshold with
  simultaneous KL and log-bet risk at most 1e-10.
  Reproduce the earlier 40-bit digests. The depth-specific
  prime probability remains a heuristic proportional
  to b and inversely proportional to bit length.
* Use all 2,400 by 2,400 pairs and signed reciprocal
  powers at admissible q equal to 1 plus k times 2^24.
  Check host arithmetic with independent powers and
  edge cases, including q just below 2^86. Keep the
  small-prime mask, Euler gate, all matching tags,
  complete chains, exact confirmations and overflow checks.
  Require independent audit over aligned blocks and
  positive controls at every width. No full prime test.
* Measure whole windows at the low and high ends of each
  band from 73 to 86, alternating sweep direction. Use
  at least 2^19 raw positions per timed window, and
  two longer interior windows at 79 and 83 bits. Time
  transfers, gate, compaction, both axes, assembly, hash
  lookup, confirmation and output. Require success on
  every control. Permit one short supervised zero-balance
  T4 run with immediate release. Treat the larger time
  per raw position across all measured windows, plus
  25%, as the primary projection. Test twice that price
  and keep the existing through-72-bit charge. Report
  both densities, both adjacent quotas, peak memory,
  limits of timing transfer and any failed checks.
  Compare to 117,183.784 / 118,352.075 T4-years at 79
  bits including all costs. Require at least 1% projected
  saving at each density under both price scenarios
  and fewer primary tests before advancing this approach.
  Sustained rates and an actual deep census remain
  independent questions.

## Additional tests after the first T4 run

The preliminary maximum of 60.845322 ns per raw position
suggests 83 bits at a 25% premium. The first receipt has
only .926 s of timed work and exercised ordinary negative
confirmations. Three reviewers flagged the original 32-bit
result counters. Test a revised implementation on one
additional short supervised zero-balance T4 allocation.

* Replace the event counters and output index by 64 bits.
  Verify every raw pair hit on the entire 41 and 42-bit
  bands with independent CPU arithmetic and compare sorted
  triple hashes, actual unique eliminations and eight
  ascending prefix proportions. This ratio of screen
  depths (42/40) is close to the planned 83/79. Require
  exact agreement, including ordinary positive confirmations.
  Report observed removals and the deviation from 1−40/42.
* Use the same 14 audit windows. Test fresh disjoint
  interior windows of 2^22 raw k in every band, then
  64 consecutive windows of 2^22 k inside the 83-bit
  band. Include all launches and transfers in the window
  prices. Require a clean result, no counter overflow and
  reuse the larger worst price across both receipts,
  including isolated outliers. Record any price reversal.
  Check independent full counts on the seven odd-width
  interior windows and the first and last extended windows
  using the host sieve and integer Euler criterion. The
  last check may use one fixed 8192-k audit subinterval
  instead for untimed verification on the Mac.
* Keep the same job and proof policies. Explore paying
  for a subset of the original 79-bit test list after
  finding actual additional divisors. This would avoid
  any need to recalibrate the conditional prime rate
  after the 79-bit screen. Retain the original incident
  budgets and charge any possible overflow loss.

## Outcome

The two T4 runs give a new price for the screen. The extra
41- and 42-bit factors rule out **172,054 distinct candidates**
on the real 3.6 million list. At the much higher proposed
depth, allowing only exact composite deletions from the old
test list gives a **projected** saving of **4.1832%** at
the original discovery threshold. This uses the earlier
assumptions about prime density and higher residue classes.
The winning prime and the full deep census remain open.

## Shared arithmetic and verification

Set \(L=2^{23}\), \(N=(16xy)^L+1\). Each prime divisor q
is odd and the order of \(16xy\bmod q\) is \(2L\), hence
\(q=1+2^{24}k\). For such a prime, two is a square.
The [GPU gate](gfn_progression_gate.cuh) sieves the small
odd primes below 8,192 in 8,192-position blocks, then
requires \(2^{Lk}=1\bmod q\). This retains every possible
prime in these bands. A passing composite costs extra work.
Each seed is a unit since every seed prime is at most 2,017.
Thus the [join](gfn_progression.cu) can compare
\[
 x^L \equiv -(16y)^{-L} \pmod q .
\]
Every match has to pass a direct power on the original
base. This gives a proper divisor even for composite q.

The [arithmetic](gfn_progression.cuh) uses three 29-bit
limbs and Montgomery scale \(2^{87}\). For an odd seed p,
compute \(t=-q^{-1}\bmod p\). The integer \((1+tq)/p\)
is the inverse of p modulo q. Divide low word first with
four Newton doublings from p modulo 8. One designated
right factor carries the 16. The [table builder](gfn_progression_t4.py)
uses 255 left and 385 right seed powers including 80 scaled
ones. With 6,386 assembly products this costs
\(640\cdot24+6386=21746\) Montgomery products per join,
plus the gate, seed inversions, tags and confirmations.
One block of 416 threads handles a full 2,400 by 2,400 grid.
All 2,048 bucket heads and the full link chains remain
available. The 31-bit affine tags only schedule direct checks.

The first build's 32-bit event counters could wrap on a
sufficiently dense window. The revised build uses 64 bits
for all three counters and the insertion index. A window
can contain at most \(2^{22}2400^2<2^{45}\) events.
The separate output buffer holds 524,288 hits. Excess
output invalidates the entire window. A production service
would need to split and replay it. Empty gate results are
valid. Explicit device allocations sum to 42,092,556 bytes
in the revision, excluding driver and context. Device peak
RSS was unavailable.

The revised [host replay](gfn_progression_replay.py)
checked all 144,000 Montgomery keys at 30 positions against
Python powers, including both shallow bands and all upper
edges through 86 bits. UBSan passed, SHA-256 of the
little-endian three-word keys
**67f554826dc75aae3c35953d612dfc5e85d7c91ee0ea3ef640db878b71028772**.
Separate checks covered 35,710 arithmetic cases, 107,130
tags, 26,570 seeds and 1,236,992 sieve flags.
Both devices' audit runs matched the full passing-position
and key fingerprints at the 14 widths, with 28 injected
true hits and 14 forced false tags per run. The independent
gate replay checked all 30 pilot windows, the seven odd
interior widths and both ends of the extended run in full.

## Exact eliminations

The [CPU census](gfn_progression_transfer.py) generated
4,693 and 9,127 progression primes in the two bands, with
independent primality checks, a batch inverse, a direct
23-square check per hit and five full Python reference joins.
The GPU used the same gate and join as the high-band test
and independently confirmed every positive on the host.
At this depth a composite q giving a hit would have a prime
divisor below \(2^{21}\), impossible by the order condition.

The two implementations gave the same counts and 64-bit
fingerprints. Sort the triples (k, zero-based x index,
zero-based y index), start h at zero per band and update
\(h\gets((h\mathbin{\mathrm{xor}}v)1099511628211)\bmod 2^{64}\)
for each successive integer v.

| Bits | Raw pair hits | Fold |
| ---: | ---: | --- |
| 41 | 143,056 | 6db38a81469650ba |
| 42 | 139,258 | 0301fe4ff034a0a5 |

The CPU reconciled the triples with the distinct ascending
40-bit survivors. Repeated hits, repeated products and
products outside the list explain the difference between
raw and distinct counts.

| Prefix | New at 41 | New at 42 | Removed | % removed |
| ---: | ---: | ---: | ---: | ---: |
| 500,000 | 12,320 | 11,623 | 23,943 | 4.788600 |
| 1,000,000 | 24,583 | 23,145 | 47,728 | 4.772800 |
| 1,500,000 | 36,720 | 34,856 | 71,576 | 4.771733 |
| 2,000,000 | 49,039 | 46,562 | 95,601 | 4.780050 |
| 2,500,000 | 61,338 | 58,028 | 119,366 | 4.774640 |
| 3,000,000 | 73,636 | 69,676 | 143,312 | 4.777067 |
| 3,500,000 | 85,894 | 81,419 | 167,313 | 4.780371 |
| 3,600,000 | 88,374 | 83,680 | 172,054 | 4.779278 |
| All 3,717,087 | 91,334 | 86,459 | 177,793 | 4.783127 |

The selected list has 3,427,946 survivors. The observed
fraction exceeds \(1-40/42\) by .017373 percentage points.
The prefixes overlap. This checks physical performance at
small factors, leaving the deep removal rate unmeasured.
For example, \(D=52{,}102{,}375{,}109\) has divisor
1,467,469,529,089 of \((16D)^L+1\), and \(D=52{,}106{,}710{,}936\)
gives divisor 3,423,810,355,201. The first new k per full-list
product as little-endian uint32, zero if absent, has SHA-256
**fefbb3ae472dfdf607ef878263494a0aa024e24d7b71f1e950555dd7d7c30c69**.

## T4 receipts

| Measured quantity | Pilot | Revised |
| --- | ---: | ---: |
| Timed high windows | 30 | 78 |
| Raw k | 23,068,672 | 327,155,712 |
| Passed small primes | 2,872,283 | 40,731,239 |
| Full joins | 837,964 | 11,510,749 |
| Direct checks | 2,254 | 30,676 |
| Ordinary high hits | 0 | 0 |
| Timed seconds | .925596836 | 11.910115101 |
| Pooled million k/s | 24.923024 | 27.468728 |
| Slowest million k/s | 16.435117 | 15.055917 |
| Setup seconds | .334885 | .360699 |
| Build / trial / lease seconds | 5.165 / 1.381 / 17.657 | 5.564 / 16.132 / 31.477 |
| Estimated / metered CU | .006474 / 0 | .011541 / 0 |

The first 73-bit window was slowest both times. The maximum
increased to .278581776 s per 4,194,304 k or **66.4190712 ns/k**.
All windows include counts, kernel launches, transfers and
result handling. The extended 83-bit region covered
268,435,456 k in 9.619075819 s or 27.906575 million k/s.
The two direct-check counts compare to 2,247.59 and
30,874.23 for uniform accidental tags. High-band positive
throughput remains unmeasured. The extra low bands and
injected controls are outside the timed high windows.

Both used a Tesla T4, CUDA 13.0.88 build 36424714 with
g++-13, sm_75, zero spills and zero local storage. Gate and
join shared storage were 17,412 and 30,080 bytes per block,
with three and two resident blocks per multiprocessor.
Registers per thread were 42 and 70 in the pilot, 42 and
60 in the revision. Both leases closed at zero balance and
the final status showed zero assignments.

| Attempt | Report SHA-256 |
| --- | --- |
| 1b149d30316445f0932c83edc979e0d4 | d584f330667d1d8281c74d7cf2b7d8b6a1341a8055382562c1f4db96a0975e0d |
| 8ef042f72cb44c8c82ed59a4e4f17b99 | 92b4ee31f1bb0dcde7e2eb1671fe2777adc17cc28414f4669616f5e460940fc2 |

The SHA-256 of the sorted JSON source manifests is
**88dd58a02d3d74f316dc8f495b5ba5744b6b4ab09c941c38f747a6923523c3b1**
and **66cf1db7c83543d4b5413f3ee60502cf018f03da1d8e80c1218efc05e7b5aa2b**
respectively.

## Retaining the original discovery model

Fix the ordered, price-trimmed 79-bit list before examining
any later divisibility outcomes. Preserve the original
positions and [incident checkpoints](gfn_prefix_recovery.md).
Mark exact composite hits as zero-work jobs, with zero
incident cost. No replacement can enter the list. The first
prime and its original index are preserved whenever execution
finishes. Budget failure at a new survivor cap gets a separate
debit. For the cap proof only, pad any shortage to n with
unused distinct labels among the first 3.6 million. Their
later divisibility is well defined even if they already
failed a gate. This dominates actual work.

Use the [prescribed signs](gfn_sign_prefix.md) with fresh
independent higher lifts per progression prime after 79 bits.
For \(K=2^{55}\le k<2^{b-24}\), let \(H=\sum 1/k\) over
prime q. Define \(f_i\) as the fraction of H satisfying
\((D_i/q)=(-1)^k\). The hit probability on a match is
\(1/k\), zero otherwise, by primitivity. Individual removal
probability is at least \(1-\exp(-H f_i)\). The lift law is
a model for deterministic arithmetic.

### Estimating exposure simultaneously for all large sublists

The [sign sampler](gfn_progression_marks.py) uses 1,048,576
proposals with Python Random 20261224186. Pick the exponent
55 through 58 uniformly, then k uniformly in its dyadic
interval with lower end a. Keep with probability a/k and
require prime q. The unconditional mass is \(1/(4k)\),
also for the 82-bit subset. Conditional on the count m
within a depth, the retained observations there are
independent harmonic draws. PCG64 20261224187 picks
\(s=32768\) independent row ranks with replacement.
Each row counts sign matches over all retained positions.
The implementation uses quadratic reciprocity and XOR,
with 84,562 direct Jacobi comparisons. A second calculation
using trial division and 7,872,992 direct Kronecker symbols
reproduced all the counts, positions and rank hashes.

For the full \(C=3600000\) rows let
\(A=E_i[(1/2-f_i)_+]\). With \(c_i\) observed matches, use
\[
 \widehat A=\frac{\sum_i(m-2c_i)_+}{2ms},\qquad
 A\le\widehat A+
 \sqrt{\frac{\log(10^9)}{2}\left(\frac{1}{4s}+\frac1m\right)} .
\]
Jensen gives \(E\widehat A\ge A\). One row changes the
statistic by at most \(1/(2s)\) and one k by at most \(1/m\).
Apply the lower tail of McDiarmid conditional on m. Use
a separate binomial KL lower bound on \(H/4\).
Each tail has allowance \(10^{-9}\), summed over both depths.
This sampling statement assumes ideal independent draws
for the seeded streams.

| b | m | H lower | Shortfall numerator | A upper |
| ---: | ---: | ---: | ---: | ---: |
| 82 | 19,482 | .070972 | 1,810,544 | .026134651259 |
| 83 | 25,898 | .094936 | 2,093,956 | .023123158629 |

Every n-row subset satisfies
\(\sum_i\min(f_i,1/2)\ge n/2-CA\) by nonnegative shortfalls.
The chord on \([0,1/2]\) followed by its constant extension
is below the increasing concave removal function. Hence
the mean number removed is at least
\[
 m_0=n\,2(1-\exp(-H_{\min}/2))(1/2-CA_{\max}/n).
\]
Round the fractional lower bound down to 12 decimals.
This strengthens the initial chord on \([0,1]\), which
gave .030227302963 and .040572395940 for all \(n\ge1600000\).
Both deductions use the same sample event.

### Turning the mean into a hard budget

Expose the later prime positions in order. If \(u_{iq}\)
is the deterministic product of future survival probabilities,
\(p_{iq}\) the current hit probability and \(X_{iq}\) the
hit indicator, the Doob increment for the final survivor
count is
\[
 \sum_{i\ {\rm alive}} u_{iq}(p_{iq}-X_{iq})\le c=n/K.
\]
The diagonal part of its cumulative conditional variance
is at most \(\sum_{i,q}u_{iq}p_{iq}=\mu\) by telescoping,
where \(\mu\) is the conditional expected number removed.
The [distinct primitive rows](gfn_shift_four.md#supply-beyond-40-bits)
are nonproportional. Their odd exponents are at most 15,
so a nonzero two-column minor has magnitude at most 225.
The [joint hit calculation](gfn_survival_product.md#dependence-calculation)
bounds a pair by \(256/k^2\). Compatible pairs have marginal
product \(1/k^2\), and incompatible pairs have zero covariance.
Summing over all integers \(k\ge K\) bounds the off-diagonal
contribution by \(\epsilon=255n(n-1)/(K-1)\).

At survivor threshold \(n-m_0+t\), use the one-sided
Freedman inequality with deviation \(t+\mu-m_0\) and
variance bound \(\mu+\epsilon\). The exponent increases
with \(\mu\ge m_0\) for \(0<t\le m_0\), since its derivative
has the sign of \(2(\mu+\epsilon)-(1-c/3)(t+\mu-m_0)>0\).
Thus the tail is at most
\[
 \exp[-t^2/(2(m_0+\epsilon+ct/3))].
\]
Take \(\lambda=\log(10^{10})\), \(z=c\lambda/3\) and
cap \(\lfloor n-m_0+z+\sqrt{z^2+2\lambda(m_0+\epsilon)}\rfloor\).
The [price replay](gfn_progression_price.py) checks the
inequality at cap and cap+1. Overflow starts at cap+1.
Subtract \(4\cdot10^{-9}+4\cdot10^{-10}\) for both depths
and both density scenarios together. The union bound
requires no independence between budget failure and the
presence of a prime. The original probability and recovery
model still applies to the intended list at its original
indices. A hole can only reduce the work exposed by a
prefix.

| Relative density | Original n | Retry cap | Adjusted score at n−1 | At n |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 1,653,856 | 3,289,210 | .50008741902745 | .50008762869633 |
| .99 | 1,670,641 | 3,322,566 | .50008745868301 | .50008766392898 |

Each clears the existing .500087571661 threshold at n.
The quoted small risks bound sampling error and overflow
under the model. They give no confidence interval for
the prime-density assumption or GPU lifetime costs.

## Matched prices

For b bits the projected screening bill in T4-years is
\[
 58.675+\frac{(2^{b-24}-2^{48})\,r}{31557600},
\]
where r is the slowest seconds per raw k over both trials
times 1.25 or 2.50. This includes the original estimate
through 72 bits. The historical 79-bit estimate was
2,004.353670 years, from extrapolating individual bases.
The new 79-bit projection is 152.721439 years at 1.25,
a 1,851.632230-year reduction before going deeper.

Charge the [full original tariff](gfn_cell_budget.py) at
6.4009265 ms per mixed step and 6.1468673 ms per plain step.
Use full widths, all terminal sides, and at least
\(4\,\mathrm{cap}-879313\) extra plain blocks from the
ascending list's valuation counts. Retain the old retry
limits, proof, independent replay and audits. In the primary
83-bit case these contribute 109,362.789678 years for initial
jobs, 1,225.281175 for recovery and 119.125625 fixed.
Screening adds 1,574.525874 years. Projected totals include
the entire primary quota even when a discovery comes early.

| Density | b | Removal fraction lower | Full-test cap | Total at 1.25 | Total at 2.50 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 82 | .030897087712 | 1,604,290 | 112,736.268 | **113,493.823** |
| 1 | 83 | .041692243795 | 1,586,684 | **112,281.722** | 113,797.573 |
| .99 | 82 | .030936940974 | 1,620,499 | 113,865.298 | **114,622.853** |
| .99 | 83 | .041739130999 | 1,602,701 | **113,397.526** | 114,913.377 |

Against the original 117,183.784237 / 118,352.075207,
the primary savings are 4,902.061885 / 4,954.548955 years
(4.183225% / 4.186280%, 1.043659× / 1.043692×). Of the
nominal saving, 3,050.429655 years come from going deeper
after repricing the screen. At twice the primary high-band
charge the 82-bit plan saves 3.148867% / 3.150956%
(1.032512× / 1.032535×). Both tests of the 1% criterion
pass at both densities. An independent calculation reproduced
the caps and costs. These are estimates of aggregate work.
The revised 83-bit timing sample covers only a tiny fraction
of the \(2^{59}-2^{48}\) positions in the high-band bill.

### Alternative with a depth-dependent prime rate

Under the additional assumption that the per-survivor
prime rate scales by b/79, one can form a new list after
deeper screening. The [supply check](gfn_progression_supply.py)
passed all 64 prefix and depth gates with sampling risk
below \(9.43\cdot10^{-11}\). It retained 34,942 draws at
86 bits. The minimum log bound exceeded 186 and survival
floors for depths 79 through 86 were .476494, .470615,
.464408, .458755, .452737, .447172, .441909 and .436405
rounded down. This checks supply in the lift model.

| Price | Density | Best b | Jobs | Retries | Score one below / at | Total years |
| ---: | ---: | ---: | ---: | ---: | --- | ---: |
| 1.25 | 1 | 83 | 1,574,150 | 3,130,815 | .5000873548481 / .5000875751315 | 111,211.651 |
| 1.25 | .99 | 83 | 1,590,128 | 3,162,567 | .5000873605939 / .5000875761131 | 112,323.772 |
| 2.50 | 1 | 82 | 1,593,348 | 3,168,966 | .5000875516196 / .5000877692503 | 112,545.831 |
| 2.50 | .99 | 82 | 1,609,520 | 3,201,104 | .5000875008189 / .5000877137718 | 113,671.455 |

The second timing raises the nominal primary projection
from 111,084.444 to 111,211.651 years. The larger 79,706-job
reduction depends on the extra prime-rate assumption. Use
the fixed-list comparison as the main result.

## Reproduction and limits

Run the following offline from the project directory with
Python 3.12, gmpy2 2.3.2, python-flint 0.9.0, NumPy 2.5.5,
Clang and the local trial archives. The replay validates
source and report digests, command, compiler return codes,
lease and meter, then recomputes the audit checks and costs.

~~~sh
python -B gfn_progression_supply.py
python -B gfn_progression_transfer.py
python -B gfn_progression_marks.py
python -B gfn_progression_replay.py
python -B gfn_progression_replay.py --attempt 1b149d30316445f0932c83edc979e0d4
python -B gfn_progression_replay.py --attempt 8ef042f72cb44c8c82ed59a4e4f17b99
~~~

Representative single-thread low-priority M4 wall times
were 5.37 s for supply, 9.57 s for transfer, 5.41 s for
signs, 2.12 s for host keys and 6.37 / 8.50 s for receipt
replay. The independent signs took 7.62 s. Peak observed
local RSS among these checks was 312,836,096 bytes.
No full primality test ran. An affordable next test is a
held-out interval above 42 bits, comparing predicted and
actual removals after freezing the list on the earlier
screen. This can test the removal model without leasing
a GPU or computing a complete 79-bit census.
