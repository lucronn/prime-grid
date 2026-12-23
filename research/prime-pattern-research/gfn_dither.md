# Shorter generalized Fermat transforms with one rounding table per transition

## Protocol · December 21, 2026

Use the [doubled grid](gfn_doubled_order.md). Replace the six length
\(2^{22}\) transforms by eleven of length \(n=2^{21}\) in
\(B=(256D)^4\). Keep all endpoints, bit streams, direct rows, proof,
candidate supply and independent verification. Standard worst-case
bounds would require more than the eleven chosen fields. Try drawing
one table of \(n\) independent 16-bit integers after the input to a
sampled transition is fixed. Reuse the same table for every square
in that transition. Work modulo the small fields, with one parity
bit per digit. Use a wide, deterministic path for the final proof.

* Require a finite upper bound below \(10^{-12}\) on a wrong lift
  across at least 2,000,000 jobs of 333,192,838 steps, four million
  extra retry spans, all boundary encodings, and either multiplier.
  Condition only on fixed incoming values and planned arithmetic at each
  refresh. Allow all reachable true states, including the negative unit,
  arbitrary dependence between steps, discrete rounding and bounded
  implementation error. Exhibit failures if a caller chooses inputs
  using the same table. Include an alarm or stop on invalid samples.
* Prove ranges for centered field weights, lift, fixed-point rounding,
  next carry, and direct residue conversion with 32-bit operands and
  64-bit accumulators. Compare against exact integers on both edges
  and check the ordinary input, wrap, signed and parity cases. Compare
  successive squares to a direct modular oracle in small rings. Reject
  mutations of signs, lift parity or the rounding rule.
* At full size take every input digit equal to B/2. Its ordinary
  convolution has coefficients up to \(n B^2/4\). Require an actual
  failure without randomization. Compare the complete rounded square
  against its independent integer formula, including multiplier three
  and all output field residues. Use the packed high benchmark input
  and deterministic test tables for reproduction.
* Analyze the time margin, bytes, refresh and fault model before
  any device request. Use the archived T4 profile only for sensitivity.
  Require new device timings before any primary speed credit.
  Keep the existing 112,760.61 T4-year reference.

## Arithmetic result

At both packed inputs the eleven-field square matched the independent
integer calculation on all \(2^{21}\) digits. The second square consumed
all the resulting field words and passed three direct coefficient checks
per field. The shorter transform removes 12.6984% of the butterflies.
After including carry and reusing products across its rows the estimated
count of 32-bit product halves falls 7.2124%. The extra additions,
synchronization, table refreshes and device throughput still need pricing.

### Correctness under a fixed incoming state

Write \(N=B^n+1\), with \(B=(256D)^4\), and let \(S\) be the signed
one-position shift modulo \(X^n+1\). Evaluation at \(X=B\) makes
\(BI-S\) vanish modulo \(N\). Put \(Q=\prod q_j\) for the eleven primes
in the [driver](gfn_dither.py). They support roots of order \(n\) for the
[two-term fold](gfn_dither_ntt.h). Throughout the admitted D interval,

\[
  7864 < Q/B^2 < 15232,\qquad 2^{157}<B<2^{159}.
\]

Fix the input mathematical residue and the planned bits. Draw independent
uniform \(U_i\) on \(\{0,\ldots,L-1\}/L\) for \(L=65536\). For the first
encoding take \(X=x\), the ordinary digits of the incoming residue, using
the vector for \(-1\) at residue \(N-1\). Thereafter take \(X=a c\)
for the signed square coefficients c and \(a=1\) or 3. Emit

\[
 z_i=\left\lfloor X_i/B+(SX)_i/B^2+U_i+e_i\right\rfloor,\qquad
 d=X-(BI-S)z,\qquad |e_i|<2^{-19}.
\]

The emitted vector represents X for any integral z. Suppose all previous
lifts were correct and \(|c_i|<.95Q\). For the canonical digits x of the
new residue, \(X-x=(BI-S)k\) for an integral vector k. Indeed, the
integer lattice on the right lies in the kernel of evaluation modulo N.
Its index is \(\det(BI-S)=B^n+1\), the size of the image of evaluation.
The inverse norm is at most \(1/(B-1)\) by the geometric series. Thus
\(\|k\|_\infty\le(3Q+B)/(B-1)<45999B\). Now

\[
 X/B+SX/B^2=k+x/B+(Sx-S^2k)/B^2 .
\]

Let \(\Delta=2^{-19}+46001/B<1/(2L)\) and \(g=z-k\).
The rounding argument for g differs from \(x_i/B+U_i\) by at most
\(2^{-19}+46000/B\). Consequently \(|g_i|\le1\), including the exceptional
negative unit, and \(\|d/B\|_\infty\le1+\Delta\). For each fixed x define
the independent ideal variables \(Y_i=x_i/B-\lfloor x_i/B+U_i\rfloor\).
At most one table value per index is close enough to an integer to change
the floor, even if the perturbation depends on the whole table. Let K
count those possible changes. The incoming term \(Sg\) adds at most one
unit per digit. Hence

\[
 \|d/B-Y\|_1\le K+n/B,\qquad
 \|(d/B)^2-Y^2\|_\infty\le(2+\Delta)(K+n/B)
\]

where squares denote signed convolutions. K is dominated by a binomial
with mean 32. The Chernoff exponent at 144 exceeds 104.

### Bounding every true square

For \(r=\{x_i/B\}\) and \(p=\lfloor Lr\rfloor/L\), the ideal variable is
r minus a Bernoulli of mean p. Its mean lies in \([0,1/L)\). Its second
moment is \(r(1-r)+(2r-1)(r-p)\le1/4+L^{-2}\) by completing the square.
At a fixed coefficient remove at most two diagonal terms of magnitude
at most one. The other unordered pairs are disjoint since each index
pairs only with its complement modulo n. Each contributes
\(\pm2Y_iY_j\). Their total absolute mean is at most \(n/L^2\), variance
at most \(V=2n(1/4+L^{-2})^2\), and centered summand bound
\(A=2(1+L^{-2})\). With the allowance for 144 possible changes, the
remaining distance to the lift guard satisfies

\[
 T=.95Q/B^2-2-n/L^2-(2+\Delta)(144+n/B)>7181.
\]

Two-sided Bernstein costs at most \(2\exp[-T^2/(2V+2AT/3)]\) per
coefficient. The exponent at the upper D endpoint is 96.59277.
Use the mathematical trajectory from the fixed transition input to
define all ideal vectors before revealing that transition's table.
A first incorrect lift requires a bound failure on this trajectory.
Union over the vectors works even when all steps reuse the table.
Condition afresh at each new transition, including every retry.

For two million jobs of 333,192,838 steps and four million extra spans
of \(2^{20}\) steps, include 683 starts for each of at most 318 spans
per job and for each extra span. The resulting state count H gives
\(Hn=1,407,224,853,299,200,000,000\) coefficient slots. The numerical
union bound is \(3.16\,10^{-21}\). The rational upper bound
\(H(10/27)^{104}+2Hn(10/27)^{96}<1.093\,10^{-20}\) uses
\(2.7<\exp(1)<2.72\). These bounds cover arithmetic lifting with
independent uniform draws and protected transition boundaries.

The input order matters. After reading the table an adversary can put
\(B/2\) only where \(U_i<1/2\) and zero elsewhere. The test then gives
a final coefficient of 8.61241 or 16.6809 times Q. A hardware error
can likewise make later steps of the current transition adaptive. Count
that entire transition under the [fault model](gfn_discovery.md).
Before the next draw, independently decode a unique signed digit per
position, verify its range, all field residues and parity, and freeze
the mathematical input. Stop and recover on any invalid sample. The
host fixture asserts against a known oracle. Implementing the protected
decoder, independent table source and recovery path on device remains
open. A winning result requires independent deterministic verification.

### Recovering the signed lift and carry

Set \(M_j=Q/q_j\). For a square coefficient c take
\(t_j=\operatorname{center}(c/M_j\bmod q_j)\). Write
\(c=\sum_j t_jM_j-hQ\). Its parity is zero at odd positions and the
XOR of the two diagonal digit parities at even positions. Since all
moduli are odd this fixes h modulo two. The nearest integer of that
parity to \(\sum_j t_j/q_j\) is unique under the .95 guard, with
\(|h|\le6\). Append \(t_{11}=-h,\ M_{11}=Q\) with zero-based indexing.

For each column precompute the nearest integer \(A_j=[aM_j/B]\), the
remainder \(aM_j/B-A_j\), and slope \(aM_j/B^2\). Store each fractional
quantity to 54 binary places as a high word scaled by \(2^{30}\) plus
a signed residual in units of \(2^{-54}\). The total absolute weight
is below \(W=6,507,000,000\). Two rounded projections contribute error
below \(W/2^{54}<2^{-19}\). Adding the previous slope with its wrap
sign, the present remainder and U gives a small integer correction by
floor. Together with the dot against A this gives z in every field
and modulo two.

For the lift, let J be the high slope for Q. Shift the uncorrected
high slope dot down by 24, multiply by \([2^{56}/J]\) and take the
signed high word. This floors an approximation to \(\sum_j t_j/q_j\).
The absolute error before that floor is bounded by

\[
 (W+2^{24})/(7864\cdot2^{30})+6\cdot45700\cdot2^{30}/2^{57}<.003 .
\]

The terms cover coefficient quantization including J, the shift and
reciprocal rounding. The parity-constrained nearest choice changes only
at integer thresholds, at least .05 away. The [bounds](gfn_dither.py)
also check the signed accumulators. The high components of ordinary
slopes are below \(2^{30}/2048\), those of fractional remainders at most
\(2^{29}+1\) in magnitude, and the low components at most \(2^{23}\).
The exceptional high slope J is below \(45700\cdot2^{30}\).

The [host carry](gfn_dither.cpp) uses \(R=2^{32}\). Canonical inputs
represent \(d/R^2\), and the normalized square returns \(c/R^4\).
Multiplication by \(R^5/M_j\) followed by Montgomery reduction gives
\(t_j\). Reducing the z dot gives \(z/R\). Combine \(t_j(aM_j/R)\),
the shifted \(z/R\) and \(-B(z/R)\) before one further reduction to
recover \(d/R^2\). Centered results are converted to \([0,q_j)\) before
the next transform. The existing device fold carries an additional
normalization factor which must be absorbed in the device weights.

Each z dot has magnitude at most \(W(\lfloor q_j/2\rfloor+1)<.8Rq_j\).
The output combination is bounded by two products of half-modulus
operands plus one such operand. Montgomery reduction uses
\(q_j^{-1}=2-q_j\bmod R\). A signed correction leaves magnitude below
\(1.3q_j\), so a single centering adjustment suffices.

The paired form uses
\((u+b)(v+a)-uv-ab=ua+vb\).
Share the input products across eleven residue rows and four projection
rows. Compute the high slope with five pairs and one direct product
before h is known. Add the sixth input pair once h is available.
The exceptional product \(-hJ\) stays separate. Pair factors fit
signed 32 bits because each paired operand has magnitude below
\(2^{30}\). The common and constant sums fit signed 64 bits. Accumulate
the paired expressions modulo \(2^{64}\), then interpret the bounded
final dot as signed. The host checks equality against dense sums.

### Work and break-even estimates

The comparison uses the [analytical six-field carry](gfn_rns_exact.md)
with 148 product halves per position, including the five division steps
and the cheaper [signed encoding](gfn_signed_carry.md). Specifically charge 18 for weights, 72 for
the full six-by-six dot, 13 for the lift times Q, one for the reciprocal,
20 for division and 24 for field encodings. Unit matrix entries may be
optimized away. Removing six wide products from that baseline alone
reduces the nominal saving to 5.20%. These are analytical operation counts. Use the folded device normalization
in the initial weights, a sign selection at each wrap, the precombined
low Montgomery constant and a signed high product for the lift.

| Per square | Six fields | Eleven fields |
| --- | ---: | ---: |
| Field words | 25,165,824 | 23,068,672 |
| Main butterflies | 528,482,304 | 461,373,440 |
| Terminal pairs | 12,582,912 | 11,534,336 |
| Transform product halves | 1,749,024,768 | 1,534,066,688 |
| Estimated total halves including paired carry | 2,369,781,760 | 2,198,863,872 |

For d fields of length \(2^s\), charge \(d2^s(s-1)\) butterflies at
three halves each and \(d2^{s-1}\) terminal pairs at 13. The proposed
carry uses \(6+5+1+14\cdot6=96\) wide products, plus three halves for
the exceptional high slope. Add 33 halves for initial weights, one
for the lift, 44 for output products and 44 for the two sets of
reductions. This gives 317 per site. Dense dots would give 483 and
pairing only the residue matrix gives 363. Those versions respectively
increase the overall proxy by 7.48% and decrease it by 3.14%. Pairing
all rows adds 178 scalar operand additions per position plus corrections.
The counts omit the duplicate dense host checks, halo lanes, indexing,
loads, synchronization, register spills and boundary work.

The table uses 4 MiB and consumes 4 MiB of reads each step. Generating
it once per 1,500 steps adds roughly 2.73 KiB of fresh draws per step.
Use a 10 ms refresh and a 25% cost premium on the two wide fields for
sensitivity. The historical T4 profile in the local short-transform
archive, race/quartets/cuda-fold/report.json, gives F, M, I, C of
1.461396, 2.899492, 1.227312, .929648 ms for forward, middle, inverse
and carry. Use its carry fraction to split the [two-term phase
prices](gfn_tail.md). The [grid weighting](gfn_grid_price.py) at
1,660,976 jobs gives \(t=5.94456554\) ms and \(c=.84788008\) ms for
a step and its estimated carry.

Put \(k=11.5/12\). Scaling the forward and inverse by nine outer
levels instead of ten gives \(r=k(.9(F+I)+M)/(F+M+I)\). Scaling all
three stages with the field words gives \(r=k\). For fractional step
saving g, the carry budget is \(t(1-g)-(t-c)r-10/1500\) ms.

| Transform assumption | Break even | Save 1% |
| --- | ---: | ---: |
| Nine outer levels | 1.28858 ms | 1.22913 ms |
| Word scaling | 1.05358 ms | .99413 ms |

These limits assume the stated refresh fee covers all boundary work.
Measure complete paired device steps, refresh, conversion, alarms and
retries before repricing discovery. The GPU-year estimate gets zero
credit from these counts.

### Reproduction and adversarial checks

Run on the M4 with Homebrew GMP, Clang and the cached Python packages.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_dither.py --audit
~~~

The audited run compiled with undefined-behavior checks. It used 10.38
CPU seconds, 10.93 wall seconds and peak RSS 210,092,032 bytes including
compilation. The fixture uses a fixed-seed generator for reproduction.
The campaign probability calculation requires fresh independent draws.

| Full-size host check | D = 3,256,033,660 | D = 3,536,515,844 |
| --- | ---: | ---: |
| Ordinary half-digit coefficients beyond Q | 2,036,225 | 2,065,695 |
| Peak randomized absolute coefficient divided by Q | .16308 | .31586 |
| Negative output digits | 1,048,564 | 1,048,562 |
| Centered field words needing canonicalization | 11,535,041 | 11,534,930 |
| Tolerated one-unit floor changes | 17 | 16 |
| Omitted predecessor failures in first 16 | 16 | 16 |
| Detected wrap and scale mutations | 11 of each | 11 of each |
| Direct checks on the following square | 33 | 33 |

The ordinary maximum aliases another integer with the same residues
and parity. For the randomized test, pack the binary flip polynomial
into GMP with a 24-bit stride. Every coefficient of its ordinary
square fits the stride. Fold the upper coefficients negatively and
expand \((B/2)(1-2g)+Sg\), where 1 denotes the all-ones vector.
Compare every square coefficient, carry, output digit, parity and
field word including the multiplier three. Check the floor against
the exact rational tolerance. Feed the canonical outputs into the next
square and compare positions \(0,n/2,n-1\) against direct signed sums
in all eleven fields. Those checks cover the handoff. The second
square's carry and a complete target exponentiation remain open.

The driver also checks 720 short-ring steps, 8,192 random lifts and
56 wrong parities. At the high packed D, a lone constant one and draw
32768 reject truncation toward zero. A lone constant \((256D)^2/2\)
and draw \(65536-a\,16384\) give an exact floor argument of one
and a permitted fixed-point output of zero. Both multipliers pass.
An independent transform check covered 89,646 coefficients across
1,008 cases and 21 primes. An independent review reproduced the
risk envelope and identified the signed input handoff, now exercised
in every full-size replay.
