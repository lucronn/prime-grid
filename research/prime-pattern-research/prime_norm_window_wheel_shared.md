# Sharing one slope across the masked search

## Protocol · December 20, 2026

Keep the [20-bit indexed address](prime_norm_window_wheel_repack.md)
and the same wheel, labels, full proof reserve, final verification,
tape charges, original slots and .50 target. Try to replace two
independent wide coordinates per panel by **one** common slope
and a polynomial of independent intercept coefficients. The
improvement sought is a lower price for the early pass at matched
discovery odds. Count every retained position against the later
reader. The producer of that aggregate remains an open problem.

* Use \(g=16,\ldots,256\), \(l=\lfloor2^{23}/g\rfloor\),
  \(25\le b\le40\). Take \(k=4,6,8\) intercept coefficients,
  uniform in a nearly dyadic ring where all nonzero differences
  of distinct panel numbers are units. Check exact interpolation,
  both endpoint quotients using the top 192 bits and the total
  coupling debit. Include the 35-panel, 34-bit predecessor with
  115,372 retained slots and its original independent control.
* Pad the surviving list with dummies to a minimum length \(M\)
  before selecting \(K\le M\) slots uniformly without replacement.
  Use the anchored first and second moments for inclusion.
  Compare cyclic rotation with a uniform subset, including all
  discarded and empty slots, the full price of random indices
  and the potential loss of a pair of primes to one word. Try
  \(M=\lceil l S_+\rceil\) plus offsets in units of the anchored
  standard deviation from −4 through 4, clipped to \([1,l]\).
  For \(b=25\) use a fixed prefix without padding. Use an
  alternating lower bound for the first singleton, conditioning
  on the common slope and retaining the slope dependence of
  prime pairs. Reject an unconditional product of failure rates.
  Test one smaller cap at every selected boundary.
* Price the same 65,536-prime batches, including the full
  8.015529 seconds from the old M4 pilot, 9.622 microseconds
  per prime for each of \(k+2\) wide reductions, fresh tape,
  rereads and a further **one microsecond per panel per prime**
  for the updates. Charge one extra microsecond per original
  rank for a uniform subset. Include twice the batch price and
  the [previous independent schedule](prime_norm_window_wheel_repack.md)
  as sensitivities. Maximize the allowable all-in seconds per
  retained index. At matching .50 odds compare the absolute and
  percentage changes in the calendar at a fixed service rate,
  including the best old masked and unmasked controls. Distinguish
  the effect of the dependence model from the new selection rule.
* Check all subsets in miniature, singleton stopping with varying
  conditional rates, a faulty unconditional calculation, nonunit
  differences, short leading words, independent direct reductions,
  clipped and empty lists, and finite sampling bias. Use small
  disjoint label ranges, no fitting, one low-priority M4 thread
  and symbolic large sizes. The native root pilot has its own
  controls. Reject a physical speedup claim without a measured
  way to acquire the final aggregate on the specified inputs.

### Before the schedule grid

The [native pilot](prime_norm_window_wheel_rootpilot.md)
also motivates a sensitivity of 60 ns per panel per prime
for that update. The primary calculation keeps the full
microsecond. For each winning common-slope schedule compare an
independent draw with the same padding rule, its own optimized
cap and the earlier wide-input price. Test skipping even words
and charging triples only when an odd collision can interrupt.
Use the independent optimum as an upper bound for pruning
the shared-input search in probability. Include the same cap
and margins in all lower bounds. Check exact decimal boundaries
after grid selection.

The first grid used the upper anchored mean \(1+(l-1)(S_++\epsilon)\)
as the center instead of the preregistered \(l S_+\). Restore the
latter with rounding after adding the offset and report any change.
The second native run exceeded 60 ns on some inputs. Add a 100 ns
sensitivity. Check the corresponding independent stopping rule by
exhausting small count distributions, and replay each selected
boundary by direct sums over previous positions.

## Result

The largest tested rate at the main prices is **5.12521837 seconds
per retained position** for a 32-panel cubic draw at 36 bits. It
uses one common slope, four intercept coefficients and 116,072
retained slots per panel. At the price of the best previous
independent masked schedule the improvement would be 1,554,661
seconds, or 4.926% of a year. Reoptimizing the independent draw
with the new sampling and stopping rules cuts that difference to
407,109 seconds or **1.290%**. The missing operation is a way to
calculate the 20-bit word on the selected indices at the quoted
price. The measured kernel handles only the early sieve.

### Drawing four, six or eight coordinates at once

Use the [long panels](prime_norm_window_wheel_buchstab.md), with
\(V=2^{173058884}, R=2^{173058804}, g\) panels of length
\(l=\lfloor2^{23}/g\rfloor\). For the wheel \(P\) of primes five
through \(2^{25}\), put \(D=2^{110730965}, X=2^{332192808}\).
The fixed \(c_0\) gives \(X+D(3+18c_0)=0\bmod P\).
Choose a single uniform \(t<R\), independent of everything else.
For \(0\le j<g, 0\le i<l\) use
\[
 w=1+2t,\qquad
 N_{ji}=X+1+D(3+18(c_0+P(v_j+iw))).
\]
The other family parameters, proof and digit checks are unchanged.
Each label has 100 million decimal digits. Dirichlet GRH gives
the same rates \(p_\pm\) and over \(2^{173058861}\) prime lifts
per fixed slope and rank in the full box. The lower rate times
the full length exceeds this threshold by much more than the
fewer than \(2^{400}\) discarded lifts.

Put \(J=\prod_{p<g}p,\ d=(V-1)\bmod J,\ U=V-d\).
Draw \(k=4,6,8\) independent uniform coefficients \(a_h<U\)
and set \(v_j=\sum_{h<k}a_hj^h\bmod U\). All panel differences
are units since \(U\equiv1\bmod J\). Vandermonde inversion
therefore gives independent uniforms on any \(k\) distinct
panels, conditionally on the shared slope. Couple the actual
full-width tape to these coefficients, and independently mix
each resulting intercept with a fresh uniform missing value
with probability \(d/V\). This last theoretical coupling restores
\(k\)-wise uniform intercepts on the entire box. The combined
charge is at most \((k+g)d/V<2^{-128}\). In the physical
implementation abort on an out-of-range coefficient.

For an evaluation use the [quotient bound](prime_norm_window_sampler_cubic.md)
with \(B=2^{192},\ C_j=\sum_h\lfloor Ba_h/V\rfloor j^h\),
\(r_j=\sum_h j^h<2^{57}\). The exact wrap lies between the
floors of \(C_j/B\) and \((C_j+r_j)/(B-1)\) as \(d<V/B\).
Abort on ambiguity. Conditional on all higher coefficients,
the constant term supplies a uniform fractional grid of mesh
\(1/U\). The combined failure probability is at most
\(g(4\max r_j/(B-1)+2/U)<2^{-123}\). All these first-stage
charges and finite subset sampling fit a debit of \(2^{-100}\).
Modulo an early sieve prime, correct the polynomial evaluation
by subtracting the wrap times \(U\bmod p\). A common step needs
only one inverse, with the zero-step case handled separately.

### Paying for collisions at the selected positions

Use the [prime-anchored moment bounds](prime_norm_window_wheel_repack.md)
for \(b>25\). Conditional on an interior prime at the target
rank, the live count \(S\) has mean at most \(m_*\) and variance
at most \(v_*\). These bounds average over the slope. They apply
to the marginal of each panel. With \(1\le K\le M\le l\),
append dummies up to \(T=\max(S,M)\) and take a uniform subset
of \(K\) positions. Discard the dummies without filling the freed
slots. In order, with \(a\) still needed from \(n\), select if
a uniform 128-bit integer is below \(\lfloor2^{128}a/n\rfloor\).
Coupling one step at a time costs at most \(gl/2^{128}\).
The alternative rotation uses one scaled 128-bit start per
panel with the same total bound.

Each live item has inclusion probability \(K/T\). By Jensen
and the second moment,
\[
 A=\frac{K}{M+(m_*-M+\sqrt{v_*+(m_*-M)^2})/2}
       \le E[K/T].
\]
The expression for the upper bound on \(E T\) is increasing
in the unknown mean. A **pair** has probability at most
\(\rho=K(K-1)/(M(M-1))\) for a subset or \(K/M\) for
rotation. No conditional independence of two ranks is required.
For \(Z\) retained primes and \(\lambda=1+2^{-59}\) set
\[
 \mu=l(p_--2^{-60})A,\quad
 u=\tbinom l2\lambda p_+^2\rho,\quad
 H=l p_+K/M,\qquad a=\mu-2u.
\]
Then \(E Z\ge\mu,\ E\binom Z2\le u\). For **every** fixed
slope the chance of any retained prime is at most \(H\) by
the ordinary intercept upper bound and the sampling cap.
The unmasked control takes a prefix of \(K\), using
\(\mu=Kp_-, u=\binom K2\lambda p_+^2,H=Kp_+\).

Use the [six-root odd address](prime_norm_window_wheel_annihilator.md)
with one proof on the first odd word. Work first with ideal
prime indicators and subtract the original norm-repeat charges
over all exposed ranks afterwards. For a shared slope let
\(h_w=\Pr(Z>0\mid w)\), \(s_w=\Pr(Z=1\mid w)\).
Credit a singleton with no previous nonempty panel. Applying
Bonferroni through \(k-1\) previous panels, a lower bound since
\(k\) is even, gives
\[
 E[s_w G_k(h_w)]\ge aG_k(H),\qquad
 G_k(x)=\sum_{j=0}^{k-1}(-x)^j\binom g{j+1}.
\]
Indeed the prior \(j\) hits and the current singleton use only
\(j+1\le k\) distinct panels. Summing over stopping positions
gives the binomial coefficient. On \(gx\le1.125\) the derivative
starts negative and successive terms shrink by a factor at most
\(2gx/3<1\). Also \(G_k(x)\ge g(1-gx/2)>0\). This deals with
the common slope without averaging a product of failure rates.

The stronger **independent** comparison skips even replies.
Write \(s=\Pr(Z=1)\), \(z=\Pr(Z\ge3\text{ odd})\).
Pointwise \(1_{Z=1}-3\,1_{Z\ge3\text{ odd}}\ge Z-2\binom Z2\),
so \(s\ge a+3z\). A continuation value \(v\le .75\) gives
\(s+(1-s-z)v\ge a+(1-a)v\). Iterate at
\(v=1-(1-a)^j\), which stays below .70 since \(a\le lp_+\)
and \(glp_+<1.125,\ g\ge16\). Thus independent panels earn
\(1-(1-a)^g\). This comparison includes a stronger stopping
rule than the older independent bound.

For the cap search \(a=AK-BK^2\) with fixed positive linear
coefficient here denoted by \(A\), and \(B\ge0\). Uniformly
\(BK/A<.09\). In fact \(S_+\ge.625\) on the masked
grid and \(l\ge32768\), so \(M>.61l\). The inclusion
denominator exceeds \(M\) by at most
\(4.5\sqrt{v_*}+2\le2.25\sqrt l+3<.025M\).
Use \(K\le M,\ lp_+<.071\) in the pair coefficient.
For \(x=H\), differentiation of \(xG_k(x)\) gives a
truncated binomial with first four terms at least
\(g[1-y+(14/15)(1-1.125/3)y^2/2]>.24g\),
\(y=(g-1)x\le1.125\). Remaining pairs are nonnegative.
The derivative of \(K^2G_k(H)\) is at most \(2Kg\).
These estimates give positive slope even including the
unmasked repeat charge. The independent bound also increases
since \((1-a)^{g-1}>.30\). To prune the grid, the very same
shared lower-bound expression is at most \(1-(1-a)^g\)
by \(H\ge a\), the alternating remainder and monotonicity.
Drop the pair and unmasked repeat charges and use the upper
mean in the denominator as a further relaxation. The code
rounds the necessary cap down by an extra slot, searches the
remaining cells in floating point, and replays selected
boundaries at 65-digit precision with two separate sums.

### Calendar and sensitivities

The baseline reserves 75 days, \(9400g\) seconds, .0010003
seconds per original slot of \(2^{23}\), 2,444,166.914668
seconds plus one CPU second for the primary, and 2,555,077.821668
for a separate base-6 replay. The execution debit is .002002.
Retain every guard, clipped-count, digit, shape and numerical
charge in the [long-panel calendar](prime_norm_window_wheel_buchstab.md).
Add the norm-repeat and sampling losses above. For the winning
cell total probability debit is .002002192036.

Use the [previous transport and packing charges](prime_norm_window_wheel_repack.md)
with the actual tape, one additional microsecond per raw rank
for subset selection and one second per masked panel. The main
charge per complete batch of 65,536 early primes including the
last partial batch is
\[
 8.015529+65536((k+2)9.622+g)10^{-6}
        +\mathrm{tapeBytes}/(320\cdot10^9)
\]
seconds. This keeps the earlier whole synthetic batch allowance,
a wide reduction for each coefficient, the slope and one extra
constant, and the additional update charge. The independent
control uses the earlier \(2g+1\) wide reductions with no
additional update charge. All rates are projections.

| Selection | Coefficients | Panels | Bits | Pad | Cap | Net | Seconds per index |
|---|---:|---:|---:|---:|---:|---:|---:|
| Prefix | 8 | 39 | 25 | 215,092 | 135,746 | .500002151 | 3.721761 |
| Rotation | 4 | 43 | 36 | 135,809 | 87,168 | .500002260 | 5.041118 |
| Subset | 4 | 32 | 36 | 182,495 | 116,072 | .500002101 | 5.125218 |
| Subset | 6 | 32 | 36 | 182,495 | 115,731 | .500002886 | 5.122368 |
| Subset | 8 | 32 | 36 | 182,495 | 115,728 | .500002548 | 5.104549 |
| Independent subset | — | 16 | 35 | 375,107 | 238,487 | .500000869 | 5.015613 |
| Independent subset | — | 32 | 36 | 182,022 | 114,481 | .500001307 | 4.691260 |
| Independent prefix | — | 32 | 25 | 262,144 | 164,431 | .500000737 | 3.757114 |

The winner uses 242,379,521 tape bytes, \(l=262144\),
\(S_\pm=.6927318665,.6961597750\), \(m_*=182494.412\),
\(v_*=55798.299\) rounded up, and 52,709 batches costing
732,527.012 seconds including panel handling. The cap gives
.500002101337 vs .499999255044 at 116,071. The remaining
19,036,619.107 seconds must cover all work on 3,714,304
positions including misses, decoding, repeats and output.
At the same 32-panel unmasked independent price, the saving
would be 5,081,555 seconds, 16.1025% or 1.19193×. Break-even
is .473370 seconds per omitted position. Against the independent
masked 32-panel control, it would save 1,611,851 seconds or
5.10765%. Against the optimized 16-panel control the advantage
is 1.01307×. These are comparisons at common modeled odds
under different draw laws. At the original \(g=35,b=34\)
and cap 115,372, padding to 176,401 gives .50347003 using a
cubic and rotation or .50928551 with the subset.

At twice the batch charge the best subset rate falls to
4.977500 seconds at 35 bits on 32 panels. At 60 or 100 ns
per update it rises to 5.155043 or 5.153701 seconds near
36 panels. The [native pilot](prime_norm_window_wheel_rootpilot.md)
exceeded 60 ns on its second run. In 324 measured passes
the slowest was 87.22 ns per panel-prime from supplied
residues. It checked 1,520,640 roots per run with independent
arithmetic and full bitmaps. Reducing all actual wide inputs
and acquiring the later aggregate are unmeasured.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_wheel_shared.py
~~~

The [replay](prime_norm_window_wheel_shared.py) checked
32,640 unit differences, 524 interpolated values, 4,320
modular reductions, 9,980 subsets and 4,608 rotations.
Removing wrap corrections spoiled 3,813 results, and
eight-bit leading words were ambiguous 1,015 times.
All nine finite stopping laws differed from full independence.
Another 4,096 independent recurrence checks passed. Two
disjoint ranges gave 73 and 149 survivors and 45 and 69
primes by trial division. All four erroneous scalar marks
came from repeated factors. Restoring the preregistered
center changed one secondary rotation optimum and left
the main result intact. The initial memory assertion
materialized a full-size power of two. Replacing it by
its exponent reduced peak RSS from 108,068,864 bytes to
25,935,872. Two runs used 1.84 M4 CPU and 1.86 wall
seconds. Separate native checks and builds used 1.47 CPU
seconds. No production candidate, training, GPU or cloud.
