# How many wrong marks can the search tolerate?

## Protocol · 2026-12-18

Use the [full-length scans](quadratic_line_rank.md),
either sign, arbitrary fixed screened placement of true
marks with mass \(\mu\in[1.11,1.30]\) per \(2^{26}\) raw
and false marks with mass bounded by \(\phi\).
The prime density and mark supply are assumptions.
Require exact oracle responses about these fixed marks.
Retain all primes in the main comparison. Check how
the conclusions change with lost primes, correlated
spatial placement and dependence on scan coins.

1. Compare the same four-block, one-proof, 23-query
   schedule for parity and nonempty-interval answers.
   Test \(\phi=0,0.065,0.45\). Include one-sided
   capacity losses, the total strike cap and all false
   stops. Use endpoint or interval bounds valid for
   every common \(\mu\). Require 50% after all charges.
2. For \(K=2,4,8\) independent equal scans, allow one
   deterministic proof per scan plus a single replay
   on success. Try \(\phi=0.75,2,5\) respectively.
   Compare earliest-mark binary descent and recovery
   by two weighted sums. Check the two-sparse arithmetic
   and characteristic-two formulas, including three
   or more marks, zero and the last rank. Price all
   response bits and any additional scans or proofs.
3. As a separate sensitivity use the [semiprime
   model](quadratic_line_visible.md) with a hypothetical
   test for no prime divisor through \(N^{1/3}\).
   Check two scans of full length and 98% length.
   Distinguish this condition from the measured
   truncation of the unitary parity sum.
4. Exhaust the three-state populations on a period of
   eight for widths 1, 2, 4 and 8 with independent
   uniform odd affine scans. Check the first-mark
   and singleton bounds by exact counts. Include a
   fixed-step counterexample, all subsets through
   two marks among 15 nonzero field elements, an
   ambiguity with more marks and exhaustive small
   controls for the quadratic masks.

Use [one low-priority core](quadratic_line_supply.md),
no full powers, GPU, cloud or predictive holdout.
These tests price necessary subroutines. A positive
conditional allowance must not be counted as an
achieved speedup. Compare the tolerances to the
finite limits on [observable classes](quadratic_line_cells.md).

### Replay details before measurement

Use a second comparison at exactly 95% retained prime
mass, with the same false-mark budgets. Test first-hit
and parity descent on all marked lists of lengths 1
through 8. Check the two integer sums and the two
field sums on all subsets of up to three tags from
1 through 15. In the field use \(t^4+t+1\), and
test the quadratic coordinates on every subset of
the eight affine tags \(8+i,\ 0\le i<8\).
Count calls, response bits, attempts and the replay
separately. Model each possible confirmation as a full
proof path. Use the existing 145 million strike bound
even on the shorter plans.

## What the guarantees require

Fix one sign and \(R=2^{252}\) positions before drawing
any scans. A mark is a tentative positive on a screened
position. The oracle must answer exactly about that one
fixed set throughout the search. A marked prime is true
and a marked composite is false. Let \(W=2^{26}\) and
write \(\mu=W\#\{\text{marked primes}\}/R\) and
\(\phi\ge W\#\{\text{marked composites}\}/R\).
These are expected counts on a uniform raw sample,
including every discarded slot. They are assumptions
about a proposed marking rule. No rule meeting them
has been found here.

The main scenario retains every prime, with
\(1.11\le\mu\le1.30\). The second retains 95%, so the
endpoints become 1.0545 and 1.235. Only global counts
enter. True and false marks may be adjacent, clustered
or spatially correlated. Fresh start, step and decoding
coins for each block must be independent of the marks
and of previous draws.

### Two ways to find a true mark

In a scan of length \(L=aW\), write \(T,F\) for the
counts of true and false marks and \(M=T+F\). Put
\(x=a\mu,\ y=a\phi\). The [odd affine sampling
bound](quadratic_line_stride.md) gives
\[
 ET=x,\qquad EF\le y,\qquad
 E[T(T-1)]\le x^2,\qquad E[TF]\le xy.
\]
Indeed each ordered pair of distinct positions has
joint inclusion probability at most \((L/R)^2\).

* **Parity.** Exactly one true mark and zero false
  marks suffice. Its indicator dominates
  \(T-T(T-1)-TF\) on every input. Consequently
  the chance of this event is at least \(x(1-x-y)\).
* **Nonemptiness.** Retrieve the first mark in scan
  order. Subtract from \(T\) the number of pairs
  consisting of a mark followed by a later true mark.
  This result is at most the indicator that the first
  mark is true. Reversing an affine scan preserves its
  law, so the expected pair count is
  \(E[T(T-1)+TF]/2\). The lower probability is
  \(x(1-(x+y)/2)\).

In either case, divide the screened positions in half
by rank, and query the corresponding raw interval for
the left half. On an odd list the parity answer chooses
an odd child. On a nonempty list the nonemptiness answer
chooses the first occupied child. A root query can be
omitted on the last attempt. If its premise fails,
the search can still use a full proof path.

### Capacity and false stops

Use the [screened fraction and strike bounds](quadratic_line_rank.md)
with \(\rho=0.12185903\). A block with capacity \(H\)
is skipped if empty or oversized. With \(H>L\rho\)
the one-sided variance bound on oversized lists is
\[
 \delta(L,H)=\frac{v}{v+(H-L\rho)^2},
 \qquad v=L\rho(1-\rho).
\]
Here the true screened fraction is at most \(\rho<1/2\),
so the upper variance and the lower gap both have
the safe direction. Empty screened lists already
contribute zero to the two success events. Charge the
145 million strike cap once by subtracting 0.00000666
at the very end. All scans together use at most \(W\)
positions. This procedure first analyzes the independent
potential scans, then allows any dependence between the
strike count and their outcomes.

For a single proof attempt take
\(a_i=(1/2,1/4,1/8,1/8)\), \(H_i=L_i/8\). Query the
first three roots in order until a positive answer,
then descend. If necessary assume the last root and
descend there. The maximum is 23 binary answers.
In block \(i\) use \(p_i\) equal to the corresponding
lower probability above minus \(\delta_i\). Committing
to a false mark on a queried positive block has
probability at most \(y_i\) since it needs a false mark.
If \(H'_i\) is an upper bound for failure starting at
block \(i\), the backward recursion is
\[
 H'_5=1,\qquad
 H'_i=y_i+(1-p_i-y_i)H'_{i+1}.
\]
Indeed the exact failure is increasing in the
probability of a false stop and decreasing in that
of a true stop. The last term reduces to \(1-p_4\)
and includes any erroneous final assumption.
All the tested coefficients are nonnegative.

For parity let \(q=1-x-y+x^2+xy+\delta\). On the
declared ranges,
\[
 2q-(2x+y-1)^2=1+2x-2x^2-2xy-y^2+2\delta>0
\]
since \(x\le0.65,\ y\le0.225,\ x+y<1\).
Thus \(q\) is log-convex in \(\mu\). The recursion
is a sum of products with nonnegative coefficients
and inherits log-convexity by Hölder's inequality.
The maximum lies at an endpoint. For nonemptiness
the derivative \(1-x-y/2\) of the success bound
in \(x\) is positive. These checks allow the same
unknown \(\mu\) across every block.

| False mean cap \(\phi\) | Parity, full retention | Nonemptiness, full | Parity, 95% | Nonemptiness, 95% |
|---:|---:|---:|---:|---:|
| 0 | 0.53128615 | 0.65275750 | 0.52356639 | 0.63570772 |
| 0.065 | **0.50080953** | 0.62976597 | 0.49413801 | 0.61343463 |
| 0.45 | 0.31920236 | **0.50099034** | 0.32339704 | 0.48875946 |

These are sufficient floors, rounded down. A floor
below half fails the test of this guarantee. Parity
can occasionally benefit from removing a mark, and
its polynomial bound also need not increase with
retention. Per-query errors that change the underlying
marks during descent require a separate error allowance.

## Multiple attempts and two weighted sums

Use \(K\) independent scans of length \(L=W/K\)
with capacity \(H=L/8\). Try one candidate per scan,
stopping after a proof succeeds. Finding the earliest
mark takes at most \(\log_2 H\) binary nonemptiness
queries per scan, with no root query. Alternatively,
recover the identities of the marks when \(M=1\) or
2 and choose uniformly among them. Count all other
cases as failures for the bound. Given \(T,F\), the
conditional chance of a true return is at least
\[
                  T(3-M)/2.
\]
This is \(T/M\) for \(M=1,2\), zero on an empty
list and nonpositive from three marks onward.
Both methods therefore give
\[
 p=x(1-(x+y)/2)-\delta(L,H),\qquad
 \Pr(\text{success})\ge1-(1-p)^K-0.00000666 .
\]
The lower bound on \(p\) is concave in the common
mean, including when \(y\) is proportional to \(x\)
as in the semiprime scenario below. Check both endpoints.

| \(K\) | \(\phi\) | Full retention | 95% retention |
|---:|---:|---:|---:|
| 2 | 0.75 | 0.50522438 | 0.49457357 |
| 4 | 2 | 0.52306325 | 0.50760796 |
| 8 | 5 | 0.50640218 | 0.48963470 |

### What each response must contain

With distinct positive integer tags \(i+1\) for raw
ranks \(0\le i<L\), return the sums \(S_1,S_2\) of
tags and squares of tags on marked ranks. Padding
a singleton with zero, recover the unordered pair by
\[
             \frac{S_1\pm\sqrt{2S_2-S_1^2}}2.
\]
Discard zeros and reject invalid, out-of-range or
unscreened tags. With \(L=2^\ell\) and capacity
\(L/8>1\), the sums are strictly below \(2^{2\ell-3}\)
and \(2^{3\ell-3}\) by distinctness. This prices
even responses with more than two marks.

For characteristic two use \(b=\ell+1\) and tags
\(z_i\in\mathbb F_{2^b}\) with coordinates given
by the leading 1 and the \(\ell\) raw rank bits.
Return \(S_1=\sum z_i\) and \(S_3=\sum z_i^3\).
For a pair \(u,v\) with optional zero padding,
the sum is nonzero and
\[
       uv=(S_3+S_1^3)/S_1.
\]
Solve \(Z^2+S_1 Z+uv=0\) by binary linear algebra
since squaring is linear. Return nothing on an empty
or invalid solution. Every coordinate of \(z_i^3\)
is quadratic in the rank bits since \(z_i^3=z_i^2z_i\).
Thus the field response is obtainable from \(2b\)
[quadratic mask bits](quadratic_line_masks.md).
The high tag bit depends only on the fixed coordinate,
so its sum includes the parity of the number of marks.
Higher multiplicity can yield a plausible but wrong
pair in either representation. Any proposed candidate
still requires deterministic verification.

## Price including failure

Charge 75 reserve days, 1 ms per raw index even on
skipped blocks, and \(K+1\) paths of 25.721604 days
for \(K\) possible proof attempts and one independent
replay on success. This covers \(K-1\) wrong candidates
followed by a true one, or every attempt failing.
For a single guess, 237.780069 days remain for 23
binary answers, at most 10.33826 days each on average.
The table shows the alternative implementation costs
for multiple attempts. Bits and query counts cover all
scans combined. A joint response means both sums, with
all setup and decoding charged. Separate calls for the
two sums share that same per-scan time.
[Signed proof budget](quadratic_line_power.md)

| \(K\) | Available days | Binary queries | Days per binary query | Integer bits | Field bits | Days per field mask | Days per joint response |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 212.05846 | 44 | 4.81951 | 238 | 104 | 2.03902 | 106.02923 |
| 4 | 160.61525 | 84 | 1.91208 | 456 | 200 | 0.80307 | 40.15381 |
| 8 | 57.72884 | 160 | 0.36080 | 872 | 384 | 0.15033 | 7.21610 |

This is a budget for a future marking procedure, including
feature generation, any training and inference, testing,
rejected inputs, oracle acquisition, recovery and retries.
This calculation uses no training data or target labels.
An implementation that emits separate masks must charge
every mask. The projected direct alternative still costs
[308,334–337,421 T4-years](quadratic_line_rank.md).

For a rule constant within each [observable cell](quadratic_line_cells.md),
a proven upper prime fraction \(c\) in every such cell
forces at least \(\mu(1/c-1)\) false mass per \(W\)
raw positions. At \(\mu=1.11\) the demonstrated
single-guess allowances 0.065 and 0.45 require aggregate
precision of at least 94.46% and 71.15%, respectively.
Exceeding a tested allowance invalidates that particular
certificate. A selector using more information or
different sampling requires its own comparison.

## Conditional semiprime sensitivity

Suppose marks indicate absence of any prime divisor
through \(N^{1/3}\). Then a marked composite has just
two prime factors counted with multiplicity. Squares
are excluded on the line. Under the extra distributional
assumptions of the [semiprime model](quadratic_line_visible.md),
try \(\phi=\mu\log 2\), rounding the factor up to
0.693147180560. The 2-scan results use \(H=2^{22}\)
in both rows, with 44 binary calls or the same two
weighted responses and bit counts as above.

| Positions per scan | Floor at \(\mu=1.11\) | Floor at \(\mu=1.30\) | Available days |
|---:|---:|---:|---:|
| 33,554,432 | 0.50143169 | 0.49872864 | 212.05846 |
| 32,883,343 | 0.50065334 | 0.50069034 | 212.07399 |

The shorter scans balance the two endpoints and reduce
capacity losses. The margin is under 0.00066.
The required condition concerns **all prime factors**
through the cube root. The parity of a truncated list
of unitary divisors can cancel on other inputs. These
figures give no procedure to obtain the roughness marks
or to transfer this false mass to a truncated parity.

## Controls and reproducibility

The [integer replay](quadratic_line_marks.py) checked
all 6,561 three-state populations on eight positions,
four widths and 32 affine scans. All 26,244 population
and width combinations passed the exact singleton,
first-mark, mixed-pair and two-mark probability checks
across 839,808 scans. The two binary descents also
passed all 510 marked lists of lengths 1 through 8,
including eight empty cases.

For a counterexample put the true mark at 1 and the
false mark at 0, width four and fixed step one.
The first mark is true on just one of eight starts,
below the putative \(1/4\) lower bound. With all four
steps \(d\) but the false mark placed at \(1-d\bmod8\)
after seeing the step, the rate is 4/32. The second
case breaks the fixed-population hypothesis.

Over the 15 nonzero tags in the four-bit field, both
decoders recovered all 121 sets of size at most two.
Among 455 triples, 15 integer and 180 field responses
matched a smaller valid set. For instance the integer
tags \(1,2,6\) give the same sums as \(4,5\). The
field tags \(1,2,4\) collide with \(10,13\) in the
polynomial basis modulo \(t^4+t+1\). On the actual
affine tags 8 through 15 the high bit separates odd
and even cardinalities, but \(8,9\) and their six-tag
complement both give \((1,5)\). Every one of 2,048
mask bits on these affine tags agreed with the direct
field arithmetic.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_marks.py
~~~

The one-core M4 replay took 0.41 CPU seconds, 0.42 wall
seconds and 59,277,312 bytes peak. A pilot used 0.42
CPU seconds. The controls use direct enumeration and
the earlier independently checked sampling and wheel
bounds. A [forward implementation](quadratic_line_deep.py)
independently sums the contributions of the possible
stopping blocks. It reproduced 0.5008095359 and
0.5009903444 at the two single-guess tolerances.
No GPU, Colab or new prediction holdout was used.
