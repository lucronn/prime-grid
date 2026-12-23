# A reply lower bound and a small structured mask family

## Protocol before the numerical checks · December 21, 2026

Work on the [balanced shift-44 rectangle](gfn_theta_balanced.md).
Each binary query is an arbitrary linear parity of the
ordinary marks with a known optional offset. Allow adaptive
queries, private randomness and one final nominated cell.
A successful nomination requires the full deterministic
proof and replay. Keep all previous fixed costs.

* Under equal prime marginals on the 6,664,809 survivors
  through 32 bits, try to rule out **22 calls** even if
  they are free. With \(K=2^{21}\), sort possible outputs
  by the first reply. Freeze every bit outside their union
  of size n. On the side whose exclusive outputs require
  masked xor one, count lost singletons and doubletons.
  Predict a success ceiling below .49 at either calibration
  including all changes due to shared fresh gates and
  possible false marks. Check the sharp monotonicities by
  rational inequalities. Construct a legal thinning law.
  Test all small output set pairs, parity masks and outside
  offsets through union size six at two rates. Check the
  signed replacement bound against all strike sets through
  size six, including a failed independent comparison.
  No claim for arbitrary side information, nonlinear
  replies or multiple proof attempts on different nominees.
* Conversely try to meet the same .500087571661 threshold
  in **23 calls** with just 13 random bits for geometry.
  Pair opposite positions of each axis. Label the first
  1,383 by 11-bit rank and the second by the same ranks.
  Use one random Walsh character on both axes with a
  uniform offset on the first and a fair transpose.
  Count only odd total and separated pairs as successes,
  charging the entire third-moment upper tail at four.
  Require a 3/8 pair floor. Check physical character
  separation using exact binary orthogonality, all
  distinct pairs on a scaled panel and every support
  on a 4 by 4 panel. Require a missed rectangle and
  a counterexample to dropping the offset on shared
  seeds. Check that every trial restricts each axis
  to a contiguous interval or a contiguous range of
  paired ranks intersected with one affine equation.
  Count every revisited position and all omitted draws.
  Retain every candidate, including the known early zeros.
  The 23-call construction remains conditional on an
  exact reader. Use at most two low-priority local CPU
  seconds and no cloud or physical primality tests.

## Why a root parity costs more than one output bit

Use the 6,664,809 unresolved entries at the frozen 32-bit
cut. Fix the strategy's random seed. A tree of depth 22
has at most \(2K\) leaves, \(K=2^{21}\). The union of its
possible survivor nominations has size \(n\le 2K\).
First use independent prime bits with rate
\(p=1.781072417990197\cdot32\rho/333192839\) and
\(w=p/(1-p)\). Conditional on all bits outside the union,
the first reply is a linear parity plus a constant offset.
Each branch has at least \(u=(n-K)_+\) exclusive candidates
since the other branch has only K leaves.

Take u such candidates on the branch that needs linear
part one. Suppose b of them occur in the first mask.
If the union contains only one prime in the other
\(u-b\) candidates, the first query takes the wrong
branch. The same holds on exactly two primes in the
b masked candidates. Those disjoint losses plus an
empty union give a miss probability at least
\[
 (1-p)^n\left(1+(u-b)w+\binom b2w^2\right)
 \ \ge\ (1-p)^n\left(1+\binom u2w^2\right).
\]
Increasing b by one changes the extra term by
\(-w+bw^2\le0\) because \(Kw<1\). The last bound
decreases through \(n=2K\), since a one-step increase
adds at most \(Kw^2<w\) to the parenthesis and
multiplies by \(1/(1+w)\). This proof allows adaptive
queries on arbitrary subsets. A single final nomination
is essential.

At a fresh gate condition on all other gates and
terminals. For any Boolean output event expand its
indicator as the no-strike value plus the change for
each individual strike. On a set of s strikes the
remainder is zero for \(s<2\) and otherwise has magnitude
at most \(s\le2\binom s2\). The constant and linear terms
agree in expectation for shared and independent strikes.
Their joint pair probabilities are at most \(2/k^2\)
and \(1/k^2\) respectively. Thus each pair reaching the
gate costs at most \(6/k^2\). The [previous pair-survival
bound](gfn_theta_rectangle_arms.md#accounting-for-the-shared-columns)
gives a total charge of at most
\(3\cdot1.2^2 U/(1-2U)\), \(U=.000154190\).
Add the square charge on every survivor, allowing even
a false bit to help the strategy, and grant free perfect
execution, proof and replay for this upper comparison.

Equal rates can occur in the stated model. As an example
retain the prescribed signs and all fresh prime columns
through 40 bits. Regardless of which columns are enabled,
each marginal survival is at least the telescoping
product \(\prod_{k=512}^{131071}(1-1/k)=511/131071>p\).
Independent terminal retention at p divided by its own
survival probability achieves the required rate.
This example suffices to test a guarantee across the
model. A different calibration with concentrated mass
could give greater success.

| 22 replies, upper bound | Nominal | .99 density |
| --- | ---: | ---: |
| Independent, output union alone | .512008358 | .508494637 |
| Independent, include root losses | .480609493 | .477499026 |
| Root plus gate and square uncertainty | .481403715 | .478293248 |
| All siblings plus sharper charges | .470311331 | .467339049 |

The [root calculation](gfn_theta_reply_limit.py) uses
\((1-p)^{2K}\ge\exp(-2Kw)\) and the degree-35 lower
Taylor enclosure. The [independent audit](gfn_theta_reply_audit.md)
uses every sibling off the zero transcript and all even
support sizes. With unequal rates capped by \(1.2/M\)
it still gives an upper bound .485555418578351. The
22-call lower limit applies to the uniform guarantee
in this parity and one-nomination model. It gives no
bound for a reader allowed separate predictive evidence.

## Thirteen random bits for the 23-call construction

Index both ordered axes by \((j,b)\) for
\(0\le j<1383,\ b\in\{0,1\}\), representing positions
\(j+1383b\). Draw one uniform 11-bit u, a fair bit c
and an independent fair transpose. On the first axis
select the half A given by \(b=u\cdot j+c\bmod2\)
using binary inner product. On the second use the
same u and offset zero for B. Every half and its
complement contains exactly one representative for
each j. Sort a half by j. The three arms are
\(A\times Y,\ A^c\times B,\ A^c\times B^c\).
For the first arm, halve the full second axis once.
Thereafter each piece of the [interleaved descent](gfn_theta_nonstrip.md)
is an interval in each inherited order. Thus an axis
is either an ordinary interval or a range of j with
one affine bit constraint. Slicing a current interval
by a contiguous subrange preserves this property.
Only 8,192 geometry choices exist, with no sampling
rejection or full random permutations.

On either axis two distinct indices with equal j are
always separated. Otherwise their nonzero xor has
balanced inner product with u. If the pair differs
on both axes the first cut alone separates it with
probability at least one half. If it shares an axis,
one orientation gives at least one half and the other
at least one quarter. In the latter case c makes the
shared coordinate miss the first arm with conditional
probability one half for **every** u. Thus the worst
case is at least \(3/8\). Omitting c leaves the first
index \((0,0)\) always selected and can give only
one quarter after averaging orientations.

Charge no detection at all on positive even counts
above two. With the [same G, P and third moment
bound](gfn_theta_balanced.md#conditional-price-and-checks)
the net lower bound is
\[
 P+\tfrac38(G-P-H_3/24)-.0040042001
          -6664809\cdot1.919270195\,10^{-11}.
\]
It is **.504071054549 nominal / .501958907188 at .99**
rounded down. The full-path guarantee with uniform
permutations is higher. On a 4 by 4 board the four
corners in rows 0 and 1 and columns 0 and 3 never
give any odd outer arm. The row and column differences
have equal low xor and opposite high bit, so exactly
one axis splits. This miss concerns the arm test.
A later reply inside the fallback can still succeed.

The checks covered 223,944 small root comparisons,
508 remainder cases, all 2,047 nonzero character
differences, 24,810 pairs on four small boards and
all 65,535 nonempty 4 by 4 supports. Exactly 511
supports on that board missed every outer test.
The observed worst pair probabilities were 1/4
without the offset and 3/8 with it.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_reply_limit.py
~~~

A low-priority Apple M4 run used .07 CPU / .08 elapsed
seconds, peak RSS 20,103,168 bytes. No physical labels
or accelerator work. The same 7,650,755 visits and
23 calls still have to fit 26,074,737.385 seconds
after the slower fixed proof, replay and setup fees.
The reader remains open. Credit 0% saved and 1.0000×
against the [matched 124,636.58 T4-year projection](gfn_rectangle.md#matched-cost-results).
