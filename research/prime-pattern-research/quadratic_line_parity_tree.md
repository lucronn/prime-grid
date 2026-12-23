# Exact single-guess performance of adaptive parity

## Protocol · 2026-12-18

Test the prime-researcher conjecture that on
independent identically distributed flags with
small mean, the best one-output depth-\(d\)
strategy using any adaptive parity masks succeeds
with probability exactly
\[
 1-(1-p)\frac{1-(1-2p)^n}{2np},
 \qquad n=2^d .
\]
Try to prove it by charging the deficit in distinct
output coordinates at every subtree. Allow answers
to be shifted by arbitrary known constants, and
leaves to repeat or point to known zeros. Compare
this with the [missed-pair bound](quadratic_line_deep.md).
Check every two-query strategy up to label permutation
on four bits and use a second implementation that
optimizes each final output after observing the
transcript. Check the induction inequality for
integer root overlaps, unused outputs and missed
coordinates through depth four. Test both \(np\le0.8\)
at large \(n\) and adversarially larger values.
Only assert a range satisfying the actual proof
inequalities. Test the case of zero density by
continuity. No fitted candidate labels.

For the application, the broad prior mean 1.111
already yields a separation. Also attempt a prior
mean of 1.1490 inside the narrower 1.1489–1.2169
scenario. The latter needs the deep sieve supply
fraction above roughly 0.09013. Try a global
two-group lower polynomial with orders
\(15,14,13,10,9,6\) on the \(2^{16}\) prefix.
Use the full product lower bound with the
[explicit progression theorem](quadratic_line_cells.md).
First test whether a perfect class-seven census
through \(2^{27}\) or \(2^{28}\) would suffice,
then run just the needed segmented class-seven
sieve for divisors of \(D\) between \(2^{26}\)
and that limit. Require the corresponding lower
fraction to clear the application even after
endpoints, exceptional roots and all residual
large gcds. Use the same modular exponentiation
and validate tiny segments directly. No full
36-bit sieve, large powers, additional primality
labels or accelerator work. Record pilot and final
costs, and distinguish the two global mean
hypotheses from an iid rate on screened labels.

## Exact binary decision theorem

Take a pool of at least \(n=2^d\) independent
flags of common probability \(p\), with \(np\le4/5\).
The task is to output one positive label using
at most \(d\) adaptive queries, each the parity
of any subset of flags. The optimum success is
\[
 \boxed{1-D_n,\qquad D_n=(1-p)\frac{1-(1-2p)^n}{2np}} .
\]
Use success zero when \(p=0\). This is an
information bound. It grants the ability to
compute every such parity.

Write \(z=1-p,\ e_k=(1+(1-2p)^k)/2\), the
probability of an even number in \(k\) positions.
For \(n=2m\), test the first half. If odd,
binary parity bisection finds one positive there.
If even, use the second half as a fresh problem
with one fewer question. At one label make a
guess. This gives \(D_1=z,\ D_{2m}=e_mD_m\).
The dyadic product telescopes by repeated
difference of squares, giving the displayed
formula. The case \(n=1\) is immediate even
when \(p>1/2\). Below take \(n\ge2\) and \(p>0\).

### Charging repeated or unavailable outputs

Pad to full depth and fix the algorithm's coins.
At any subtree let \(h\) be the number of distinct
fresh output labels among its leaves. Other
outputs are known zeros. Allow any additional
independent flags in questions and affine constants.
Put \(w=p/z\) and
\[
 g_k=(1-(k-1)w^2)/z .
\]
For every dyadic subtree size \(k\le n\), failure
is at least \(D_k g_k^{k-h}\). This holds for
\(k=1\) since a known zero always fails.

Here are the inequalities used in the induction.
Take \(k=2m\) and \(R_m=e_{m-1}/e_m\).
The sequence \(e_j\) is log-convex as a sum of
two positive geometric sequences. Thus
\(e_{m-l}/e_m\ge R_m^l\) and \(e_mR_m^m\le1\).
We have \((1-e_j)/e_j\le jw\), by summing
over a distinguished positive position of each
odd pattern and deleting that position's one.
By \(e_m=ze_{m-1}+p(1-e_{m-1})\),
\[
 zR_m\ge1-(m-1)w^2=z g_m .
\]
All penalties are positive since \(kp\le4/5\)
and \(p\le2/5\), with the \(k=2\) case direct
and \(p\le1/5\) for larger \(k\). Also
\[
 zR_m g_m\ge g_{2m},\qquad
 g_{2m}\le\min(R_m,g_m).
\]
The first follows by squaring \(1-(m-1)w^2\).
The second follows from the definitions and
\(R_m\ge g_m\). By induction \(D_k g_k^k\le1\)
using \(e_mR_m^m\le1\) on one power of size \(m\)
and \(D_m g_m^m\le1\) on the other. Even if
\(g_k<1\), the target \(D_k g_k^{k-h}\) is
then bounded by \(D_k\le1\).

Condition on all flags outside the fresh outputs
of this subtree. Their contributions are constants.
Normalize the root constant by swapping its children
if needed. Write \(A,B\) for the fresh output
sets available on answers one and zero, with
\[
 |A|=m-r,\quad |B|=m-s,\quad |A\cap B|=l,
 \qquad k-h=r+s+l .
\]
Let \(b\) of the \(B\)-only coordinates appear
in the root question. The following two failure
contributions are disjoint.

1. All \(A\) coordinates vanish and the \(b\)
   queried \(B\)-only coordinates sum to one
   modulo two. The wrong child is forced. This
   costs \(z^{m-r}(1-e_b)\).
2. All shared coordinates and the \(b\) queried
   ones vanish. The queried \(A\)-only bits have
   even parity, with probability at least
   \(e_{m-r-l}\). Condition on every \(A\) bit.
   The zero child has \(m-s-l-b\) fresh independent
   output labels, and its other output labels
   are known zeros. Apply induction. The failure
   contribution is at least
   \(z^{l+b}e_{m-r-l}D_m g_m^{s+l+b}\).

Using the three ratio inequalities above, the
second contribution is at least
\(D_k g_k^{k-h}(z g_m)^b\). Since the target
is at most one, its shortfall is at most
\(b(1-zg_m)=b(m-1)w^2\).
The first contribution by counting exactly one
positive among those \(b\) bits is at least
\(bpz^{k-1}\) when \(b>0\). This covers the
shortfall. For \(k=2\) it is zero shortfall.
For \(k\ge4\), Bernoulli's inequality on four
equal groups gives
\[
 z^{k+1}\ge (1-kp/4)^4(1-p)
 \ge (4/5)^4(1-0.8/k)
 > 0.4(1-2/k)\ge(m-1)p .
\]
This proves the induction. At the full tree we
need failure at least \(D_n\). For \(n\ge4\),
\(g_n\ge1\) since \(1-(n+1)p+p^2\ge0\) at
\(p\le0.8/n\). At \(n=2\) a repeated output or
an unavailable leaf leaves only one possible
fresh winner, with success at most \(p\le1-D_2\).
This completes the proof for arbitrary adaptive
masks including duplicate leaves. Mixing over
coins preserves the upper bound.

### Finite controls and counterexample outside the range

The [replay](quadratic_line_parity_tree.py) checked
5,308 possible induction coefficients across
depths one to four. It optimized the output after
each transcript on all 4,096 two-query mask trees
using integer weights. At probabilities
\(0,1/8,1/5,1/2\) the maximum success was
\(0,823/2048,353/625,7/8\) respectively,
matching the formula. At \(p=4/5\) with four
labels the maximum is \(124/125\), exceeding
the proposed \(608/625\). Two individual tests
followed by a fresh guess attain the larger
value. The theorem is restricted to sparse flags.

## Can the smaller uncertainty band change the answer?

Take \(n=2^{22}\) and \(S\) screened slots in
\(R=2^{252}\). As a proof device assign iid flags
of probability \(p=\lambda R/(2^{26}S)\).
For the broad hypothesis use \(\lambda=1.111\).
With the [previous supply bound](quadratic_line_deep.md)
of 0.08848490, \(np<0.78474\) and success is
at most 0.495472. For the narrower band take
\(\lambda=1.1490\). Now more precise supply
is needed. The theorem's success increases
with \(p\) here by the product of the \(e_j\).

### An improved global lower sieve

The old complete product exceeds
\(0.12651/1.038448\). On the rest charge
0.28792 for four roots per split prime through
\(Y=2^{36}\), all residual gcd classes divided
by \(Y\) above it, and the mass at divisors of
\(D\) in class 7 above \(2^{26}\). If a census
through \(2^b\) finds no new such divisors,
use the [progression mass and count](quadratic_line_cells.md)
from \(2^b\) to \(2^{30}\) plus
\(\lfloor166096418/b\rfloor/2^{30}\) minus the
lower prime count divided by \(2^{30}\).
Allow the gcd charge above \(Y\) even when
this counts the same prime twice. Multiply
the total additional mass by \(2^{26}/(2^{26}-4)\)
to bound the negative log.

For the incomplete period use the [same
two-group error formula](quadratic_line_deep.md)
with **odd** outer order five and inner orders
\(15,14,13,10,9,6\), giving the lower direction.
Use the 6,526-class prefix through 65,536, upper
product 0.206, mass at most 2.352727 for all
classes, and \(2^{33}\) large root classes.
The truncation loss is below 0.000108388 and
the 226-bit endpoint numerator costs less than
\(7.62\cdot10^{-9}\). All 1,089 count pairs
passed the pointwise bound.

Even a clean census through \(2^{27}\) gives
only 0.08998078 as a lower fraction and 0.500475
as the narrow-band success ceiling. At \(2^{28}\)
the projected figure clears the test. The
segmented check over \(2^{26}<p\le2^{28}\)
then found 1,334,040 class-seven primes and
**zero** divisors of \(D\). The independent
prime-researcher check used all odd sieving
divisors, scalar modular powers and smaller
segments. Its two octaves had 455,654 and
878,386 primes with no exceptions. The residual
class-seven mass is below 0.00966442. This
proves a global deep survivor fraction greater
than **0.09034256** per sign. The cap of
0.092728 still applies.

### Consequences

| Global mean interval | Mean used in prior | Upper \(np\) | Upper success |
|---|---:|---:|---:|
| 1.11–1.30 | 1.111 | 0.768603 | **0.489321** |
| 1.1489–1.2169 | 1.1490 | 0.794892 | **0.499284** |

Out-of-band probability is at most
\(\lambda 2^{26}/(\Delta^2 R)\) for distance
\(\Delta\) to the nearer endpoint, below
\(1.07\cdot10^{-60}\) in both cases. Dividing
the unconditioned success cap by one minus
this loss preserves both displayed upper roundings.
Thus in **each** interval, for every randomized
one-output 22-parity algorithm there is a fixed
admissible assignment on which it fails to
reach 50%. This uses the prior to prove existence
of a hard placement. The true flags of the
quartic family are fixed by arithmetic. Additional
arithmetic information, multiple guesses or
nonempty queries change the problem.

The [22 nonempty and 23 parity constructions](quadratic_line_deep.md)
therefore attain the optimal worst-case number
of answers of their types in both mean bands,
when a single candidate must be returned and
all flags are exact. These are decision counts.
The unsolved cost is still acquiring the answers.
The improved supply can only reduce the already
charged redraw risk. The independent direct
median stays at **252,934–253,125 T4-years**
to the displayed precision.

Run the [one-core command](quadratic_line_supply.md)
with the replay filename. The final M4 run used
0.66 CPU seconds, 0.70 wall seconds and 73,482,240
bytes peak. The pilot used 0.67 CPU seconds.
The independent census used 1.337 CPU seconds,
1.673 wall seconds and 20,021,248 bytes peak,
with under 0.001 CPU seconds for the additional
probability audit. No full 36-bit enumeration,
target powers, new prediction data, GPU or Colab.
