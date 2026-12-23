# Partial continued fractions on the screened progression

## Protocol · 2026-12-16

The [class-number method](regulator.md) needs an accurate
regulator estimate on millions of inputs. A possible predictor
could use the digits of many simultaneous continued fractions,
starting at small split ideals, to estimate the period. Test
the following stronger restriction on prime yield directly.

Write \(m=166096404,\ D=2^m,\ K=D/4\),
\(N_j=D^2/2+D+1+2Dj,\ y_j=\sqrt{N_j}\) for \(0\le j<K\).
Supply the full residues modulo every odd prime through
\(2^{26}\), giving all methods the same trial sieve and Euler
factors. Set these target observation limits before testing.

* Give the score a raw interval of \(j\) of length at least
  \(2^{m-4000000}\), an arbitrary specified class modulo the
  product \(P\) of these primes, \(\lfloor y_j\rfloor\bmod Q\)
  for \(1\le Q\le2^{1000000}\), and an interval for the
  fractional part of \(y_j\) of length at least \(2^{-2001024}\).
  Test whether the actual prime fraction for \(N_{j+h}\) is
  below eight per million in **every** such class, for any
  fixed offset keeping the whole interval in range.
* For a random block of 150 million raw positions allow joint
  scores on the leading \(3999998\) index bits, the residues
  above and all comparisons of the fractional parts to rational
  numbers of denominator at most \(2^{1000000}\), for all
  offsets at once. Use a common \(Q\). Include any partial
  quotients and split ideal choices determined by these data.
  Allow up to \(2^{40}\) independent uniform starts and twelve
  full tests with binary feedback. Reject this information as
  a sufficient predictor if the unconditional success ceiling
  is below 0.01%, granting zero cost to all observations,
  training and proposal generation.
* Try a second derivative bound after two finite differences.
  Apply an upper-bound sieve requiring only counts on progressions.
  Check the bit length of \(P\) by a floor-quotient recurrence for
  counts and sums of primes. Control nearby square roots by their
  common slope on each leading-bit interval. Check boundary cells,
  exact stopping of the continued fractions, and possible leakage
  from the other positions in a block.
* For small controls use all plus inputs at \(6\le m\le10\).
  Check the exact rational cuts of denominator at most 16
  against all regular continued fraction prefixes after the
  integer part with convergent denominator at most eight.
  Include \((P_0+y_j)/q\) for \(q=1,2,3,5,6,10,15\) and
  every \(P_0\bmod q\). Require a counterexample to doubling
  the convergent cap without changing the cut denominators.
  At \(m=10,12,14\) check the variation of neighbor differences
  at offsets through seven, in consecutive groups of four starts.
  Check exact sieve weights through 13 after trial division
  through five on the latter inputs, splitting by residue,
  integer-part parity and fractional half. Trial label all
  inputs. Independently check the floor-quotient recurrence
  against direct counts through \(2^{16}\).

These are theorem and arithmetic tests. Any failed bound or
identity requires revision. No feature is fitted or tuned on
the controls. The earlier confirmation sets remain reserved.

## Result and information available to the score

For uniform sampling within every prescribed cell in the
first test, the fraction with \(N_{j+h}\) prime is below
\(6.206\cdot10^{-6}\). This is under 44.52 times the
ordinary TF26 model. For the block experiment the probability
of a prime among twelve full tests is below **0.00745%**.
These are bounds on actual primes. They need no prior on
class numbers or on the distribution of prime labels.

Here are examples of information contained in the fractional
cuts. For an integer \(P_0\) known modulo \(q\mid Q\),
write \(a=\lfloor y_j\rfloor,\ x=\{y_j\}\). Then
\[
 \left\{\frac{P_0+y_j}q\right\}
   =\frac{((P_0+a)\bmod q)+x}{q}.
\]
Any rational threshold of denominator \(b\) on the left
pulls back to a threshold on \(x\) of denominator at most
\(b\). A continued fraction prefix after the integer part,
with final convergent \(u/v\) and predecessor \(u'/v'\),
has endpoints \(u/v\) and \((u+u')/(v+v')\). The observation
therefore determines all such prefixes with
\(v+v'\le2^{1000000}\). In particular one can report the
entire prefix obtained by stopping before the denominator
would exceed \(2^{999999}\). Outputting a longer prefix
within that cap is decidable from the same list of cuts.

For example one \(Q\) can include \(2^{450000}\) and all
23,000 primes through \(2^{18}\), counting 2 only in the
power of two. The [elementary primorial bound](probe.md)
keeps this below \(2^{1000000}\). The known residues give
the roots of \(P_0^2=N_j\bmod 4p\) for every odd split
prime \(p\) in that list. This allows simultaneous tails at
the two reduced surds with \(q=2p\), choosing \(P_0<y_j\)
as large as possible in each root class modulo \(2p\).
The theorem also allows conditioning on the Euler product
through the full sieve. The complete integer part of a surd
or the coordinates of a later reduced ideal can give extra
information.

## A finite sieve calculation without constructing the primorial

Use \(Y=2^{26}\). Compute counts and sums of primes at the
distinct floor quotients of \(Y\), including all integers
through \(\sqrt Y\). Start with the count and sum on
\([2,x]\). On processing a prime \(p\), for \(x\ge p^2\)
subtract the current counts between \(p-1\) and
\(\lfloor x/p\rfloor\), and subtract \(p\) times the
corresponding sums, in decreasing order of \(x\). This
removes composites of least prime factor \(p\) exactly once.
All needed arguments are among the floor quotients.

For odd primes through \(Y\), write \(b_p=\lceil\log_2 p\rceil\).
The count is \(C=3957808\),
\(\sum b_p=98570835\), and
\(\sum 2^{26-b_p}p=198758163838724\). Thus the mean of
\(p/2^{b_p}\) is below \(3/4\). By AM–GM and
\((3/4)^5<1/4\), the product \(P\) has
\(\log_2 P<98570835-2C/5=96987711.8\).

The same counts sharpen the [survival estimate](overlap.md).
For \(V=\prod_{3\le p\le Y}(1-1/p)\) use the exact product
through 8192. For \(1\le i<8192\) let
\(A=\lfloor Y/(i+1)\rfloor,\ B=\lfloor Y/i\rfloor\),
with prime count \(c\) and sum \(s\) on \((A,B]\).
Skip empty intervals. By Cauchy–Schwarz and the secant
upper bound for \(1/(p-1)\),
\[
 \frac{c^2}s \le \sum\frac1p
 \le\sum\log\frac p{p-1}
 \le\sum\frac1{p-1}
 \le\frac{(A+B-1)c-s}{(A-1)(B-1)} .
\]
Rounding each bound outward to units \(10^{-12}\), the
total log correction is between 0.690103976268 and
0.696639266408. Alternating Taylor bounds give
\[
 0.06203297<V<0.06243971 .
\]

## Distribution of the square-root cells

Consider any progression \(j=j_0+Un\) within the raw interval
with \(2^{111999999}<U\le2^{112000000}\) and length
\(L\ge2^{50000000}\). The normalized interval discrepancy
of \(\{y_j/Q\}\) is below \(2^{-3005000}\), uniformly for
the allowed \(Q\). The large step here is an auxiliary
refinement. No array of this length is needed.

### Finite differences

Write \(e(t)=\exp(2\pi i t)\). At a frequency
\(1\le h\le T=2^{3010000}\) put \(F(n)=h y_{j_0+Un}/Q\).
Take positive difference steps \(a<2^{6400000}\) and
\(b<2^{12800000}\). Since
\[
 F^{(4)}(n)=-15(h/Q)(DU)^4/y_{j_0+Un}^{\,7},
\]
the second derivative of \(g=\Delta_a\Delta_b F\) has
constant sign and magnitude between \(\lambda\) and
\(12\lambda\), by integration, where
\[
 \lambda=15(h/Q)ab\,U^4/D^3,\qquad
 2^{-68000000}<\lambda,\qquad 12\lambda<2^{-28000000}.
\]
The factor 12 uses \(2^{7/2}<12\) over the full input range.

To see the second derivative estimate directly, the consecutive
increments \(d_n=g(n+1)-g(n)\) are monotone with spacings
between \(\lambda\) and \(12\lambda\) in absolute value.
With \(\eta=\sqrt\lambda\), each strip within \(\eta\)
of an integer contains at most \(1+2\eta/\lambda\)
increments. On a run with
\(k+\eta<d_n<k+1-\eta\), the sum of \(e(g(n))\) over the
corresponding indices costs at most \(1/\eta\). Telescope
\((e(g(n))-e(g(n+1)))/(1-e(d_n))\). The multiplier has
real part \(1/2\), monotone imaginary part
\(\tfrac12\cot(\pi d_n)\), endpoint magnitudes at most
\(1/(4\eta)\) and total variation at most \(1/(\pi\eta)\).
There are at most \(12\lambda L+2\) strips of each kind.
Including the last term, the doubly differenced sum divided
by the original \(L\) has magnitude at most
\[
 L^{-1}+48\sqrt\lambda+8/(L\sqrt\lambda)<2^{-13999994}.
\]

Let \(M_i\) be the maximum such normalized magnitude after
\(i\) differences, over the designated steps and frequencies,
using only overlapping indices. Padding by zero, averaging
over \(H\le L\) shifts and applying Cauchy–Schwarz gives
\(M_i^2\le 2/H+2M_{i+1}\). Indeed the shifted sum is
supported on at most \(2L\) indices, the diagonal costs
\(HL\) and all off-diagonal terms cost at most
\(H(H-1)LM_{i+1}\). Using the second and first step caps
for \(H\) in turn gives \(M_1<2^{-6399999}\) and
\(M_0<2^{-3199998}\).

### From Fourier bounds to intervals

Use \(\epsilon=2^{-3005002}\). Enlarge or shrink the
interval by \(\epsilon\) at each end on the circle, saturating
at the full or empty circle. Convolve these two indicators
with 1024 uniform probability densities of width
\(\epsilon/1024\) centered at zero. The total displacement
is at most \(\epsilon/2\). This gives a majorant and a
minorant for any endpoint conventions, with mean errors
at most \(2\epsilon\). The nonzero Fourier coefficients
at integer \(h\) are bounded by
\[
 \frac1{|h|}\min\left(1,\frac{1024}{|h|\epsilon}\right)^{1024}.
\]
Through \(T\) the discrepancy contribution is below
\(2(1+\log T)M_0\). The tail is at most
\((2/1024)(1024/(T\epsilon))^{1024}\) by integration.
Adding both and the mean error proves the claimed discrepancy.

## Prime fraction in every prescribed cell

Fix the allowed raw interval of length \(H\), \(j\bmod P\),
integer residue and fractional interval. The last two together
form one interval for \(\{y_j/Q\}\) of width
\(w\ge2^{-3001024}\). Put \(z=2^{7500000}\).
For every squarefree \(d\le z^2\) prime to \(2P\), also
require \(d\mid N_{j+h}\), now with \(h\) a fixed offset.
This means exactly one class modulo \(Pd\) by CRT. Refine
it by powers of two to a union of progressions of step
\(U=2^aPd\) in the required range. This works since
\(Pd<2^{97000000+15000000}\). Each refined progression
has at least \(H/U-1>2^{50000000}\) entries.

Summing the discrepancy bound back over the refinement,
the number of indices is
\[
 \frac{Hw}{Pd}(1+\theta_d),\qquad
 |\theta_d|<2^{-3975}.
\]
Indeed the relative discrepancy per piece is at most
\(2^{-3976}\) and rounding the original progression size
has relative cost at most \(Pd/H\). With \(d=1\) there
are more than \(2^{62000000}\) positions in the cell.
Dividing by that cell count gives divisibility probabilities
\((1+\delta_d)/d\) with \(|\delta_d|<2^{-3900}\).
TF26 survival at the tested offset is fixed in the cell.

For clarity, define
\[
 G=\sum_{q\le z,(q,2P)=1}\frac{\mu(q)^2}{\varphi(q)},\qquad
 W(n)=\frac1G\sum_{q\le z,(q,2P)=1}
            \frac{\mu(q)c_q(n)}{\varphi(q)}
 \]
with Ramanujan sums \(c_q(n)\). Each prime input exceeds
\(z\), so \(W=1\) there. Under exact divisibility frequencies
\(1/d\) the mean of \(W^2\) is \(1/G\) by orthogonality.
Equivalently average over a full common period. Expanding
\(c_q(n)=\sum_{d\mid(q,n)}d\mu(q/d)\) shows the coefficient
of \(1_{d\mid n}\) for squarefree \(d\le z\) prime to \(2P\)
is
\[
 \lambda_d=\frac{\mu(d)d}{\varphi(d)G}
  \sum_{\substack{b\le z/d\\(b,2Pd)=1}}
  \frac{\mu(b)^2}{\varphi(b)} .
\]
Its magnitude is at most one, since each such \(b\) can
be multiplied by every divisor of \(d\) inside \(G\).
The total factor is \(\sum_{a\mid d}1/\varphi(a)=d/\varphi(d)\).
Thus the actual prime fraction in the cell is bounded by
\[
 \mathbb E W^2
 \le \frac1G+2^{-3900}\sum_{d,e\le z}\frac1{[d,e]}
 \le \frac{2}{V\log z}+2^{-3800}<6.206\cdot10^{-6}.
\]
For the sum write \(d=ga,e=gb\) with \(g\) the gcd, and
bound the three harmonic sums by \((1+\log z)^3\).
For \(G\) group integers by radical as in the
[modular probe bound](probe.md), giving
\(G\ge\varphi(2P)\log(z)/(2P)=V\log(z)/2\).

## A joint score on translated blocks

Assume fresh independent uniform starts, keeping each start
hidden except for the allowed observations. Give a simulator
the top index bits, \(j\bmod P\), integer residue and a
grid of mesh \(g=2^{-2001024}\) for the fractional part
at each start. These give precisely cells of the kind just
bounded. Truncate the fractional part at the left endpoint
of its bin.

Let \(j_0\) be the left endpoint of a leading-bit interval,
of length \(2^{m-4000000}\). Except when the block crosses
the interval end, simulate \(y_{j+h}\bmod Q\) by adding
\(y_{j_0+h}-y_{j_0}\) to the truncated start value modulo
\(Q\). Since \(|y''_j|\le3/D\), the error in this increment
is at most \(3h\,2^{-4000000}<g\). The total error modulo
\(Q\) is below \(2g\). All the raw residues at every offset
are obtained by addition. The leading bits are constant.
End crossings, including wrap, cost at most
\(2^{40+28+4000000-m}\) across all the proposed blocks.

For each actual offset, including cyclic wrap, the raw
index is marginally uniform. Apply the same discrepancy
lemma with \(Q=1\) by partitioning the entire index range
into progressions of step \(2^{112000000}\). The chance
of distance at most \(2g\) to a given cut on the circle
is at most \(4g+2^{-3005000}<8g\). The cut at zero accounts
for the integer residues. There are at most \(2^{2000000}\)
distinct rational cuts modulo one. Across all positions
and starts the union bound, including end crossings, is
below \(2^{-952}\).

Freeze the score's randomness. Condition on the **simulated**
cells and take the list of tests it would make on the
all-negative path. The start cells remain independent
uniform draws within the prescribed restrictions. Each
chosen offset has prime probability at most the single-cell
cap. For the last leading-bit interval use the affine formula
for \(N_{j+h}\) even beyond \(K-1\) in this simulated list.
The sieve proof only needs the shifted number to exceed \(z\).
Actual wrap is already charged to the crossing risk.
The first actual success must occur in that list unless
the coupling failed. Add the error after applying the union
bound. This avoids assuming that conditioning on good
approximations leaves the starts uniform. The proof also
allows adaptive residue moduli whose lcm per block stays
within the same bound. On any fixed transcript, the residue
restrictions give one class modulo their lcm. Replacing any
start by another in its cell replays all the earlier choices.

Independence of the starts matters. For example rotations
of the bits of a single uniform index all have uniform
marginals, but a few dozen exposed leading pieces can
reveal every bit. Likewise binary feedback on failed tests
is used when fixing the list. Detailed factors or residues
from a failed full test can supply further information.

## Cost, controls and consequences

Run [python3 -B cf_sieve.py](cf_sieve.py) and
[python3 -B cf_check.py](cf_check.py). The exact checks
covered 511 prime count and sum pairs, 20,832 lists of
partial quotients, 28,098 neighboring increments and 96
conditioned sieve cells. Trial division labeled 5,616 inputs.
In the latter three sizes, 2,868 inputs survived through five,
including 576 primes. The sieve majorant dominated the exact
count in every cell. At \(N=2625,3393\) the fractional parts
both lie between \(3/13\) and \(1/4\), in one order-16
Farey interval. Their prefixes through denominator 16 are
\((4,3)\) and \((4)\). This falsifies a larger prefix
claim based on these cuts alone. Independent reviews checked
the prime product and weights, derivative constants and
adaptive block argument. Apple M4, 0.24 CPU seconds total,
under 22.5 MiB peak RSS.

At 26.11 days per test with a separate successful proof
replay, twelve full tests fit in 365.25 days. Even with
free feature computation, sieving, setup and retries the
twelve-test union bound is below 0.00745%. At least 80,578
full tests would be needed for 50%, costing over 5,760
T4-years with replay at that rate. The forecast of 355,449
T4-years at ordinary independent odds receives no discount.

The tighter range \(0.062<V<0.0625\) also changes the
**conditional** regulator budget. Taking gaps of 100,000
on either side of the mean bounds in the [shift variance
argument](overlap.md), 112 million raw positions give
6.844–7.10 million survivors except with risk at most
0.0007 plus \(2^{-254}\), including the 4096 Euler error.
At 75% class-one recall the independent scenario would
exceed 51.01% success with 2.8965 seconds per survivor.
For 150 million positions the corresponding planning range
is 9.2–9.475 million, success above 61.66% and 2.1705
seconds per survivor. These estimates include all prior
reserves. Such a predictor would have to use information
beyond the permitted partial quotients and residues.
