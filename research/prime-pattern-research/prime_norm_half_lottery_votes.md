# Exact vote thresholds on short coprime periods

## Protocol · 2026-12-20

The [stability test](prime_norm_half_lottery_tails.md) leaves
open threshold decisions made with very small margins. Compare
the entire selection event with actual primes at both proof
depths of the [two-packet draw](prime_norm_half_lottery_runs.md).
Use 1,024 rows of 32,767 slots, no prior exclusions, the full
small-prime screen and both 3.8 million caps. Keep the choice
of a uniform accepted position from the first nonempty packet,
or any priority order fixed before the additional observations.
Allow different thresholds and tables for every position and
arbitrary dependence across positions within a period.

* Condition on slopes, prior coins and both screening residues.
  Allow up to \(2^{40}\) binary votes on a common list of
  pairwise coprime additional moduli at most \(2^{64}\).
  A vote can use all of one residue. Include cyclic parities,
  arbitrary precomputed tables and data-dependent choices using
  the free observations. Use integer vote sums, including atoms,
  constant votes, unequal biases and exact ties. Require that
  every proposed reduction include the actual local unit classes.
* Test arithmetic transfer to independent residues conditioned
  on a prime at one fixed slot. Price every joint pattern of
  up to 440,000 moduli under Dirichlet GRH. Compare with raw
  residues on that same list. For the deeper packet try a
  positive Selberg weight instead of progression estimates.
  Keep the floor errors, the cost of all extra prime factors
  and the difference between a majorant and the prime count.
* For joint characteristic functions expand each local phase
  about its independent mean. Truncate after centered degree
  220,000 and bound the recursion error by the last retained
  term for each prefix. Test the prediction that the squared
  norm of that term is exactly one Poisson-binomial mass.
  Require accuracy on a box with sum of marginal frequency
  times standard deviation up to 420, including correlated
  coordinate sums. Compare against the one-dimensional
  Taylor and smoothing approach. Use separate exact Fourier
  inversion for small variances.
* In groups of eight through twelve positions, upper-bound
  selection by winning inside the group. Test a one-sided
  majorant on the selected position and shifted competitors
  on earlier ones. Sum over the group using the same raw law.
  Include the final partial group, both packet caps and all
  approximation errors. Target a chance below .50 for the
  shallow proof path. Preserve separate results for any
  per-slot statement, transfer to a deeper path and extensions.
  No inference of prime enrichment from a negative bound.
* Exact controls before the first replay. Use parity-conditioned
  fair bits through 12 coordinates with both parity choices,
  heterogeneous weighted residues and phase values among the
  fourth roots of unity. Check the matching moments, top-degree
  squared norms, prefix telescoping and a deliberately false
  full-independence control. Use small CRT grids with partial
  periods, true signed cyclic words, a nonunit class, shared
  and repeated factors, varying thresholds and correlated
  positions. Exhaust all binary outcomes up to group size ten
  for the selection inequality. Test the sign and sampling
  identities on half-integer grids with inverse bandwidths
  from two to 32 including nonintegers. Reject any deterministic
  identity on one discrepancy. Use integer and ball arithmetic
  for the physical constants and no full-size labels.

### Numerical choices before replay

Use frequency budget 420 with equal shares in groups of
\(r=8,\ldots,12\). For the current slot use
\((1+H(x)+K(x))/2\), where \(K(x)=\operatorname{sinc}^2(x)\)
with the normalized sinc and \(H\) is the Beurling approximation
to the sign. For preceding slots use \((1+H(x-1))/2\) as the
acceptance score, so one minus that is the rejection factor.
Check the unit-shift identity with a square of two neighboring
sincs, a .01 leakage allowance per predecessor, and the mass
of the difference on the full grid. Use exact integer thresholds
when the bandwidth reaches \(\pi\). Check the univariate effect
of a 420 budget on the expected size of any threshold shortlist
capable of .50 success. For that calculation use a positive
one-root sieve through \(2^{52000000}\), omitting the extra
prime factors of every modulus. Compare with an unweighted
sieve control and use the [screen](prime_norm_half_lottery_inert.md)
through \(2^{22}+1\). Include the exact cost of moving from
independent residues to the physical anchor distribution.

For controls take all parities on even lengths four through
twelve, four weights with denominators 3, 4, 5, 6 and three
choices of correlated signed vote lists on the 600 clip.
Check at least one case where treating repeated factors as
independent changes the outcome. Use integer moments and
exact Gaussian-integer products for the prefix identities.
Check actual screen cells for a finite prime majorant with
sieve primes disjoint from the vote moduli.

### Refinements after the initial controls

At clip 600 the words at five and ten are identically zero.
The first attempted negative control therefore had the right
answer even under false independence. Keep that case and the
repeated five. Add shared seven and fourteen, repeated seven,
and a coprime 7, 11, 13 panel with no constant words. Check
the common frequencies chosen from the raw variances against
the changed variances when one candidate is forced to be a
unit. Allow a maximum summed phase variance of 176,401 in the
prefix bound.

Independently test the arithmetic transition on a small full
grid for both the uniform and unit classes. In the comparison
of thresholds give the selected position the unused bandwidth
from the later competitors. Test equal budgets and a fixed
budget of 35 per predecessor for groups of twelve. Use only
upper bounds on the positive part of the excess if the two
bandwidths differ. Price the last position separately, since it
will never be a predecessor. Check the effect of the change on
both the GRH path and the deeper positive-sieve path.

### Additional shared-factor test

To allow overlapping periods, give the observer an initial
adaptive transcript fixing the anchor modulo \(L\), a multiple
of the screen with \(\log_2 L\le33000000\). Try \(2^{42}\)
additional pairwise coprime residual blocks of at most 64 bits,
a 100,000 centered degree, frequency budget 270 and ordered
groups of ten. Include the new prime factors of \(L\) in the
unit price exactly once. Check whether **all** explicit dense
period lists \(q\le2^{64},\ \sum q\le2^{66}\) can first be
reduced to blocks on single prime powers by spending part of
that transcript. Use the lcm through \(2^{24}\) followed by
one smaller prime power for each period still containing two
large powers. Check the count using the existing prime census
and test all small periods through \(y^2\) and selected
periods up to \(y^3-1\) at \(y=8,16,32\). Include nested
powers of one prime. Distinguish arbitrary compression to one
binary vote per residual prime from a sum retaining multiple
values at that prime.

## Decision

On the shallower proof path the probability that the ordered
threshold rule selects a prime is below **.35188**, assuming
Dirichlet GRH. This includes an independently randomized order,
so it covers the uniform first-nonempty-packet choice. The
result applies even when a one-vote change flips the answer.
The allowed votes can be arbitrary binary tables on their own
residues, with any dependence across candidate positions in
the same table. The bound grants free acquisition.

For either depth, a second result permits **any** subsequent
processing of the accepted list. To contain a prime with
probability at least .50, its expected length must exceed
**1,915,682** at the shallow depth under GRH, or **259,596**
at the deeper depth by a positive sieve. This does not put
a small upper bound on success of a powerful second stage
working on a sufficiently large list. The deeper ordered
selection bound itself is inconclusive.

### What is observed

Fix the [two actual packets](prime_norm_half_lottery_runs.md).
A packet has a uniform integer anchor \(0\le a<K\), a slope
drawn independently and labels
\[
   N_i(a)=N_i(0)+6\cdot2^d a
\]
at each fixed row and slot \(i\). Write \(W\) for the product
of primes from five through \(2^{22}+1\) and
\(\delta=\varphi(W)/W\). The [earlier counts](prime_norm_half_lottery_inert.md)
and [fixed point check](prime_norm_half_lottery_tails.py) give
\(.11<\delta<.110454\). Condition on both slopes, the two
anchors modulo \(W\), and all prior coins. This fixes both
screened lists, including the abort above 3.8 million retained
slots in either packet. Retain the original prior exclusions
of zero. The packets can overlap.

For one packet, write \(a=a_0+Lh\) with \(L=W\) initially.
The remaining \(h\) runs over \(H_0\) consecutive integers.
The two proof choices give

| \(d\) | \(\log_2 K\) | lower bound on \(\log_2 H_0\) |
|---:|---:|---:|
| 110,731,001 | 221,461,780 | 213,073,146 |
| 166,096,019 | 166,096,762 | 157,708,128 |

Use \(\log_2 W<8388634\). Allow a list of \(n\le2^{40}\)
moduli at most \(2^{64}\). A modulus \(q\) for the anchor
reduces to \(q/\gcd(q,L)\) for \(h\). Require the resulting
moduli \(q_\ell\) to be pairwise coprime. At each slot
\[
          X_i=\sum_{\ell=1}^n B_{i\ell}(h\bmod q_\ell)
\]
is an unweighted sum of binary votes. Accept if
\(X_i\ge k_i\), allowing arbitrary integer thresholds,
zero or constant votes, and arbitrary tie priorities set
before the remaining residues. The functions, order,
thresholds and moduli can use the fixed information.
For instance, a clipped cyclic product evaluated at
\(S_i\bmod q\) is such a function of the anchor. All
positions in a packet share the family of independent
residue blocks in the reference law. Within a block their
votes can be identical, opposite or otherwise dependent.
A first-nonempty selection is contained in the event that
its chosen position wins among any group of its own packet
that includes it. This avoids assumptions about correlations
of accepted positions or independence after selection.

## Four probability measures

The reference \(U\) draws every block residue independently
and uniformly. For a proposed position \(i\), write \(U_i\)
for this law conditioned on \(N_i\) being a unit at every
prime in the moduli. If a prime already divides \(6L\),
\(N_i\) is either fixed to a unit or the proposed position
cannot be prime. In the latter case omit it from the prime
upper bound. All other prime divisors impose one forbidden
class each. Thus \(U_i\) is still a product over blocks.

The two physical measures are the actual uniform anchor
inside the transcript, and that same anchor conditional
on the proposed label being prime. At the deeper depth
replace the latter by a positive upper sieve. The transfer
only requires agreement on sets of at most \(s=440000\)
blocks. Agreement on the full list would be a much stronger
hypothesis.

### Cost of unit conditioning

For a set of new prime factors above the screen with total
logarithm to base two at most \(2^b\), put
\(D=\prod p/(p-1)\) over that set. Use the
[Rosser–Schoenfeld product bound, Theorem 8](https://doi.org/10.1215/ijm/1255631807)
at \(x=2^b\) and the [elementary bound on \(e^\gamma\)](quadratic_line_radius_strip_square_budget.md).
There are at most \(2^b/b\) prime factors above \(x\),
each contributing at most \(1/x\) to \(\log D\). Dividing
out the known factors through the screen gives
\[
 D\le\frac{.110454}{3}\,1.782\,b\log 2
   \left(1+\frac{1}{2(b\log 2)^2}\right)e^{1/b}.
\]
With \(b=46\) this gives \(D<2.15\) for the entire list.
Consequently \(E_{U_i}f\le D E_U f\) for nonnegative \(f\).
If the initial transcript itself has extra prime factors,
charge their part of \(D\) in the marginal instead, once.

### Arithmetic errors at low orders

For at most \(s\) specified blocks the product \(Q\) of
the moduli is at most \(2^{64s}\). Uniform anchor probabilities
of any particular joint residue have error at most \(1/H_0\)
against \(1/Q\). In the shallow case use the
[two-endpoint GRH progression bound](quadratic_line_radius_strip_grh.md).
The progression step for the prime count is
\(6\cdot2^d L Q\). Take the **same label interval** from
the first label minus one through the last label for every
residue. The logarithmic integral main term is identical
in every admissible class, including at a partial period.
Each class has absolute error below \(2^{166096420+29}\).
Excluded classes contribute nothing, since the label
exceeds every possible shared prime. The total prime count
in the base progression exceeds \(H_0 2^{-27}\). This
follows by the same main term, using \(N<2^{332192840}\),
stride to totient ratio at least three and the endpoint
error. Its fraction is at most
\[
       p_+/\delta,\qquad p_+=1.30289\cdot10^{-8},
\]
for \(L=W\), by \(N>10^{99999999}\), the stride to
totient ratio \(3/\delta\) and the same error allowance.
Extra prime factors of \(L\) add their unit price.

Normalizing by the prime count and summing the absolute
residue errors gives at most
\[
  \frac{2^{166096420+29+27+64s+2}}{H_0}
\]
error for a joint function bounded in modulus by one
against \(U_i\). This includes the denominator error.
Even after multiplying by \(2^{41s}\) there are 776,668
bits of slack. At the deeper depth this direct comparison
does not suffice.

### A positive measure for the deeper depth

Use \(z=2^{52000000}\). In the [Selberg square](quadratic_prefix.md)
omit all primes dividing \(6L\prod q_\ell\). Sieve one
class per remaining prime, the multiples of that prime in
the label. Write
\[
 G=\sum_{\substack{u\le z\\(u,6L\prod q_\ell)=1}}
             \frac{\mu^2(u)}{\varphi(u)},\qquad
 \psi=\left(\sum_{\substack{u\le z\\u\mid N_i}}\lambda_u\right)^2
\]
with zero coefficients off the indicated squarefree support,
\(\lambda_1=1,\ |\lambda_u|\le1\). The square dominates
the prime indicator. The independent main term is \(1/G\).
Grouping the harmonic sum by its radical outside the omitted
set as in the [residue bound](prime_norm_half_lottery_tails.md)
gives \(G\ge\delta\log z/(3D)\). Also
\(G\le(1+\log z)\prod_p(1+1/(p(p-1)))<2^{27}\), by
expanding \(u/\varphi(u)\) into a divisor sum.

Every pair of weight indices fixes one progression coprime
to \(Q\). Thus the unnormalized expectation of \(\psi\)
on one particular joint residue is within \(z^2/H_0\) of
\(1/(QG)\). Normalize the measure to probability. The total
error against \(U\) for a bounded function on these blocks
is at most \(2^{28}z^2 Q/H_0\) with the factor two for
the denominator, using the exact main mass to bound the
change from normalization. There are 7,508,100 spare bits
even after charging \(2^{41s}\). Undo the normalization
at the end with \(E\psi\le1/G+z^2/H_0\). This comparison
uses neither an independence assumption on actual labels
nor GRH.

## A joint characteristic function at finite cost

There is a benefit to expanding **one phase per residue**
rather than taking separate powers of the score coordinates.
Let the reference be \(U_i\) or \(U\) as appropriate and
let \(\mathcal P\) be the corresponding physical probability
law above. For arbitrary real frequencies \(t_j\) on a group
of slots put
\[
 v_\ell=\exp\left(i\sum_j t_j B_{j\ell}\right),\quad
 m_\ell=E_{\rm ref}v_\ell,\quad w_\ell=v_\ell-m_\ell .
\]
For a prefix of length \(l\), let \(A_{l,h}\) be the coefficient
of \(Y^h\) in \(\prod_{\ell\le l}(m_\ell+Yw_\ell)\).
Truncate at \(d_0=220000\), writing \(R_l\) for the full
prefix phase minus the sum through degree \(d_0\).
Direct multiplication gives
\[
 R_l=v_l R_{l-1}+w_l A_{l-1,d_0},\qquad
 |R_n|\le 2\sum_{l=1}^n |A_{l-1,d_0}|.
\]
The critical factor here is \(|v_l|=1\), even on the physical
law. Under the independent reference the centered products
on distinct subsets are orthogonal. Hence
\[
 E_{\rm ref}|A_{l,d_0}|^2
  =[Y^{d_0}]\prod_{\ell\le l}
          (|m_\ell|^2+Y(1-|m_\ell|^2)).
\]
This is the probability of exactly \(d_0\) successes in a
sum of independent Bernoulli variables with means
\(1-|m_\ell|^2\). The squared norm uses at most \(2d_0\)
blocks per term. Its expansion costs at most
\((2n)^{2d_0}\le2^{41s}\) in absolute weights by
\(|w_\ell|\le2\). The sum of degrees through \(d_0\) costs
less than this too, including \(n=1\). Thus the arithmetic
comparisons apply to the squared norm and the truncated
expectation. If \(d_0>n\) the remainder is identically zero.

Write \(\sigma_j\) for the standard deviation of \(X_j\)
under the **common raw law** \(U\), including any fixed
initial observations. Each extra modulus has at most two
prime factors above \(2^{22}\). Conditioning that block to
a unit increases a vote variance by at most the factor
\(1/(1-2/2^{22})\), since one can center at its old mean.
By \(|e^{ix}-e^{iy}|\le|x-y|\) and the triangle inequality
in the direct sum of the block \(L^2\) spaces,
\[
 \sum_\ell(1-|m_\ell|^2)\le
   \frac{(\sum_j|t_j|\sigma_j)^2}{1-2/2^{22}}<176401
      \quad\text{if}\quad \sum_j|t_j|\sigma_j\le420 .
\]
This accounts for correlations within each block and permits
the same functions of the scores for every proposed winner.
The Bernoulli upper tail at degree \(d_0\) is at most
\(\exp(-(d_0-176401)^2/(2d_0))\), by the exponential
moment bound. Its square root is below \(2^{-3116}\).
Cauchy–Schwarz, the arithmetic errors, both prefix sums
and \(n\le2^{40}\) now give absolute joint characteristic
function error below **\(2^{-3000}\)** throughout this region.
This also works at the full lattice frequency \(\pi\) on
a coordinate of sufficiently small variance. It avoids a
normal approximation in the presence of atoms.

### Scalar Taylor control

For comparison take a single centered reference score \(Z\)
of variance \(v\), and even order \(s=440000\). For
\(u=\min(1,\sqrt{s/(220v)})\), using one when \(v=0\),
Taylor expansion through order \(s-1\) at \(|t|\le\pi u\)
has mean absolute remainder at most
\[
 \frac{E Z^s}{s!}(\pi u)^s\le
 2(\pi/4)^s\exp(v(e^{4u}-1-4u))<2e^{-.016s}.
\]
Indeed each centered binary summand has absolute moments of
order at least two bounded by its variance. Expand both
exponential moments at \(\pm4u\) and use independence.
The exponent is at most \(s(e^4-5)/220\). The same score
polynomials compare under the physical law by expanding
centered sums and charging at most \(n^j\) bounded terms
at order \(j\), times the bounded exponential-series sum
of coefficients. For the common raw variance in the
unit-conditioned case allow the earlier variance inflation.
This sufficient scalar budget is about
\(\pi\sqrt{s/220}=140.5\) in frequency times deviation.
The centered product argument gives 420 and permits mixed
frequencies on several scores in the same calculation.

## Exact thresholds and ordered decisions

Give each coordinate a frequency allowance \(b_j\) with
\(\sum b_j\le420\). Set \(T_j=\min(\pi,b_j/\sigma_j)\),
using \(\pi\) if \(\sigma_j=0\). If \(T_j=\pi\), represent
the exact threshold on \(0,\ldots,n\) by ordinary Fourier
inversion of its finite indicator, at total variation cost
at most \(n+1\). All the comparison functions for this
coordinate can then be the exact indicator. Thresholds
outside the range can always be treated as constants.

For a remaining coordinate let \(a=k_j-1/2\),
\(x=\Delta(X_j-a)\), \(\Delta=T_j/(2\pi)\).
At a lattice point the desired flag is \(A=1_{\{x>0\}}\).
Use
\[
 \begin{aligned}
 S(x)&=\sin(\pi x)/(\pi x),\quad S(0)=1,\quad K(x)=S(x)^2,\\
 H(x)&=\sum_{m\ge1}\big(K(x-m)-K(x+m)\big)+2xK(x),\\
 g(x)&=(1+H(x)+K(x))/2,\qquad
 h(x)=(1+H(x-1))/2 .
 \end{aligned}
\]
Use \(g\) for the current slot and \(1-h\) for preceding
slots. The lower companion \((1+H-K)/2\) is useful when
pricing a single threshold.

### Bounds and sampled masses

For \(y>0\), summing translates of \(K\) gives
\[
 \frac{1-H(y)}2=\frac{\sin^2(\pi y)}{\pi^2}
   \left[\sum_{m\ge0}(m+y)^{-2}-1/y-1/(2y^2)\right].
\]
The bracket equals
\(\int_0^\infty e^{-yt}((t/2)\coth(t/2)-1)\,dt\).
It lies between zero and \(1/(6y^3)\), by
\(1\le u\coth u\le1+u^2/3\) for \(u>0\), obtained by
multiplying by \(\sinh u\) and comparing coefficients.
Also \(\sum_{m\ge1}(m+y)^{-2}\le1/y\), so the bracket
is at most \(1/(2y^2)\). Thus \(0\le(1-H(y))/2\le K(y)/2\).
Oddness gives
\[
     0\le h\le1,\qquad (1+H-K)/2\le A\le g .
\]
If \(x<0\), then \(h(x)<.01\). For \(y=1-x\in[1,1.2]\)
use \(\sin^2(.2\pi)/(6\pi^2)\). Above that interval use
\(1/(6\pi^2\,1.2^3)\).

There is a simple positive square for the shift. Subtracting
the two defining series and collecting the central terms gives
\[
       H(x)-H(x-1)=(S(x)+S(x-1))^2 .
\]
Hence \(g-h\ge0\). On the grid \(x=\Delta(j-a),j\in\mathbb Z\),
the sum of \(K(x)\) is \(1/\Delta\), and the sum of the shift
square is \(2/\Delta\). These are Parseval identities on
\([-1/2,1/2]\) using the rectangle of width \(\Delta\) and
its modulation by \(e^{-2\pi i t/\Delta}\). Their cross term
vanishes by integration over one period. In particular
\[
       \sum (g-h)=3/(2\Delta),\qquad
       \sum(g-A)=1/(2\Delta).
\]
The latter uses reflection about the half-integer threshold.
For two different frequency allowances use the positive
parts separately. The signed sum of \(A-h\) is \(1/\Delta\).
On the negative side the excess \(h(x)\) is bounded by
\(1/(6\pi^2(1+|x|)^3)\). The midpoint sum of this convex
function is bounded by its integral divided by the spacing.
Therefore
\[
          \sum(A-h)_+\le(1+1/(12\pi^2))/\Delta .
\]

For use in expectations under \(U\), each atom of a score
of standard deviation \(\sigma\ge8\) has mass at most
\(.42/\sigma\). Indeed its characteristic function has
modulus at most \(\exp(-2\sigma^2\sin^2(t/2))\). On
\(|t|\le1\) integrate the Gaussian using
\(|\sin(t/2)|\ge23|t|/48\), and on the rest of
\([-\pi,\pi]\) use \(e^{-.45\sigma^2}\). This gives
\(24/(23\sqrt{2\pi})+\sigma e^{-.45\sigma^2}<.42\)
after multiplying by \(\sigma\). Every smoothed coordinate
below has \(\sigma>b_j/\pi\ge27/\pi>8\). Coordinates of
smaller variance use the exact inversion.

### Making the Fourier transfer finite

On all actual supports \(|x|\le2^{42}+2\), including the
extension below. Truncate the series for \(H\) at \(M=2^{120}\).
The omitted sum in absolute value is at most
\(2/(\pi^2(M-|x|))\), also allowing the shift by one
with the stated margin on \(|x|\). Represent \(K\) by its
triangular Fourier density \(1-|u|\) on \([-1,1]\).
Integration by parts represents \(2xK(x)\) by a density
of absolute value \(1/\pi\) there. Translations do not
increase total variation. Each truncated factor has Fourier
norm below \(2^{124}\) in the allotted frequency interval,
including the constant term. A product of twelve such
factors costs at most \(2^{1488}\) times the joint
characteristic function discrepancy. The uniform truncation
errors on the physical supports accumulate by telescoping,
with individual factors bounded by two there. Both errors
together are below \(2^{-80}\) per product. The extremely
long Fourier sum is used only to prove the comparison.

### Group calculation

Partition the fixed priority order in each packet into
groups of \(r\), padding the last with deterministic rejections.
A global winner is a group winner. Number positions from
zero inside a group. For a proposed winner \(i\), use
\[
            U_i^*=g_i\prod_{j<i}(1-h_j).
\]
This function is nonnegative and at least \(.99^{r-1}\)
on the winning event. The factors in each product use at
most the allotted joint bandwidth. Apply the characteristic
function comparison under its own prime or sieve law,
then charge the unit ratio to move to the common raw law.
On that law, for **every** set of scores, telescoping gives
\[
 \sum_{i=0}^{r-1} U_i^*
 \le 1+\sum_{i=0}^{r-1}(g_i-h_i)_+ .
\]
Indeed the terms \(h_i\prod_{j<i}(1-h_j)\) sum to
\(1-\prod_j(1-h_j)\). This controls exact selection even
when the accepted set is very large on only a small
fraction of the draws.

At equal allowances \(420/r\) the raw average per position,
including the factor for preceding rejections, is at most
\[
     \frac{1/r+.42\cdot3\pi r/420}{.99^{r-1}}.
\]
Multiply by the number of padded positions across the two
packets and by \(2.15p_+/.11\) on the shallow path. Include
\(2^{-70}\) of normalized error per position. For
\(r=8,9,10,11,12\) the respective upper bounds on prime
selection are .41612, .41096, .41154, .41641 and .42461.

For \(r=12\) assign each preceding \(h_j\) allowance 35
and the current \(g_i\) allowance \(420-35i\). The final
\(h_{11}\) is never used as a predecessor, so set it to
the exact flag for the telescoping argument. Against the
common raw law, charge
\((g_i-h_i)_+\le(g_i-A_i)+(A_i-h_i)_+\). The respective
sums of expectation bounds over the group are at most
\[
 \begin{aligned}
     C&=.42\pi\sum_{i=0}^{11}(420-35i)^{-1}<.116989,\\
     B&=.42\cdot2\pi(1+1/(12\pi^2))\,11/35<.836384.
 \end{aligned}
\]
Thus the average charge is \((1+C+B)/(12\cdot.99^{11})
<.181810\). With 7,600,008 padded slots the shallow upper
bound is **.351872**. The deeper replacement
\(3D/(.11\log z)\) gives 2.248 before clipping at one,
so that bound is inconclusive.

This gap in the deeper argument cannot be closed by just
tuning group size and bandwidth in this price formula.
Even grant unit ratio one, no leakage, no padding and no
current-slot excess. With total bandwidth \(B_0\), the
predecessor price by Cauchy is at least
\[
 \frac{1+.42\cdot2\pi(r-1)^2/B_0}{r}
 \ \ge\ \frac{2}{1+\sqrt{1+B_0/(.42\cdot2\pi)}} .
\]
Use the continuous minimum in \(r\). This is a statement
about the uniform sufficient estimates being charged.
The retained transfer budget requires
\(2\log_2 z+210 B_0^2\le157708128\), even before the
endpoint and tail margins. On \(B_0\) intervals 0–450,
450–650 and 650–870 use the left endpoint in the allowable
sieve level and the right in the predecessor price. The
resulting optimistic expressions exceed .5380, .6208 and
.9038 respectively. No larger bandwidth is feasible in
that accounting. A different estimate might succeed.

### Any second stage after one threshold per position

Let \(M_0\) be the total number of accepted positions across
both packets, zero on abort, with both sets evaluated
conceptually before stopping. For one threshold put the
entire 420 budget on the coordinate. Transfer its upper
function \(g\) from the prime or positive-sieve law to the
reference. Separately transfer the lower function
\((1+H-K)/2\) from \(U\) to the actual unweighted law.
The difference is \(K\), with expectation at most
\(.42\cdot2\pi/420\) under \(U\). The difference is zero
for exact inversion. With a \(2^{-70}\) allowance for
normalization and approximation, put
\(\eta=.42\cdot2\pi/420+2^{-70}\). A union bound now gives
\[
 \Pr(\text{any accepted prime})
       \le c\,(\mathbb E M_0+7600000\,\eta),
 \quad c=
 \begin{cases}
  2.15p_+/.11 &\text{shallow under GRH},\\
  3\cdot2.15/(.11\cdot52000000\log2)&\text{deep}.
 \end{cases}
\]
Solving at .50 gives the necessary expected list sizes in
the decision above. A method retaining too few positions
cannot recover the lost primes by spending more afterward.
These are expectations over the actual input law. They do
not require independence of outcomes at different positions.

## Overlapping periods

Allow an adaptive initial transcript fixing the shallow anchor
modulo \(L\), a multiple of the screen with \(\log_2 L\le33000000\).
Each terminal transcript still fixes a progression per anchor by
the [adaptive argument](prime_norm_half_lottery_tails.md).
Allow \(2^{42}\) residual blocks at most 64 bits each. At
centered degree 100,000 the expansion costs \(2^{43s}\) for
\(s=200000\). The arithmetic slack is
\[
 221461780-33000000-166096420-29-27-2-107s=965302 .
\]
At frequency budget 270 the phase variance is below 72,901
and the norm bound saves more than 2,600 bits. This covers
all Fourier integration costs for ten positions. The split
calculation with share 27 per predecessor gives a raw average
below .222241. Include each new prime factor of \(L\) in the
marginal and each remaining new prime in the conditional-to-raw
ratio once. The combined log product is at most
\(33000000+64\cdot2^{42}<2^{49}\). At unit price below
2.27532 the prime selection probability is below **.45520**.

### A reduction for explicit tables

Take any list \(q\le2^{64}\) with \(\sum q\le2^{66}\).
The latter exceeds the bits writable at 320 decimal GB/s in
18,109,703 seconds. This is a generous model for explicit
tables charged one bit per cyclic coefficient. A sparse
reader could use different resources.

Put \(y=2^{24}\). Begin with \(\operatorname{lcm}(1,\ldots,y)\).
The [prime census](quadratic_line_radius_strip_dense.md)
gives 1,077,871 primes through \(y\) including two and three.
The highest power of each costs at most 24 bits. At most two
maximal prime powers of a period \(q\) exceed \(y\), since
\(y^3>2^{64}\). For every period with two, include the smaller
one in the initial lcm. Its log cost is at most
\((\log_2 q)/2\le24q/y^2\) since \(q>y^2\) and
\((\log q)/q\) decreases there. Thus
\[
        \log_2 L\le24\cdot1077871+24\cdot2^{18}
                    =32160360.
\]
Every remaining \(q/\gcd(q,L)\) is one or a power of one
prime. Group powers of the same prime under the largest
power. There are at most \(2^{42}\) nonconstant blocks
since every contributing original period exceeds \(y\).
The total log cost of their prime factors is at most
\(24\sum q/y\le24\cdot2^{42}\) by the same decreasing
ratio. Including the initial transcript this fits
\(2^{47}\), giving unit price below 2.18442.

Allow arbitrary processing of the initial observations
and **one binary vote per residual prime per position**
using its entire block. The shallow selection upper bound
is now **.43701**. The prime-power reduction also applies
when periods repeat. An ordinary sum retaining integer
weights from several periods at a prime can have large
lattice gaps and needs a different atom estimate.

## Replay and costs

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_lottery_votes.py
~~~

* The [replay](prime_norm_half_lottery_votes.py) matched 80
  moments on parity-conditioned bits. All 80 nontrivial
  threshold counts differed from full independence by the
  predicted amounts. All 12,816 centered prefix identities
  and 58 second moments passed, including 29 comparisons
  on dependent inputs.
* Seven grids gave 567 sign and shift checks and seven
  sampling sums inside the tail allowance. All 2,046 binary
  groups passed, including 2,036 with a winner. The signed
  CRT checks matched 648 unit-conditioned comparisons and 96
  variance tests. The two zero-word controls concealed false
  independence. Overlapping seven and fourteen or repeating
  seven exposed it. The sieve majorized 1,293 small prime
  indicators and all 105 partial cells met the endpoint bound.
* On 37,373 periods the enlarged transcript left at most
  one residual prime per period. These included 4,995 two-power
  reductions and 2,546 nested-power cases. Two prime-researchers
  derived or independently audited the phase comparison,
  sign approximation, unit costs, selection bounds, shortlist
  and deeper optimization limit. The first run stopped on
  the zero-word control. Both full runs with the additional
  nonconstant controls passed.
* Six low-priority timed invocations including probes used
  **1.94 M4 CPU seconds**, 2.17 summed wall seconds and
  61,603,840 bytes peak RSS. The last complete replay took
  .50 CPU and .56 wall seconds. Independent tiny checks were
  untimed. No GPU, cloud, model training or prize-scale test.

Keep the [supplies and costs](prime_norm_half_lottery_strands.md)
including the [charged screen](prime_norm_half_lottery_sharing.md),
inputs, 10,800 seconds setup, bitmap operations, output,
retries, 75 reserve days, one deterministic proof and an
independent replay. Under Dirichlet GRH at fixed slope and
slot the pre-cap supply exceeds \(2^{221461753}\) or
\(2^{166096735}\) proof-eligible starts. Both draws can overlap.
The remaining 15,375,589–17,368,916 or 16,448,608–18,109,703
seconds must cover every residue, table, vote and memory cost
along with the screen and handoff. Inputs and tables are free
only in the upper bounds. No annual implementation or measured
enrichment. The [longer-period rule](prime_norm_half_lottery_tails.md)
still requires exponentially large tables. The [direct estimate](prime_near_precision.md)
gives **139,017–159,354 years for 50%** with one M4 thread and
one T4 at pilot prices, independent final survivors, proof
and replay.

The December 20 [EFF award](https://www.eff.org/awards/coop)
and [rules](https://www.eff.org/awards/coop/rules) review
applies. The $150,000 tier requires a distinct prime of at
least 100 million digits, earliest verifiable UTC deterministic
proof, reproducible public methods and code, hardware and
timing records, unrestricted redistribution, independent
checking and a published citation after EFF-approved refereed
review. No qualifying discovery.

### Next decisive test

Retain the integer contribution of all periods in each
residual-prime block. Replace the binary atom argument by
an interval concentration inequality when no block's range
is a substantial fraction of the score standard deviation.
Then condition on the largest blocks and reapply the proof
to the tail. Charge every block disclosed in the initial
lcm. Distinguish rare large jumps with small variance from
high-variance blocks. Test equal lattice jumps, superincreasing
weights, a heavy atom at the threshold, correlated positions
and many repeated periods at one prime. Aim for a bound below
.50 on the dense-table budget or an explicit family outside
the obstruction. Test a common approximation to the entire
winner event for the deeper proof path.
