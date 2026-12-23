# Prime selection with adaptive remainders and private computations

## Protocol · 2026-12-19

Take the [dyadic draw](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md), with \(2^{24}\)
slots per grid and a uniform 166,096,853-bit anchor.
Grant independent redraws up to \(2^{40}\), all grid
descriptions, arbitrary local functions on the lower
and upper halves of all anchors, and adaptive remainders
of both halves. Charge only messages crossing the cut
and public output, and impose a pathwise limit on the
lcm of the free remainders per half per draw. Bound the
chance of picking at least one actual prime with six
proof attempts, and with eight if the reserve is waived.
Allow adaptation to pass or fail. Charge any richer
feedback as part of the transcript.

Try to strengthen the [two-sided sieve](selector_sieve.md)
by adding nonnegative weight on simultaneous multiples
of several primes. Set \(X=2^a,\ Z=2^z,\ z\ge22a\).
The target is to erase every nonconstant denominator
through \(X^2\) while increasing the normalized constant
from 1 to at most \(31/30\). Use dependent rounding
of the prime coefficients so the extra terms have
bounded support and controlled higher moments.
The previous method began its error bound at \(X\).
Require a ceiling below half with at least seven
million public bits and six choices on unscreened
grids, or four million bits with a 32-million-bit
lcm allowance per half. Include a million-bit case
and a fully specified list using only 144 public bits.
Compute the constants with rational upper bounds,
charging every denominator band.

For small controls use exact fractional Ramanujan
coefficients from the existing arithmetic code, then
independently obtain the correction by branching on
pairs of fractional entries. Check total mass, all
marginals and joint inclusion bounds, support,
pointwise positivity and the full Fourier expansion.
Use a larger correction cost on small primes if needed.
Test the effect of independent rounding and replacing
a joint event by a sum of individual indicators.
Test an adaptive decision tree with overlapping
moduli, two independent starts, nonlinear local
messages and a final choice. Check the leaf mass
inequality including empty leaves, selected prime
counts by exact small arithmetic, and the effect
of allowing previous failures. These are proof
controls with no learned model or holdout. Reject
a formula on any discrepancy. Use one low-priority
local thread and no production labels.

## Result and selection model

For each independent anchor write
\[
       a_j=x_j+2^l y_j,\qquad
       l=83048426,\quad 0\le x_j<2^l,\quad
       0\le y_j<2^{l+1}.
\]
Fix up to \(2^{40}\) grids before drawing their anchors.
The same grid may be reused. Each slot on grid \(j\)
has the form \(A_{ji}+m a_j\), with the [wheel and
size conditions](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md) of the actual draw. The
anchors are independent uniform strings. The prime
events need no independence assumption.

One side sees **all** the \(x_j\), the other all
the \(y_j\). Either can compute and train locally
without limit. They may interleave two operations.

* Publish a bit depending on one side's entire
  input and all earlier public answers. There are
  at most \(c\) such bits on a path, including
  public identification of the outputs.
* Ask for a remainder of any one half of any
  anchor. The index and modulus follow from the
  public history. On each path the lcm per half
  per anchor is at most \(2^r\). These answers are
  free. This includes even moduli, repeated moduli
  and overlaps with the wheel. Revealing both
  halves' residues determines the anchor and all
  label residues at that modulus.

Independent random coins and training data can
be fixed first. For adaptive pass or fail feedback
follow the hypothetical all-failure path. The first
prime attempted is on its list. Charge other signals
derived jointly from private inputs to this same
protocol. Apply the limits on the all-failure path
and truncate extraneous branches if needed. Grant
success whenever any selected integer is prime.
For each attempted position it suffices to publish
the draw and label of that position. The bound can
be applied separately at each position of the list.

| Remainder budget \(r\) | Public bits \(c\) | \(a\) | \(z\) | Attempts | Success probability below |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 7,159,808 | 1,790,000 | 39,734,047 | 6 | .497726 |
| 32,000,000 | 4,399,808 | 1,100,000 | 24,424,047 | 6 | .497595 |
| 60,000,000 | 1,959,808 | 490,000 | 11,034,045 | 6 | .490640 |
| 0 | 5,439,808 | 1,360,000 | 40,164,003 | 8 | .498817 |
| 32,000,000 | 3,279,808 | 820,000 | 24,704,000 | 8 | .488975 |
| 32,000,000 | 1,000,000 | 250,048 | 25,273,526 | 6 | .109311 |
| 32,000,000 | 144 | 84 | 23,822,490 | 6 | .000039913 |

These ceilings allow private arithmetic and selection
for free. They apply to the stated split and uniform
draws. An unrestricted implementation can move more
bits than these limits cheaply. A bound on message
length by itself gives no lower bound on general
hardware runtime.

## Suppressing all small denominators

On a fixed leaf and selected draw let \(U,V\)
be the two observed lcms for this draw. Keep only
squarefree \(d\le Z=2^z\) with prime factors above
\(X=2^a\) and coprime to \(UV\), including one.
Here \(a\ge84,\ z\ge22a\). Let \(c_d\) be the
Ramanujan sum over primitive additive characters.
Normalize the [earlier square](selector_sieve.md) as
\[
 G=\sum_d\frac1{\varphi(d)},\qquad
 T(N)=\frac1G\left(\sum_d\frac{\mu(d)c_d(N)}{\varphi(d)}\right)^2
      =1+\sum_{q>1} t_q c_q(N).
\]
It equals \(G\) at every prime label, and is
nonnegative. The constant equals one by orthogonality
on a complete period. For each squarefree \(q\) in
the expansion, \(q\le Z^2\) and
\[
 |t_q|\le \frac{3^{\omega(q)}}{\varphi(q)},\quad
 \lambda_p=-t_p=
 \frac{p}{(p-1)^2G}
   \sum_{\substack{d\le Z/p\\p\nmid d}}\frac1{\varphi(d)}
                     \quad(X<p\le X^2,\ p\nmid UV).        \tag{1}
\]
The inner sum uses the same admissible \(d\)'s.
For the singleton coefficient, separate terms
containing \(p\) and use
\(c_p^2=(p-1)+(p-2)c_p\). The two cross terms
contribute \(-2/(p-1)\) and the diagonal adds
\((p-2)/(p-1)^2\), giving the displayed sign and
size. For general \(q\) each prime can be on
either side alone or on both sides. The remaining
common factors contribute at most \(G\) before
normalization.

The [explicit product estimate](probe.md) for
\(E(a)=1.41/(a\log2)+3\cdot2^{-42}\) gives
\[
 \sum_p\lambda_p\le
 (1+2^{-84})^2(\log 2+E(a))<.72.
\]
Indeed \(p/(p-1)^2\le(1+2^{-84})^2/p\) and
\(\sum 1/p\) on this band is bounded by the log
of the reciprocal Euler product ratio. Each
\(30\lambda_p<1\).

### A joint nonnegative correction

There is a random subset \(B\) of these primes with
\[
 |B|\le22,\qquad \Pr(p\in B)=30\lambda_p,\qquad
 \Pr(S\subseteq B)\le\prod_{p\in S}30\lambda_p              \tag{2}
\]
for **every** subset \(S\). Begin at the fractional
coordinates \(v_p=30\lambda_p\). While two coordinates
are fractional, vary them by \(+t,-t\) to one of the
two feasible endpoints, choosing the probabilities
so the expected increment is zero. At least one
coordinate becomes integral each time. The sum is
unchanged. For any inclusion monomial the value
as a function of \(t\) is constant, affine, or a
concave quadratic. Its conditional expectation never
increases. Round the last fractional coordinate,
if present, with its own probability. This preserves
individual means and increases the total to at most
its ceiling, bounded by \(\lceil30\cdot.72\rceil=22\).
The same procedure proves all upper bounds in (2)
simultaneously. This law is used only to establish
a mathematical inequality.

Add the correction
\[
       T'(N)=T(N)+\frac1{30}\mathbb E_B
                    \prod_{p\in B}p\,{\bf1}_{p\mid N}.      \tag{3}
\]
All added values are nonnegative, so \(T'\ge G\)
on primes. Since \(p\,{\bf1}_{p\mid N}=1+c_p(N)\),
the constant is \(31/30\) and the new singleton
coefficient is exactly \(\lambda_p\). It cancels
(1). All other new frequencies have squarefree
denominator \(q>X^2\), bounded above by
\(X^{44}\le Z^2\). For \(h=\omega(q)\ge1\),
their added coefficients are bounded by
\[
       \frac{30^{h-1}}q
             \prod_{p\mid q}(p/(p-1))^2.
\]
Combining this estimate with (1) gives
\[
       T'=\frac{31}{30}+\sum_{X^2<q\le Z^2} b_q c_q,
                 \qquad |b_q|\le 64^h/q\le q^{-1+6/a}.     \tag{4}
\]
Thus the first possible denominator has squared
while the constant has risen by only \(1/30\).
Adding the singleton indicator corrections separately
would pay \(\sum\lambda_p\) in the constant.
Independent subset selection has no analogous
deterministic size cap. A second prime-researcher
checked the joint monotonicity, coefficient bounds
and support of (3).

### Limitation of this correction

A second-moment obstruction appears if the correction
must cancel pairs as well. On a set of primes whose
singletons and every pair are all to be removed,
write \(S=\sum{\bf1}_{p\mid N}\),
\(A=\sum1/p,\ L_1=\sum(1-1/p)\lambda_p\).
Take expectation over the complete common period.
If \(D\ge0\) is an additive correction with mean \(c_0\)
and \(T+D\) has these modes zero, then
\(\mathbb E[DS]=c_0A+L_1\).
The square \(S^2\) has only the indicated modes
and the constant. Since \(T\ge0\),
\(\mathbb E[DS^2]\le(1+c_0)(A+A^2)\). Cauchy–Schwarz
therefore requires
\[
            (c_0A+L_1)^2\le c_0(1+c_0)(A+A^2).
\]
Here cancellation means every corresponding additive
character vanishes. The inequality is a constraint
on maintaining a low constant when extending (3).

## Adaptive leaves and many draws

Write \(L=2^l,H=2^{l+1}\). Once a transcript is
fixed, all private inputs satisfying it form a
rectangle \(\mathcal A\times\mathcal B\) in the
two vectors of halves. Individual remainder answers
constrain the coordinates to progressions of steps
\(U_j,V_j\). Let \(p_\ell\) be the actual probability
of this leaf and \(w_\ell=\prod_j (U_jV_j)^{-1}\).
Empty leaves may be kept. The bounds needed are
\[
                 \sum p_\ell=1,\qquad
                 \sum w_\ell\le2^c .                        \tag{5}
\]
For the second inequality, take a fictitious integer
per coordinate uniform modulo the lcm of all the
possible queries to that coordinate in the finite
tree. Answer the remainder queries by these integers
but branch both ways on every private bit. For fixed
fictitious inputs at most \(2^c\) leaves are reached.
The probability of reaching a consistent leaf this
way is \(w_\ell\) by the generalized CRT. The chosen
moduli can vary across branches. Neither a minimum
actual leaf size nor mutual independence of the
observations is required.

Fix the proposed draw \(i\) and slot at this leaf.
Write \(U=U_i,V=V_i\). Temporarily freeze all
other coordinates. On the two remaining progressions
of lengths at most \(L/U+1,H/V+1\) the label has
slopes \(mU,mLV\), both units at all retained
denominators. For the band \(2^b<q\le2^{b+1}\),
the reduced frequencies on either side have
separation at least \(2^{-2b-2}\), since either
slope merely permutes each set of reduced numerators.
The [additive large sieve](https://doi.org/10.1112/S0025579300004708)
and Cauchy–Schwarz on the two transforms therefore
bound the absolute band contribution at these frozen
coordinates by
\[
  2^{-b(1-6/a)}
  \sqrt{\frac{P_x P_y}{UV}}\,
                 2^{1+\max(0,\,2b+3+r-l)} .                \tag{6}
\]
Here \(P_x,P_y\) are the densities of the two
remaining private sets relative to \(L,H\).
Indeed the squared low-side bound on its normalized
transform is
\((1+(1+2^{2b+2})U/L)P_x/U\), and similarly on the
other side. This includes any incomplete endpoint.

For the other coordinates the conditional densities
are supported on the designated progressions.
Averaging \(\sqrt{P_xP_y}\) in (6) by Cauchy–Schwarz
costs at most
\[
 \sqrt{p_\ell\prod_{j\ne i}
              (1/U_j+1/L)(1/V_j+1/H)} .
\]
The combined endpoint inflation after taking the
square root is below two, since there are at most
\(2^{40}\) draws and \(l-r>23\) million in the
table. This proves a bound of twice the coefficient
in (6) times \(\sqrt{p_\ell w_\ell}\) with the
density and lcm factors there replaced. The use
of the other draws' restricted support is essential.
Summing over (5) gives a factor at most \(2^{c/2}\).
The fixed Fourier term contributes exactly
\(31p_\ell/30\) at each leaf before division by its
own \(G\).

### Constants and price

Set \(c=4a-192\) and
\[
 z=\left\lfloor\frac{(l-r-2a-64)a}{2(a+6)}\right\rfloor.
\]
The band exponent in (6) is convex in \(b\).
Evaluate at \(2a\) and \(2z-1\), then charge \(2z\)
bands, the factor two for endpoints and \(2^{c/2}\).
The [rational replay](prime_selector_correction.py)
checks this is at most \(2^{-54}\) in every row.

Group the harmonic sum through \(Z\) by the
part supported on excluded primes and then by
the radical of the remainder. This gives
\(G\ge\log Z\prod_{p\ {\rm excluded}}(1-1/p)\).
Besides the primes through \(X\) there are at most
\(2r/a\) omitted primes dividing \(UV\). Their
log cost is at most \(2r/(a2^a)<2^{-60}\).
The bound on one choice after summing the leaf
masses is therefore
\[
       \left(\frac{31}{30}+2^{-54}\right)
            \frac{1.782\,a}{z}\exp(E(a)+2^{-60}).            \tag{7}
\]
A union bound over the attempts gives the table.
No model of prime density is used.

The [two trace paths](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md) each cost
498,291,255 squares and at most 830,488,157
linear operations. At .0066899224 projected T4
seconds per square and zero to .001 per linear
operation this is 38.5825–48.1947 days per path.
With one replay, 75 reserve days and two setup
hours, a 365-day year permits six or five attempts.
Free overhead permits eight or six. The last row
of the table would require at least 75,165 attempts
for half odds **if each position on the all-miss
path has its own protocol within the stated limits**.
At these path costs that is at least 7,940 to
9,918 T4-years depending on the timing endpoint,
including one replay and the stated fixed allowance
once. This is a lower bound for a restricted
selection model, not an estimated search schedule.
It credits free grid generation, messages, modulus
queries, fitting, selection and screening even at
the largest number of draws.

## Reproduction and falsification checks

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_selector_correction.py
~~~

At \((X,Z)=(3,11),(5,29),(7,53)\) take subset caps
1, 2 and 2. Use the larger of the largest required
marginal weight and the sum divided by the cap for
the correction cost. The [existing divisor
expansion](selector_checks.py) supplies the initial
coefficients. The new replay branched on both
endpoints of every update, giving 42 atoms. All
2,116 joint inequalities held. All 19 singleton
coefficients vanished, and pointwise evaluation
matched the full Fourier expansion on 424 inputs,
including 62 prime checks above the sieve level.
Independent choices put positive mass beyond the
size cap in all three cases. Separate corrections
cost more on two panels.

For the decision tree, give each side a pair of
integers in \([0,12)\). Interleave remainders
modulo 2, 4, 6, 3 or 5 with two nonlinear private
bits, then choose a first integer and a fallback.
The [code](prime_selector_correction.py) fixes the
integer progression and all branching rules.
All 20,736 assignments appeared once. The 304
reference leaves included 38 empty ones and
had total reference weight four. Exact sieve
labels gave 8,292 first primes, 8,383 fallback
primes, 3,318 overlaps and 5,065 new successes
after failure. The full list and adaptive count
agreed at 13,357. These small controls check
identities and dependence. Their prime rates
do not extrapolate to the target. The first
replay took .29 M4 CPU seconds and .34 wall
seconds, with a peak of 44,285,952 bytes.

## Second protocol · ranking every actual label

The preceding calculation strengthens the exponent
available to the [top-rank approximation](selector_sieve.md).
Test whether it covers whole-list ranking with
*per-candidate* summaries, even when collecting
the entire list of summaries would exceed the
interaction budget many times. Give one public
preprocessing stage 16,000 message bits and the
same adaptive remainder observations. Use one
draw, public tie breaking and the top six of all
\(2^{24}\) labels. Fix degree 35,999 and uniform
step error \(2^{-30}\). Check that a comparison
of real matrix rank at most \(2^{144}\) fits with
16 million remainder bits per half, and rank
\(2^{108}\) with 32 million. Try rank \(2^{182}\)
with no free remainders.

On actual labels, test the public shared carry
and a private per-slot carry needed for exact
binary weight and cyclic Hamming distances.
Include the full wrap, ordering ties and the
low bits fixed by the wheel. For two chosen
lags through 20, clip only provably exceptional
low-side counts and charge the whole event
before conditioning. Check the triangular
count law over all short bit strings and compare
every reconstructed total with direct rotation
on two miniature grids. Challenge omission of
the common quotient, the individual carry and
the crossing pairs. Also check the numerical
bounds in the companion observation notes
using independent finite calculations.

### Applying the bound to a full ranking

At each preprocessing leaf allow an arbitrary
strict total order with a public tie convention,
as long as each pairwise comparison has a real
matrix of rank at most \(2^b\) across the two
private inputs. Restrict to the leaf's private
sets. A score for each slot can use a separate
\(b/2\)-bit summary of the entire low side, public
information and the entire high side. Each
comparison then has at most \(2^b\) distinct rows.
This covers an arbitrary nonlinear learned scoring
function under this input restriction. A comparison
reading the other slots' summaries as well would
need its own rank bound.

Write \(n=2^{24}, k=6\) and let \(t_i\) count slots
ahead of slot \(i\). Its matrix has rank at most
\(n2^b\). The [discrete step projection](selector_sieve.md)
gives a polynomial \(P\) of degree below \(d=36000\)
with uniform error \(\delta=2^{-30}\) for
\([t<k]\) on \(0,\ldots,n-1\). Specifically set
\[
 \beta=d^2/n,\qquad
 S_d=\sum_{j=0}^{k-1}\prod_{i=1}^j
       \left(3+\frac{d(d+1)}{i(n-k)}\right).
\]
The squared error bound is
\(S_d^2e^{-\beta}(1+10/(\beta-9))<2^{-60}\).
The [rational check](prime_label_ranking.py) uses
a 64-term positive Taylor sum for
\(\exp(\beta/16)\) raised to the sixteenth power.

Use \(B_i=P(t_i)+\delta\). These nonnegative weights
dominate the true top-six indicators and have sum
at most \(s=k+2n\delta=6+1/32\). By expanding
monomials in a rank decomposition their individual
ranks are at most
\[
       R=\binom{n2^b+d-1}{d-1}
          \le\left(\frac{3(n2^b+d-1)}{d-1}\right)^{d-1}.
\]
The main term in (7) is now multiplied by \(s\).
For the error use singular-value decomposition
in (6). An individual weight costs at most
\(\sqrt R\|B_i\|_2\) in place of the product of
indicator norms, taking RMS over the whole grid
with zero outside the leaf. The sum of their
squared norms is at most \((1+2\delta)s p_\ell\).
Cauchy–Schwarz over the \(n\) slots and (5)
over the leaves therefore give the former
bound multiplied by \(\sqrt{(1+2\delta)s}\le s\)
provided \(16000+24+\lceil\log_2 R\rceil\le4a-192\).
All remainders and preprocessing observations
are taken before the final ranking. Proof feedback
can stop this list at the first prime.

| Lcm bits per half | Pair log rank \(b\) | Bits per slot | Total exponent bound | Six-choice chance below |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 182 | 91 | 6,963,831 | .488646 |
| 16,000,000 | 144 | 72 | 5,595,869 | .484010 |
| 32,000,000 | 108 | 54 | 4,299,905 | .490690 |

The table uses \((a,z)=(1750000,39774044)\),
\((1400000,32124043)\), and \((1080000,24444045)\).
It includes a further \(2^{-110}\) allowance for
the clipping argument below.

### Actual binary features, including carries

Write \(S=2^{k_0-2046},\ k_0=166096404,\ m=SW\),
and \(A_i=c_0+SC_i,\ 0\le c_0<S\). Split the
physical label after \(l+\log_2 S\) bits. Publish
\(\lfloor Wx/2^l\rfloor\) once for the whole
grid at a cost of at most 1,590 bits. The low
word is \(c_0+S((Wx+C_i)\bmod2^l)\). The high
word on the other side is
\[
   Wy+\lfloor C_i/2^l\rfloor+\lfloor Wx/2^l\rfloor+
        [(Wx\bmod2^l)+(C_i\bmod2^l)\ge2^l].
\]
The last bit can be part of each separate summary.
All \(2k_0\) physical bits are included.

For Hamming weight the low side supplies the count
on its \(l\) moving bits. For a cyclic comparison
to a rotation by \(h\) positions, count internally
the XORs with the bit \(h\) positions earlier,
ending on each moving low bit. The stationary
lower part is public. The high side handles its
internal count, the \(h\) crossing pairs using
the last \(h\) low bits, and the wrap using the
known first \(h\) bits. Thus one lag through 17
and the weight take \(27+27+17+1=72\) bits
exactly. Taking the largest lag suffices for all
earlier crossing pairs.

For a fixed slot the moving low word is uniform
because \(W\) is odd. For every positive \(h\le20\)
the \(l\) internal XORs form a triangular bijection
of that word with prescribed earlier bits. Each
count including weight therefore has the ordinary
binomial law before any observations. Encode each
in 17 bits for counts in
\([l/2-65536,l/2+65536)\), clipping elsewhere.
The probability any slot, or any one of these
21 counts per slot, clips is bounded by
\[
  2\cdot21\cdot2^{24}\exp(-2\cdot65535^2/l)<2^{-110}.
\]
This union is taken before conditioning, so even
adaptive choices based on the public preprocessing
can use the bound. The 72-bit row now includes
weight and any two of the first 20 cyclic distances
at a cost of \(3\cdot17+20+1=72\) bits. The 54-bit
row includes weight and any one lag through 19.
A trained score may also use the full high input
and all public remainder and preprocessing data.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_label_ranking.py
~~~

On two miniature affine grids with wheels 15 and
105, the [check](prime_label_ranking.py) reconstructed
3,840 labels and 11,520 cyclic distances for lags
1, 2 and 4. Direct rotation matched every sum.
Omitting the shared quotient changed 3,744 labels,
omitting the slot carry changed 2,496 and omitting
the crossing terms changed every distance. Direct
enumeration confirmed 24 binomial histograms.
The replay also checks the numerical endpoints
in the [anchor bit](prime_dispersed.md), [label
bit](prime_label_bits.md) and [pair count](prime_popcounts.md)
calculations, using the exact wheel ratio and
separate elementary inequalities. It took .25 M4
CPU seconds and .30 wall seconds, with peak
40,992,768 bytes. These tests concern arithmetic
and bounds, with no measured predictive gain.
