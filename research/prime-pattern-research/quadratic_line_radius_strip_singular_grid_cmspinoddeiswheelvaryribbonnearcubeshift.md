# Transferring all 24 cube shifts to short rational grids

## Scope · 2026-12-19

Use the [wheel section](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md) and the
[uniform cube](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearbox.md). Put
\[
 k=166096404,\quad X=2^{2k},\quad D=2^{k-2047},\quad
 m=2DW,\quad K=2^{k+300},\quad Y=2^{k+180},
\]
where \(W\) is the odd primorial through 1,129.
Keep the same \(A_0\), one independent uniform
\(0\le a<K\), and the integer labels
\[
 N_e=A_0+m\left(a+\sum_{j=0}^{23} e_j\Delta_j\right),
 \qquad I(e)=\sum_{j=0}^{23}2^j e_j,\quad e_j\in\{0,1\}.
\]
There is no wrap of the intercept. Replace the
independent uniform shifts in \([0,Y)\) one at a
time by independent grids. Compare events on the
original labels with fixed marking and tag rules,
including repeated labels. The auxiliary denominators
are used later for an exact coefficient calculation.

The replacement costs less than \(2^{-62}\) in the
expected success credit for a uniform choice of a
prime among one or two ordinary marks, and less
than \(2^{-40}\) in total variation for the entire
48-bit additive word. The analysis uses the uniform
anchor for every half-cube translation. It requires
no high joint prime estimates for the grid law.

## One 389-bit draw

Choose a uniform prime \(p_j=5\bmod6\) strictly
between \(2^{102}\) and \(2^{103}\), set
\(q_j=p_j^2\), and draw \(r_j\) uniformly modulo
\(q_j\). Independently draw an integer \(u_j\)
uniformly below \(H=2^{80}\). Put
\[
           \Delta_j=\lfloor r_jY/q_j\rfloor+u_j .
\]
Since \(Y/q_j>H\), every output is in \([0,Y)\).
Each accepted triple uses at most \(103+206+80=389\)
bits. The 24 descriptions use 9,336 bits, for a
total of **166,106,040 bits** with the anchor.
This is accepted input size. Prime selection,
verification, rejection sampling and arithmetic
are additional work.

As in the [original grid proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygapmean.md),
the explicit progression bound under Dirichlet GRH
gives more than \(2^{94}\) eligible primes. Sampling
from \(2^{101}\) odd numbers and capping each prime
draw at \(2^{17}\) trials costs at most
\(24e^{-1024}\) failure probability. Uniform rejection
from the bit length of \(q_j\) has acceptance at least
one half. A 512-attempt cap per numerator adds at most
\(24\cdot2^{-512}\). These estimates use exact prime
selection. If using the [earlier randomized
implementation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbon.md), coupling to exact
selection adds at most \(24\cdot2^{17-256}\) for
128 independent uniform strong tests per surviving
proposal. Uniform base rejection with the same cap
adds at most \(24\cdot2^{17}\cdot128\cdot2^{-512}\).
Proof and replay concern the original winning label.

## Real frequencies with a shorter perturbation

Write \(\mu\) for a single grid law, \(\nu\) for
uniform on \([0,Y)\), and \({\rm e}(x)=\exp(2\pi i x)\).
The needed estimate is
\[
       \sup_{\xi\in\mathbb R}
         |\mathbb E_\mu{\rm e}(\xi t)-\mathbb E_\nu{\rm e}(\xi t)|
              <\varepsilon=2^{-68}.                        \tag{1}
\]
First take \(\alpha=b/Y\) for centered nonzero \(b\)
modulo \(Y\). Before rounding, the numerator average
vanishes unless \(p_j^2\mid b\). Fewer than
\(\log_2(Y)/204<2^{20}\) distinct primes of the given
size can satisfy this, giving probability below
\(2^{-74}\). The effect of rounding on the phase
is at most \(2\pi|\alpha|\). Multiply this error
by the modulus of the independent perturbation
average *before* taking a uniform bound:
\[
  2\pi|\alpha|\min\{1,1/(2H|\alpha|)\}\le\pi/H .
\]
Thus the nonzero cyclic bias is below
\(\delta=2^{-74}+\pi 2^{-80}\). The zero-frequency
difference is exactly zero.

For a real frequency write \(\xi Y=b+\rho\),
\(b\in\mathbb Z,\ |\rho|\le1/2\). On the chosen
representatives let \(g(t)={\rm e}(\rho t/Y)\).
Replace \(g\) by its cyclic average \(g_h\) over
\(t,t+1,\ldots,t+h-1\), with
\(B=2^{77},\ h=Y/B\). Use normalized cyclic Fourier
coefficients. For centered \(l\ne0\) the geometric
sum for \(g\) is bounded by \(1/(2|l|-1)\), and
the averaging multiplier by
\(\min(1,B/(2|l|))\). Consequently
\[
  \|\widehat g_h\|_1
   \le1+\sum_{l\ge1}\frac2{2l-1}\min(1,B/(2l))
   \le4+\log(2B)<59 .                                      \tag{2}
\]
For the middle bound sum through \(B\) by integration
after the first term, then use \(B/l^2\) on the tail.
Multiplication by the integer character of frequency
\(b\) only permutes these coefficients.

The pointwise difference between \(g\) and \(g_h\)
is at most \(\pi h/(2Y)+2[t\ge Y-h]\). For fixed
denominator and perturbation the last interval
has grid mass at most \(h/Y+H/Y+1/q_j\), by the
spacing of the unrounded fractions. Its uniform
mass is \(h/Y\). Replacing \(g_h\) by \(g\) in
both averages therefore costs less than
\(8h/Y=2^{-74}\). Equations (1) and (2) follow
since \(59\delta+2^{-74}<2^{-68}\). This step
avoids a factor proportional to \(\log Y\) in
passing from cyclic to real frequencies.

## One replacement covers an entire half-cube

Freeze all shifts except the one being replaced.
For any fixed finite-dimensional real or complex
Hilbert space take functions \(f(a)\) and
\(g(a+t)\) of the two disjoint sets of slots
with that bit zero and one. Here the functions
can process their whole half-cube, including any
fixed functions of the original labels. Extend
\(f\) by zero off \([0,K)\) and \(g\) by zero off
\([0,K+Y)\) on \(\mathbb Z/(2K)\). For the difference
between the two shift laws, Fourier expansion and
Parseval give
\[
 \left|\frac1K\sum_a
    (\mathbb E_\mu-\mathbb E_\nu)
           \langle f(a),g(a+t)\rangle\right|
 \le\frac{\varepsilon}{K}
       \left(\sum_a\|f(a)\|^2\sum_b\|g(b)\|^2\right)^{1/2}.    \tag{3}
\]
Indeed the convolution difference has multiplier
bounded by (1) at every frequency of the larger
group. No shift in the first support wraps. For
pointwise norms bounded by one the cost is at most
\(\beta=\varepsilon\sqrt{1+Y/K}\), with \(Y/K=2^{-120}\).
The bound holds for every frozen environment. A
hybrid of 24 independent replacements therefore
costs at most \(b_*=24\beta<2^{-63}\) for any
such test that has this factorization at each split.
An event that tests the shifts or their descriptions
directly need not have this property.

### Additive words, counts and joint distributions

Suppose a statistic \(Z\) is a sum in a finite
abelian group \(G\) of fixed contributions from
the slots. Each character of \(Z\) factors across
every split with modulus one. For a function
\(\Phi\) of the result, normalized Fourier inversion
therefore bounds the change of its expectation by
\[
   b_*\sum_{\chi\ne1}|\widehat\Phi(\chi)|
   \le b_*\sqrt{(|G|-1)\operatorname{Var}_{G}(\Phi)},        \tag{4}
\]
where the variance is for uniform input to the
function. This single bound holds for every chosen
test. The distributional conclusions come from
taking the supremum over events. In particular the
two output laws admit a coupling with disagreement
at most their total variation. This assertion
concerns the specified output, without a coupling
of every sampled shift.

* A particular word costs at most \(b_*(1-1/|G|)\),
  irrespective of how many field components it has.
  Full total variation is at most
  \(b_*\sqrt{|G|-1}/2\). For the 48-bit field
  word this is below \(2^{-40}\). For a vector of
  words use their **total** number of bits in
  \(|G|\). A product of many outputs may exhaust
  the bound.
* A count \(C\) of marked occurrences is additive
  modulo \(2^{24}+1\), without aliasing. Its full
  total variation is below \(2^{-52}\). Any subset
  of counts zero, one and two costs at most
  \(\sqrt3\,b_*<2^{-62}\). The joint law of the
  entire count and the 48-bit word has total
  variation below \(2^{-28}\). Including a second
  such count gives a bound below \(2^{-16}\).
* Write \(J\) for the number of true eligible
  prime visits among \(C\) ordinary marks. The
  uniform selection credit \(J/C\) for \(C=1,2\),
  set to zero otherwise, has squared sum \(9/4\)
  on the product of the two count groups. Its only
  nonzero values are \(1,1/2,1\) at
  \((C,J)=(1,1),(2,1),(2,2)\). Thus (4) costs at
  most \(3b_*/2<2^{-62}\). Apply this to the bounded
  success credit after proving a lower bound under
  the uniform law. Large polynomial moments under
  the grid law need no separate transfer for this use.

### All slot patterns through two visits

There is also a bound for **any** event on the
marked slot set through size two, with an optional
prime or false color on every marked slot. Assign
one overflow symbol to larger supports. By taking
the complement when needed, it suffices to consider
events vanishing on overflow. Split into disjoint
cases at each replaced shift.

1. An empty left half allows an arbitrary predicate
   on the right. A nonempty left half and empty
   right half allow a predicate on the left. These
   two scalar products cost \(2\beta\) together.
2. Otherwise precisely one slot in each half can
   be marked. There are at most \(2\cdot2^{23}\)
   possible colored singletons per half. Center the
   acceptance matrix of the two singletons at
   \(1/2\). The constant part costs \(\beta/2\).
   Use the coordinate unit vector of the left
   singleton and the column of centered payoffs for
   the right one, setting the corresponding vectors
   to zero outside the singleton case. Their norms
   are bounded by one and \(2^{11}\). Equation (3)
   costs \(2^{11}\beta\).

Hence the complete truncated colored support has
total variation below \((2.5+2^{11})b_*<2^{-52}\).
The colors refer to fixed tests on labels. Arbitrary
full label values are not encoded by these two colors.

## A sparse 24-binomial numerator after the wheel

Use \(\zeta\) of order \(2^{24}+1\) in the field
of \(2^{48}\) elements, with tag \(\zeta^{I(e)}\).
Let \(O(N)\) be the ordinary positive norm parity.
Put \(Q=\prod_j q_j<2^{4944}\), allowing repeated
primes. Each \(p_j\) is inert for the Eisenstein
norm. The [inert-square argument](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygapmean.md)
gives \(O(QN_e)=O(N_e)\) by successive divisions,
including shared factors with \(N_e\). For a primitive
marker the scaled coordinates would instead need
content exactly \(\prod_jp_j\). Ordinary parity
keeps the composite marks used in the count bound.

Set
\[
 \begin{split}
 r&=QA_0\bmod m,\qquad J_0=(QA_0-r)/m+Qa,\\
 F_r(x)&=\sum_{v\ge0}O(r+mv)x^v,\qquad
 \rho_j=r_jY\bmod q_j,\\
 H_j&=(Q/q_j)r_j,\qquad
 L_j=(Q/q_j)(q_j u_j-\rho_j),\qquad
 Q\Delta_j=YH_j+L_j .
 \end{split}
\]
In particular \(0\le H_j<Q,\ |L_j|<Q2^{80}\),
and \(\sum_j |L_j|<2^{5029}\). The residues need
only a small modular power for \(Y\bmod q_j\).
Each \(L_j\) may be negative. Write
\(L_j=L_j^+-L_j^-\) using its nonnegative parts.
With \(B_0=2^{5029}\) choose one common translation
\[
            \eta=(-J_0+\sum_j L_j^-)\bmod B_0 .
\]
The exact word is
\[
 \boxed{\displaystyle
 [x^{J_0+\eta+Y\sum_jH_j+\sum_jL_j^+}]
 (x^\eta F_r(x))
   \prod_{j=0}^{23}\left(x^{YH_j+L_j^+}
                        +\zeta^{2^j}x^{L_j^-}\right) .}      \tag{5}
\]
Taking the tagged term at indices with \(e_j=1\)
leaves exponent \(J_0+\eta+Q\sum e_j\Delta_j\)
in the shifted series, as required. The direction
of the tag and the two low parts matter. The shift
is a change of origin for the whole section, implementable
with leading zeros. It depends on the grid but does
not change any underlying test in (3).

Every expanded numerator exponent in (5) has the
form \(Yh+l\), \(0\le l<B_0\). Its middle digits
are all zero. Every requested shifted-series address
has the form
\[
    (J_0+\eta-\sum L_j^-)
       +Y\sum e_j H_j
       +\left(\sum L_j^-+\sum e_j L_j\right).
\]
The parenthesized first term is a multiple of \(B_0\).
The last is in \([0,B_0)\). The same structure holds
for the target exponent. Thus the **166,091,555
middle bits** from positions 5,029 through
\(\log_2Y-1\) agree across all requests, deterministically.
The [wheel sizes](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md) give
\(2^{k-457}\le m<2^{k-456}\) and all labels
below \(7X/8\). Even including \(\eta\), the address
above the middle fits **5,221 bits**, since
\(QX/(mY)<2^{4944+457-180}\) with the label
margin absorbing the translation.

If retaining the original origin, use 5,160 low
bits instead. Conditional on every grid choice
\(J_0\bmod2^{5160}\) is uniform since \(Q\) is
odd and \(a\) is uniform. The entire signed range
has width \(\sum|L_j|<2^{5029}\), giving probability
below \(2^{-131}\) of any low carry or borrow.
Even on that event there are at most three middle
values from the signed carry \(-1,0,1\), reduced
modulo the middle radix. The exact translated
version in (5) needs no carry failure allowance.

## What remains to be evaluated

The factored numerator has 24 binomials. Its
expanded support is usually of full size. For a
nonzero difference vector in \(\{-1,0,1\}^{24}\)
up to sign, freeze the denominators and all but
one participating numerator. Equality of two high
subset sums modulo \(Q\) fixes at most one remaining
numerator, since the step \(Q/q_j\) has additive
order \(q_j\). The union over
\((3^{24}-1)/2<2^{38}\) differences costs less
than \(2^{-166}\). For equality of full shifts,
freeze the other 23 draws and the last denominator.
The last numerator and perturbation are jointly
injective since \(Y/q_j>H\). The same union bound
is below \(2^{-246}\). Neither type of collision
invalidates (5) or the occurrence-based comparison.

The description saves independent long differences.
It still requires the dense anchor, wheel section,
coefficient extraction, memory, verification and
decoding. Expansion ordinarily visits \(2^{24}\)
addresses. These paper bounds give neither a timing
for (5) nor a reduction in the [proof and independent
replay budget](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md). The next
test is a simultaneous evaluation on the shared
middle digits that includes construction of \(F_r\)
or the required section values.
