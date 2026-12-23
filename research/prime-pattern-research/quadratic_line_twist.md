# Full-word parity with column-dependent coefficients

## Protocol · 2026-12-18

The [communication test](quadratic_line_compare.md)
leaves open even the parity of a bitwise AND. Test
actual selection when one whole word can choose a
different low-degree Boolean polynomial on the other
word in every branch. Include an arbitrary local
function on either side, so that a fixed-column
polynomial bound need not apply. Use the original
and [Proth](quadratic_line_proth_fold.md) lines with
at least 41,146,376 bits on each side. Condition on
all nonconstant directions, relative offsets and
independent coins. As before each leaf selects one
fixed slot given this information.

* Try to put 23 adaptive answers of this type below
  half success with no density premise, even at
  degree six in the row bits. Include the case of
  23 arbitrary parity masks chosen from the other
  word. Test degree seven and higher if the margin
  permits. For a positive prime majorant use just
  one prime per term before squaring, with split
  primes above \(2^b,\ b\ge25\), through \(2^w\).
  Test \(w\) from 68 through 160. Charge every
  leaf of the decision tree including wrong answers.
* In a column Gram product the row-local sign
  cancels. Separate equal rational frequencies by
  the column frame and the leaf probability. For
  each nonzero difference of frequencies use the
  [binary uniformity estimate](quadratic_walsh.md).
  Compare a bound from the smallest allowed digit
  transition count, the sum over all other frequencies
  for one fixed frequency, and a prime-researcher
  refinement using the squared coefficient mass
  at each reduced difference and two column frames.
  Include shared and cancelled conductor primes.
  Count all denominator bins and all adaptive leaves.
* On tiny examples use literal averages over all
  row and column values, repeated masks, nonlinear
  coefficient choices and all two-bit outcome paths.
  Test the exact Gram split, the frame inequality,
  Boolean degree of the column products, twists by
  XOR translation, and local Euler weights including
  frequencies that sum to zero. Check dyadic digit
  bounds by direct enumeration of short odd moduli.
  Require failures on unrestricted high-degree
  products, a nonunit column step, or discarding
  off-diagonal frequencies. Use seed 20261218.

One low-priority CPU thread, analytic price checks,
no predictive holdouts, target arithmetic or cloud.
A new obstruction must apply to the chosen slot,
even if intermediate answers make mistakes.

### Refinement before the replay

With the prime-researcher use the exact one-prime
and two-prime Fourier coefficients. For a reduced
difference conductor \(q\) allow at most four
primes and bound the root-sum-square of its pair
weights by \(.251\cdot3^{\omega(q)}/q\) including
the cancellation factors. For a \(j\)-bit conductor
try blocks of \(2j+2\) digits, rewarding an extra
unit of attenuation at the end of each run of
transitions. Compare a two-state transfer matrix and
a bound forcing one transition in each \(j\)-bit
half. Verify the boundary loss separately. Test
\(b=25\) and \(w=120\) for degree seven,
\(w=160\) for degree six and the entire 68–160
range for degree eight. Keep the stronger estimate
from charging the diagonal by each leaf's mass.
Test a two-bit miniature split also at depth three
with repeated tests and a four-bit row example
where the local function alone exceeds the column
degree. Use exact weights and interval bounds at
target exponents, and absolute tolerance \(10^{-8}\)
for the tiny complex controls.

## Result for actual selection

On either the [original](quadratic_line_cubes.md) or
[Proth](quadratic_line_proth_fold.md) line, split the
common uniform offset into two binary words \(x,y\)
of at least \(n_0=41146376\) bits apiece. On each
branch allow any answer of the form
\[
                        F(x)\oplus P_y(x).
\]
Here \(F\) is arbitrary and each column chooses an
arbitrary binary polynomial \(P_y\) of degree at
most \(d\), including its constant term. Keep the
same choice of polynomial side throughout a tree.
The roles can be exchanged throughout. The functions
can depend on all earlier answers and all conditioned
data, including the nonconstant directions and
relative offsets. An example is the parity of the
bitwise AND of \(x\) with any mask computed from \(y\),
XORed with arbitrary local decisions on each side.

With 23 adaptive answers and a fixed slot per leaf,
the probability of choosing a prime is **below .419133
at degree seven** and **below .373071 at degree six**.
The estimates apply even when the answers misstate
parities or select by some other rule. Neither result
requires a lower bound on the prime density. The
orientation condition matters. For instance, allowing
an arbitrary function of both words as a coefficient
does not give the polynomial identity used below.

## A short positive sieve

Write \(z=2^b,\ Y=2^w\). Use split primes in \((z,Y]\)
excluding divisors of \(A\). All are outside both
wheels for \(b\ge25\) and have two distinct forbidden
classes on each line. For such a prime let \(X_q\)
be the forbidden indicator on the raw index, and put
\[
 h_q=2/q,\quad g_q=2/(q-2),\quad
 \eta_q=(h_q-X_q)/(1-h_q),\quad
 G=1+\sum_q g_q,\quad \mu=1/G,\qquad
 S=\mu^2(1+\sum_q\eta_q)^2 .
\]
Each label exceeds \(Y\). The sieve equals one on
primes and is nonnegative everywhere. Its complete
CRT mean is \(\mu\) by independent centering and
\(\mathbb E\eta_q^2=g_q\). Use the [split mass](quadratic_line_triple_sum.md)
on \((2^{25},Y]\), subtract its upper bound through
\(2^b\) when \(b>25\), and subtract \(2E=.00007428\)
for divisors of \(A\). This lower bounds \(G-1\).
At \(b=25,w=68\) already \(\mu<.5004\). At all
reported parameters \(G-1<2\).

Expand \(T=S-\mu\) into nonconstant rational
frequencies \(\theta\bmod1\) with coefficients
\(c_\theta\). As \(\eta_q^2=g_q+(g_q-1)\eta_q\),
a single-prime coefficient has magnitude at most
\(\mu^2(1+g_q)g_q\). A two-prime coefficient costs
at most \(2\mu^2g_pg_q\). These types exhaust the
support. Write \(g_*=2/(z-2)\). Then
\[
         \max |c_\theta|\le \mu^2(1+g_*)g_* .
\]
A crude squared mass bound is four. Indeed for
\(t=\sum g_q<2\), independence and \(|\eta_q|\le1\)
give fourth moment at most \(1+11t+3t^2\) for
\(1+\sum_q\eta_q\). Multiply by \(\mu^4\) and use
Parseval.

## Matching the two column signs

A slot XOR-translates the offset, permuting each
axis. Change variables to remove this translation
before bounding the error. The Boolean degree is
unchanged. The index is now \(x+M y\), with
\(M\) the length of the low-word axis. On exchanging
the roles the corresponding step on each axis is
still a power of two, which permutes the rational
frequencies within each odd denominator.

For one leaf expand the product of its path
indicators as a signed average of at most \(2^{23}\)
signs \(U(x,y)=(-1)^{F(x)+P_y(x)}\). Each summand
uses one fixed subset of the path tests. Bound
\(\mathbb E_{x,y} U(x,y)T(x+My)\) in absolute value.
By Cauchy its square is at most
\[
 \mathbb E_x\left|\mathbb E_y U(x,y)T(x+My)\right|^2
       =\sum_\delta \mathbb E_{y,y'} A_\delta(y,y')D_\delta(y,y'),
\]
where \(e(t)=\exp(2\pi i t)\) and
\[
 A_\delta=\mathbb E_x U(x,y)U(x,y')e(\delta x),\qquad
 D_\delta=\sum_{\theta-\phi=\delta}c_\theta\overline{c_\phi}
                         e(M(\theta y-\phi y')) .
\]
The **same sign** appears on both columns, so \(F(x)\)
cancels. The product is a degree-at-most-\(d\) sign
in \(x\). Using the original leaf indicator here
could retain an arbitrary row function. If all
row terms themselves have degree at most \(d\),
the leaf product instead expands as an average of
degree-at-most-\(d\) signs even with different
subsets at the two columns. In this restricted case
one can use the leaf indicator directly.

All denominators are at most \(2^{2w}\). The normalized
column synthesis matrix for \(e(M\theta y)\) has
squared operator norm at most
\(J=1+2^{4w-n_0}<1+2^{-100}\) by the
[additive large sieve](selector_sieve.md).
At \(\delta=0\) the contribution is bounded by
\(J\max|c_\theta|^2\mathbb E|U|^2\) by Bessel in
\(y\) at each \(x\). Summing square roots over leaves
costs \(2^{23}\) for general signs or at most
\(2^{23/2}\) for actual indicators by Cauchy.
This difference is included in the two price columns.

For \(\delta\ne0\) a prime-researcher suggested
applying the column frame on **both** axes of
\(D_\delta\) before taking absolute coefficient sums.
It gives
\[
 \|D_\delta\|_2
 \le J\left(\sum_{\theta-\phi=\delta}
                  |c_\theta c_\phi|^2\right)^{1/2}.
\]
Here the norm is the root mean square on column
pairs. To verify the weight, bound each coefficient
by \(2\mu^2\prod_{q\mid\mathrm{cond}(\theta)}g_q\).
At a prime dividing the reduced denominator \(r\)
of \(\delta\), either of the local frequencies can
be zero or both are nonzero with given difference.
This contributes \(2g_q^2+(q-2)g_q^4<9/q^2\)
inside the squared sum. Outside \(r\) the local
factor is \(1+(q-1)g_q^4\). Their product is at
most \(\exp(81/(2\cdot2^{50}))\) by summing over
all integers above \(2^{25}\). Enlarging the local
choices only increases this bound. Thus
\[
                   \|D_\delta\|_2
             \le .251\cdot 3^{\omega(r)}/r .
\]
The original two-prime support gives \(\omega(r)\le4\)
and \(r\le2^{4w}\). These estimates include common
primes that disappear from the difference.

## Digit runs at a reduced difference

For \(m=d+1\), the [binary cube estimate](quadratic_walsh.md)
bounds \(|A_\delta|\) by
\[
 \prod_{i=0}^{n-1}\left(1-
      \frac{1-\cos(2\pi 2^{i+m-1}\delta)}{2^m}\right)^{1/2^m}
 \le\exp\left[-4^{-m}\sum_{i=0}^{n-1}(1-\cos(2\pi z_i))\right],
 \quad z_i=\{2^{i+m-1}\delta\}.
\]
Here \(n\ge n_0\) is the row width. Repeated Cauchy
eliminates the polynomial in the \(m\)-fold binary
difference. Every digit contributes independently,
with a nonconstant phase only when all its shifts
have a one there.

For \(t_i\) the transition between the first two
digits of \(z_i\), the four pairs
\((t_i,t_{i+1})=00,01,10,11\) give lower costs
\(0,1-\sqrt2/2,1+\sqrt2/2,1\) respectively.
Summing over the entire word gives
\[
       \sum_i (1-\cos(2\pi z_i))
       \ \ge\ \sum_i t_i+\sum_i t_i(1-t_{i+1})-1 .
\]
The discarded boundary term is
\((1-\sqrt2/2)(t_n-t_0)\), paid once for the word.

For \(2^{j-1}<r\le2^j\), divide into
\(L=\lfloor n_0/(2j+2)\rfloor\) disjoint digit
blocks of length \(2j+2\), dropping transitions
across their boundaries. Within each use \(2j+1\)
transition bits and all adjacent pairs. By spacing,
no two reduced fractions in the bin share the
same first \(2j\) digits. A dyadic shift permutes
the full bin. Hölder over blocks therefore bounds
the sum of \(|A_\delta|\) in the bin by the sum
of the \(L\)-th powers of the weights on one
block, times \(\exp(4^{-m})\) for the boundary.
Take \(v=\exp(-L/4^m)\).

The first \(j\) digits and the next \(j\) digits
each contain a transition since every shifted
fraction is more than \(2^{-j}\) from an integer.
Choose one in each half, at positions \(i,k\)
with \(0\le i<j-1,\ j\le k<2j-1\).
The two disjoint pairs \((i,i+1),(k,k+1)\)
each cost two, since \(1+t+1-t=2\). Sum the
remaining bits freely. Alternatively the sum over
all words is bounded by the symmetric transfer
matrix with rows \((1,v),(v,v)\). Indeed the
transition weight for next digit-change bit \(b'\)
from \(a'\) is \(v^{b'+a'(1-b')}\).
The endpoint weights are \((1,v)\) and \((1,1)\),
including the initial bit factor separately. Thus
a block upper bound including both choices of
initial binary digit is
\[
 B_j=\min\{8(j-1)^2v^4(1+v)^{2j-3},\,4\rho^{2j}\},\qquad
 \rho=(1+v+\sqrt{(1-v)^2+4v^2})/2 .
\]

The complete off-diagonal charge to a squared
correlation is bounded by
\[
 D=\sum_{j=b+1}^{4w}.251\cdot
       3^{\min(4,\lfloor(j-1)/25\rfloor)}2^{1-j}
       \exp(4^{-m}) B_j .
\]
For each leaf its CRT mean contribution is \(\mu\)
times its actual probability. The leaf probabilities
sum to one. The prime ceiling using arbitrary row
terms is therefore
\[
             \mu+2^{23}\sqrt J\,\mu^2(1+g_*)g_*+2^{23}\sqrt D .
\]
For the restricted indicators replace just the
diagonal multiplier \(2^{23}\) by \(2^{23/2}\).
All numbers below round up.

| Degree | \(b\) | \(w\) | \(\log_2 D\) upper | Arbitrary row term | Restricted |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 5 | 25 | 80 | −311.54 | .569438 | .462526 |
| 6 | 28 | 160 | −145.31 | .373071 | .364759 |
| 7 | 25 | 120 | −65.29 | .466576 | .390755 |
| 7 | 28 | 120 | −65.29 | .419133 | .408758 |

The degree-six row also covers every smaller degree.
The first parameters lose the target on the diagonal.
At degree seven and \(w=120\), using only the worst
transition bound on each pair gives a log upper
estimate of 480.12, using all other frequencies for
one fixed frequency gives 175.74, and grouping by
difference while counting only changes gives 107.39.
For the first two estimates use the squared mass
bound four, at most \(2^{4w}\) frequencies and
\(v_0=\exp(-\lfloor n_0/(4w)\rfloor/4^m)\).
A row has total weight at most
\(2(4w)v_0(1+v_0)^{4w}\) by one mandatory transition
and \(4w\)-digit separation. For the plain bin bound
use the two [required changes](quadratic_walsh.md)
in blocks of \(2j\) digits. At degree eight even
the run estimate at \(j=272\) exceeds \(2^{121}\),
a term present for every tested \(68\le w\le160\)
with the specified cutoffs. This proof leaves that
degree open.

## Replay and cost

Run [the program](quadratic_line_twist.py) with the
[one-core command](quadratic_line_supply.md). The
binary checks used 29,880 weighted paths and 992
fractions. The first pass checked only whole block
lengths and exposed no boundary failure. Extending
to all 13,268 prefixes gave 256 failures on omitting
the endpoint. The local checks covered 177 residues,
including seven cancellations, and 299 complete
CRT coefficients. The Gram test checked 216 leaves
with 1,728 nonzero-difference matrices. Dropping
off-diagonal terms changed 138 energies. The
nonunit step merged the column frequencies.
Unrestricted column products broke ten polynomial
bounds. Using an arbitrary row indicator directly
broke four. A prime-researcher separately obtained
a degree-seven ceiling below .490 at \(b=30,w=90\).

The M4 replay took .45 CPU seconds, .50 wall seconds
and 63,324,160 bytes peak RSS after a .36 CPU-second
pilot. The sieve expansion is a proof tool. The
bounds grant all computations inside each test for
free. The [Proth plan](quadratic_line_proth_fold.md)
still needs all acquisition in 212.738–238.460 days
after seed traffic, reserves, proof and replay. An
unrestricted operation with carries across many
bits can exceed the stated column degree.
