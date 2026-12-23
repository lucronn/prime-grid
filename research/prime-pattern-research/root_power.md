# Lifting the argument prime itself

## Protocol · 2026-12-16

The previous [conic experiment](root_descent.md) treated
a fitted small square and subproducts of other bank
arguments. Try lifting the known orientation at the
distinguished prime to \(\ell^t\) for **odd**
\(t=2h+1\). A success with
\[
 a^2-Dc^2=2^j\ell^t b,\qquad
 b=\operatorname{sign}(d)\,r s^2,\quad
 r\in\{1,\mathrm{sf}(2k)\}
\]
and \(j\) even would give the answer on dividing out
known factors. Verify the fraction and all guards.
Use \(D=-N\) or \(qN\) and the same small auxiliary
bank as before. Test both direct lifts and the
shortest vector in the positive definite form. A short
search must pay for every lift, reduction, failure,
proof and independent replay. Reuse only the 25 TF64
controls with the same five arguments. Leave the
ranking splits and all large candidate arithmetic alone.

* Lift by Newton doubling. Take \(t=1,3,\ldots,15\)
  and even \(0\le j\le n\), using every orientation.
  First try the centered value \(c=1\), then include
  Gauss reduction for the positive form. On the
  indefinite branch try the same reduction with
  \(|D|\) as a positive metric but evaluate the true
  signed norm. Include the first nonzero second
  coordinate when the shortest vector is rational.
  Try both reduced basis columns. Compare the fraction
  from division by known factors with modular powering
  on primes. Count coverage of all requests separately
  from the stopping experiment. Compare with uniform,
  TF997 and the direct powers through Lucas proof and
  independent replay. Time preparation as well.
* Independently check the odd lifts by exhaustive
  small roots, and the shortest-vector costs by direct
  bounded enumeration on small lattices. For positive
  sign try the odd order of a prime above \(\ell\)
  in the maximal order as an existence argument.
  Determine the minimum size of \(\ell^t\) required
  at the target, the amount of lifting and what
  remains unknown in extracting the order. A small
  failure may never exclude a candidate.

### Sieve on the argument fixed before measuring

Try to bound *all* possible returns on the first
random argument by considering the primes \(\ell\)
for which \(D c^2+2^j b\ell^t\) is a square as
integers. For each odd auxiliary prime \(p\) the
power map on units has the same multiplicities as
the exponent \(\gcd(t,p-1)\). Use a quadratic
character bound and Gallagher's larger sieve to
charge about half of its residue classes. Make all
cutoffs explicit. Include the bad primes dividing
the constants, the small arguments, the weight and
ticket rounding, and all allowed choices after
seeing the bank. The main target is **any odd
\(t<2^{24}\)**, all even \(j\le n\), either easy
class and \(c=s=1\). Expand the two independent
menus for \(c,s\) as far as the estimates support.
Distinguish a bound for one fixed candidate, a
whole bank and one for any prime under the joint
moment model. Consider conditioning on other
arguments for additional fixed menus.

Use the elementary factorial bounds for prime sums
and a divisor sum over progressions to control the
loss for \(p>2^{24}\), or sharpen the split if
needed. Check the local counts by independent
enumeration on the odd primes through 127, odd
powers through 31 and both signs of the coefficients
from the tiny examples. Include examples with
vanishing square tests. Verify the larger-sieve
inequality using literal differences on small
integer intervals. A new shortcut requires prime
retention sufficient for the [prefix budget](bank_order.md)
with all setup and cleanup inside 2.15798 s per
reached square, or 3.77798 s under the additional
rough-factor assumptions. No throughput credit for
an existence proof alone.

### Refinement after the basis experiment

The reduced basis recovered all 95 prime requests on
the small controls. The sieve with fixed \(c,s\) does
not cover an unrestricted reduced vector. Test a second
argument with **arbitrary \(c\)** on every actual prime
in the TF28 mask, restricting just the remaining square
\(s^2\). Work in the maximal order of discriminant
\(-N\). Use GRH for its unramified Hecke characters,
including the principal zeta function, and the
[weighted prime-ideal formula](cubic_moment.md).
Give every negative request to the generator for free.

For each odd \(t<2^{24}\), write \(H_t=G^t\) in
the class group. For each possible odd residual
ideal, a hit requires membership in a translate
of an interval of powers of the prime over two.
Bound the Fourier cost by a Dirichlet kernel, the
uniform mass by the order of this prime, and the
number of exceptional \(t\) with \(|H_t|<2^{80}\)
by their gcd and injection of triples of small
split primes. Test the group claims by full
enumeration on small cyclic products with varied
translations, including a power image meeting
only some terms. Verify the harmonic bound on
Fourier costs, the packing inequalities, the
finite GRH constants and all residual orientation
counts. Price \(s=1\) and \(1\le s\le 16,64,256\)
and include the chance of success on all 32 inputs.
This refinement targets small remaining square
parts even after arbitrary reduction. An unbounded
square part is a separate case.

### Enlarging the square menu before the group checks

Combine disjoint translates by selecting a maximal
disjoint family of equal intervals. Cover their
neighbors by a convolution with a symmetric interval.
Check a square-root dependence of its Fourier norm
on the number selected, using Parseval. For the
exceptional powers try translating a hit by powers
of \(P^t\) through a fixed interval, paying for all
odd ideals at once with the known relation at two.
Compare a pair of hits by reducing their distance
to \(qe+r\), \(|r|\le e/2\), and using the norm
of the resulting ideal. Use the same argument for
the enlarged interval of the convolution.

Four decreases in an odd gcd give a factor of at
least 81. Test a cutoff \(\lfloor(2^{24}-1)/81\rfloor\)
with **four** small split primes in place of three,
and try the threshold \(2^{144}\) in place of
\(2^{80}\). Price through \(s=2^{32},2^{48},2^{56},
2^{60},2^{64}\) with explicit constants. Include
small checks of the distance restriction using
actual ideals, the Fourier norm versus an exact
interval spectrum and the prime-ideal mass needed
to price the positive sign.

## Lift and verification

Write \(N=k2^n-1\), \(n=332192807\) at target, and
\(d=\sigma\ell\), \(\sigma=(\ell/N)\). Use the
[previous orientations](root_descent.md), including
the nonresidue for Tonelli–Shanks. Start with the
inverse \(z\) of a root of \(D\) at \(\ell\).
The update \(z\gets z(3-Dz^2)/2\) squares the
divisibility of \(1-Dz^2\) and two is a unit.
Multiplying the answer by \(D\) gives one of the two
opposite roots. Combine both with the dyadic roots
by CRT. For a combined orientation \(v\bmod L\)
with \(L=2^j\ell^t\), reduce the lattice generated
by \((L,0),(v,1)\) in the metric \(a^2+|D|c^2\).
In the positive branch this minimizes the norm. In
the negative branch it is a heuristic for a small
signed norm.

For either returned vector satisfying the proposed
norm equation, put \(u=1\) for \(r=1\), otherwise
use \(u=\sqrt{(N+1)/r}\). Then
\[
 \left(\frac{au}{s2^{j/2}\ell^{(t-1)/2}}\right)^2
   =\sigma\ell\bmod N.
\]
Check that the denominator is a unit and verify this
identity by cross multiplication. A proper gcd proves
compositeness. A failed search cannot exclude a prime.

### How large an exponent is necessary?

In the positive branch strip any rational common
factor from \(a,c\), subtracting even valuations
from the right. Write \(s\le2^b\), \(\ell>2^{65}\),
\(b\le64\), and \(m=(n-1)/2\). For \(j\ge2\),
\(a=\delta c+2^{j-1}w\) for a sign \(\delta\)
since \(a,c\) are odd and \(j\le n\). Here \(w\)
cannot vanish as \(\ell\nmid k\) and the pair is
primitive. The positive form in the earlier note gives
\[
  \ell^t r s^2\ge (\sqrt{N+1}-1)|cw|\ge 2^m .
\]
At \(j=0\) use \(Nc^2\) instead. The coordinate
\(c=0\) is impossible by odd valuation at \(\ell\).
A stripped pair may have a smaller exponent, which
only strengthens the restriction on the original one.
For \(s=1\) this requires \(192t>m-29\), or odd
\(t\ge865087\). A literal lift needs at least 20
precision doublings, and the power occupies at least
166,096,375 bits. The same argument with \(s\le2^{64}\)
subtracts 128 further bits. These are operand sizes.
Reduced ideal composition can represent a power
implicitly without constructing its whole norm.

At any prime \(N=7\bmod8\), the class group of the
maximal order of discriminant \(-N\) has odd order
by genus theory. For a split \(\ell\) the order
\(t\) of the class of a prime above it is odd. A
generator of its \(t\)-th power has norm \(\ell^t\).
Writing it in the integral basis and doubling gives
\(a^2+Nc^2=4\ell^t\), with no common factor at
\(\ell\). This proves existence when the exponent
is unrestricted. The cost of finding the order
and extracting its generator remains open.

## An unconditional sieve on the short prime

Fix \(D,c,j\), an odd \(1\le t<T=2^{24}\), and
\(0<|B|\le2^{192}\). Consider primes \(\ell<X=2^{192}\)
for which
\[
                     Dc^2+2^jB\ell^t
\]
is an integer square, zero allowed. This includes
\(B=\sigma r s^2\) with either easy class. This
section imposes no size bound on the **fixed** \(c\).
Fitting it later costs a union over the allowed menu.

### Local loss and the larger sieve

Drop \(\ell\le2^{112}\) once. For each auxiliary
prime \(p\le Q\le2^{112}\) all remaining arguments
are units. Write \(v=p-1,\ g=(t,v)\). At odd
\(p\nmid B\), the number \(\nu_p\) of allowed
residues is at most
\[
               [v+2+(g-1)(\sqrt p+1)]/2 .
\]
If \(p\mid Dc^2\) the number is exactly \(v/2\).
Otherwise the \(t\)-power map on units has the
multiplicities of the \(g\)-power map. Expand them
as the sum of the \(g\) multiplicative characters
of order dividing \(g\). The principal term against
the quadratic character of the affine expression
has absolute value one. Each other term has absolute
value \(\sqrt p\) by the Jacobi sum formula, since
\(g\) is odd. At most \(g\) zeros add to the count.
Always use \(\nu_p\le p-1\), including at bad primes.

If there are \(Z\ge2\) such primes, the product of
their pairwise differences in absolute value is
less than \(X^{Z(Z-1)/2}\). Grouping by residue gives
at least \((Z^2/\nu_p-Z)/2\) pairs equal modulo
\(p\). Thus
\[
 Z\left(\sum_{p\le Q}\frac{\log p}{\nu_p}-\log X\right)
 \le \theta(Q)-\log X .
\]
Here \(\theta\) sums \(\log p\) over primes and
\(\psi\) over prime powers. An empty local set
already rules out all hits. This argument counts
all possible roots, even if the algorithm picks
its lift after seeing the argument.

### Explicit cutoffs

Use natural logarithms and put
\[
 D_t=\sum_{d\mid t}\varphi(d)/d,\quad
 W=\lceil32D_t\rceil,\quad Y=W^2,\quad Q=16W\sqrt X.
\]
The product for \(D_t\) has local factor
\(1+e(1-1/p)\). Dividing it by \(p^{e/4}\) gives
decreasing consecutive ratios. Its maxima for
\(p=3,5,7,11,13\) occur at \(e=2,1,1,1,1\)
and their product is below two. For \(p\ge17\)
the maximum is one. Consequently \(32\le W\le4096\).
Averaging over the odd \(t<T\), each odd \(d\)
divides a fraction at most \(1/d+1/T\) of these
exponents. The mean of \(D_t\) is therefore at most
\(1.5+\tfrac12\log T<10\), giving mean \(W<321\).

Write \(A(z)=\sum_{p\le z}\log p/(p-1)\).
We use \(\psi(z)\le2z\log2\). For even integers
bound the difference from the half point by the
central binomial logarithm. At \(2m+1\) subtract
\(\psi(m+1)\) and use
\(\binom{2m+1}m\le2^{2m}\), then induct.
Comparing to \(\log(Q!)/Q\) gives
\(A(Q)\ge\log Q-1\). At \(Y=W^2\), the analogous
upper bound from \(\log(Y!)/Y\) pays for rounding
by \(\psi(Y)/Y\). Missing powers of \(p\le W\)
cost at most \(2\theta(W)/Y\). For larger \(p\)
the tail is bounded by
\(\sum_{m>W}\log m/(m(m-1))\le(\log(W+1)+1)/W\)
by summation by parts. With the integral upper bound
on the factorial, \(A(Y)<\log Y+0.64\).

Start from \(2A(Q)\). For \(p\le Y\) lose at most
\(A(Y)\). For \(p>Y\) dividing \(B\) lose at most
\(\log|B|/Y\). The other losses are bounded by
\[
 \sum_{Y<p\le Q}\frac{[4+2(g-1)(\sqrt p+1)]\log p}{(p-1)^2}.
\]
For the constant part, \(p-1\ge Y\) is even.
The first term plus half the integral costs at most
\(4\log(Y+1)/Y^2+2(\log(Y+1)+1)/Y\), bounded by
\(4(\log(Y+1)+1)/Y\). For the rest,
\(g-1=\sum_{1<d\mid t,\ d\mid p-1}\varphi(d)\).
Write \(p-1=2dm\). The first term plus the tail
integral of \(\log(x+1)x^{-3/2}\) give
\[
 \sum_{2dm\ge Y}\frac{\log(2dm+1)}{(2dm)^{3/2}}
 \le \frac{3\log(Y+1)+4}{2d\sqrt Y}.
\]
For the first term use \(2dm\ge2d\) and monotonicity
of \(\log(x+1)/\sqrt x\) above \(Y\).
Also \((\sqrt p+1)/\sqrt{p-1}<1.032\).
The resulting loss is at most
\(1.032(3\log(Y+1)+4)(D_t-1)/W\). After subtracting
\(\log X\), the denominator is at least
\[
  2\log16-2-0.64-0.130-0.031-1.739>1.
\]
Hence \(Z\le 2Q\log2\), also valid for at most one hit.

### Weight of the possible hits

The prime-researcher agent sharpened the lower bound
on the [weighted mass](cubic_short.md). For
\(w(x)=x-x^3\), let \(a_z<b_z\) be the two roots of
\(w(x)=z\) on the unit interval. Up to \(z=w(1/\sqrt7)\)
one has \(b_z\ge2a_z\). Integrating the weight by
levels, use \(\theta(a_z X)\le2a_z X\log2\) and
\[
 \theta(b_z X)\ge(b_z X-2)\log2-\log(X+1)-\sqrt X\log X.
\]
This follows by taking the largest even integer at
most \(b_z X\) in the central binomial lower bound
and subtracting higher prime powers. The integral
of \(b_z-2a_z\) on this range equals \(5/28\)
by the primitive \(x^2/2-3x^4/4\) of \(x w'(x)\).
Including the ticket error the total exceeds
\(0.123X\). Since \(w<0.385\), each atom is below
\(3.14\log X/X\). The dropped short tail costs
under \(3.46\cdot10^{-22}\) once per draw.

Summing over all \(T/2\) odd powers and even shifts
through \(n\) gives **\(5.233\cdot10^{-8}\)** per
fixed \(D,c,B\), besides the tail. Allow all 98
signed choices and two easy classes with sign fixed
by the branch. The per-position, per-draw upper bound
is \(1.026\cdot10^{-5}\) when \(c=s=1\), 0.002626
for \(c,s\le16\), 0.04201 through 64, 0.16804 through
128 and 0.67213 through 256. At one and the same
position, even the last cap allows all 32 independent
draws with probability below \(3.009\cdot10^{-6}\).
At most \(0.000329\) covers **any** of the draws at
\(c=s=1\). Additional fixed menus cost their
cardinality by a union. One can condition on the
other arguments for the one-draw calculation.
Multiplying the probabilities across draws requires
the per-draw event to depend on that draw alone.

The agent proposed a sharper count. Write
\(c=2^v c_0,\ s=2^u s_0\), then divide the
equation by \(2^{2v}\gcd(c_0,s_0)^2\). This leaves
coprime odd coordinates and replaces \(j\) by
\(j+2(u-v)\). A negative shift gives a rational
square with a dyadic denominator, still a square at
every odd auxiliary prime. At two only the baseline
unit bound was used. For \(c,s\le512\) there are
53,187 such pairs and at most 18 extra even shifts.
Allowing both signs at the special near-square
auxiliary now costs 99 signed choices. Doubling
\(Q\) to \(32W\sqrt X\) increases the denominator
by \(2\log2\) to over 2.3919 and doubles the
discarded short tail bound, now through \(2^{113}\).
The probability of a return is below 0.46075 per
draw, hence below \(1.701\cdot10^{-11}\) for all
32 at a fixed input. Even summing over **every**
TF28 input gives less than 0.0001321. This bound
is unconditional on prime
density and GRH for the specified weighted stream.

## Removing the restriction on the reduced vector

Assume here that \(N\) is any prime in the actual
TF28 pool. Let \(G\) be the class group of its
maximal imaginary quadratic order of discriminant
\(-N\). Use GRH for its unramified class characters
including the principal Dedekind zeta function.
Consider **all** positive returns
\[
 a^2+Nc^2=2^j\ell^t r s^2,\qquad
 0\le j\le n,\quad t<T\ \text{odd},\quad
 r\in\{1,\mathrm{sf}(2k)\},\quad 1\le s\le 2^b .
\]
Here \(0\le b\le64\). Allow arbitrary \(a,c\), even
odd \(j\) as an enlargement, and every negative
request for free. In particular a reduction procedure
has full latitude to fit the denominator to the
observed bank.

### Conditional law at a prime

Use the [weighted explicit formula](cubic_moment.md)
with conductor factor \(A_0=N\). The same complex
gamma factor applies to any imaginary quadratic field.
The principal pole gives \(X/4\) in the sum over
**oriented** degree-one prime ideals, after dropping
inert ideals, powers and ramification within error
\[
 E=\sqrt X\left[\tfrac43(\tfrac12\log N+5)+
         2\log X\right]+\log N+2.
\]
A nontrivial character sum has absolute value at most
\(E\). The rational total is also \(X/4\) within
\(E\). Indeed RH follows from the factorization of
this Dedekind zeta function. Apply the same kernel
to \(\zeta(s)\), completing it with
\(s(s-1)\pi^{-s/2}\Gamma(s/2)\). Its completed
logarithmic derivative at two is less than five.
On the shifted line the gamma derivatives at
\(-1/4+it/2\) and \(3/4-it/2\) obey the same
\(40+2\log(4+|t|)\) envelope after recurrence to
positive real parts and the Euler bound at \(3/2\).
There is no trivial zero at zero for \(\zeta\).
The stated \(E\) dominates these rational errors.

Here \(E/X<1.938\cdot10^{-21}\). Remove primes
below \(2^{65}\) from the positive event and account
for the rounding error by a loss at most
\(134\cdot 2^{65}+268X/2^{96}\) in rational mass,
twice this in oriented mass. A fresh rational draw
is large and split with probability at least
\(1/2-\epsilon\), \(\epsilon=10^{-20}\).
Conditionally, after choosing a uniform orientation,
every nonprincipal class character has expectation
of modulus at most \(\epsilon\). For a prime candidate
the split sign is the positive request. The possible
return set below includes both orientations whenever
either works, since conjugating all ideals gives the
opposite orientation. No additional factor two is
needed. The sampler's finite failure risk is separate.

### The possible classes

Write \(k=2^v a_0,\ e=n-2+v,\ Q_0=2^e a_0\).
The TF28 exclusions give \(a_0>1\). Use
\(\alpha=(1+\sqrt{-N})/2,\ P=(2,\alpha)\) and
\(A=(a_0,\alpha)\). The
[known relation](class_orbit.md) is
\(P^e A=(\alpha)\), with one-sided valuations
above every prime dividing \(2a_0\). In class
expressions identify ideals with their classes.

After dividing common rational factors out of
\(a,c\), the exponent on \(\ell\) remains odd and
positive, at most the initial \(t\), since
\(\ell>2^{65}\) is outside the residual factors.
The remaining odd part away from \(\ell\) is the
odd part of \(r\) times an odd square of root at most
\(2^b\). At any odd prime the primitive pair has
one-sided valuation, since divisibility in the order
by a rational odd prime forces both coordinates to
vanish there. At two just take the difference of
the two valuations. For a split prime ideal
\(\mathfrak l\) above \(\ell\), a necessary condition
is therefore
\[
 [\mathfrak l]^t\in
 \mathcal V=\bigcup_B\{[B]P^i: -J\le i\le J\},
 \quad J=n+2b+1,\quad \operatorname{Nm}(B)\le2^h,\quad h=28+2b .
\]
Here \(B\) ranges over the indicated odd ideals,
including conjugates, and \(t\) denotes the resulting
odd exponent. The number of intervals is at most
\[
 C=129\cdot2^b(3+b\log2)/4\quad(b\ge1),\qquad C=129\quad(b=0).
\]
Indeed \(3\nmid k\) and the eight smallest primes
from five have product exceeding \(2^{28}\).
There are at most \(1+2^7\) choices from \(r\);
the others are bounded by
\(\sum_{s\le2^b,\ s\ {\rm odd}}2^{\omega(s)}
\le\sum_{s\le2^b,\ s\ {\rm odd}}\tau(s)\).
For \(R=2^b\) even, each odd divisor \(d\le R\)
occurs at most \(R/(2d)+1/2\) times. The reciprocal
sum over odd \(d\le R\) is at most \(1+\tfrac12\log R\)
by integral comparison. Powers of two were already
included in \(J\).
Overlapping prime supports only reduce this bound.

### How many powers can have a small image?

Let \(H_t=G^t\). An exceptional exponent has
\(|H_t|<2^{180}\). The oriented split mass exceeds
\(X/5\), so over \(X/(5\cdot268)>3\cdot2^{180}\)
rational split primes are available. Choose one
orientation of each. Products of \(u\) distinct such
ideals have distinct \(g\)-th power classes whenever
\(2u\cdot192g\le n-2\). Otherwise multiplying one
powered product by the conjugate of another would
give a principal ideal of norm below \(Q_0\).
Its generator must be rational by the norm formula
in the integral basis. A prime appearing in just
one product has unequal valuations above it,
contradicting rationality.

The first calculation used the gcd of all exceptional
exponents at threshold \(2^{144}\). Four strict
decreases of odd gcds suffice to reach
\(\lfloor(T-1)/81\rfloor\) or less, if the gcd is
that small. For at most five selected exponents
one has \(H_{\gcd(t_i)}=\prod H_{t_i}\) by Bézout.
Four-prime packing then gives more than \(2^{720}\)
classes, a contradiction. Rounding the number of split
primes down to \(2^{181}\) loses this last inequality.
The checked lower bound \(3\cdot2^{180}\) suffices.

The agent's pair version is stronger. One-prime
packing requires an exceptional \(t>(n-2)/384\).
For two distinct exceptional exponents \(t,u\),
\(H_{\gcd(t,u)}=H_tH_u\) has size below \(2^{360}\).
Two-prime packing gives more than \(2^{360}\)
classes unless \(\gcd(t,u)>(n-2)/768\).
The difference of these two odd integers is a
multiple of twice their gcd. The first exceptional
exponent and each gap thus exceed 865,085, leaving
**at most 19** below \(2^{24}\). No distribution
of class numbers or torsion was assumed.

### A uniform bound on exceptional images

Consider any coset of \(H_t\), with its uniform
measure. Put \(l=\log_2 a_0\) and
\[
 K=e\left((n-3-2h-e/2)/l-1\right).
\]
Suppose \([B_1]/[B_2]=P^d\) with \(|d|\le K\).
Write \(d=qe+w,\ |w|\le e/2\). Replace \(P^e\)
by \(A^{-1}\) and inverses by conjugate ideals.
The resulting principal integral product has norm
at most
\[
 2^{2h+e/2+l(K/e+1/2)}<Q_0.
\]
The generator is rational. At two this forces
\(w=0\), because both \(B_i\) and \(A\) are odd.
At every odd prime dividing \(a_0\), one-sidedness
of \(A\) requires cancellation by the two \(B_i\).
Thus \(a_0^{|q|}\le 2^{2h}\) and \(|d|\le2he/l\).

Translate a coset element \(x\) along \(xP^{ti}\)
for \(0\le i\le\lfloor(K-2J)/t\rfloor\).
Two hits in \(\mathcal V\) require
\(t|i-i'|\le2J+2he/l\) by the preceding argument.
All translates have the same law. Averaging gives
the coset mass bound
\[
             \frac{2J+2he/l+t}{K-2J}.
\]
This handles all the odd residual ideals together.
In the calculation divide numerator and denominator
by \(e/l\), then use \(l\le28,\ n-2\le e\le n+26\).

### Controlling the Fourier error for a large union

The order of \(P\) exceeds \(1.97\cdot10^{15}\)
by the [return bound](class_orbit.md).
A single interval of length \(L=2J+1\) has the
ordinary Dirichlet kernel spectrum. A sum over all
\(C\) intervals would pay a character error for
each. Instead select a maximal disjoint family of
the proposed intervals and let \(U\) be its union.
Every point of \(\mathcal V\) is within \(3J\)
dyadic steps of a selected center. Therefore
\[
 F(x)=\frac{1}{L}\sum_{z=-4J}^{4J}
                 \mathbf1_U(xP^z)
 \ \ge\ \mathbf1_{\mathcal V}(x).
\]
Take the Fourier transform with uniform normalization
on \(G\). Parseval for \(\mathbf1_U\) and character
orthogonality on the distinct \(P^z\) give
\[
 \|\widehat F\|_1
 \le \sqrt{|U|/|G|}\sqrt{|G|(8J+1)}/L
 \le 2\sqrt C .
\]
Every character trivial on \(H_t\) contributes its
exact uniform-image average when evaluated at
\([\mathfrak l]^t\). For each other character the
power is nonprincipal, giving an error at most
\(2\epsilon\sqrt C\) in total per \(t\).
The average of \(F\) on \(H_t\) is less than four
times the largest coset mass of \(U\). Use
\(CL/2^{180}\) on ordinary images and the preceding
packing estimate on the at most 19 exceptions.

### Result through a full bank

Let \(p_+\) bound a return conditional on a large
split draw. Sum the previous bounds over all \(T/2\)
odd exponents. Allow the solver to handle every
other draw successfully. For a fixed prime the
chance of 32 returns is at most
\((1/2+\epsilon+p_+/2)^{32}\). This uses independent
draws from the ideal stream with rounded tickets.
All proposed fits are included in the event for
each draw, regardless of the algorithm's dependence
on the other draws. The candidate positions may be
arbitrarily correlated. A union over all \(7,766,338\)
positions requires no prime-count model. Add the
[finite sampler failure](signed_root.md) below
\(2^{-65}\) once. The table rounds upper bounds up.

| Largest \(s\) | Conditional positive return | All 32 at a fixed prime | Any prime in the whole mask |
| ---: | ---: | ---: | ---: |
| 1 | 0.00005190 | \(2.333\cdot10^{-10}\) | 0.001812 |
| 16 | 0.00005922 | \(2.333\cdot10^{-10}\) | 0.001812 |
| 64 | 0.00006288 | \(2.333\cdot10^{-10}\) | 0.001812 |
| 256 | 0.00006654 | \(2.334\cdot10^{-10}\) | 0.001813 |
| \(2^{32}\) | 0.0001108 | \(2.337\cdot10^{-10}\) | 0.001815 |
| \(2^{48}\) | 0.0002361 | \(2.346\cdot10^{-10}\) | 0.001822 |
| \(2^{56}\) | 0.001809 | \(2.467\cdot10^{-10}\) | 0.001916 |
| \(2^{60}\) | 0.006993 | \(2.910\cdot10^{-10}\) | 0.002260 |
| \(2^{64}\) | 0.02834 | \(5.693\cdot10^{-10}\) | 0.004421 |

At \(2^{64}\), the original first-moment model gives
a sharper full-bank upper bound
\(S p_{\rm high}\cdot5.693\cdot10^{-10}<6.65\cdot10^{-10}\)
before sampler failure. This extra estimate alone
uses the candidate-rate hypothesis. The result limits
a solver relying on the indicated bounded returns.
In particular the class calculation uses \(D=-N\)
for positive arguments. Routing those to a real
quadratic auxiliary needs a separate analysis.
It leaves open a much larger square part, larger
powers, a different probe law or a solver that can
answer failed requests some other way.

## Reproduction and decision

~~~sh
/usr/bin/time -l nice -n 15 python3 -B root_power.py
/usr/bin/time -l nice -n 15 python3 -B root_power_sieve.py
/usr/bin/time -l nice -n 15 python3 -B root_power_group.py
~~~

The [literal experiment](root_power.py) included the
TF64 pool setup, choice of auxiliaries, generation,
all failures, Lucas tests and independent U-ladder
replays. Tests were on the 25 reused positions at
exponents 7, 9 and 11 and the five arguments
17, 19, 23, 29 and 31. The successful reduced-basis
experiment places no bound on the square part.

| Method | Retained | Primes of 19 | Work before proof | Total ms |
| --- | ---: | ---: | --- | ---: |
| Uniform | 25 | 19 | All survivors | 0.101 |
| TF997 | 19 | 19 | Trial primes through 997 | 0.194 |
| Direct powers | 19 | 19 | 101 powers | 0.154 |
| Centered lifts | 2 | 2 | 6,029 norm tests | 5.401 |
| Include both basis vectors | 19 | 19 | 10,688 norms and 13,730 reduction steps | 12.989 |

The centered rule misses 17 primes. The basis rule,
direct powers and TF997 each have descriptive lift
25/19 at complete recall. The basis implementation
was about 84 times slower than the direct powers on
these tiny inputs. The stopping run used 105 requests,
3,605 orientations and 221 Newton steps. Across all
125 separate requests it solved all 108 locally
soluble cases, including 95 on primes. The first-hit
counts at exponents 1, 3, 5, 7 were 43, 10, 3, 0
on positive arguments and 38, 10, 2, 2 on negative
arguments. Of these answers 49 used the added basis
vectors. The independent minima checks enumerated
906 rows on 293 lattices and all possible residues
for 73 lifts. These controls give no held-out yield
estimate at larger sizes.

The [argument sieve](root_power_sieve.py) matched
the agent's independent modular enumeration on 7,680
local cases, including 4,442 ordinary cases with
a zero root. It checked 1,234 differences across
52 sets. The reviewer caught the possible endpoint
\(p-1=Y\), attained at \(t=3,\ p=2917\). The
inclusive progression sum above handles it. The
[group checks](root_power_group.py) covered 96 gcd
images, 1,320 translated intervals with 400 partial
hits, 48 spectra, 640 odd residual menus and
120,394 norm comparisons with 119 forced returns.
The prime-researcher agent independently checked
the image spacing, the packing and the Fourier
majorant. Their initial mask bound of 0.01012
used all integers for the residual square root.
Counting only odd parts tightens this to 0.004421.

On Apple M4 with Python 3.14.6 and NumPy, the final
three runs used 0.50 CPU seconds and 0.58 summed
wall seconds, below 35 MiB peak RSS. Earlier sieve
and group runs used another 0.68 CPU seconds,
including the failed four-prime count using a
rounded split supply. Small arithmetic scratch checks
and agent review were additional. No target-sized
power, new holdout, GPU or Colab expenditure.

A single literal positive lift with \(s=1\) needs
over 20 MB for just its odd modulus. The lift,
CRT, reduction, fraction verification and failed
attempts all share the 2.15798-second price under
the original model. Even granting these operations
for free, the bounded family fails the 50% retention
requirement on the stated bank. The unrestricted
small experiment cannot be extrapolated. Keep the
[direct projection](bank_order.md) of **325,150
T4-years** through proof and replay before overhead.
