# Collapsing translated middle digits

For the [middle-digit map](grid_return_middle.md), h equally spaced
translations collapse to one evaluation when \(3\nmid h\). With 128
translations of \(1/257\), the shortcut took 34.1 μs versus 5.41 ms
for the explicit sum in one Python CPU run. The sum still contains a
complete middle-digit evaluation. Closing the loop with the Proth
multiplier cancels the unknown we want to compute.

The [replay](grid_return_translate.py) checks 1,152 rational sums, 150
canonical offsets and 13 orbit and stride combinations. The bounds
below concern identities on open intervals and reconstructions of the
full masked fraction on a prime orbit. Computing its single required
two-adic bit at \(1/n\) remains open.

## Translation and doubling

Use \(I(x)=[1/3\le\{x\}<2/3]\),
\(B(x)=\sum_{j\ge0}3^{-j-1}I(3^jx)\) and \(F=B-1/6\).
Write \(\chi(h)=1,-1\) for \(h=1,2\bmod3\), respectively. Then
\[
             \sum_{r=0}^{h-1} F(x+r/h)=\chi(h)F(hx).
\]
Indeed, counting the h grid points in the middle third gives
\(h/3+\chi(h)(I(hx)-1/3)\). At every later digit the offset indices
are permuted by multiplication by three. Summing with the digit
weights proves the formula, including terminating expansions.

In particular \(B(x)+B(x+1/2)+B(2x)=1/2\). Set
\(n=1+d2^m=2\bmod3,\ x=1/n\). Repeated doubling from dx gives
\[
 F(2^mdx)=(-1)^m F(dx)
   +\sum_{j=0}^{m-1}(-1)^{m-j}F(2^jdx+1/2).
\]
Now \(F(2^mdx)=F(1-x)=F(x)\) by digit complementation. Expanding
\(F(dx)\) by the translation formula produces \(F(x)\) with
coefficient \((-1)^m\chi(d)=1\). Thus the resulting identity is
\[
 0=\sum_{r=1}^{d-1} F(x+r/d)
    +\sum_{j=0}^{m-1}(-1)^{m-j}F(2^jdx+1/2).
\]

## A normal form for rational affine substitutions

On an open interval, allow ordinary coefficients continuous except at
finitely many breakpoints. For distinct rational s modulo one with
denominators coprime to three, the translates \(B(y+s)\) have no
polynomial relation over those coefficients, apart from coefficients
vanishing on each continuity interval. This statement applies even if
the relation is imposed only where all terms are continuous.

To see this, the discontinuities of B occur at nonintegral ternary
rationals. At a reduced such point with denominator \(3^j\), one
one-sided limit ends in zero masked digits, the other also ends in
zero masked digits, and the j-th masked digits differ. The jump has
size \(3^{-j}\). The translated jump sets are dense and disjoint,
since two allowed s cannot differ by a nonintegral ternary rational.

At a jump of one variable take the two one-sided limits of a putative
polynomial identity. All the other variables agree. The divided
difference in that variable is zero. Take jumps approaching any common
continuity point, with orders j tending to infinity. The divided
difference tends to the corresponding partial derivative. This makes
the derivative another identity. Iterating on a monomial of highest
total degree forces its coefficient to vanish. Descending in degree
proves the assertion.

For any finite list \(B(a_i x+b_i)\) with nonzero rational slopes,
include the target \(B(x)\) in the list. Take T the lcm of the
slope denominators and first use reflection to make slopes positive.
The reflection holds off ternary boundaries. Write
\(Ta_i=3^{f_i}u_i\), with \(3\nmid u_i\). Choose J with
\(J\ge f_i+v_3(\operatorname{den}(b_i))\) for every i. Removing
\(J-f_i\) digits leaves a finite step function plus
\[
 3^{f_i-J} B(u_i y+c_i),\qquad
 y=3^Jx/T,\quad c_i=3^{J-f_i} b_i.
\]
The translation identity now expresses this tail as a constant plus a
multiple of the sum of \(B(y+s)\) over all offsets
\(s=(c_i+r)/u_i\bmod1,\ 0\le r<u_i\). Their denominators are
coprime to three. Thus polynomial or rational identities on intervals
can be checked by treating the distinct translated tails as independent
variables, with denominators cleared where defined.

### Why short periods alone cannot isolate the target

Fix a hypothetical prime p of this grid. Allow any rational affine
arguments whose values at \(x=1/p\) have reduced denominators coprime
to p. This includes all those with eventual ternary periods shorter
than \(2^m\), because a denominator divisible by p has period divisible
by \(\operatorname{ord}_p(3)\), a multiple of \(2^m\).

In the normal form let \(\eta\) be the p-primary part of \(3^J/(pT)\)
modulo one. In other words, \(\eta\) has denominator a power of p and
subtracting it leaves denominator coprime to p. Its order is
\(p^{1+v_p(T)}\). An allowed tail has p-primary part of
\(c_i\) equal to \(-u_i\eta\). Offset zero occurs exactly when
\(c_i=0\bmod1\), and offset \(\eta\) occurs exactly when
\(c_i=u_i\eta\bmod1\). If \(u_i\eta\ne0\bmod1\), neither is possible
since p is odd. Otherwise the conditions coincide. Each allowed term
therefore has identical coefficients at zero and \(\eta\).

The target \(B(x)\) has offset zero with nonzero coefficient and
lacks \(\eta\), since its normalized slope divides T. Formally
increasing the zero variable and decreasing the \(\eta\) variable
equally fixes every allowed expression and varies the target. By the
independence result this prevents an interval identity solving for
the target from the allowed terms, even using nonlinear combinations.
A formula restricted to a single rational or computing a residue only
could bypass the interval hypothesis.

## A bound on the prime orbit itself

Let \(p=1+d2^m\) be prime, \(m\ge5\), with 3 a nonsquare. The
[prize grid](grid_return_supply.md) has \(m=332192810,\ d<2^{353}\).
Let \(G=\langle3\rangle\bmod p\) and \(L=|G|\ge2^m\). Consider a fit
to \(B(r/p)\) for \(r\in G\) using least positive representatives.

Allow s exceptional inputs. On the rest, within each residue class
\(r\bmod T\), let the fit have at most K consecutive monotone pieces
as a function of r, with arbitrary parameters for each class. Then
even absolute error strictly below \(6d^2 T/p\) requires
\[
                KT+s > \frac{7p}{3456d^2} > 2^{332192448}
\]
where the last bound uses the prize parameters. In particular this
covers exact orbit-wide fitting. A polynomial of degree b requires
at most \(\max(1,b)\) monotone pieces on one interval. A rational
function of numerator and denominator degrees at most b has at most
\(3b+1\), by its poles and derivative zeros.

For a fixed dictionary of s rational affine probes restricted to
arguments of short ternary period, T can be taken as the lcm of their
slope denominators. Indeed a slope a with \(v_p(a)\le0\) gives a
p-integral argument at most once on the orbit. Otherwise two such
arguments differ by \(a(r-r')/p\), which has negative p-valuation.
These inputs can be exempted. A slope with \(v_p(a)>0\) yields a
constant fractional part on each residue class modulo T. Thus the
bound applies when the remaining formulas have the indicated monotone
piece counts. It charges the variation of the fit, including any
branching that creates additional pieces.

### Counting the forced turns

Put \(w=12d^2\). If \(T>p/(6w)\) the bound follows from \(K\ge1\).
Otherwise let D be the largest power of three at most \(p/(2wT)\),
so \(D\ge3\) and \(D>p/(6wT)\).

For all cyclic starting points a, count \(X_a\), the number of elements
of G in \(a,a+T,\ldots,a+(w-1)T\bmod p\). Its mean is \(wL/p\).
At each nonzero frequency the unnormalized Fourier transform of the
indicator of G has magnitude at most \(\sqrt p\), by averaging the
multiplicative Gauss sums of characters trivial on G. Parseval applied
to the convolution with the w-point progression gives
\(\sum_a (X_a-wL/p)^2\le pw\). Therefore the fraction of empty
windows is at most \((p/L)^2/w\le3/32\), since \(p/L\le d+2^{-m}\).

Partition the unit interval into D ternary cells and split the sampled
integers r by their residue modulo T. For each empty cell and class
pair at least \(p/(2DT)\) starts of that class fit an entire w-point
progression in the cell. Indeed there are at least
\(\lfloor p/(DT)\rfloor-w+1\) such starts. The sets of starts are
disjoint. At most \(3DT/16\) pairs are empty. Group sibling cells in
threes within each class. At least \(DT/3-3DT/16=7DT/48\) triples
have all three cells occupied.

The three children of a ternary prefix have masked digits 0, 1, 0.
The middle values exceed the outer ones by at least \(1/(2D)\).
An error below \(6d^2T/p\le1/(4D)\) preserves every strict turn.
Removing s inputs spoils at most s triples. The others each require a
cut between monotone pieces in their class, giving
\(T(K-1)+s\ge7DT/48>7p/(3456d^2)\).

### Numerical checks

On the reduced grids with p equal to 257, 13,313, 151,553, 286,721,
114,689 and 65,537 the replay verified the cyclic window variance,
empty counts and turns using eight extra ternary digits. It tested
strides 1, 2 and 5 whenever \(p\ge6wT\). At 286,721 the orbit had
40,960 elements. At 65,537 the three strides gave 729, 486 and 405
complete triples. The translation timing compares exact expansion of
all the translated rationals with the one-term formula. It excludes
primality testing.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_return_translate.py
~~~
