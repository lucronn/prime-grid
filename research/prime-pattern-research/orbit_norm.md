# Can independent dilations cancel enough of a norm?

## Protocol · 2026-12-16

The [cluster bound](tower_norm.md) uses the same odd dilation
for a numerator and denominator. Test products and quotients
whose factors have unrelated dilations. At conductor \(D=2^s\),
\(4096\le s\le166096404\), use \(R=2^{\lfloor s/32\rfloor}\)
as a budget on the combined number of roots, their degrees
over the rationals and their absolute log heights. Include a
common coefficient field of degree at most \(R\) lower in the
same cyclotomic tower. Permit repeated factors, signs and
arbitrary further unit factors. Seek a rigorous obstruction
to any integral construction of absolute norm \(N\) or
\(N^2\) for the [plus interval](digit_sieve.md). Price
denominators at the primes where cancellation could occur.

* Expand the nonzero nontorsion roots of the factors into
  \(\alpha_i\zeta^{-u_i}\), with each \(u_i\) odd. Compare
  actual common ideal divisors at odd primes to a formal
  calculation on roots of unity. For independent roots try
  eliminating the phases with a short simultaneous integer
  relation. For dependent roots use the entire class modulo
  torsion. Verify both the local prime-power multiplicities
  and the global height normalization.
* Test whether a signed combination of the formal divisors
  must either cancel identically or have a minimum squared
  norm by Fourier uncertainty. Require an error small enough
  for all the terms together before drawing conclusions.
  Try to falsify replacement of a whole class by a list
  of pairwise compatible terms.
* Check every pair of rotations \(u=1,3,\ldots,15\) at
  \(D=32,64\) with rational bases \(2,3,3/2\) raised to
  exponents \(1,2,3,5,6,9,15\). Evaluate the common ideal
  index by eliminating the linear root, then independently
  check it by substitution in the other linear relation.
  Test the overlap bound at independent bases and the
  formal value at equal bases. Exhaust all signed triples
  of cosets in the twelfth roots of unity, with repetitions.
  Compare direct signed functions, the pair Gram calculation,
  the uncertainty bound and the exact polynomial identities
  on zero profiles.

These are exact arithmetic tests with no fitting, threshold
selection by observed labels or use of the reserved populations.
Use the same target comparator and cost model as in the first
norm experiment. Any identity failure requires a revision.

## Statement

Let \(K=\mathbb Q(\zeta_D)\) have degree \(d=D/2\).
Let \(E\subseteq K\) be a lower field in the dyadic tower
with \([E:\mathbb Q]\le R\). Consider
\[
 A=U\prod_j F_j(\zeta_D^{u_j})^{\epsilon_j},
 \qquad \epsilon_j\in\{-1,1\},\quad u_j\text{ odd},
\]
where \(U\) is any algebraic integer unit of \(K\). Take
nonzero \(F_j\in E[X]\) of total degree at most \(R\),
counting repetitions. Require each root to have degree at
most \(R\) over the rationals and absolute logarithmic
height at most \(R\). Constants in \(E^\times\) are free.
This includes integer polynomials of total degree \(R\)
with coefficient magnitudes at most \(2^R\), since the log
Mahler measure is at most the log of the coefficient sum
of magnitudes. Each factor has its own choice of rotation
and may depend on the candidate.

Suppose \(|\operatorname{Norm}_K A|\) is \(N\) or \(N^2\).
The log norm of the denominator ideal, restricted to odd
rational primes \(q\) of \(\operatorname{ord}_D(q)\le R\),
is at least
\[
 d/R^8 .
\]
At the target \(s=m\), the bound is \(2^{124572307}\).
Each such prime is at least \(2^{160905891}-1\) by the
[order bound](tower_norm.md). Thus no integral product or
quotient of the stated kind works, including an integral
real output with real norm \(\pm N\). At \(s=m\) the
root budget \(R\) is \(2^{5190512}\).

## Normalized prime ideal weights

Work in a number field containing the numbers in a given
calculation. For a function \(f\) of the odd prime ideals
write
\[
 \langle f\rangle=\frac1{[L:\mathbb Q]}
 \sum_{\mathfrak P\nmid2} f(\mathfrak P)\log\mathcal N\mathfrak P.
\]
Use integral valuations \(v_\mathfrak P\), and put
\(w(z)=\max(v_\mathfrak P(1-z),0)\).
Weights of valuations and their pairwise minima are
unchanged on extending \(L\), since valuations multiply
by ramification indices and the log norms multiply by
residue degrees.

Assume the claimed log denominator bound fails, and call
the restricted log norm \(B<d/R^8\). Let
\(L_A=\log|\operatorname{Norm}_K A|<4m\log2\).
Expand the roots of the polynomials with repetitions.
For a nonzero nontorsion root \(\alpha_i\) put
\(z_i=\alpha_i\zeta^{-u_i}\), retaining the sign of the
factor. Write \(w_i=w(z_i)\). At an odd prime ideal,
the valuation of a polynomial evaluation, minus its
coefficient content valuation, equals the sum of the
\(w_i\)'s for that factor. Indeed the negative valuations
of \(1-z_i\) are those of \(\alpha_i\), and local Gauss
multiplicativity cancels them against the leading coefficient.
Zero roots contribute nothing. A torsion root of degree
\(\le R\) has two-primary order below \(D\), so it cannot
reduce to a primitive \(D\)-th root at an odd prime.

Any positive \(w_i\) over \(q\) forces
\(\operatorname{ord}_D(q)\le\deg\alpha_i\). Reduce in
\(\mathbb Q(\alpha_i,\zeta)\). The primitive root
\(\zeta^{u_i}\) then belongs to the residue field of
\(\mathbb Q(\alpha_i)\). In particular \(q\ge D/(2R)-1\).

To handle contents, let \(n=[K:E]\ge d/R\). At a prime
\(\mathfrak p\) of \(E\) above an odd \(q\), the primitive
values can have positive valuation on primes of total
relative residue degree at most \(R\). For each polynomial
this follows by counting roots of its nonzero local primitive
reduction, since the odd dilation permutes distinct roots
of the relative cyclotomic polynomial. Equivalently use
the [local quotient dimension](tower_norm.md). Elsewhere
over \(\mathfrak p\) the valuation of \(A\) is exactly the
signed sum of the content valuations.

For \(\operatorname{ord}_D(q)>R\) there are no primitive
contributions at all. The rational norm exponent is a
multiple of \(n>4m\), hence zero. The restricted numerator
therefore has log norm \(B+L_A\), since the target is odd.
On restricted primes a nonzero content sum would force
\(B+L_A\ge(n-R)\log2\), impossible. Consequently
\[
 \left\langle\left|\sum_i\epsilon_i w_i\right|\right\rangle
 = (L_A+2B)/d < 3R^{-8}.
 \tag{1}
\]
We will show that a nonzero signed divisor cannot be this
small.

## A single rotated root

Whenever \(\gamma\ne0\) is nontorsion, of degree at most
\(R^2\) and height \(h(\gamma)\le R\), and \(v\) is odd,
\[
 \big|\langle w(\gamma\zeta^v)\rangle-h(\gamma)\big|
 <R^{-22}.
 \tag{2}
\]
By the product formula the normalized log numerator over
all finite primes is \(h(\gamma)\) plus the archimedean
mean of
\(\log(|1-\gamma\zeta^v|/\max(1,|\gamma|))\) over the
embeddings. This uses the equality of the finite negative
parts for \(1-\gamma\zeta^v\) and \(\gamma\).
Removing the prime two costs at most \(\log2/d\). Indeed
with the local valuation of two normalized to one, the
valuation of \(1-\zeta^v\) is \(1/d\), while the valuation
of \(1-\gamma\) has denominator at most \(R^2<d\). Their
different valuations give the minimum on subtraction.

Fix the image of \(\gamma\). The remaining images of
\(\zeta\) form a coset for a subgroup of index at most
\(R^2\) in \((\mathbb Z/D)^\times\), by intersecting the
two fields. This subgroup contains all \(R^2\)-th powers,
which are precisely the residues \(1\bmod 4R^2\) by the
structure of the dyadic units. Group the images into
cycles of length \(J=D/(4R^2)\). For one such cycle the
sum of the scaled logs is \(\log|1-w|\) with
\(w=\gamma_*^J\eta\), where \(\gamma_*\) is the image
or its inverse of modulus at most one and \(\eta\) has
order \(4R^2\). Thus \(w^{2R^2}=-\gamma_*^d\) and
\[
 \frac{|1+\gamma_*^d|}{2R^2}\le |1-w|\le2.
\]
Apply the [two-number logarithm bound](tower_norm.md)
to \(\gamma_*,-1\) with exponents \(d,1\).
Here the field degree is at most \(R^2\) and modified
heights may be \(R^3+4,4\). Including \(\log(2R^2)\),
the loss per cycle is below \(2^{94}R^7\), since
\(1+2\log R<2^{23}\) and \(1+\log D<2^{27}\).
Divide by \(J\ge R^{30}/4\) and include the dyadic
correction. This proves (2) for \(R\ge2^{128}\).

## Two roots in different classes

Group the \(z_i\)'s by multiplicative dependence modulo
roots of unity. These are the one-dimensional rational
directions in the multiplicative group modulo torsion.
For two indices in distinct classes,
\[
 \langle\min(w_i,w_j)\rangle<R^{-12}.
 \tag{3}
\]
Pigeonhole the residues \(a u_i+b u_j\bmod D\) on
\(0\le a,b\le\lfloor\sqrt D\rfloor\). Differences give
nonzero signed \(a,b\) of magnitudes at most \(\sqrt D\)
with residue zero. Neither coordinate alone can vanish.
Now \(\delta=\alpha_i^a\alpha_j^b=z_i^a z_j^b\ne1\).
At a simultaneous positive valuation both are local units,
so \(v(1-\delta)\) dominates the minimum.

For the saving in this argument work over
\(F=\mathbb Q(\alpha_i,\alpha_j)\), \(L=F(\zeta)\).
At any given odd prime of \(L\), at most one element of
\(\operatorname{Gal}(L/F)\) can give a positive valuation
on the translated first factor. The images of the primitive
root under odd dilation are distinct modulo that prime.
The sum of the translated minima is therefore at most
\(w(\delta)\). By invariance, the height inequality for
\(1-\delta\), and \([L:F]\ge d/R^2\),
\[
 \langle\min(w_i,w_j)\rangle
 \le\frac{R^2}{d}(2R\sqrt D+\log2)<R^{-12}.
\]
This bound allows actual independent intersections.

## A whole dependence class

Within a class, invert individual \(z_i\) as needed.
This preserves the numerator weights and the allowed
degree and height. The subgroup generated modulo torsion
is finitely generated of rank one and torsion-free. Write
\(z_i=\eta_i z^{n_i}\) with \(n_i>0\), \(\eta_i\) roots
of unity, using one representative generator \(z\).
Now use the finite sets
\[
 S_i=\{x:\eta_i x^{n_i}=1\}.
\]
The relation of having a common point is not transitive.
For example \(\{1\}\) and \(\{\exp(2\pi i/3)\}\) both
meet the cube roots but are disjoint from each other.

For \(g=\gcd(n_i,n_j),\ a=n_i/g,\ b=n_j/g\),
the intersection has size \(g\) if \(z_i^b=z_j^a\),
and zero otherwise. In the disjoint case the ratio
\(z_i^b/z_j^a\) is a nontrivial root of unity. Its order
is prime to every possible odd support prime \(q\).
After removing a power of \(\zeta\) the torsion lies in
a field of degree at most \(R^2<q-1\). Thus it cannot
reduce to one at such a prime and the actual overlap
is zero.

In the other case take \(l a+k b=1\) and
\(y=z_i^l z_j^k\), so that \(z_i=y^a,\ z_j=y^b\).
Then \(y=\gamma\zeta^v\) with \(\deg\gamma\le R^2\).
The exponents \(a,b\) must both be odd. Opposite parity
in the equality \(z_i^b=z_j^a\) would put a primitive
\(D\)-th root in a field of degree at most \(R^2\).
The Bézout identity then makes \(v\) odd. The
[height lower bound](tower_norm.md) gives
\[
 R^{-3}<h(\gamma)=h(y)=g h(z)\le R.
\]
In particular \(a,b<R^4<q\) on the odd support.
At a common prime \(y\) reduces to one and both valuations
are exactly \(v_{\mathfrak P}(1-y)\), by the geometric
sum at powers prime to \(q\). Conversely every positive
valuation of \(1-y\) is common. With (2) this gives,
including the diagonal,
\[
 \left|\langle\min(w_i,w_j)\rangle-
             h(z)|S_i\cap S_j|\right|< R^{-22}.
 \tag{4}
\]
All simultaneous positive weights within a class are equal
at a given odd prime.

### Preventing near-total cancellation

For one class put \(f=\sum_i\epsilon_i1_{S_i}\) on a
finite cyclic group of roots of unity containing every
\(S_i\), of order \(L\). If \(f=0\), the rational function
\(\prod_i(1-\eta_i X^{n_i})^{\epsilon_i}\) is identically
one, by its divisor and constant term. At every prime with
some positive valuation, \(z\) is a local unit, so the
signed sum of the numerator valuations is exactly zero.
If this happens on every class then (1) has left side zero,
contradicting \(L_A>0\).

Otherwise choose a class with \(f\ne0\). Its Fourier
support is at most \(\sum_i L/n_i\), since each \(S_i\)
is a coset of a subgroup of size \(n_i\). The product of
the two support sizes is at least \(L\), by Parseval and
Cauchy–Schwarz. Using integral values of \(f\) gives
\[
 h(z)\sum_x f(x)^2
 \ge\left(\sum_i1/h(z_i)\right)^{-1} \ge R^{-4}.
 \tag{5}
\]
In particular a generator of extremely small height does
not weaken the estimate.

For this class \(C\), put \(s_C=\sum_{i\in C}\epsilon_i w_i\).
The signed sum of the local pair minima is at most \(R|s_C|\):
if the nonzero weights equal \(w\) and their signed count
is \(k\), it is \(k^2w\le R|k|w\). Expanding the square
in (5), the absolute cost of replacing all formal pair
terms by actual minima via (4) is at most \(R^{-20}\).
At a prime the triangle inequality loses at most twice
the sum of pair minima across different classes when
replacing \(\sum_C |s_C|\) by \(|\sum_C s_C|\). Indeed
the loss is twice the smaller of the total positive and
total negative masses, and the minimum is subadditive in
either variable. By (1) and (3),
\[
 R^{-4}\le R\langle |s_C|\rangle+R^{-20}
 <3R^{-7}+R^{-9}+R^{-20}.
\]
This is impossible, proving the denominator obstruction.

## Finite checks and scope

Run [python3 -B orbit_norm.py](orbit_norm.py). For coprime
\(a,b\) the quotient by \(b\zeta^u-a\), away from two,
is cyclic as an additive group, of order the odd part of
\(a^d+b^d\). Indeed \(b\) is invertible there and
\(\zeta=(a/b)^{u^{-1}\bmod D}\). For two such quotients,
the common index is the gcd of both orders and the
difference of these roots. Substituting the first root
into the second defining relation gave the same index
in all 28,392 comparisons. Among 9,576 dependent pairs,
606 had nontrivial overlap. All 18,816 independent pairs
met the bound on common divisibility by the short relation,
including 65 actual hits. In the cyclic controls all
32,480 signed triples passed, with 24 zero profiles checked
by independent polynomial evaluation at 37 field elements.
Apple M4, 0.33 CPU seconds and under 18.4 MiB peak RSS.
Independent reviews checked the height normalization, common
prime weighting, the nontransitivity issue and class energy.

This excludes the stated integral norm generators at all
target inputs. It leaves sums combining unrelated exponents
inside one factor, and common ideal divisors taken directly.
There is no compute gain to apply to the TF26 estimate of
355,449 T4-years including one independent replay. The
large ideal norm required on fractions can have a short
description, so its bit length alone is not a runtime bound.
