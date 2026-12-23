# Can cubic periods supply a scalar root?

## Protocol · 2026-12-16

The [fixed pivot calculation](cubic_moment.md) gives a
specific root problem. At every ordinary TF28 position
choose a primary Eisenstein pivot of split norm at most
163 and nonzero label. For each new split prime
\(\ell\), the globally adjusted numerator \(D\) has
label zero. Its ratio \(D/\bar D\) specifies a cyclic
cubic field of small conductor. Extract a root modulo
the unknown \(N\) of the cleared depressed cubic for
\(D\) without raising a general element to an exponent
of bit length near \(n\). The combined challenge
allowance is 1.75138 seconds, including failures and
verification, under the previous assumptions.

* Establish the precise connection with cubic Gaussian
  periods for a single split prime and a product of
  distinct split primes. Determine the conjugation,
  unit and sign corrections by an algebraic derivation.
  For a cubic Dirichlet character \(\chi\) on the
  conductor \(m\), test the eigenvectors of the three
  periods \(\sum_{\chi(a)=\omega^j}\zeta_m^a\).
  Express the depressed cubic root via the cubic
  Gauss sum and Jacobi sum using a bounded number of
  field operations. Check whether \(\chi(N)=1\)
  makes the resulting element a scalar in the full
  quotient or only in its components.
* On split conductors \(7,13,19,31\) and products
  of two distinct members, verify the character,
  Jacobi-sum and period identities by direct integer
  and polynomial arithmetic. Include both relative
  orientations. Use all rational primes \(5\le p<128\)
  coprime to the conductor. Check the predicted
  splitting and number of scalar roots by enumeration.
  Include composite controls formed from the same
  small primes with cancelling global labels. Compare
  the actions on the full cyclotomic quotient and
  on a single factor when one is known independently.
* Attempt to isolate a component by gcd, trace,
  idempotent, a small auxiliary character, or a
  shorter power. Charge the work of producing that
  component. Check whether an apparent shortcut has
  merely computed the rational Frobenius substitution.
  Bound the cost of a literal table for the 192-bit
  bank, and test a smaller bank only if it has an
  independent rejection analysis. Investigate
  whether the binary form of \(N\) changes the
  component extraction cost. No target powering,
  new held-out ranking blocks or GPU spending.

### Component tests before calculation

For each conductor use the first nontrivial cube root
of unity returned by the existing split-prime routine,
and at the second prime use both it and its inverse.
Compute the three periods as polynomials in the
cyclotomic quotient over the integers. Compare the
two Gauss-sum squares, their product and the cleared
cubic by exact reduction. Independently check the
rational period equation and its roots by enumeration
at every eligible control prime. Count a bad index
prime dividing the depressed cubic discriminant
separately. Test every pair of distinct eligible
primes with opposite nonzero labels. Check that the
formal substitution fixes the quotient element even
when there is no scalar root. Where the cubic splits,
use each enumerated simple root separately to isolate
a component by polynomial gcd and count its degree.
This last control gives the gcd a root for free.

For an attempted shortcut with no known root, test
whether a polynomial with few distinct powers of
the large prime root of unity can select a component.
Choose one reproducible 192-bit split prime
\(\ell=6q+1\) with \(q=h2^{100}+1\) prime, scanning
odd \(h\) upwards from the lower endpoint. Require
deterministic Proth and Pocklington certificates.
Enumerate all six roots of unity to check whether
\(N^6=1\bmod\ell\) is possible anywhere in the raw
multiplier interval. At a possible prime \(N\) with
large order, use the norm of a prime Fourier minor
and the order of \(N\) modulo \(\ell\) to bound
the number of frequencies needed for any unbalanced
gcd. Include coefficients from the small pivot
algebra. Check all square minors for orders 7 and
13 where affordable, using the complementary minor
identity or just sizes through three at 13. Include
a case where reduction modulo a small prime destroys
a nonzero minor. This special conductor is a stress
test. Any change to the challenge distribution would
need new error bounds.

### Additional sparse test before running the minor checks

There is a field-independent alternative to bounding
a determinant norm. Suppose a polynomial on the
\(\ell\)-cycle vanishes on a coset of a subgroup \(H\)
of index \(b\). Multiply its dilations with one
independent representative of each coset of \(H\).
The product vanishes at all primitive roots. Can a
single chosen monomial in the expansion survive by
avoiding collisions? Check the resulting threshold
at \(b=1,2,3,6\) for the certified prime, and check
small support sets including those where the original
coefficient sum vanishes. Compare it to the Fourier
minor threshold. Also test a rational expression
constant on each of the three cubic classes by
cross-multiplying with a kernel rotation. Keep costs
of expanding supports separate from circuit costs.

## Exact normalization and the missing scalar

Let the conductor \(m\) be a product of distinct split
primes. At each \(\ell\) use the primary generator
\(\pi=-1\bmod3\) of \((\ell,\omega-w)\) and the
character \(\chi_\ell(a)=\omega^j\) determined by
\(w^j=a^{(\ell-1)/3}\bmod\ell\). Extend by zero at
nonunits. Write \(\chi=\prod\chi_\ell\),
\(D=\prod\pi\), \(2D=x+y\sqrt{-3}\) and
\(\zeta=\zeta_m\). All the local characters are even.
In the pivot adjustment use the conjugate generator
for the inverse orientation. The required Jacobi sum is
\[
 J=\sum_{a\bmod m}\chi(a)\chi(1-a)=D.
\]
Indeed, at a single prime its reduction modulo \(\pi\)
is the field sum of \(a^e(1-a)^e\) for \(e=(\ell-1)/3\).
The degrees are positive and less than \(\ell-1\), so
it vanishes. The norm is \(\ell\) from the Gauss-sum
identities below. Modulo three, expand the character
powers in \(\omega-1\), whose square vanishes there.
The exponent sum over the \(\ell-2\) regular sites
is \(2(\ell-1)\), giving \(J=-1\bmod3\). This fixes
the associate. CRT multiplies Jacobi sums without an
additive-character correction.

Put \(\tau=\sum_a\chi(a)\zeta^a\). The Fourier transform
at a unit \(c\) equals \(\bar\chi(c)\tau\) and at a
nonunit it vanishes by summing over a missing prime
coordinate. Parseval gives \(\tau\bar\tau=m\).
Grouping the double sum by \(a+b\) gives
\(\tau^2=J\bar\tau\). The nonunit sums vanish by
the same local nontriviality of \(\chi_\ell^2\).
In particular \(\tau^3=mD\). With
\(U=\tau+\bar\tau=3\sum_{\chi(a)=1}\zeta^a-\mu(m)\)
and \(Y=(\tau^2+\bar\tau^2)/m\) the conversion is
\[
 U^3-3mU=mx,\quad Y=U^2/m-2,\quad U(Y-1)=x,\quad
 Y^3-3Y=(x^2-3y^2)/(2m).
\]
For the last equality, \(u=\tau^2/m\) has norm one
and \(u^3=D/\bar D\). Thus the desired scalar and
one period are rationally interconvertible at the
target, with no sign choice or square root. All target
primes exceed the possible nonzero \(3mxy\) in
absolute value for distinct short challenge and pivot
norms. The nonzero \(x,y\) follow from the distinct
prime ideal valuations of \(D\) and \(\bar D\).

In the cyclotomic algebra the substitution
\(\zeta\mapsto\zeta^N\) rotates the three periods
by the known label. For a prime with \(\chi(N)=1\)
they are fixed but have different scalar values
on the three classes of primitive roots. Each class
has \(\varphi(m)/3\) elements. Any aggregate trace
over the full algebra counts those classes equally.
Taking a gcd with \(Y-b\) isolates the desired class
if the scalar \(b\) is supplied first. At composites
with cancelling nontrivial labels the substitution
still fixes \(Y\), even though no local scalar exists
at either of the cancelling prime factors.

### Diagnostic controls

Run [python3 -B cubic_period.py](cubic_period.py).
The 16 characters gave the exact integer identities
and 436 prime reductions. There were 308 nonsplit,
114 regular split and 14 singular split cases. Each
singular case had a simple and a double root of the
depressed cubic. For every one of 356 simple roots,
the two gcds from \(Y\) and \(U\) agreed as monic
polynomials and had degree \(\varphi(m)/3\). All
1,449 opposite-label pairs fixed the formal expression
despite having no scalar root. The formal fixed-point
test has exactly 1× yield on the globally adjusted
population. These are exhaustive controls on specified
conductors, without a statistical extrapolation.

## Can sparse gcds distinguish the components?

Consider the fibre obtained by fixing the root of
unity for the small pivot, if present. Use \(Z\)
for the remaining primitive \(\ell\)-th root. Count
frequencies after collecting modulo \(Z^\ell-1\).
The prime-researcher agent independently supplied
the two following restrictions on selectors.

* If a nonzero integral polynomial value at \(\zeta_m\)
  vanishes on \(h\) primitive roots in characteristic
  \(p\nmid m\), its absolute norm is divisible by
  \(p^h\). Indeed its multiplication matrix has
  corank \(h\) after reduction and extension to the
  algebraic closure. The norm is at most the coefficient
  one-norm raised to \(\varphi(m)\). A numerator for
  one cubic idempotent therefore has coefficient
  one-norm at least \(p^{2/3}\), even with a denominator
  invertible at every component.
* An explicit indicator of one cubic class on a fibre
  needs at least \(2(\ell-1)/3\) frequencies for the
  target primes. Invert the length-\(\ell\) Fourier
  transform. The free value at 1 adds a common constant
  to each coefficient. At nonzero indices the other
  terms are the three prime-conductor periods, each
  occurring \((\ell-1)/3\) times, up to a common scale.
  They are distinct by the discriminant of the above
  \(U\) equation, \(81\ell^2 y^2\). At most one
  group can be cancelled.

For a ratio \(A(Z)/B(Z)\) defined at all primitive
roots and constant on each cubic class, let \(s\)
count the union of the two supports. Each cubic
residue \(c\) gives
\[
 A(Z)B(Z^c)-B(Z)A(Z^c)=0\bmod Z^\ell-1.
\]
It also vanishes at 1. If the two coefficient rows are
independent, fix a nonzero minor at indices \(i,j\).
Its exponent \(i+cj\) must collide with another ordered
pair. Each distinct pair rules out at most one \(c\).
Thus \(s^2-1\ge(\ell-1)/3\) for a nonconstant ratio.
This works even with arbitrary coefficients on a
fixed small-prime fibre.

### A single zero without a full selector

Suppose a polynomial with \(s>0\) nonzero frequencies
vanishes at all \(\zeta_\ell^a\) for \(a\) in a coset
of a subgroup \(H\) of index \(b\). Choose one dilation
\(c_i\) independently and uniformly from each coset.
The product \(\prod_i F(Z^{c_i})\) vanishes at all
primitive roots. If \(s^b\le |H|\), it has fewer than
\(\ell\) terms and hence is zero modulo \(Z^\ell-1\),
since a nonzero multiple of \(\Phi_\ell\) of degree
below \(\ell\) has all \(\ell\) coefficients nonzero.
But for any fixed term tuple, each other tuple can
collide with it with probability at most \(1/|H|\),
by fixing all but one differing coordinate. The union
bound gives a strictly positive probability of an
isolated term. This contradiction proves
\[
                         s^b>|H|.
\]
The proof includes the case \(F(1)=0\) and applies
to any characteristic different from \(\ell\). The
agent independently obtained the three-class version.

For one stress conductor take
\(h=412646679761793424966380291\),
\(q=h2^{100}+1\), \(\ell=6q+1\).
The Proth witness at \(q\) is 5, and Pocklington at
\(\ell\) uses the factor \(q>\sqrt\ell\) and witness
2. The six possible solutions of \(N^6=1\bmod\ell\)
give lifts \(k=(1+\xi)2^{-n}\bmod\ell\). One is
zero, the least positive exceeds \(2^{184}\), and
none are in the raw range. The second reviewer
independently reproduced the search and these lifts.

If \(p=N\) is prime, its order modulo \(\ell\)
is divisible by \(q\). For a small pivot norm \(r\)
let \(d=\operatorname{ord}_r(p)\), or 1 if absent.
Passing to \(p^d\) fixes the small coordinate and
retains order divisible by \(q>163\) at \(\ell\).
On each fibre any zero therefore gives the preceding
coset with \(H=\langle p^d\rangle\), \(b\mid6\).
Unless the specialization is identically zero, even
one primitive zero needs **at least 2,838,548,508
frequencies**. A gcd of smaller support can only
retain or discard entire fibres. Each retained fibre
has equal counts of all three classes. The conclusion
persists for Boolean combinations of those zero sets.

This also rules out a sum of up to 26 geometric
progressions of arbitrary lengths with scalar weights,
initial shifts and nonzero strides modulo \(\ell\).
Clearing the \(L\) invertible binomial denominators
leaves at most \(L2^L\) terms. Zero-stride terms can
instead be combined as single monomials. The explicit
indicator for this \(\ell\) would take over
\(2\cdot10^{57}\) entries, before even storing one
target-width coefficient per entry. The stress prime
is a member of the original proposal support. Its
order bound does not describe an arbitrary sampled
bank. The ratio and three-class bounds above apply
more generally. None is a bound on arbitrary circuit
complexity.

### Fourier-minor comparison and reproduction

Alternatively choose \(s\) rows in the zero coset
and take the prime Fourier minor on the support.
It is nonzero over the complex numbers by Chebotarev's
prime Fourier theorem. Reduction gives a singular
matrix at one prime over \(p\), whose residue degree
is at least \(q\). Thus the determinant norm is at
least \(p^q\), while Hadamard gives at most
\(s^{s(\ell-1)/2}\). This already excludes \(s\)
through 4,814,388 using \(\log_2 s<23\). The dilation
argument gives a stronger bound without a minor theorem.

Run [python3 -B cubic_period_sparse.py](cubic_period_sparse.py).
The exact determinant check covered 556 translation
orbit pairs through size three at 7 and 13. At 7
complementation covers all remaining sizes by
invertibility and the complementary minor formula.
The minor on rows \(1,2,4\) and columns \(0,1,3\)
vanishes at a root of \(T^3+T+1\) in characteristic
two. The script also verified 13,163 isolated-term
and 14,199 ordered-pair isolation controls on the
small conductors.

The final two runs used 0.77 CPU seconds and 0.89
summed wall seconds, peak RSS under 36 MiB on Apple
M4 with Python 3.14.6 and NumPy. A first check of gcd
degrees before comparing full monic factors used
another 0.72 CPU seconds. No target powering, held-out
labels or GPU time. A scalar still costs the previous
long power in the available implementation. The
conditional 1.75138-second allowance and unaccelerated
325,150 T4-year median are unchanged.
