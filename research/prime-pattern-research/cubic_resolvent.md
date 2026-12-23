# A cubic with a supplied square root of its discriminant

## Protocol · 2026-12-16

The prime-researcher agent proposed
\(X=2^{(n-1)/2},\ d=2k,\ N=dX^2-1\),
\(A=X+t\sqrt{-3},\ C=1+3dt^2\). With
\(\omega=(-1+\sqrt{-3})/2\), rotate \(A\) by
\(\omega^j\) to be primary up to sign. Try the
rational-denominator cubic Jacobi identity
\[
 (A/N)_3=\omega^{-j(N^2-1)/3}(\omega^j A/C)_3 .
\]
Check singular cases with a separate gcd, and implement
the right side without building \(X\) or \(N\). Test
the Eisenstein Euclidean algorithm independently on all
odd rational denominators \(5\le D<128\) prime to three
and all coefficients through 8 in either sign, against
literal local powering with multiplicities.

For odd \(n=7,9,11\) and \(k=1\bmod3,\ 1\le k\le64\),
deduplicate by number before applying TF64. For
\(0\le t\le32\) compare the compressed expression with
direct prime-factor arithmetic. Include all raw cases,
then report the screened subset. At each prime divisor
away from \(3tC\) count roots of
\[
 f(Y)=Y^3-3Y-h,\qquad h=2(1-3dt^2)/C .
\]
Try proving that a nontrivial local symbol is equivalent
to irreducibility, including at primes \(2\bmod3\).
Use a precomputed root-count table per small prime.
Test also the explicit prime Frobenius substitution
in the quotient algebra against independent powering.
Check which identities still hold at a composite,
and seek an independently computable comparison.

For the TF64 comparison use \(t=1\) as a single
preselected filter, and all 21 arguments \(1,\ldots,21\)
as diagnostics. Compare nontrivial global label, all
local labels nontrivial, uniform and TF997 through
Lucas V and U replay. The local version must pay for
factorization. Record all misses. This reused grid
cannot validate a predictor. At \(n=332192807\) take
only \(k=1,4,7,2^{28}\) as raw arithmetic controls,
without inferring primality. Verify that \(C\) through
\(t=1\) fits 31 bits and that the formula also handles
192-bit parameters. Separately test common factors of
\(C,N\) and the singular constant case.

For fixed \(n\) and unbounded \(k\), try to prove joint
independence of 21 nonconstant rational-denominator
symbols among primes in the progression, including
after fixing the trial residues. Choose private prime
divisors of \(X^2+3t_i^2\) above \(2^{28}\) by CRT,
eliminate repeated valuations, and bound the heights.
This asymptotic experiment has no automatic implication
for the bounded TF28 population.

### Additional controls before testing

In the algebra modulo \(f\), compare the global prediction
with \(Y^N\) on the full small grid and with \(Y^p\) at
every prime factor whenever \(tC\) is a unit. Verify the
root equation and order-three composition for all three
predicted substitutions on every good input, independent
of primality. Charge long powering as a diagnostic.
Use the height control \(t=2^{192}-1\) and the first
21 split primes above \(2^{28}\) as tags. The tests
exercise local types, signs and zero denominators.

### Comparing two algebras before measurement

For \(t=1,2\), \(C_t=1+6kt^2\) is 7 modulo 9
and the two \(C_t\)'s are coprime. Generalize to 21
values \(t=M i\) where \(i\) ranges over positive
integers through 31 prime to 3 and \(M\) is the
product of primes from 5 through 61. Prove that the
cyclic cubics are independent over \(\mathbb Q(\sqrt d)\)
for every ordinary TF28 multiplier using private
prime valuations, without factoring the \(C_t\)'s.
At a prime two irreducible cubics must be isomorphic.
Test whether a cheap cross-map or an individual root
can use coefficients in \(\mathbb Q(\sqrt d)\) of
bounded height, or a fraction of short sums of arbitrary
binary shifts. Look for a lift to a positive real radical
and determine its maximal totally real subfield. Check
the integer pairwise bounds on the 21 parameters, and
enumerate root and cross-map counts through \(p=43\)
at all distinct nonsingular depressed cubic parameters
in the supplied-root construction. Include split
algebras. Compare the predicted Frobenius action with
the actual one. A representation obstruction alone
does not bound unrestricted algorithms.

## Prime Frobenius from a small denominator

Put \(s=\sqrt{-3}=1+2\omega\). Throughout the TF28
progression \(X^2 d=N+1\), so the residue \(dX\)
is a square root of \(d\) and the inverse of \(X\).
The cubic \(f_t=Y^3-3Y-h_t\) in the protocol has
discriminant \(1296dt^2/C_t^2\). This is a different
cubic from \(Y^3-c\). Its discriminant root is supplied
by the family, and it admits a cheap prediction on
prime inputs.

**Reciprocity.** Work in \(\mathbb Z[\omega]\) with
the cubic residue symbol valued in \(\mu_3\). Since
\(dA\bar A=N+C\), a common factor can be detected by
\(\gcd(N,C)\) using only \(N\bmod C\). Otherwise make
\(A\) primary by a sign and \(\epsilon=\omega^j\).
Both rational denominators are already primary up to
sign. Cubic reciprocity twice gives
\[
 (\epsilon A/N)_3=(N/\epsilon A)_3
 =(-C/\epsilon A)_3=(\epsilon A/C)_3 .
\]
Minus one is a cube. The supplementary law at \(\omega\)
gives \((\omega/N)_3=\omega^{(N^2-1)/3}\), including
composite denominators by multiplicativity. Compute
\(X\bmod 3C\) and \(N\bmod9\), then use the formula in
the protocol. At \(t=1\), \(C\le1+6\cdot2^{28}\)
fits 31 bits. Computing \(X\bmod 3C\) uses a slightly
larger register. At \(0\le t<2^{192}\), \(C<2^{415}\).

The [implementation](cubic_resolvent.py) represents
\(a+b\omega\) by \((a,b)\) with norm \(a^2-ab+b^2\).
Rounding both coordinates of a quotient makes the
remainder norm at most three quarters of the previous
divisor norm. Strip \(1-\omega\) before rotating.
The classical supplementary law at a primary
denominator \(3m-1+3l\omega\) contributes exponent
\(2m\bmod3\) for each stripped factor. The control
uses only finite-field powering and trial factorization
to check the resulting symbol.

**Local interpretation.** At a prime \(p\mid N\)
away from \(3tC\), write
\(z=A/\bar A\) and label the local symbol by
\(\omega^j\). At a split prime evaluate \(\omega\)
at one of its roots. The other root gives the opposite
character orientation and conjugates \(A\), so the
product is \(z^{(p-1)/3}\). At an inert prime use
\(\mathbb F_{p^2}\), where \(A^p=\bar A\) and the
symbol is \(z^{-(p+1)/3}\).

Choose \(u^3=z\). The three values
\(Y_i=\omega^i u+\omega^{-i}u^{-1}\) are distinct
roots of \(f_t\) since \(z+z^{-1}=h_t\). In the
split case \(u^p=\omega^j u\), and in the inert
case \(u^p=\omega^{-j}u^{-1}\). In both cases
\(Y_i^p=Y_{i+j}\). Therefore the polynomial has three
roots when \(j=0\) and is irreducible when \(j\ne0\).
The identity
\((Y_0^2-1)(u-u^{-1})=z-z^{-1}\) yields the
substitutions
\[
 \sigma_0(Y)=Y,\qquad
 \sigma_{\pm1}(Y)=-Y/2\mp
   \frac{6tX}{(X^2+3t^2)(Y^2-1)} .
\]
In the algebra,
\((Y^2-1)^{-1}=(2Y^2-h_tY-4)/(4-h_t^2)\).
These formulas predict \(Y^N\) on primes at short cost
given the sparse input and working modulo \(N\).

On any good composite with \(tC\) a unit, each of
the three maps is an automorphism of order dividing
three. The same root permutation argument holds after
adjoining the roots and inverting the discriminant,
or by substitution and cancellation of denominators.
In particular the identities hold independently of
the global label. That label is the sum of local labels
with multiplicity. Checking \(Y^N=\sigma_j(Y)\)
by direct powering still requires a long computation.

## Can two independently labeled algebras be compared cheaply?

For \(t=1,2\) the integers \(C_1,C_2\) equal 7
modulo 9, hence are noncubes, and a common divisor
divides \(C_2-4C_1=-3\), so they are coprime. More
generally, set \(M=19548063559901161830545\), the
product of primes from 5 to 61, and
\[
 \mathcal T=\{M i:1\le i\le31,\ 3\nmid i\}.
\]
All 21 values are below \(2^{80}\), with \(C_t<2^{189}\)
and \(C_t=7\bmod9\) for every TF28 multiplier.
A common prime of two such \(C\)'s would divide
\(i^2-j^2\), whose prime factors divide \(6M\), and
each \(C_t\) is coprime to \(6M\). This gives pairwise
coprimality and a private valuation nonzero modulo
three at every parameter. These are universal integer
identities, independent of the trial sieve.

Set \(F=\mathbb Q(\sqrt d)\), a real quadratic field
since \(N+1\) is not a proper power. Over
\(E=F(\omega)\) write
\[
 z_t=\frac{1+t\sqrt{-3d}}{1-t\sqrt{-3d}} .
\]
At a prime \(\ell\) private to \(C_t\) with
\(3\nmid v_\ell(C_t)\), \(\ell\nmid6d\), so it is
unramified in \(E\). The numerator and denominator
have product \(C_t\) and cannot both vanish at a prime
above \(\ell\), because they sum to two. Thus the
valuation of \(z_t\) is \(\pm v_\ell(C_t)\) and all
other \(z\)'s have valuation zero there. The classes
are independent in \(E^*/E^{*3}\). Each adjoining
of a cube root gives the splitting field of \(f_t\)
over \(E\) by the three-root formula, recovering \(u\)
from \(Y\) and \(z-z^{-1}\). The \(f_t\) over \(F\)
have square discriminant and are irreducible. Their
splitting fields are independent cyclic cubic fields,
also jointly, since their degrees already multiply over
\(E\). Each is totally real, as \(|h_t|<2\) at both
embeddings. This gives a characteristic-zero obstruction
for both the pair and the separate 21-element set.

**Height bound on an actual candidate.** At a prime,
any two irreducible cubics give isomorphic finite
fields. To exhibit a map from the \(t\) algebra to
the \(s\) algebra, the image of \(Y_t\) must be a root
of \(f_t\) in the second algebra. Suppose it has the
form \(P/L=(A+B Y_s+D Y_s^2)/L\) with
\(A,B,D,L\in\mathbb Z[\sqrt d]\), specialized by
\(\sqrt d\mapsto dX\bmod N\). Give each coefficient
and the common denominator absolute value at most
\(2^H\) under both real embeddings. For a map require
\(L\) a unit. The cleared equations would even force
a contradiction for \(L\ne0\bmod N\).

The coefficient mass of \(P^3-3PL^2-h_tL^3\) is
at most \(38\cdot 2^{3H}\). Reduction by \(f_s\)
costs at most a factor 25 in absolute mass, since
\(Y_s^6=(3Y_s+h_s)^2\), and denominators divide
\(C_s^2\). Clearing \(C_t C_s^2\) yields integral
coefficients below \(2^{3H+10} C_t C_s^2\) under both
embeddings. For \(|t|,|s|<2^{192}\) and
**\(H=55365000\)** this is less than \(\sqrt N\).
Every coefficient vanishing modulo \(N\) has rational
integer norm divisible by \(N\), hence is zero. The
map would lift to a root in the other cubic field,
contrary to independence. This bound applies to
pairs meeting that independence condition, in particular
each pair in either construction, when \(C_t C_s\)
is invertible. Taking \(B=D=0\) rules out an individual
root with the same representation. A missing inverse
at the target exposes a proper factor by the small gcd.

**Arbitrary high shifts.** Allow \(A,B,D,L\) instead
to be integer sums on a union of ten arbitrary binary
shifts below \(n\), each coefficient of magnitude at
most \(2^{128}\). The three cleared equations are
homogeneous cubics. For \(v\) shared positions their
coefficient mass before folding is at most
\(25\cdot38 v^3 2^{384} C_t C_s^2\).
The [simultaneous lift](cubic_orientation.md) forces
an exact root in the second algebra over
\(K=\mathbb Q((N+1)^{1/r})\). Double the slopes if
needed so \(r\) is even and \(F\subset K\). The
[integer bounds](cubic_sparse.py) give forced-zero
thresholds 109,437,480 for the pair and 201,947,580
for the 21-element construction, both below \(n\).

Every totally real subfield of \(K\) lies in \(F\).
Indeed write \(\alpha=(N+1)^{1/r}\). If
\(\sum_{j<r} a_j\alpha^j\), \(a_j\in\mathbb Q\),
has all conjugates real, then the Fourier transform
of \(a_j\alpha^j\) is real as the conjugates use every
\(r\)-th root of unity. Fourier inversion forces
\(a_j\alpha^j=a_{r-j}\alpha^{r-j}\) for \(0<j<r\).
Independence of the powers leaves only \(j=0,r/2\).
The joint totally real splitting field therefore
intersects \(K\) in \(F\), and is Galois over \(F\).
It stays of full degree over \(K\), contradicting
the proposed lifted root. These bounds rule out the
specified explicit maps. They do not measure the cost
of deciding whether a map exists.

## A second independence statement for the global symbols

For fixed \(n\), the parameters \(t_i\) can also be
chosen to make the **global** rational-denominator
characters independent on unbounded progressions even
after fixing the dyadic and trial-prime residues.
Here \(A_i=X+t_i\sqrt{-3}\) is fixed and its norm
\(D_i=X^2+3t_i^2\) is independent of \(k\).
For the first 21 split primes \(q_i>2^{28}\), take a
root of \(-3\) modulo \(q_i\), divide \(X\) by the
root modulo \(q_i\), and add \(q_i\) to that solution
if necessary to avoid divisibility by \(q_i^2\).
Direct modular checks verify \(q_i\parallel D_i\)
and \(q_i\nmid D_j\) for \(j\ne i\). The largest
parameter here has 28 bits.

By reciprocity each label, restricted to rational
arguments, is a Dirichlet character on units with
modulus dividing a product of 9 and the norm. At the
private split prime exactly one prime ideal occurs
to the first power. Its residue field is the rational
prime field, so this component of the character is
surjective. Varying the rational argument by CRT at
the private primes makes the labels jointly uniform
on the reduced classes, even when trial and dyadic
residues are fixed compatibly. The prime number theorem
in fixed progressions transfers this to the limiting
prime frequencies. This statement uses a different
bank from the 21 independent cubic algebras. It has
no uniform error estimate on the short TF28 interval.

## Checks and timing

~~~sh
/usr/bin/time -l nice -n 15 python3 -B cubic_resolvent.py
/usr/bin/time -l nice -n 15 python3 -B cubic_resolvent_check.py
/usr/bin/time -l nice -n 15 python3 -B cubic_sparse.py
~~~

The Euclidean procedure matched all 12,138 independent
symbol evaluations, including 806 nonunits. At the
actual exponent, the four raw controls together took
0.026 ms for \(t=1\) and 2.707 ms at the 192-bit
parameter. The largest raw multiplier already has a
factor 79 at \(t=1\) and 7 at \(t=2\), both below the
existing sieve. These are arithmetic checks with no
claim of a new screened exclusion.

[Direct checks](cubic_resolvent_check.py) on 54 distinct
small numbers gave 1,782 agreement cases for compression,
825 after TF64, 54 constant cases and 115 singular gcds.
The 590,484 directly enumerated root sites supported
1,535 split and 1,396 inert local checks including 139
repeated-factor checks. Every one of 4,503 substitutions
passed the defining equation and order-three check.
The predicted \(Y^N\) matched all 607 good prime cases
and zero of 894 good composite cases. Direct powering
was charged separately. At primes through 43, enumerating
131,718 trace-zero images covered all possible isomorphisms,
since the image \(a+bY+cY^2\) must satisfy \(3a+6c=0\).
There were 3,624 isomorphisms over 1,788 ordered pairs,
with counts three for two fields, six for two split
algebras and zero for different types.

| Reused TF64 rule | Tests | Primes | Recall | Lift | ms through V and U |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uniform | 25 | 19 | 100% | 1 | 0.122 |
| TF997 | 19 | 19 | 100% | 1.316 | 0.210 |
| Global nonzero at one | 22 | 16 | 84.21% | 0.957 | 0.196 |
| Local nonzero at one with factors | 19 | 16 | 84.21% | 1.108 | 0.171 |

Both symbol rules missed 20,479, 51,199 and 94,207.
Across the 21 diagnostic parameters, the two bits
agreed at all 399 prime arguments and disagreed on
89 of 126 composite arguments. A short Frobenius
prediction alone gave no enrichment on the chosen grid.
The two resolvent scripts used 0.39 CPU seconds and
0.44 summed wall seconds with peak RSS below 23 MiB
per process, Python 3.14.6 on Apple M4. The sparse
script is already charged to the orientation study.
