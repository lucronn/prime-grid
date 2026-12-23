# Comparing a partial Euler power to roots of unity

## Protocol · December 20, 2026

On the [direct line](prime_norm_window_queueprice.md) let
\(L=2^r,\ r=166096404,\ u=3\bmod6,\ 3\le u<2^{2078}\),
\(T=2^{r/4},\ N=T^8+uT^4+1\). Stop the ordinary Euler
power at \(y=b^{(N-1)/(2A)},\ A=2^s,\ 1\le s<r\).
At a prime, \(b=3,6\) both require \(y^A=-1\).
Try comparing to a known root or a polynomial factor of
this equation. A positive comparison must imply the
[full proof](prime_norm_window_wheel_vieta.md) and every
prime must have a supported branch if a miss is to reject it.

1. Establish the exact intersection of the
   [quarter-shift field](prime_norm_window_wheel_quarterroot.md)
   with the dyadic cyclotomic tower. Check the two
   possible factorization patterns with the independent
   prime-researcher review. Bound the number of product
   gates for an equality in the input \(y\), permitting
   free field-linear combinations and divisions.
2. Lift the equality obstruction to actual moduli using
   the resultant against \(Y^A+1\), with coefficients
   in \(T\) of degree at most seven and integer height
   at most \(2^h\). Use centered shifts. Quantify the
   range for \(1\le s\le15\). Compare the product norm
   to a second computation by an integer determinant
   on \(A=2,4,8,16\). Include vanishing resultants and
   an escape when the height limit fails.
3. For \(r=8,12,16,\ u=3,9,\ldots,225\) compare every
   depth through \(s=r-1\) to direct trial division
   and complete modular powers, including both signs
   when a formal square root of minus one is available.
   Record the loss from keeping a single sign and the
   exceptional-multiplier supply on the full transposed
   panel. Charge both comparison and selection, trial
   supply, proof and independent replay. Keep all
   production powers and held-out ranking labels untouched.
4. One low-priority M4 thread. A single saved square
   per proof is the trivial reference. Continue this
   route only for a larger validated net saving.
   Otherwise test cheaper *necessary* Jacobi constraints
   at a partial endpoint, which could reject composites
   before completing a full proof.

### Sign follow-up

All eight prime comparisons in the first control used the
negative sign. For \(u=v^2+2,\ a=L+1,\ c=v2^{r/2}\),
test the quartic reciprocity prediction
\(3^{(N-1)/4}=6^{(N-1)/4}=-\sigma a/c\) at primes with
\(\sigma\in\{1,-1\}\) congruent to \(v\bmod3\).
Use the full positive range \(1\le v\le255\), odd and
coprime to three, at \(r=8,12,16,20\), retaining \(u<L\).
Use independent direct trial division. Require a real
prime case of each sign and test the loss from skipping
the sign calculation. This is a theorem check after a
small observation. It is ineligible as a ranking holdout.

## Result

Only \(u=v^2+2\) admits a formal saving, of one square.
The correct sign is computable from \(v\bmod3\). At most
one such multiplier occurs among all \(2^{27}\) raw slots
of a transposed panel. Even that happens on less than a
\(2^{-1010}\) fraction of uniform origins. No additional
calendar saving is established.

### Minimal comparison degree

Let \(B=\mathbb Q(\theta)\), \(\theta^4=\lambda\), with
\(\lambda^2+u\lambda+1=0\) as in the
[quarter-shift argument](prime_norm_window_wheel_quarterroot.md).
Write \(K=\mathbb Q(\lambda)\) and \(w=\theta^2\).
The argument excluding new rational square roots in
\(B/K(w)\) also works for negative rational radicands:
if \(cw\) is square in \(K(w)\), its norm forces
\(-\lambda=\eta^2\) with \(\eta\) of norm \(-1\).
Then \(K(w)=K(i)\) and dividing by \(2i=(1+i)^2\)
would make \(\pm c\eta/2\) square, impossible by
opposite real signs. Thus every quadratic subfield lies
in the biquadratic field \(K(w)\). Its three square
classes, from \(w\pm w^{-1}\) and their product, are
\(2-u,-2-u,u^2-4\).

All are odd, so neither \(2\) nor \(-2\) occurs.
The class \(-1\) occurs precisely when \(u-2\) is square,
since \(u+2=2\bmod3\). The only quadratic subfields in
the dyadic cyclotomic tower have classes \(-1,2,-2\).
An abelian 2-extension of degree at least four with
only one quadratic subfield would be cyclic. Its element
of order two would fix that quadratic subfield, which is
impossible for complex conjugation on \(\mathbb Q(i)\).
The intersection is therefore \(\mathbb Q\), or exactly
\(\mathbb Q(i)\) in the exceptional case.

It follows that \(Y^A+1\) is irreducible over \(B\) in
the ordinary case. In the exceptional case its two
irreducible factors are \(Y^{A/2}\pm i\). Every polynomial
equality hitting even one formal primitive endpoint needs
degree at least \(A\) or \(A/2\). Starting with \(Y\) and
constants, maintain a common denominator for all live
values. Field-linear operations preserve the maximum
degree. A product can square the denominator and a
division can multiply it by the divisor numerator,
in either case at most doubling the maximum degree.
Thus an informative equality requires at least \(s\)
or \(s-1\) product or division gates. This covers a
branch evaluating such an equality with defined divisions.
It does not constrain arbitrary predicates on residue
digits or other information about \(N\).

### Actual congruences

Take a nonzero cleared comparison
\(P(Z,Y)=\sum_{j=0}^{d}p_j(Z)Y^j\), \(d<A\), with
integer \(p_j\) of degree at most seven and coefficient
magnitudes at most \(2^h\). Consider
\[
 R(Z)=\operatorname{Res}_Y(Y^A+1,P)
     =\prod_{\omega^A=-1} P(Z,\omega).
\]
If the two polynomials share a value \(y\bmod N\) at
\(Z=T\), then \(N\mid R(T)\), even over a composite
modulus by the resultant identity. The product has
degree at most \(7A\) and coefficient sum in absolute
value at most \((8A\,2^h)^A\) by the triangle inequality
at each unit complex root. Using the centered shift
\(Z^{-4D}\) for \(D=\lfloor7A/8\rfloor\) and the
[previous reduction](prime_norm_window_wheel_quarterroot.md),
the lift works whenever
\[
            A(s+3+h)+2078D<41524101 .
\]
Then \(R(\theta)=0\). Since the coefficients of \(P\)
have degree below eight, the specialization is nonzero
as a polynomial, so the preceding minimal degrees apply
to a physical modular hit. The cap concerns the actual
cleared expression. Large coefficients, unrestricted
circuit intermediates and higher depths need separate
arguments.

| \(s\) | \(A\) | Maximum \(h\) by this bound |
|---:|---:|---:|
| 1 | 2 | 20,761,007 |
| 2 | 4 | 10,379,461 |
| 3 | 8 | 5,188,688 |
| 4 | 16 | 2,593,431 |
| 5 | 32 | 1,295,801 |
| 6 | 64 | 646,986 |
| 7 | 128 | 322,578 |
| 8 | 256 | 160,374 |
| 9 | 512 | 79,271 |
| 10 | 1,024 | 38,719 |
| 11 | 2,048 | 18,443 |
| 12 | 4,096 | 8,304 |
| 13 | 8,192 | 3,234 |
| 14 | 16,384 | 699 |
| 15 | 32,768 | none |

The [replay](prime_norm_window_wheel_endpoint.py) pairs
opposite roots by taking the even part squared minus
the variable times the odd part squared at the next
level. It checked 96 resultants, including 16 formal
zeros after reduction, against 288 fraction-free
multiplication determinants. All 96 height-controlled
evaluations agreed. Outside the bound, \(T=2,\ u=9\)
gives \(N=401,\ y=3^{50}=45\bmod401\), with
\(45^4+1=4100626\) divisible by 401. A linear
comparison can hit there.

### Which sign at an exceptional prime?

Let \(a=L+1,\ c=v2^{r/2},\ u=v^2+2\).
Then \(N=a^2+c^2\). At any unit denominator
\(i=-a/c\bmod N\) has square \(-1\).
A comparison \(c y^{A/2}=\pm a\bmod N\) then implies
the full Euler pass by squaring. For a prime at
\(4\mid r,\ r\ge8\), set \(\pi=a+ic\) in the Gaussian
integers, so reduction at \(\pi\) uses that same \(i\).
Both \(\pi\) and \(-3\) are primary. Quartic reciprocity
gives
\[
 \left(\frac{3}{\pi}\right)_4
 =\left(\frac{-3}{\pi}\right)_4
 =\left(\frac{\pi}{-3}\right)_4
 \equiv\pi^2\equiv(-1+iv)^2\equiv vi\bmod3 .
\]
Here \(v\) is coprime to three. The right side identifies
the fourth root of unity \(\sigma i\), \(\sigma=\pm1\)
chosen by \(v\bmod3\). Also \(2=-i(1+i)^2\), and
\(16\mid N-1\). The quadratic character of \(1+i\)
is that of \((c-a)/c\). Both numerator and denominator
are quadratic residues: two is a residue, the odd part
of \(c\) sees \(N=a^2\bmod v\), and \(|c-a|\) sees
\(N=2a^2\bmod |c-a|\) with \(c-a=-1\bmod8\).
Use reciprocity and \(\gcd(a,c)=1\). Consequently
\(2^{(N-1)/4}=1\bmod N\), and both 3 and 6 give
\[
              c y^{A/2}=-\sigma a\bmod N .
\]
The prime-researcher agent independently checked the
intersection, degree argument and quartic signs.

The first 114 labels included 22 primes. All 2,508
depth and base checks matched trial division. The
15 exceptional labels gave four primes and all eight
prime comparisons had \(y^{A/2}=-a/c\). In the
extended sample, 196 labels included 25 primes. Six
labels had nonunit denominators, all composite.
Both bases passed exactly the 25 primes in 380 checks.
Keeping only the first negative sign would have missed
11 primes. The two directions occur already at
\((r,v,N)=(8,7,78593)\) and \((12,47,25833473)\).

### Supply and cost

In the transposed panel \(v^2=1+6(o+2^{2048}i)\).
The allowable \(v\) are precisely positive integers
coprime to six up to
\(V=\lfloor\sqrt{6\cdot2^{2075}-5}\rfloor<2^{1039}\).
Their count is \(V-\lfloor V/2\rfloor-\lfloor V/3\rfloor+
\lfloor V/6\rfloor\), with logarithm 1037.207519 in
base two. Two distinct such \(v,w\) in one panel would
give \(2^{2049}\mid(v-w)(v+w)\). One factor has exact
valuation one and the other has magnitude below
\(2^{1040}\), impossible. The uniform-origin probability
of even one raw exception has logarithm \(-1010.792481\).
Miniatures with 256, 4,096 and 65,536 origins matched
all 19, 74 and 295 exceptional slots.

There is at most one saved square on a primary and
one on the independent replay before accounting for
the integer square test, sign, unit check, multiplication
by \(c\) and comparison. Even granting those for free,
the full panel can save at most .01338 T4-second,
conditional on the exceptional slot being used for
both paths. Any extra screening charge exceeding
that already loses on such a panel. No change to the
[direct calendar](prime_norm_window_queueprice.md) near
138,000 years at .50 with one M4 thread, one T4, the
nested sieve, 75 days and independent replay.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -u prime_norm_window_wheel_endpoint.py
~~~

Initial and extended checks including a failed syntax
run cost .38 CPU and .44 wall seconds on one M4 thread,
peak 29,884,416 bytes. No training, cloud or GPU.
