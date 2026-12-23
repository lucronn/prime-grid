# Testing Jacobi conditions on a partial Euler power

## Protocol · December 20, 2026

An [exact root comparison](prime_norm_window_wheel_endpoint.md)
needs almost the entire remaining calculation at modest
depth. A necessary sign test could have much greater
upside. Put \(A=2^s,\ m=2A\) and
\(y=3^{(N-1)/m}\bmod N\). At a direct prime,
\(y\) is a primitive \(m\)-th root. If the prime case
requires a known Jacobi sign on a cheap polynomial
\(P(y)\), a disagreement might save the last \(s\)
squares on a composite. At half rejection and
\(s\) near \(r=166096404\), this would be worth
almost a quarter of the primary work before overhead.
A certificate still needs the full proof on survivors.

1. First ask which polynomial signs follow just from
   the cyclotomic and base-three conditions. Prove
   the exact parity obstruction for coefficients that
   are zero or odd. For general primitive integer
   polynomials use the squared length of a cyclotomic
   square root, simultaneous approximation of its
   nonzero indices and a lift to a Laurent identity.
   Include the prime-researcher agent's improvement
   using forced coordinates modulo two. Treat the
   difference between low-degree prime-ideal constraints
   and membership in the actual sparse progression.
2. Check the paired-coordinate argument by exhaustive
   powers of small integral vectors in the eight-element
   power basis, including wraps and reinforced positions.
   Try to break the lift by even simultaneous multipliers,
   and verify its depth and height inequalities at
   \(s=8,9,20,1024,83047170,166096403\). Check the
   classification at small degrees with an independent
   modular sign test.
3. At \(A=512\) enumerate all primitive polynomials of
   degree at most six, signed coefficients bounded by two,
   positive leading coefficient. Detect monomial times
   rational square by exact coefficient reconstruction.
   The comparison pool is the first 80 trial-proven primes
   with \(\nu_2(p-1)=11,\ p=17\bmod24\), searching at
   most 32,768 odd cofactors in order. Check the signs of
   \(P(3^{(p-1)/1024})\), recording zeros independently
   and stopping a polynomial after both signs appear.
   Require both signs for every predicted nontrivial class
   to declare the finite control decisive. Preserve any
   surviving pattern for independent review. This is a
   falsification control for a universal sign claim,
   without training or projection from prime labels.
4. Keep the existing sieve and proof accounting for
   discovery. No GPU, cloud or production search. Aim
   below three CPU seconds for the first experiment on
   one low-priority M4 thread.

## Result

All 37,930 nontrivial polynomials in the finite test
took **both signs** on trial-proven primes with the
specified exponent and base-three conditions. A general
bound rules out a constant prime-only sign for many larger
polynomials from the same conditions, even if the prime
admits the formal [quarter shifts](prime_norm_window_wheel_quarterroot.md).
It covers degree six with coefficient magnitudes through
31,388,878 at \(s=83047170\). It leaves open additional
arithmetic information specific to the sparse direct line.

### A short cyclotomic square root

Write \(\zeta\) for a primitive \(2A\)-th root,
\(A=2^s,\ s\ge2\), and \(F_\infty\) for the union
of the dyadic cyclotomic fields. Let \(P\) be a nonzero
primitive integer polynomial of degree \(d<A/2\).
Assume \(P(\zeta)\) is square in \(F_\infty\).
The tower above \(\mathbb Q(\zeta)\) has a unique
quadratic step, obtained by adjoining \(\sqrt\zeta\).
Thus for some \(\epsilon\in\{0,1\}\),
\[
     \zeta^\epsilon P(\zeta)=w^2,\qquad
     w=\sum_{j=0}^{A-1} w_j\zeta^j,\quad w_j\in\mathbb Z .
\]
Integrality follows because the left side is integral
and the cyclotomic integers have this power basis.
The odd conjugates give orthogonal columns on this
basis. Averaging over them, then using Cauchy–Schwarz,
gives the energy bound
\[
 \sum_j w_j^2=\operatorname{avg}_{a\ {\rm odd}}|P(\zeta^a)|
 \le \left(\sum_e P_e^2\right)^{1/2}.
\]
Write \(U=\lfloor\|P\|_2\rfloor\) and \(h\) for the
number of odd coefficients. Reduce modulo two. Since
\(\zeta^A=-1\), each odd coefficient at \(e\) requires
\(e+\epsilon\) even and one odd entry in the pair of
coordinates
\[
           j=(e+\epsilon)/2,\qquad j+A/2 .
\]
The \(h\) pairs are distinct. Thus \(h>U\) already
precludes a square. In every other pair the two entries
have equal parity. Each such pair with a nonzero entry
costs at least two units of energy. At most
\(k=\lfloor(U-h)/2\rfloor\) additional pairs occur.

If every nonzero coefficient is odd, the parity test
alone forces all exponents to have one parity. Remove a
monomial and rewrite the remainder at \(\zeta^2\).
Every power of \(\zeta\) is square in the tower. Repeating
the argument forces the support to be a single index.
For primitive inputs these are just signed monomials.

### Lifting to an ordinary polynomial identity

For arbitrary coefficients a sufficient bound is
\[
                  4(d+1)4^k < A .                         \tag{1}
\]
The prime-researcher agent checked the simultaneous
approximation argument and identified the forced indices.
Pairing the two possible lifts of each remaining index
is what gives the divisor two in \(k\).

Use one representative \(j\) of each additional pair.
Partition the unit cube on these indices into four
equal intervals per coordinate. Two of the \(4^k+1\)
points with coordinates \(\{2nj/A\}\), \(0\le n\le4^k\),
share a box. Thus an integer \(1\le n\le4^k\) gives
distance to the nearest integer strictly below \(1/4\)
in every coordinate. Put \(2n=2^t b\) with \(b\) odd
and \(M=A/2^t\). The automorphism \(\zeta\mapsto\zeta^b\)
is defined even when the approximating multiplier is
even. The factor \(2^t\) is instead absorbed into the
coefficient field \(\mathbb Q(\zeta^M)\).

Every additional \(bj\) is within \(M/4\) of a multiple
of \(M\). This holds for both members of each pair since
\(M\mid A/2\). The forced representatives already satisfy
\(b(e+\epsilon)/2<M/4\) by (1). Write the transformed
\(w\) as \(W(\zeta)\), with Laurent exponents strictly
between \(-M/4\) and \(M/4\) and coefficients in the
smaller field. The two Laurent polynomials
\[
                 W(X)^2,\qquad X^{b\epsilon}P(X^b)
\]
agree at \(\zeta\), with all exponents strictly between
\(-M/2\) and \(M/2\). But the degree of \(\zeta\) over
that coefficient field is \(M\). Clearing the negative
exponents proves ordinary polynomial equality. At
every nonzero complex root the map \(X\mapsto X^b\)
preserves multiplicity. Hence all nonzero roots of
\(P\) have even multiplicity. By unique factorization
and primitivity
\[
                     P=\pm X^j Q(X)^2,\quad Q\in\mathbb Z[X].
\]
Conversely all these forms are squares at \(\zeta\)
in the tower. For the direct endpoint with \(s\le r-2\),
\(y\) is already a square and \(N=1\bmod4\), so the
nonzero Jacobi signs of these forms are positive even
on composites. A zero can give a proper gcd, but the
gcd may also equal the entire input.

For degree at most six and height \(H\), use
\(U\le\lfloor\sqrt7 H\rfloor,\ h\ge1\).
The columns use the largest allowed \(k\) and sufficient
integer height by this uniform estimate.

| \(s\) | Additional pairs | \(H\) |
|---:|---:|---:|
| 8 | 1 | 1 |
| 9 | 2 | 2 |
| 20 | 7 | 6 |
| 1,024 | 509 | 385 |
| 83,047,170 | 41,523,582 | 31,388,878 |
| 166,096,403 | 83,048,199 | 62,778,538 |

The last row has \(s=r-1\). There \(y\) is an odd
power of 3 and its Jacobi symbol is already \(-1\)
on every direct label. There is again no discrimination
by the signed monomial factor itself.

### Does selecting the endpoint force a sign?

Fix \(r\ge s+1\) and \(r\ge3\). Consider primes with
\(\nu_2(p-1)=r\), \(p=17\bmod24\), and the **specific**
root \(y=3^{(p-1)/(2A)}\). One may also require a
degree-one prime of \(B=\mathbb Q(\theta)\) from the
[formal shift construction](prime_norm_window_wheel_quarterroot.md)
at fixed \(u\), or omit \(B\). A degree-one prime means
the residue field is exactly \(\mathbb F_p\). These
conditions alone give both signs for every nontrivial
\(P\) covered above. The following argument uses the
prime-researcher agent's disjointness and twist checks.

Take \(E=B\mathbb Q(\zeta_{2^r})\). The next dyadic
step is quadratic by the [intersection calculation](prime_norm_window_wheel_endpoint.md).
The field \(E\) and that next step are unramified at
three, since \(Z^8+uZ^4+1\) is separable modulo three
and the cyclotomic levels are dyadic. Consequently
\(X^{2A}-3\) is Eisenstein at three even after that step.
Adjoining its root gives a cyclic extension of order
\(2A\), disjoint from the next dyadic step over \(E\).
Prescribe Frobenius nontrivial on that step and acting
by multiplication by \(\zeta\) on \(3^{1/(2A)}\).
At degree-one primes this fixes the exact valuation,
the selected endpoint, and \((3/p)=-1\). These imply
\(p=17\bmod24\).

If \(P(\zeta)\) has no square root in this compositum,
both Frobenius signs occur on its quadratic extension.
Chebotarev over \(E\) gives degree-one primes of both
types, since higher residue degrees contribute density
zero. An obstruction would require \(P(\zeta)\) or
\(3P(\zeta)\) square in \(F_\infty B\), using the unique
quadratic subfield of the cyclic radical extension.

Here is why the extra fields cannot hide such a square
for primitive inputs of degree below \(A/2\). Over
\(F=F_\infty\mathbb Q(\lambda)\), \(\theta^4=\lambda\).
If \(\lambda\) is nonsquare in \(F\), the extension is
cyclic quartic because \(i\in F\). A quadratic root
over \(F\) in this field lies in the unique intermediate
quadratic field
\[
 F(\sqrt\lambda)=
 F_\infty(\sqrt{2-u},\sqrt{-2-u}).
\]
If \(\lambda\) is square in \(F\), the three quadratic
classes of \(\mathbb Q(\sqrt\lambda)\) must occur in
\(F\). The dyadic classes are generated by \(-1,2\)
and the remaining generator is \(u^2-4\). As \(u\pm2\)
are odd and \(u+2\) is nonsquare modulo three, this
requires \(u-2=v^2\). Write \(-\lambda=\eta^2\) with
\(\eta\) of norm \(-1\) and trace \(v\), changing
the sign of \(v\) if needed. Then
\[
 F_\infty B=F_\infty(\sqrt\eta)
          =F_\infty(\sqrt{v+2i},\sqrt{v-2i}),
\]
using \((\sqrt\eta\pm i/\sqrt\eta)^2=v\pm2i\)
and the half-sum of those two roots. The first equality
uses that \(i\) is square in the tower.

Thus an obstruction would make \(\delta P(\zeta)\)
square in \(F_\infty\), with \(\delta\) a product of
the indicated odd Gaussian integers and possibly three.
If a Gaussian prime occurs to odd order, all primes
over it must divide \(P(\zeta)\) because the tower
is unramified there. Its product ideal in
\(\mathbb Z[\zeta]\) is therefore a divisor of
\((P(\zeta))\). The integral basis
\(1,\zeta,\ldots,\zeta^{A/2-1}\) over \(\mathbb Z[i]\)
then forces every rational coefficient to be divisible
by the underlying rational prime. This contradicts
primitivity. The remaining Gaussian unit is square
in the tower, so the untwisted argument applies.

The quantified prime set need not have \(p=N\) at
the prescribed \(T=2^{r/4}\). The proof excludes
universal signs deduced from the stated field and
Frobenius data. It cannot exclude a relation that
requires that additional integer equality.

### Reproduction and price

The [replay](prime_norm_window_wheel_earlysquare.py)
tested 13,312 signed integral vectors, with 13,088
wraps and 13,216 cases having a coefficient of magnitude
above one. It directly compared Laurent coefficients
at 168 lifts, including 36 that required a scale above
two. All 96 nonzero odd-only results were monomials.

The 80 comparison primes ranged from 59,393 to 4,360,193.
Of 37,969 primitive polynomials, 10,382 failed the
parity count immediately. The remaining 27,587 met
the paired bound. Exact square reconstruction gave
39 trivial forms. Every one of the other 37,930
took both signs by the 19th prime at the latest.
All 116,862 direct Euler signs matched Jacobi computation.
At \(p=59393,\ y=31203\), the polynomial
\(1-Y^2+Y^4-Y^5+2Y^6\) vanished. A zero alone would
have rejected a prime. No ranking is fitted here.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -u prime_norm_window_wheel_earlysquare.py
~~~

Two local runs including zero-case logging used .74
CPU and .78 wall seconds on one M4 thread, peak
21,413,888 bytes. The proposed constant sign has zero
validated rejection gain. Charge the existing full
primary and independent replay, staggered sieve,
handoffs and 75 reserve days. The [direct projection](prime_norm_window_queueprice.md)
remains about 138,000 years at .50. No GPU, cloud,
production powers or ranking confirmation labels.
