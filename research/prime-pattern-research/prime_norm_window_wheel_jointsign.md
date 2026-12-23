# Joint sign constraints at arbitrary list length

## Protocol · December 20, 2026

The [paired-coordinate bound](prime_norm_window_wheel_earlysquare.md)
depends on the norm of the entire expanded polynomial.
The [reciprocal comparison](prime_norm_window_wheel_sophiesign.md)
showed that dense products of individually cheap factors
can have very different degrees. Try a uniform theorem
for every subset of all primitive irreducible integer
polynomials of positive degree at most \(D\), coefficient
magnitudes at most \(H\), positive leading coefficient,
excluding \(X\). Use the same \(A=2^s\), primitive
\(2A\)-th root and base-three selection conditions.

1. Prove or falsify that distinct small irreducibles
   cannot cancel their odd prime ideals against one
   another. Compare the resultant bound with the
   smallest possible rational odd prime under an ideal
   divisor. Use the odd class number of the dyadic
   cyclotomic field to handle nonreciprocals. For
   reciprocal factors try sign changes on the unit
   circle, then the signatures of real units for
   factors with no such roots. Include \(X\pm1\)
   explicitly. Require a uniform separation estimate
   and a proof of how the base choice and formal
   quarter shifts affect the result.
2. Evaluate sufficient height cutoffs at \(s=40,1024,
   83047170,166096403\), degrees 1, 2, 3, 6, 64
   and 1024. At \(s=40,\ D=3,\ H=2\), generate
   every polynomial in the class by a rational-root
   test and check with independent factorization.
   Measure the joint sign rank at
   \(y=3^{(p-1)/(2A)}\) on the first number-of-columns
   plus 32 complete prime rows, with
   \(\nu_2(p-1)=s+2,\ p=17\bmod24\), within the first
   65,536 odd cofactors in order. A complete row has
   no zero symbol. Prove primality by Proth's test and
   verify by FLINT. Require full rank and independent
   signs. Check a known dependence at \(s=3\) from
   the [binomial tree](prime_norm_window_wheel_binomialsign.md)
   and the trivial repeated-factor mask.
3. Verify all pairwise resultants and the prime-size
   margin in the small coefficient set. Test the
   signatures of the proposed units at small levels
   by exact embedding signs and binary ranks. No
   training, production positions or discarded-prime
   shortcuts. One low-priority M4 thread, no GPU or
   cloud. Aim below three CPU seconds for the pilot.

## Result

At \(s=83047170\) every subset of the specified factors
through degree six and height 2,117 has independent sign
coordinates in the auxiliary prime model. This includes
products whose expanded coefficients exceed the earlier
height limit. At \(s=40\), 169 low-degree coordinates
gave rank 169 in the small-prime check. A prime-specific
rule would need some further property, for instance
using the actual integer equality with \(2^r\), or
factors outside the covered range.

### Uniform sufficient conditions

Let \(\zeta\) be primitive of order \(2A\), \(A=2^s\).
Let \(P\) range through the polynomials in the protocol.
Set
\[
 U=\sqrt{D+1}\,H,\qquad
 k=\left\lfloor\frac{\lfloor\sqrt{D+1}\,U^2\rfloor-1}{2}\right\rfloor .
\]
Use all four inequalities
\[
\begin{aligned}
 2D(2H+1)^{D+1}&<A,\\
 D(U^{2D}+1)&<2A,\\
 16(2D)^{D+1}U^{4D-2}&<A,\\
 4(2D+1)4^k&<A .
\end{aligned}
\]
Under these conditions no nonempty product of distinct
\(P(\zeta)\) is a square in the dyadic cyclotomic tower.
The proof also works after adding the formal quarter
shifts and the prescribed base-three root as explained
below. Repeated factors, monomials and known scalar
characters should be removed first.

### Distinct odd ideal supports

Write \(K=\mathbb Q(\zeta)\). Any odd prime ideal dividing
\(P(\zeta)\) lies over a rational prime \(p\) with
residue degree \(f=\operatorname{ord}_{2A}(p)\le D\):
the polynomial remains nonzero by primitivity and the
reduction of \(\zeta\) generates the residue field.
For \(f=1\), \(p\ge2A+1\). Otherwise \(f\) is even and
\[
 v_2(p^f-1)=v_2(p-1)+v_2(p+1)+v_2(f)-1.
\]
One of the first two valuations is one. Therefore
\(2A\mid f(p\pm1)\) for some sign, so \(p\ge2A/D-1\).

If the same ideal divided another factor \(Q(\zeta)\),
then \(p\) would divide the nonzero integer resultant
of \(P,Q\). Hadamard on the Sylvester matrix bounds
its magnitude by \(U^{2D}\), too small by the second
inequality. Hence in any putative product square,
**each factor individually** must have even valuations
away from two. The dyadic tower is unramified there.

### Two class-number and signature facts

Both \(K\) and its maximal real subfield \(K^+\) have
odd class number. For completeness, each is a Galois
2-extension of the rationals with two totally ramified
and no other finite ramification. If its ordinary class
number were even, class field theory would give an
unramified quadratic extension. The compositum of its
conjugates is Galois over the rationals and unramified
over the chosen field at finite primes, with nonzero
elementary abelian relative group. The dual of that
group has a nonzero invariant linear form by orbit
counting under the 2-group. Quotient by its kernel.
In the resulting central extension by a group of order
two, the inertia group above two maps isomorphically
onto the original Galois group by total ramification
and absence of new ramification. It is a complement,
so the central extension is a direct product. The
other quadratic field obtained by fixing that inertia
group would be unramified at all finite rational
primes, impossible by its discriminant.

Every totally positive unit of \(K^+\) is a square.
Put \(z=\zeta+\zeta^{-1}\). At conductor eight its
minimal polynomial is \(X^2-2\), and at each doubling
substitute \(X^2-2\) into the previous polynomial.
Evaluation at \(-1\) stays \(-1\). Therefore \(1+z\)
is a unit of norm \(-1\). Its conjugates have independent
signatures modulo two: a nonzero kernel would contain
the all-ones vector by transitivity and orbit counting,
whereas the product of all conjugates is negative.
They exhaust the available dimension by Dirichlet's
unit theorem. This proves the assertion. The
prime-researcher agent independently checked these
uses of odd class number and full signature rank.

### Nonreciprocal factors

Suppose \(\alpha=P(\zeta)\) has even valuations away
from two. The unique prime above two is generated by
\(1-\zeta\). Removing its power leaves a square ideal,
whose square root is principal by odd class number.
Thus \(\alpha=(1-\zeta)^e w^2 u_0\) for a unit \(u_0\).
The quotient \(u_0/\overline{u_0}\) is a root of unity
by Kronecker's theorem, since it is a unit with all
conjugate magnitudes one. The quotient of \(1-\zeta\)
by its conjugate is \(-\zeta\). All roots of unity
in this dyadic field are squares higher in the tower.
Consequently \(\alpha/\bar\alpha\), and hence
\(\alpha\bar\alpha\), are squares there.

Write \(P^*(X)=X^{\deg P}P(1/X)\). Then \(PP^*\)
is primitive, has degree at most \(2D\), and its
coefficient two-norm is at most
\(\|P\|_1\|P\|_2\le\sqrt{D+1}\,U^2\). It has at least
one odd coefficient. By the fourth inequality the
[paired-coordinate lift](prime_norm_window_wheel_earlysquare.md)
forces \(PP^*\) to be a signed monomial times a square.
This contradicts nonreciprocal irreducibility. Thus no
such factor can occur in the putative product.

### Reciprocal factors

Apart from \(X\pm1\), the remaining irreducibles are
palindromic of even degree \(2d\). The element
\(\zeta^{-d}P(\zeta)\) lies in \(K^+\). If there is
no unit-circle root, the corresponding real function
\(e^{-idv}P(e^{iv})\) has constant sign. After a possible
negation the element is totally positive. It still has
even valuations away from two, since \(K/K^+\) is
unramified there. The prime at two in \(K^+\) is
generated by \(2-z\), totally positive and a square
in the dyadic tower by the half-angle formula.
Removing that power, odd class number gives a square
times a totally positive unit, also a square. Thus
\(P(\zeta)\) is a square in the tower, which the same
paired bound excludes for one irreducible \(P\).

For factors with roots on the unit circle, all these
roots are simple and distinct across the list. To see
that embeddings detect the sign changes, take a pair
of distinct roots on the closed upper semicircle,
including the endpoints as needed. Make a squarefree
polynomial \(R\) of degree \(n\le2D\) from their one
or two irreducibles, using \(X\pm1\) for endpoints.
Its Mahler measure is at most \(U^2\) by the coefficient
two-norm bound on each factor. If their chord distance
is \(\delta\), subtract the two corresponding Vandermonde
rows. Their difference has length at most
\(n^{3/2}\delta\). Bounding each remaining row by
\(\sqrt n\max(1,|\alpha_j|)^{n-1}\), and including
the leading coefficient in the discriminant, gives
\[
       1\le|\operatorname{disc} R|^{1/2}
       \le n^{n/2+1}\delta\,M(R)^{n-1}.
\]
Hence every angular gap is at least the chord gap,
which exceeds \(16/A\) by the third inequality.

Use the embeddings taking \(\zeta\) to \(\zeta^j\),
\(j=1\bmod4,\ 0<j<A\). Extend to the half-power by
the same odd exponent. The spacing is \(4\pi/A\),
so each adjacent interval and both endpoint intervals
contain sample points. The normalized factors \(X+1\)
and \(X-1\) become \(2\cos(v/2)\) and \(2\sin(v/2)\)
after removing the half-power and, for the latter,
\(i\). Both stay positive on this mesh. Every other
unit-circle factor changes sign at each of its upper
roots. The product cannot keep constant sign if any
such factor occurs. But any real nonzero square in a
dyadic cyclotomic field has one sign across its real
embeddings: conjugation takes a square root either to
itself or its negative and commutes with all embeddings.
The normalizing roots of unity are squares in the
tower. This excludes every selection with an interior
root. Finally \(X\pm1\) by themselves are independent
by the [odd-index argument](prime_norm_window_wheel_binomialsign.md).
This exhausts all nonempty selections.

### Selected roots and what was checked

By the first inequality even the product of the entire
list has degree below \(A/2\) and it is primitive.
The [Gaussian twist and Frobenius proof](prime_norm_window_wheel_earlysquare.md)
then applies to every nonempty subproduct. In particular,
an odd Gaussian prime twist making it square would
divide every rational coefficient, which is impossible.
The full collection of signs is independent as square
classes after the prescribed auxiliary extensions.
Chebotarev therefore supplies every joint pattern at
auxiliary primes with the specified two-adic level,
base-three endpoint and a degree-one formal quarter
shift. This rules out deterministic rejection based
solely on those data and the nonzero signs. It does
not assert that the same patterns occur on the exact
integer progression, or that sign frequencies at its
finite size are uniform.

The following are largest sufficient coefficient heights
from the four conservative inequalities. A dash means
they certify no positive height at these parameters.

| \(s\) | \(D=1\) | 2 | 3 | 6 | 64 | 1,024 |
|---:|---:|---:|---:|---:|---:|---:|
| 40 | 3 | 2 | 2 | — | — | — |
| 1,024 | 19 | 14 | 11 | 7 | — | — |
| 83,047,170 | 5,418 | 3,997 | 3,221 | 2,117 | 398 | 50 |
| 166,096,403 | 7,663 | 5,653 | 4,556 | 2,994 | 562 | 71 |

The [small replay](prime_norm_window_wheel_jointsign.py)
checked 222 candidates by rational roots and independent
FLINT factorization. Six linear, 27 quadratic and 136
cubic factors qualified. All 14,196 pairwise resultants
were nonzero, with maximum absolute value 1,236.
Among 201 complete prime rows the rank reached 169 at
row 174 and stayed there. All 33,969 symbols agreed
between implementations. Proth's criterion applies
since the chosen odd cofactor is below \(2^{42}\).
The largest sampled prime was 67,875,051,805,868,033.
At \(s=3\), 105 prime rows instead obeyed the predicted
five-factor dependence and the repeated-factor control.
The nine exact signature ranks doubled from two to
512. Full binary rank is a falsification control for
linear constraints, while the assertion about every
joint pattern uses the field proof.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u prime_norm_window_wheel_jointsign.py
~~~

One M4 thread used .33 CPU and .43 wall seconds, peak
31,948,800 bytes. No GPU, cloud or production labels.
No speedup is assigned. The [direct .50 estimate](prime_norm_window_queueprice.md)
remains near 138,000 years including the existing
overlapping sieve, proof and replay.
