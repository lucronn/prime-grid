# Cropped dyadic addresses with an odd local mask

## Protocol · 2026-12-19

Test the [normalized neighbor sum](quadratic_line_radius_strip_singular_grid_cmspinoddskip.md)
at signed addresses with \(b\) free low bits after removing the
two fixed sign bits. Write \(r\) for the minimal polynomial of
the local sum on the mask and \(M\) for its minimal polynomial
on the span of all translates by individual neighbors. Predict
that \(rM^{2^b-1}\) annihilates the mixed query at every address.
Test the cheaper guess \(r^{2^b}\) and whether a shift of the low
address depending on the local point removes the mixed action.
At one bit derive an exact first correction and compare it to
the full product action. Test whether the individual branches
already generate the whole antipodal local module.

Use \(p=3,11\), then \(13,19\), active strikes at seven and
seventeen and the inactive control at eleven when distinct.
Check both dyadic types at one bit. At seven extend to two
dyadic bits on whole orbits from the matching type, and check
the joint odd orbit with seventeen separately. Compare exact
binary annihilators and the mask-only and mixed predictions
for the two supplied exponents. Reject identities on the first
discrepancy. Use one low-priority core and no target-size inputs.

## Commuting probe check

After the first replay, the extra factor \(z+1\) at \(p=19\)
and \(q=7\) suggests testing simultaneous projections before
discarding a probe component. Check commutation of all four
one-bit lifts pairwise at seven and seventeen. Predict that
the local \(D_{19}^3\) projector annihilates the mask at seven
while the lifted eighth power is idempotent and nonzero on
the mixed query. Check commutation of the first correction
with the reflection of the vertical coordinate and compare
its restricted minimal polynomials. Use both dyadic types.

## A sufficient mixed annihilator

Take an odd neighbor prime \(p\) away from five, the even
base center and the odd mask moduli. Use the normalized signed
scalar \(\widehat p\) and the dyadic coordinates \(u=(Z,X,R)\)
of the [address calculation](quadratic_line_radius_strip_singular_grid_cmspinoddskip.md).
Explicitly write
\[
 (z,x,w)=(1,x_*,1)+4(Z,X,X+2R)
\]
with \(x_*=1\) if the center is two modulo four, five otherwise.
For a product of odd local shells let \(L_i\) be pullback by
the \(i\)-th normalized neighbor and let \(f\) be the strike
indicator for **survival**. Put
\[
 W=\operatorname{span}_{\mathbb F_2}
  \{L_{i_1}\cdots L_{i_j} f:j\ge0\},\qquad D=\sum_i L_i .
\]
Let \(r\) annihilate \(f\) under \(D\), and \(M\) annihilate
all of \(W\). The mixed neighbor sum \(\mathcal D\) uses the
same branch on its dyadic and odd coordinates. For any
dyadic function \(g\) of total binary binomial degree \(d\),
\[
             \boxed{(rM^d)(\mathcal D)(g\otimes f)=0.}          \tag{1}
\]
In particular one signed address with \(b\) remaining bits
has \(d=2^b-1\). An arbitrary union of these bins has degree
at most that large. The address is pulled back by the signed
scalar before evaluating the formula.

Indeed the branch is \(u\mapsto u+c_i+2T_i u\) with integral
two-adic entries. Its action on the highest homogeneous part
in the binomial basis is the identity by the degree calculation
in the linked note. Therefore each successive quotient of
the total-degree filtration has diagonal action \(D\) on
every copy of \(W\). Applying \(r\) removes the first layer,
and each \(M\) removes at least one more. For a polynomial
test \(P\), divisibility by \(rM^d\) suffices. A multiple
of \(M\) alone can retain nonzero terms in lower degrees.
For the unstruck skip take \(P=F_a+1\), and for the extra
strike at an inert supplied prime take \(P=F_a+F_{a-1}\)
under the hypotheses of that note.

## Size of the branch module

At a strike \(q\) prime to the center, scale the center to one.
The states are \(v=(z,x,w)\) of \(2z^2+x^2+5w^2=2\bmod q\),
identified with their negatives because \(f\) is even.
At seven and seventeen choose a pole \(d=(0,\sqrt2,0)\).
The translates of \(f\) are among the functions
\[
             f_d(v)=[B(v,d)^2\ne4],\qquad
 B(v,d)=2z_vz_d+x_vx_d+5w_vw_d .
\]
Here \(B\) uses physical coordinates without the lattice scale.
The possible translates are linearly independent at both primes.

At seventeen the orthogonal plane at the pole is anisotropic,
since minus ten is a nonsquare. Therefore \(f_d=1+\delta_d\).
There are \(136\) projective states, so the square of this
matrix is the identity in characteristic two. At seven put
\(s=x/\sqrt2\) and represent a point by a matrix
\[
       \begin{pmatrix}s&z+w\\z-w&-s\end{pmatrix}.
\]
It squares to the identity. Its two eigendirections identify
the projective state with an unordered pair of distinct points
of \(\mathbb P^1(\mathbb F_7)\). Conversely assigning signs to
those two lines constructs the matrix up to sign. The trace
of a product equals \(B(v,d)\). In a basis diagonalizing
the pole, trace \(\pm2\) is equivalent to one off-diagonal
entry vanishing. Thus \(f_d\) detects **disjoint** pairs.
The square of the disjointness matrix has entries
\(\binom62,\binom52,\binom42\) for identical, intersecting
and disjoint pairs respectively. These reduce to \(1,0,0\).

The tensor product for both primes is likewise invertible.
The dimension of \(W\) is therefore exactly the number of
reachable poles, even on the joint shell. All four tested
primes reached all \(28\cdot136=3808\) joint poles. For
a new prime this supplies an upper bound without assuming
transitivity. At the inert control \(q=11\) only the constant
function is needed for the annihilator.

## One-bit refinement

Let \(c_i\) now denote just the translation bit of \(X\),
and put \(C=\sum_i c_iL_i\). With respect to the constant
and linear coefficients in \(X\bmod2\), the matrix is
\[
               \mathcal D=\begin{pmatrix}D&C\\0&D\end{pmatrix}.
\]
For the minimal \(r=\sum_j r_j z^j\) on \(f\), set
\[
 g_r=\sum_j r_j\sum_{h=0}^{j-1}D^h C D^{j-1-h} f .
\]
Then the exact minimal polynomial on either single bin is
\(r\,r_{g_r}\), with \(r_{g_r}\) the minimal polynomial on
\(g_r\) under \(D\) and \(r_0=1\). Indeed the linear coefficient
forces any annihilator to contain \(r\), after which the
remaining vector is the constant \(g_r\). This also proves
the claim for the two bins simultaneously.

The reflection \(\tau:(z,x,w)\mapsto(-z,x,w)\) commutes
with \(C\) as well as \(D\). Conjugation permutes the
neighbors preserving their normalizations, since the
[physical \(x\) row](quadratic_line_radius_strip_singular_grid_cmspinoddrows.md)
\((2t,b,5s)\) changes to \((-2t,b,5s)\) with \(t\) even.
The value at the base point changes by \(-4t=0\bmod8\).
Thus both \(f\) and \(g_r\) lie in \(\operatorname{Fix}(\tau)\).
In particular \(r_{g_r}\) divides the smaller annihilator
on this fixed space.

This improvement extends to the first two layers of (1)
when the original polynomial depends only on \(X\). In
degree \(j-1\) of a branch applied to \(\binom Xj\), the
only corrections use the translation bit multiplying
\(\binom X{j-1}\) and the leading part of
\((T_i u)_X\binom X{j-2}\). This follows by keeping the
first nonconstant terms of the binomial generating series.
The row of \(T_i\bmod2\) is unchanged by the reflection
since the \(Z\) entry changes sign. Hence each such
correction commutes with the reflection on the local space.
Writing \(M_\tau\) for an annihilator on its fixed space,
\(rM_\tau M^{d-1}\) suffices for \(d\ge1\). The later
layers may already depend on \(Z\) and \(R\).

An exchange \(X\mapsto X+h(v)\bmod2\) depending on the local
state would change \(C\) by \(HD+DH\), \(H=\operatorname{diag}(h)\).
To eliminate the correction up to a common flip \(\epsilon\)
requires \(C_{ij}=0\) where \(D_{ij}=0\), and
\(h_i+h_j=C_{ij}+\epsilon\) on every edge \(D_{ij}=1\).
Checking these equations on the full local states after
cancellation failed for both choices of \(\epsilon\) in all 22 cases,
even allowing exchanges unrelated to the arithmetic signs.

## Lifted commutation and a missing eigenvalue

Distinct odd-prime sums commute on the mixed states by the
unique ordered factorization of the normalized matrices.
A commuting primary projector on the odd states can be
lifted by evaluating the same polynomial on the mixed
probes and raising to a power of two exceeding \(d\).
Indeed the idempotence error lowers degree by one, and
Frobenius kills it at that power. For any such lifted
projector the first \(j\) missing layers save \(j\) copies
of its restricted annihilator. On its image the associated
graded pieces belong to the original projected subspace,
by idempotence. This is a way to use a proven gap across
several layers. A gap just in the top layer can stop there.

For example take \(q=7,\ p=19\). The local polynomial
on the mask is \(z^3\), while the full one is \(z^3(z+1)\).
The local projector \(D_{19}^3\) kills \(f\). Its lift
\(\mathcal D_{19}^8\) at one bit is idempotent and has
the same action on the diagonal. Its value on either
masked single bin has **14 of 28** entries set in the
constant layer, for both dyadic types. The extra eigenvalue
one is already present in the first correction. It persists
despite commutation with the lifted probes at 3, 11 and 13.
Both supplied exponents are one modulo three, where
\(F_a(1)=0,\ F_a(1)+F_{a-1}(1)=1\). Thus the unstruck
identity and struck zero both fail on this mixed module,
even though both hold on the original mask.

## Replay and cost

Polynomials below use bit \(j\) for the coefficient of \(z^j\)
in hexadecimal. The first two columns after the primes apply
to the odd local space. The last two give exact joint
annihilators of all single-bin queries on the tested dyadic
orbits. Both dyadic types gave the same values.

| \(p\) | \(q\) | \(r\) | \(M\) | One bit | Two bits |
|---:|---:|---:|---:|---:|---:|
| 3 | 7 | 28 | 88 | 88 | 1010 |
| 11 | 7 | c | 14 | 14 | 44 |
| 13 | 7 | a | 1e | 3c | 110 |
| 19 | 7 | 8 | 18 | 18 | f0 |
| 3 | 17 | 38d6000 | aa22000 | 288a2a000 | |
| 11 | 17 | ae000 | 4ab96000 | 39972000 | |
| 13 | 17 | ec80 | 65180 | 173cb80 | |
| 19 | 17 | 3388 | aa088 | aa088 | |

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddmix.py)
checked (1) in all 30 cases including six inactive controls.
The guess \(r^{2^b}\) failed eight times. The one-bit formula
matched all 22 full product computations and improved the
sufficient bound in 20. At two bits the dyadic orbits start
at \((1,1,1)\) and \((1,5,1)\). Across the 24 active cases
and both exponents, all 48 tests failed both the unstruck
identity and struck zero. All 12 inactive controls passed
both. The extra replay verified 24 lifted commutations,
16 reflection tests and both projector witnesses. These
are exact finite-state comparisons, with no statistical fit.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinoddmix.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -c 'import quadratic_line_radius_strip_singular_grid_cmspinoddmix as m
m.commuting_replay()'
~~~

The two runs used .47 and .12 M4 CPU seconds, **.59 total**,
.62 summed wall and 31,293,440 bytes maximum RSS. No target
prime list, large powers, training, accelerator or cloud.

For a nonzero mask, even assigning degree one to every
annihilator in (1) requires a test polynomial of degree
at least \(2^b\) for a single bin. The
[supplied exponent](quadratic_line_radius_strip_singular_grid_cmspinoddsupply.md)
ceiling of 1,150,000 therefore gives at best 20 bits from
this sufficient bound. The first two layers improve the
local factors but preserve this degree floor. At the required
166,490,621 bits even one stored bit per degree would exceed
the 6.6361 T4-day allowance at 320 GB/s. This prices a
literal degree expansion. A smaller exact annihilator
or a calculation restricted to the scheduled centers may
still behave differently. The product experiments establish
local identities only. Discovery cost remains unmeasured.
