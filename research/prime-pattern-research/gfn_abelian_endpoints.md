# Algebraic endpoints for mixed divisors of the Euler exponent

## Question and scope · December 21, 2026

Write \(N=B^L+1,\ L=2^{23},\ A=2L,\ K=\mathbb Q(\zeta_A)\).
At a prime input, \(\zeta_A\) can reduce to B. If \(d\mid N-1\),
could a fixed residue-class rule determine the shorter endpoint
\(W^{(N-1)/d}\), or force a low-degree polynomial relation between
two such endpoints? Give the rule arbitrary fixed abelian data over K.
Allow odd and dyadic factors in d together, and use the
[cyclotomic witness](gfn_cyclotomic_power.md) alongside literal three.

The following obstruction concerns a rule that must hold on every
degree-one comparison prime with the given abelian observations.
It allows the witness and d to depend on the original candidate
before forming its comparison class. It does not assert that every
comparison prime is a generalized Fermat number. A separate argument
using the integer equality \(N=B^L+1\), a test driven by the numerical
endpoint or a method detecting composites on its exceptional branches
could escape this model.

The prediction is full support after the forced power relations for
the two witnesses below. Check the descent over small cyclic groups,
then require every predicted endpoint in finite prime panels and
test the predicted joint support. Retain any failure of the selected
orientation. For pricing, decline any saving from an obstruction.
The arithmetic examples are finite support checks without target
primality labels, selection, training or an enrichment estimate.

## Commuting radical descent

Let \(E/K\) be any finite abelian extension containing \(\mu_d\).
Fix an automorphism \(\tau\) of E over K fixing \(\mu_d\). This
corresponds to comparison primes \(p\equiv1\bmod d\), after
excluding ramification, nonunit inputs and denominators.
For \(W\in K^\times\), choose \(\gamma^d=W\) and put
\[
                   t=[E(\gamma):E],\qquad m=d/t.
\]
The extension over E acts on \(\gamma\) through exactly \(\mu_t\).
Thus \(t\mid d\), and \(y=\gamma^t\) belongs to E with \(y^m=W\).
The extension \(E(\gamma)/K\) is Galois. The lifts of \(\tau\) give
a coset of size t for \(\sigma(\gamma)/\gamma\). Every member occurs
as the reduction of \(W^{(p-1)/d}\) at infinitely many degree-one
primes of K with suitable choices of places above them. Indeed
Chebotarev gives the prescribed conjugacy class over K. Choose a
place above each prime giving the specified representative.
Higher residue degrees over the rationals have density zero.
Frobenius acts by the p-th power on the residue, giving the assertion.
Compatible orientations of \(\mu_d\) matter when \(d\nmid A\).

Set \(w=\gcd(A,m)\). For every \(\rho\in\operatorname{Gal}(E/K)\)
let \(\xi_\rho=\rho(y)/y\in\mu_m\), with \(v_\rho\) the exponent
of its action on \(\mu_m\). Choose h invertible modulo m such that
\(u=1+wh\) is also invertible modulo m. At primes of w any unit h
works. Every prime of m outside w is odd, so one can avoid zero and
\(-w^{-1}\) modulo each of them and use CRT. Since \(u=1\bmod w\),
cyclotomic compatibility gives \(\sigma\) over K acting by u on
\(\mu_m\), extended to E. Commuting \(\sigma\) and \(\rho\) gives
\[
            \xi_\rho^{wh}=\xi_\sigma^{v_\rho-1}.
\]
With \(\nu=\xi_\sigma^{h^{-1}\bmod m}\), the element
\(z=y^w/\nu\) is fixed by every \(\rho\). Consequently
\[
             W=\eta z^{m/w},\qquad z\in K,\quad \eta\in\mu_w.
\]
The case \(m=1\) is immediate. Conversely, such a representation
gives an m-th root of W in an abelian extension of K. Adjoin a
w-th root of z, which is Kummer over K, and a root of unity whose
m-th power is \(\eta\). This converse permits enlarging E.

## A height bound for a single endpoint

Suppose \(W=P(\zeta_A)/Q(\zeta_A)\) is nontorsion, where both
arrays have length L with integral coefficients of magnitude below
\(2^{80}\). By orthogonality of the odd-power embeddings and concavity
of log,
\[
 h(W)\le\tfrac12\log\sum_{j<L}(P_j^2+Q_j^2)<92\log 2.
\]
Here h denotes the absolute logarithmic height. The integral pair
has nonpositive finite-place contribution. The
[Frobenius-at-seven argument](gfn_cyclotomic_power.md#allowing-a-denominator)
applies unchanged at this conductor. For nontorsion z the difference
\(z^7-\sigma_7(z)\) is nonzero, and Frobenius on z or its inverse
saves a factor seven at places over seven after dividing by the
local height factors of degrees seven and one. At infinity the
loss is at most two. Thus \(h(z)\ge\log(7/2)/8\). Descent gives
\[
              m/w < 736\log 2/\log(7/2) < 408.
\]
The exact threshold is bracketed by
\(7^{407}<2^{1143}\) and \(7^{408}>2^{1144}\). In particular
\(d\le407At\). If a nonzero polynomial of degree r in the endpoint
with coefficients fixed in E vanishes on every compatible prime,
it must vanish on all t members of the coset. A nonzero evaluation
at an algebraic number remains nonzero at all but finitely many
places. Hence \(d\le407Ar\), even for mixed divisors.
For a nonsquare at an actual prime where \(2A\mid N-1\), the
exponent \(m/w\) must be odd since every rotation is then a square.

## Exact two-witness support

Take \(W_1=3,\ W_2=\alpha=1+u+u^3,\ u=\zeta_A^{A/8}\).
Then \((u+u^3)^2=-2\) and \(\alpha\bar\alpha=3\).
The two distinct primes above three in \(\mathbb Q(\sqrt{-2})\)
remain unramified on extending to K. Taking one prime over each,
the valuation matrix of \(3,\alpha\) is
\[
                       \begin{pmatrix}1&1\\1&0\end{pmatrix}.
\]
Enlarge E to contain A-th roots of both witnesses, an abelian
extension of K since \(\mu_A\subset K\). Let \(g=\gcd(A,d)\)
and \(T=d/g\). For each \(\gamma_j^d=W_j\), its T-th power
already belongs to E. Thus over E the joint radical group
is a subgroup of \(\mu_T^2\). If a pair \((a,b)\) annihilates
this subgroup, \(\gamma_1^a\gamma_2^b\in E\) is a d-th root of
\(3^a\alpha^b\). Apply the commuting argument directly with
\(m=d\) to this root. The two valuations imply \(T\mid a+b\)
and \(T\mid a\), so \(T\mid b\) too. The annihilator is trivial.
The group is all of \(\mu_T^2\).

Consequently the two symbols attain a Cartesian product of two
cosets, with exactly \(T^2\) points, even with further fixed
abelian data. Any Laurent polynomial identity must vanish after
combining exponent pairs modulo T and using the two fixed
values of \(X^T,Y^T\). This follows by univariate interpolation
in each variable. For example, adding the conjugate witness
gives just \(X/Y\). The same argument works for any collection
of witnesses whose prime-valuation matrix has an integral left
inverse.

## Adaptive equality decisions

Take a formal path with one or both endpoints as variables,
constants from E, free linear operations and J equality tests.
Charge h products, squares and divisions after obtaining the
endpoints. Assume the generic path rejects, so that acceptance
at a prime must depart from this path on an exceptional equality
or denominator. Identical expressions follow their equality
branch. As in the [common denominator bound](gfn_cm_points.md#one-common-denominator-even-after-branching),
one can retain all registers over one common denominator, with
total degrees at most \(2^h\) for numerators and denominator.
For each multiplication square the old denominator, and for
division multiply the denominator by the divisor numerator.
Keep all earlier factors. In particular even cancelled poles
are covered by the last denominator.

A nonzero polynomial of degree r has at most r roots on a
single coset and at most rT zeros on a two-coset grid of
side T by the ordinary polynomial grid bound. The first
exceptional event must lie on a polynomial from the generic
path. Covering all compatible primes therefore requires
\[
 t\le(J+1)2^h\quad\text{or}\quad T\le(J+1)2^h,
\]
respectively. A bound on the number of primes in a finite
window would need a different argument.

Use the binary length of \((N-1)/d\) as the initial depth
proxy, even granting the second witness at the cost of one.
Relative to \((N-1)/2\) the net reduction after h more gates
is bounded by \(\lceil\log_2(d/2)\rceil-h\). At \(J\le2^{40}\)
this is at most **72 levels** for one dense ratio and **64**
for the two fixed witnesses, including the final denominator.
These are depth comparisons under the specified cost model.
Specialized powering from a different representation and tests
whose generic path accepts require separate arguments.

## Finite controls

The [replay](gfn_abelian_endpoints.py) checks the CRT choice at
3,072 pairs \(A=2,4,\ldots,64\) in powers of two and \(1\le m\le512\).
Through \(m=31\) it checks every compatible cyclotomic exponent
and all 50,718 commuting pairs of radical phases. It also tests
every prime \(p=1+dk\) through stated limits by a segmented
sieve of k. All matching endpoints are exact field evaluations.

The initial orientation chose the first integer \(a\ge2\) with
\(z=a^k\) primitive of order d. At \(A=8,d=40,\ k\le65536\),
retain \(x=3^k\) where \(x^{d/A}=z^{d/A}\). Among 11,918 prime
positions 5,073 matched, but only the exponents 1 and 25
occurred, with counts 4,782 and 291. Two is a square in these
fields. When \(3^k\) is primitive the procedure selects three
itself. When it is imprimitive and the orientations agree, the
exponent is 25. This shows why a fixed numerical choice of lift
can lose support.

After observing that failure, start the search at five. In
each panel let \(u=z^{d/8}\), try both W and retain \(x=W^k\)
with \(x^{d/A}=z^{d/A}\). All exponents \(1\bmod A\) now
occurred in each marginal through \(k=24576\). Raising the
witness to five left exactly \(h/\gcd(h,5)\) distinct values
where \(h=d/A\).

| A | h | Primes | Three matches | Quadratic matches |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 5 | 4,808 | 638 | 575 |
| 8 | 7 | 4,339 | 555 | 544 |
| 8 | 20 | 4,339 | 564 | 543 |
| 8 | 25 | 4,265 | 556 | 479 |
| 16 | 5 | 4,549 | 287 | 264 |
| 16 | 7 | 4,162 | 254 | 244 |
| 16 | 20 | 4,133 | 261 | 266 |
| 16 | 25 | 4,082 | 255 | 229 |

For a joint check orient \(\zeta_A\) by \(3^{(p-1)/A}\)
on \(p=2\bmod3\), require the quadratic witness to have
that same A-th symbol and range over all compatible primitive
orientations of \(\zeta_d\). Stop when the grid is full or
at \(k=65536\). The checks below include repeated lifts at
one p and overlapping progressions, so they give no independent
frequency measurements. The two rows at h = 10 add a new d/A choice.

| A | h | Last k | Primes seen | Matching fields | Orientations | Pairs |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 5 | 2,452 | 571 | 40 | 160 | 25 |
| 8 | 7 | 4,325 | 880 | 52 | 312 | 49 |
| 8 | 10 | 6,812 | 1,394 | 78 | 624 | 100 |
| 16 | 5 | 1,235 | 291 | 11 | 44 | 25 |
| 16 | 7 | 6,568 | 1,222 | 32 | 192 | 49 |
| 16 | 10 | 62,887 | 10,395 | 322 | 2,576 | 100 |

## Pricing and reproduction

The [matched budget](gfn_warp_variants.md#price-sensitivity-after-the-failed-stability-check)
uses 1,570,382 primary jobs at .500088250031 conditional
discovery and proof probability. Even granting 72 free mixed
steps per paid job at 7.252794350 ms gives 9.4914 T4-days.
At 64 steps this is 8.4368 days. This isolated depth charge
omits all new preparation, probes, divisions and second-witness
work. The experiment supports 0% credited savings, 1.0000×,
and retains 112,353.623 or 125,907.976 modeled T4-years
including screening, retries, proof and replay. Supply below
the measured 44-bit screen and sustained rates remain uncertain.
The next useful test needs a relation using the literal
integer or a technique aimed directly at composite rejection.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --python 3.12 python -B -u gfn_abelian_endpoints.py
~~~

The four low-priority M4 pilots including the orientation
failure used 1.22 CPU / 2.85 wall seconds, peak RSS
27,656,192 bytes. The saved standard-library replay used
.59 CPU / .65 wall seconds, peak RSS 18,415,616 bytes.
No device time or new target prime labels. The proof and
finite calculations here use one implementation.
