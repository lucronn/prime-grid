# Rational abscissas and the signed Frobenius test

## Result · December 23, 2026

Two necessary primality checks work at the fixed abscissa 2.
One replaces a long scalar with the structured power $H^m$
on the positive character branch. A generic implementation
still needs essentially the Euler bit length in arithmetic
gates. In the tested ladder the large scalar alone requires
at least 166,096,403 doubling and differential addition pairs.

## Two checks without choosing a square root

Use $E:y^2=x^3-x$, $K=H^m$ and
$P=(1+t)^2+(K-t)^2$ from the
[signed curve proof](gfn_family_four_dual_norm.md#why-a-prime-supplies-the-points).
At a prime P the Frobenius has the form
$\pi=1+t+(K-t)\psi$ with $\psi(x,y)=(-x,iy)$ for one
choice of $i^2=-1$. Take $Q=(2,\sqrt6)$ over the quadratic
extension. Then $\pi Q=[\chi]Q$ for $\chi=(6/P)$.
Since $P\equiv1\bmod8$ and $3\nmid P$, take $\chi=1$
for $P\equiv1\bmod3$ and $-1$ otherwise.

Write $B=K-t$ and $L=t+1-\chi$. Multiplying
$[L]Q+[B]\psi Q=O$ by $\psi$ gives
$[B]Q=\psi[L]Q$. Thus for projective abscissas
$(X:Z)=x([L]Q)$ and $(U:V)=x([B]Q)$ require

$$
UZ+VX=0.
$$

Alternatively $[K+1-\chi]Q=(1+\psi)[L]Q$. Addition
on E gives $x((1+\psi)R)=-i(x(R)^2-1)/(2x(R))$.
With $(R_0:R_1)=x([K+1-\chi]Q)$ require

$$
(2R_0XZ)^2+(R_1(X^2-Z^2))^2=0.
$$

The projective formula sends the origin and the point
$(0,0)$ to infinity, as required. A zero pair is invalid.
Each check discards sign information. Either failure rules
out primality, and a pass still needs a certificate.

## The cost of a structured scalar

At target height $|t|/K<1/1000$ by the two embedding
bounds in the [signed grid](gfn_family_four_sign_units.md).
Both $B^2$ and $(K+1-\chi)^2$ exceed $.99P$.
The [existing ladder](gfn_family_four_dual_norm.py)
uses one doubling and one differential addition per bit
after the leading one. On E at abscissa 2 their displayed
formulas together cost five squares and six products per
bit, ignoring small constants. A 166-million-bit scalar
therefore already costs more than 1.82 billion such
operations before evaluating the smaller scalar.
Using $[H^m]$ as a composition of $[H]$ requires m
applications. Squaring H during scalar construction does
not double the endomorphism degree in a single operation.

### Even a balanced endomorphism split has large degree

Suppose fixed endomorphisms g and h give the nonidentity
comparison $x(gQ)=x(hQ)$ on **every** point of
$G=\ker(\pi-[\chi])$. The group G is covered by the two
subgroups killed by $g-h$ and $g+h$. If both are proper,
adding elements exclusive to each contradicts the cover.
Thus one nonzero difference or sum kills G. Its degree is
at least $|G|=P+1-2\chi(1+t)\ge(\sqrt P-1)^2$ since
$\pi-[\chi]$ is separable. The degree parallelogram
identity now gives

$$
\max(\deg g,\deg h)\ge (\sqrt P-1)^2/4.
$$

An endomorphism induces a rational map on x of the same
degree by commuting with the degree-two x projection.
The [common-denominator argument](gfn_cm_points.md#one-common-denominator-even-after-branching)
shows that t products, squares or divisions starting from
a variable x and constants give rational degree at most
$2^t$. Thus even one branch needs at least **332,192,805**
charged gates to compute its generic map. This statement
covers endomorphism splits on the whole character group.
A formula specific to the single input 2 could evade the
bound. The ladder counts above apply directly to that input.

## Reproduction

The [check](gfn_family_four_sign_cmtest.py) used $m=4,8$,
$1\le s\le12$, primitive $1\le a\le6$, $1\le b\le5$,
even $sa$, both signs and the original Hasse size condition.
FLINT proved 29 primes among 204 positive-character inputs
and 43 among 318 negative-character inputs. Both tests and
the Euler check agreed on all 522 cases. These reduced
observations establish no prime-yield or device saving.

Use the [one-thread environment](gfn_family_four_flags.md#reproduction).

~~~sh
probe gfn_family_four_sign_cmtest.py
~~~

One low-priority M4 thread used 1.11 CPU / 1.14 wall
seconds with 80,592,896 bytes peak RSS.

The publication replay checked the projective pair
validity separately for each test and reproduced all
counts and the degree bound in .96 CPU / .98 wall
seconds.
