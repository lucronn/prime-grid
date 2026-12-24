# How much of the signed candidate's predecessor is known?

## Result · December 23, 2026

For every one of the 7,064,788 signed candidates in the
[weighted grid](gfn_family_four_sign_units.md), the entire
part of $P-1$ supported on the small input height H is
below **$2^{71,437,089}<P^{0.21505}$**. This includes extra
powers of primes already in H. It falls short of both a
square-root Pocklington threshold and a cube-root threshold.
The [two-curve proof](gfn_family_four_dual_norm.md#certificate)
uses different information. It remains available.

Write $[z]_d$ for the product of the full prime powers
of $|z|$ at primes dividing d. This analysis covers the
specified support. Primes outside H might also divide
$P-1$. Determining their contribution is a separate question.

## Identities

Take $m=2^{22}$, $\alpha=s(a+b\sqrt2)$ with $(a,b)$
primitive and positive, $sa$ even. Put $\delta=2$ for
even a and 1 otherwise. Set

$$
\begin{aligned}
\beta&=\alpha/(s\sqrt\delta)=U+V\sqrt2, &
\beta^m&=A+B\sqrt2,\\
F&=(\delta s^2)^{m/2}, &
H&=s^2|a^2-2b^2|,\\
K&=H^m=F^2(A^2-2B^2), &
t&=2\sigma F B.
\end{aligned}
$$

Here $(U,V)=(a,b)$ for odd a or $(b,a/2)$ otherwise.
U is odd and the pair is primitive. A is odd and
$\gcd(A,B)=1$, since modulo each odd prime the quadratic
algebra is a field or a product of two fields and the
image of $\beta$ is nonzero. The predecessor is

$$
P-1=K^2+2t(1-K+t).
$$

Every prime of $2s$ occurs in F with exponent at least
$m/2$. For such a prime, $1-K+t$ is a unit and $K^2$ is
divisible by $F^4$. The bound below gives $[B]_{2s}<2^{222000}$,
so the valuation of $2t$ is strictly smaller than that of
$K^2$. Consequently

$$
[P-1]_{2s}=4F[B]_{2s},\qquad
\nu_2(P-1)=\nu_2(F)+24+\nu_2(V).
$$

### Analytic bound on the inherited support

Let $A_j$ be the real coordinate of $\beta^j$.
Repeated squaring gives $B=2^{22} V\prod_{j=0}^{21}A_{2^j}$.
Every real coordinate is odd. If an odd prime $\ell\mid s$
divides $A_{2^j}$, both images of $\beta$ are units modulo
$\ell$. Otherwise the vanishing trace at that power forces
both images to vanish, contradicting primitivity. The ratio
$\beta/\bar\beta$ has order exactly $2^{j+1}$ in one of
the split fields or in the norm-one subgroup of the quadratic
field. Its order divides $\ell-1$ or $\ell+1$. Hence this
prime occurs in at most one real coordinate and
$2^j\le(\ell+1)/2$.

Write $R=1087000$, $H_0=833544587590$ and let $r>w$ be
the absolute embeddings of $\alpha$. Since $r<R$ and
$rw\ge H_0$, the gap satisfies
$2s\sqrt\delta\le r-w<R-H_0/R$. Thus $s\le160084$ and
$s\sqrt\delta<160085$. Also $H<4s^4$ forces $s>675$.
Both embeddings of $\beta$ have magnitude below $R/s$.
The sum of $\ell+1$ over distinct odd primes of s is
at most $s+1$, by multiplying the distinct primes and
using $u+v+2\le uv+1$ for $u,v\ge3$. Counting V once gives

$$
[B]_{2s}\le 2^{22}(R/s)^{(s+3)/2}<2^{222000}.
$$

The logarithm of the middle expression increases over
the given interval since $\log(R/s)>1+3/s$ there.
The resulting analytic bound is $[P-1]_{2s}<2^{72750000}$.

## Extending to every prime of H

The [replay](gfn_family_four_sign_support.py) reconstructs
all 3,532,394 geometries using the [independent census](gfn_family_four_sign_recount.py).
On odd primes of s, the radical coefficient of
$(a+b\sqrt2)^m$ differs from B by a power of two. A gcd
of that coefficient with the odd part of s therefore
identifies every relevant odd prime. The valuation at
two follows from the identity above.

Put $g=|a^2-2b^2|/\delta$, which is odd. If an odd
$\ell\mid g$ lies outside s then $\alpha$ has split
images zero and $2sa$ modulo $\ell$. Thus t is a unit,
$2t^2\equiv(2sa)^{2m}$, and a hit on either sign requires
$\ell\mid d=\gcd(g,(2sa)^{2m}-2)$. This d is coprime
to $2s$. Since $d^{16}\mid K$, the extra supported
part is obtained from $1+t$ modulo $d^{16}$.

For either gcd tag d, equality of the gcds at $d^{15}$
and $d^{16}$ certifies the full supported part. An
unsaturated valuation would strictly increase the gcd.
Every check passed. The array operations use 64-bit
unsigned integers and all input coordinates and small
moduli are below $2^{22}$. The prime-power checks use
arbitrary precision. In the following table the second
row counts a geometry if either sign has an extra part.

| Odd excess | Geometries where present | Largest multiplier |
| --- | ---: | ---: |
| On s, beyond F | 1,696,318 | 81,450,625 |
| On g, outside s | 326,120 | 2,430,481 |

The largest $\delta s^2$ is 17,957,072,016. Including
the power of two, the largest $[P-1]_H/F$ is
11,195,821,508,788,224. Combining these two maxima
gives the reported upper bound. They may occur on
different rows.

The maximum $\nu_2(P-1)=71303192$ occurs only at
$(sa,sb)=(131072,655360)$. Here $s=2^{17}$ and
$(a,b)=(1,5)$. The plus sign was already eliminated
by 167772161 and the minus sign by 10871635969, both
below $2^{34}$.

## What this buys on the two curves

If P is prime, the [Frobenius formulas](gfn_family_four_dual_norm.md#why-a-prime-supplies-the-points)
give the largest full rational torsion orders on the
two curves as

$$
D_1=\gcd(t,K)=2F[B]_{2s},\qquad
D_2=\gcd(t-K,FA)=F\gcd(A,1+\sigma FB).
$$

Here full order D means both independent D-torsion
directions are rational. For the first identity,
$\gcd(B,A^2-2B^2)=1$ and every supported valuation in
$2B$ fits inside F. For the second, reduce
$2\sigma B-F(A^2-2B^2)$ modulo A and use
$\gcd(A,2B)=1$. Hence $D_1=[P-1]_{2s}/2$ and
$[D_2]_H=F$. Neither of these supported orders clears
the single-curve Hasse threshold $D>P^{1/4}+1$.

Every prime $\ell$ in the extra part $D_2/F$ is
coprime to H. Since $\ell\mid A$, the embedding ratio
has order $2m$ and $\ell\equiv\pm1\bmod 2m$. Also
$FB\equiv-\sigma$ implies $H^m\equiv-2\bmod\ell$,
so $-2$ is a square. This excludes the negative class,
leaving $\ell\equiv1\bmod 2^{23}$ at the target m.
The extra part can occur. At $m=16$, $(a,b,s)=(5,1,306)$
and $\sigma=-1$, FLINT proved the 674-bit candidate
prime and $D_2=2593F$. The bound here applies to the
H-supported contribution only.

## Consequence for an Euler screen

For $D=[P-1]_H$, the exponent $(P-1)/D$ still has more
than 260 million bits. Computing a power with that
exponent would leave a D-th-root-of-unity test at a
prime. Raising the result to D restores the original
Fermat exponent. No cheaper membership test follows
from these identities. The [Gaussian one-witness proof](gfn_gaussian_norm.md#certificate-and-distinctness)
requires a much larger dyadic part relative to its
candidate. These results justify no timing or yield credit.

## Reproduction

Use the [one-thread environment](gfn_family_four_flags.md#reproduction).

~~~sh
probe gfn_family_four_sign_support.py
~~~

The small controls compared 1,728 signed cases at
$m=32,64$ with exact integers before the target census.
One low-priority M4 thread used 7.23 CPU seconds and
7.24 wall seconds with 159,645,696 bytes peak RSS on the
final replay. Earlier checks reproduced the same maxima.

The publication replay reproduced the 1,728 small
checks, the 674-bit prime control and all census maxima.
The bound in bits was 71,437,088.9852010559 to the
shown precision. The run used 8.42 CPU / 8.87 wall seconds.
