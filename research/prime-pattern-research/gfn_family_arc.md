# Can the eighteen-prime arc remove more fourth-twist screen positions?

The [eighteen-term run](prime_thirteen_arcs.md) comes from

$$
f(x)=14\,825\,233+31\,996x-43x(x-1)
    =-43x^2+32\,039x+14\,825\,233.
$$

Every integer input avoids zero modulo every prime through 41.
For the [fourth twist](gfn_family_four_twist.md), set
$N=2^{21}$, $m=4N=2^{23}$, $z=|f(x)|$, $C=4z^4$ and $P=C^N+1$.
An entire position $q$ can be skipped by a polynomial identity
if $P$ has no root in $x$ modulo $q$. Here all eligible primes
below $2^{46}$ have roots. The literal arc supplies just **9,859**
distinct radices in the current geometry before screening.

## Why every eligible prime through 46 bits has roots

The argument also works for the smaller powers of two tested below.
If an odd prime $q$ divides $P$, then $C$ has order $2N$.
Thus $q\equiv1\bmod 8$, two has a square root and
$C=(\sqrt2 z)^4$ in the field. Consequently $2m\mid q-1$.
Conversely at each such prime the equation in $z$ is

$$
z^m=-2^{-m/2}.
$$

Multiplying $z$ by $\sqrt2$ gives the $m$-th roots of $-1$.
The allowed residues form one coset $z_0H$ of the subgroup of
order $m$ in $\mathbf F_q^\times$. All are nonzero. The coset
is closed under negation, so the sign of $f(x)$ has no effect.

Let $f(x)=ax^2+bx+c$ be any quadratic taking integers to integers,
$\Delta=b^2-4ac$, and $\chi$ the quadratic character with
$\chi(0)=0$. Its coefficients have denominators dividing two by
finite differences. Suppose $a\Delta\ne0$ in the field. Counting
the preimages of each $z$ by its quadratic discriminant gives

$$
R_q=\#\{x\bmod q:P(x)=0\bmod q\}
   =m+\sum_{z\in z_0H}\chi(\Delta+4az).
$$

Write $r=(q-1)/m$. Expand the indicator of $z_0H$ on the nonzero
field elements as $r^{-1}\sum_{\psi^r=1}\psi(z/z_0)$.
Substitute $y=-4az/\Delta$ in each sum. Up to a factor of absolute
value one the result is the Jacobi sum
$\sum_{y\ne0}\psi(y)\chi(1-y)$. For the principal character its
value is $-1$, and for $\psi=\chi$ it is $-\chi(-1)$.
Every other sum has magnitude $\sqrt q$ by the Jacobi sum formula
$J(\psi,\chi)=G(\psi)G(\chi)/G(\psi\chi)$ and the magnitude
$\sqrt q$ of each nontrivial Gauss sum. Hence

$$
|R_q-m|\le\frac{2+(r-2)\sqrt q}{r}<\sqrt q.
$$

In particular $R_q>0$ for $q\le m^2$. At the 32-bit cut even the
weaker bound puts $R_q$ strictly between 8,323,072 and 8,454,144.
This pertains to whole residue fields. A restricted list of
integer inputs can still miss those residues.

For the literal arc, $a=-43$ and $\Delta=3\,576\,437\,597$.
All eligible $q$ exceed 43. If $q$ divided $\Delta$, the positive
quotient would be at most 213 and congruent to
$\Delta\equiv2\,890\,589\bmod 2^{24}$, which is impossible.

### Exceptional reductions

* If $a=0$ modulo $q$ and $b\ne0$, the linear map gives $m$ roots.
  If both vanish, the constant gives $q$ roots or zero according
  as $c$ belongs to the coset or lies outside it.
* If $a\ne0$ and $\Delta=0$ modulo $q$, complete the square.
  The coset lies in one square class since $r$ is even.
  There are $2m$ roots if $\chi(a)=\chi(z_0)$ and zero otherwise.

For a nonzero rational discriminant only a few such exceptions
can be engineered within the current geometry. Let $L=589\,405\,034\,240$
and $U=640\,080\,325\,293$ be the limits on $z$ derived below.
Assume at least three distinct inputs $s<t<u$ have $|f|\le U$.
The two adjacent secant slopes $d_1,d_2$ have magnitude at most
$2U$. The identities

$$
a=\frac{d_2-d_1}{u-s},\qquad
f'(t)=\frac{(u-t)d_1+(t-s)d_2}{u-s}
$$

give $|a|\le2U$ and $|f'(t)|\le2U$. Thus
$|\Delta|=|f'(t)^2-4af(t)|\le12U^2$.
The nonzero integer $4\Delta$ has magnitude at most
$48U^2<2^{85}$. At most three distinct primes exceeding $2^{24}$
can divide it. Every exceptional reduction with zero roots
requires such a divisor, including the constant case.

## What happens above the finite bound?

For a fixed rational quadratic with $a\Delta\ne0$, the relative
natural density of eligible primes with **zero** roots is exactly
$2^{-m}$. At $m=2^{23}$ its base-ten logarithm is about
$-2\,525\,222.63$. The argument uses the following square classes.

Take a primitive $2m$-th root of unity $\zeta$ and
$K=\mathbf Q(\zeta)$. The roots $z_j=\zeta^{2j+1}/\sqrt2$ for
$0\le j<m$ form one Galois orbit. Indeed $2z_j^2$ generates the
$m$-th cyclotomic field, which contains $\sqrt2$ since $8\mid m$.
Then $z_j$ generates $K$. Its Galois group has order $m$, a power
of two.

The elements $\delta_j=\Delta+4az_j$ have independent classes
in $K^\times/K^{\times2}$. To see this, the binary space of
relations is invariant under the Galois group. If nonzero, it
has even cardinality. Every orbit of size greater than one
has even size, so besides zero a fixed relation must exist.
Transitivity forces that relation to use every index. Yet

$$
\prod_j\delta_j
 =\Delta^m+2^{3m/2}a^m
 =(\Delta^{m/4})^4+(2^{3m/8}a^{m/4})^4.
$$

This positive rational is nonzero, and all the classes are
therefore defined. Fermat's theorem that two nonzero fourth
powers cannot sum to a square applies after clearing denominators.
The two summands also have distinct even 2-adic valuations,
$m v_2(\Delta)$ and $3m/2+m v_2(a)$, so the sum cannot be twice
a rational square. The only quadratic subfields of $K$ are
$\mathbf Q(i)$, $\mathbf Q(\sqrt2)$ and $\mathbf Q(\sqrt{-2})$,
as follows from the three index-two subgroups of
$(\mathbf Z/2m\mathbf Z)^\times$. These exhaust the ways a positive
rational can become a square in $K$. The fixed relation is impossible.

Thus $E=K(\sqrt{\delta_0},\ldots,\sqrt{\delta_{m-1}})$ has
Galois group over $K$ consisting of all $2^m$ independent sign
choices. It is Galois over $\mathbf Q$ since the radicands are
permuted. Eligible primes split in $K$. Outside finitely many
ramified primes and primes of bad reduction, Frobenius over $K$
has a positive sign at precisely those indices where $\delta_j$
is a square in the residue field. Conjugation permutes the signs.
Chebotarev's density theorem applied to the union of classes with
$j$ positive signs gives conditional density
$\binom mj/2^m$ for $R_q=2j$. In particular the all-negative
pattern has the stated density.

This is a limit for fixed $f$ and $m$ as the prime cutoff goes
to infinity. It gives **no numerical frequency bound at 84 or
85 bits** and cannot certify which positions to skip there.
The finite character estimate runs out at 46 bits. Neither
statement predicts individual candidate primality after screening.

## Supply in the current radix interval

Use the [existing field-product constraint](gfn_family_four_twist_check.py)
with $Q$ the product of the first eleven fields in descending order.
The exact integer endpoints are

$$
L=\left\lceil(\mathrm{LOW}/4)^{1/4}\right\rceil,\quad
U=\left\lfloor\left(\min(\mathrm{HIGH},\sqrt{Q/5450})/4\right)^{1/4}\right\rfloor.
$$

The width $W=U-L$ is 50,675,291,053. The vertex of the literal
arc is at $32\,039/86$ with value $\Delta/172<21\,000\,000$.
Only the negative band can contribute. Completing the square yields

$$
10\,068\,826\le |86x-32\,039|\le10\,492\,730
$$

by taking the ceiling and floor of $\sqrt{\Delta+172L}$ and
$\sqrt{\Delta+172U}$. This gives $-121\,635\le x\le-116\,707$
and $117\,452\le x\le122\,381$, respectively 4,929 and 4,930
inputs. Equal values at distinct integers would require their
sum to be $32\,039/43$, which is nonintegral.

For **any one integer-valued quadratic** the same geometry admits
at most **405,316** distinct $|f(x)|$ values. Negate $f$ if
necessary to take $a>0$ and write $k=2a$, a positive integer.
On one side of the vertex the inverse image of one band of width
$W$ has length at most $\sqrt{2W/k}$. If both bands occur, the
minimum of $f$ is at most $-L$. The positive band then has length
at most $\sqrt{2(U+L)/k}-\sqrt{4L/k}$ on that side, since the
difference of square roots decreases as the vertex moves lower.
Each interval contains at most its length rounded down plus one
integer. Both length bounds decrease with $k$.

* For $k=1,2$, write $f(x)=kx(x-1)/2+Bx+c$ with $B$ integral.
  Reflection $x\mapsto1-2B/k-x$ preserves integer inputs and values,
  so one side suffices. The two bounds at $k=1$ give at most
  $318\,357+32\,657=351\,014$ distinct values.
* For $k\ge3$ count both sides using $k=3$. The bound is
  $2(183\,803+18\,855)=405\,316$.

If $\Delta=0$ over the rationals, all nonzero values have one
absolute square class $d$ and are $d j^2$ for a fixed positive
squarefree integer $d$. At $d=1$ there are
$\lfloor\sqrt U\rfloor-\lfloor\sqrt{L-1}\rfloor=32\,323$ choices.
For $d\ge2$ the length bound $(\sqrt U-\sqrt L)/\sqrt2+1$ is smaller.

The [fourth-twist price comparison](gfn_family_four_twist.md#proof-and-pricing)
requires 1,546,119 jobs even at equal rates. One quadratic falls
short before any losses. Combining many quadratics would require
new inventory, overlap and screen-cost measurements. At the
compiled arithmetic premium the host screen ratio would need to
fall from 1.6056234 to 1.23682, a 22.97% reduction. The root
calculation supplies no measured reduction.

## Reproduction

The [C11 check](gfn_family_arc.c) takes every prime
$q=1+2mt\le m^2$ for the four reduced exponents. It directly
squares $(4z^4)$ to power $N$ at every residue, then looks up
every input of each polynomial. It checks the sharper Jacobi
bound with integer arithmetic. Neither $a$ nor $\Delta$ of
the arc vanishes in any of the 89 fields.

| N | m | Fields | Inputs per polynomial | Arc roots | Minimum at q | Maximum at q | Square hits | Square misses |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 64 | 8 | 13,704 | 531 | 58 at 1,153 | 78 at 1,409 | 4 | 4 |
| 32 | 128 | 13 | 121,613 | 1,690 | 118 at 11,777 | 146 at 7,681 | 6 | 7 |
| 64 | 256 | 24 | 780,312 | 6,073 | 224 at 50,177 | 274 at 15,361 | 17 | 7 |
| 128 | 512 | 44 | 4,937,772 | 22,584 | 470 at 95,233 | 562 at 133,121 | 24 | 20 |

For each field the controls $qx^2+x+1$, $qx^2+qx+z_0$ and
$qx^2+qx+q$ gave $m,q,0$ roots respectively. Here $z_0$ is the
least positive coset representative. The last two columns count
fields where $x^2+q$ had $2m$ or zero roots. Replacing its leading
coefficient with the least positive nonsquare reversed all results.
The 35,120,406 polynomial evaluations took 0.07 CPU seconds,
0.26 wall seconds and 1,998,848 bytes peak resident on one
low-priority M4 thread, excluding compilation.

~~~sh
clang -std=c11 -O2 -Wall -Wextra -pedantic gfn_family_arc.c -o /tmp/gfn-arc-check
nice -n 19 /usr/bin/time -l /tmp/gfn-arc-check
~~~

The following Python checks use integer arithmetic for field
selection, both endpoints, the literal arc and the two width
bounds. The far-band floor comparison squares only nonnegative
quantities.

~~~python
from math import isqrt, prod

fields = [q for q in range(1_103_626_241, 810_024_960, -(1 << 19))
          if all(q % d for d in range(3, isqrt(q) + 1, 2))]
assert len(fields) == 64
Q = prod(fields[:11])
low, high = ((256*d)**4 for d in (3256033567, 3536515888))
L = isqrt(isqrt((low-1)//4)) + 1
U = isqrt(isqrt(min(high, isqrt(Q//5450))//4))
assert (L, U) == (589405034240, 640080325293)
W = U-L
assert 48*U**2 < 2**85
assert isqrt(U) - isqrt(L-1) == 32323
delta = 32039**2 + 172*14825233
assert delta == 3576437597 and delta % 2**24 == 2890589
lo = isqrt(delta+172*L-1) + 1
hi = isqrt(delta+172*U)
assert (lo, hi) == (10068826, 10492730)
assert (-((hi-32039)//86), (32039-lo)//86) == (-121635, -116707)
assert (-((-lo-32039)//86), (32039+hi)//86) == (117452, 122381)

def within_far_width(k, n):
    s = 2*W - k*n*n
    return s >= 0 and s*s >= 16*k*n*n*L

for k, near, far in [(1, 318356, 32656), (3, 183802, 18854)]:
    assert isqrt(2*W//k) == near
    assert within_far_width(k, far)
    assert not within_far_width(k, far+1)
~~~
