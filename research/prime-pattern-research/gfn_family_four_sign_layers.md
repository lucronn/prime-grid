# Four early powers and every signed rotation

## Result · December 23, 2026

The [eight-sign experiment](gfn_family_four_sign_octants.md)
tested one early state in the base-three Euler computation.
At every prime in the [signed grid](gfn_family_four_sign_units.md),
allow the base to vary while keeping its **entire power-of-two
projection** equal to that of three. Look at the signs for
all 33,554,432 rotations at the early state and at its next
three squares. Of 134,217,728 signs, **83,886,080 are free**.
Every regular assignment of these bits occurs. Exact product
identities recover all the others, including at composites.

This excludes a guaranteed rejection based solely on a missing
nonzero sign pattern under those assumptions. The theorem
varies the base at one fixed prime. The actual base three
selects one word, and its distribution across signed candidates
remains open. No prime-yield estimate or time saving follows.

## The signed quotient and the two possible base signs

Set $S^2=2$, $\alpha=x+yS$, $m=2^{22}$, $r=8m$,
$X=\alpha^m$, $G=X^2+\sigma SX+1=u+wS$ and $P=u^2-2w^2$.
Work in $R=\mathbb Z[S]/(S^2-2,G)$, of order P.
The other sign gives $G(X^2-\sigma SX+1)=X^4+1$.
Thus $\omega=\alpha$ satisfies $\omega^{r/2}=-1$
and has exact order r in R and in every residue field.
The [progression argument](gfn_family_four_dual_norm.md#the-integer-and-its-progression)
gives $P\equiv1\bmod r$ and $3\nmid P$.

For composite inputs R can have characteristic smaller than P.
An explicit multiplicative symbol handles this without choosing
one scalar root modulo P. Set $g=\gcd(u,w)$, $L=P/g^2$,
$s=-(u/g)/(w/g)\bmod L$, and define

$$
\chi_R(c+dS)=
  \left(\frac{c^2-2d^2}{g}\right)
  \left(\frac{c+ds}{L}\right)
$$

using Jacobi symbols, with denominator one giving one.
The primitive pair $(u/g,w/g)$ gives $\gcd(w/g,L)=1$
and $s^2=2\bmod L$. The first factor uses the multiplicative
norm modulo g. The second uses evaluation at s modulo L.
Both maps respect reduction by G. On rational inputs this is
$(c/P)$, including zeros. At prime P, $g=1$ and the second
map identifies R with the prime field. These statements also
fix the orientation when the opposite sign of G is used.

Write $P-1=2^v h$ with h odd and $\epsilon=(3/P)$.
Quadratic reciprocity gives $\epsilon=+1$ at $P=1\bmod3$
and $-1$ at $P=2\bmod3$. At a prime restrict the base b by

$$
      b^h=3^h,\qquad z=\epsilon b^{2^{v-1}} .
$$

The restriction fixes the full dyadic projection. In particular
$b^{(P-1)/2}=\epsilon$, so $z^h=1$ for either sign.
Write H for the order-h subgroup. The possible b form $3H$.
Exponentiation by $2^{v-1}$ permutes H, so the map from the
allowed b to z is a bijection onto H. Equivalently $z=t^{2^v}$
with $t\ne0$, each z having exactly $2^v$ preimages.

## Which rotations are free?

At exponent e read all signs
$C_{e,a}=\chi_R(z^e-\omega^a)$, $0\le a<r$.
Use a finite set E of positive exponents less than P, containing
$e/2$ whenever it contains an even e. At every even e,

$$
       C_{e,2a}=C_{e/2,a}C_{e/2,a+r/2},
       \qquad 0\le a<r/2 .
$$

This is the difference of two squares in R, including at a
composite and even for a zero sign. Keep all indices on odd
rows and only odd indices on even rows. Let $n_e$ be their
counts, r and $r/2$ respectively. Write

$$
       k=\sum_{e\in E}n_e,\qquad
       D=2^v\sum_{e\in E} e n_e .
$$

At a prime each retained observation is the character of
$t^{2^v e}-\omega^a$. Each polynomial has simple nonzero
roots. Every nonempty product of distinct retained polynomials
has a simple root, as follows.

* Choose a selected factor whose exponent $e=2^j d$ has
  the largest odd part d. Over an algebraic closure, choose a
  root with odd part of its order exactly d. This is possible
  by multiplying a power-of-two order root by a primitive
  d-th root of unity.
* For that root to vanish on a second factor, d must divide
  its odd part. Maximality forces the same d. At different j
  with this d, vanishing on the lower row forces an even
  rotation index on the higher row by squaring. This index
  was discarded. At equal j the rotation index is unique.

For any prescribed vector of k signs, let N count the nonzero
t giving that vector with every queried argument nonzero.
Expand the sign indicators $(1\pm\chi)/2$ over the prime
field. The multiplicative Weil bound on each nonempty product
is at most its degree times $\sqrt P$ by the simple-root
argument. Each retained polynomial occurs in half the subsets.
Deleting $t=0$ and all roots costs at most $D+1$. All omitted
zeros are covered by the product identities. Hence

$$
       \left|N-\frac{P}{2^k}\right|
         \le \frac{D}{2}\sqrt P+D+1 .
$$

The number of admissible **bases** yielding the vector is
$N/2^v$. Positive counts for every vector establish the claim
for arbitrary Boolean rules and adaptive reading of these signs.
Zeros have a separate test. At a prime $z^e=\omega^a$ requires
$a=0$ since h is odd. On a power-of-two row it also forces
$z=1$. No zero frequency at target size has been measured.

## How many rows fit?

At 100 million digits $\log_2\sqrt P>166096403$.
On the full [valuation census](gfn_family_four_sign_support.md),
$v\le71303192$. For $\ell$ consecutive rows starting at 1 and
doubling, $k=(\ell+1)r/2$ and $D=2^v r2^{\ell-1}$.
The table subtracts $k+\lceil\log_2 D\rceil$ from 166,096,403.
A positive margin M gives relative count error below $2^{-M}$.
A negative margin leaves the question open.

| Upper v | Exponents | Free signs | Margin in bits |
| ---: | --- | ---: | ---: |
| 71,303,192 | 1, 2, 4, 8 | 83,886,080 | 10,907,103 |
| 71,303,192 | 1, 2, 3 | 83,886,080 | 10,907,103 |
| 71,303,192 | 1 through 16 by doubling | 100,663,296 | −5,870,114 |
| 2,097,185 | 1 through 128 by doubling | 150,994,944 | 13,004,242 |
| 2,097,185 | 1 through 256 by doubling | 167,772,160 | −3,772,975 |

The last two rows concern the [odd-scale slice](gfn_family_four_sign_octants.md#cost-and-supply).
The two successful full-grid choices are separate tests.
The cubic choice has $D=5r2^v$. Including all four dyadic
rows and the cubic row together exceeds the full-grid bound.

## Small checks

The [replay](gfn_family_four_sign_layers.py) enumerated every b
satisfying the literal projection at four auxiliary primes
verified by trial division. It separately powered all nonzero
field elements and checked every image multiplicity against
$2^v$. A quadratic-residue table and
sampled direct Jacobi computations agreed. Both menus attained
every regular word in each field. The first two fields satisfy
the positive lower bound. The other two give checks beyond
its sufficient range.

| Field | Base sign | r | Words per menu | Counts per word for 1, 2, 4, 8 | Counts per word for 1, 2, 3 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 300,007 | −1 | 2 | 32 | 4,618–4,737 | 4,588–4,800 |
| 300,299 | +1 | 2 | 32 | 4,597–4,792 | 4,599–4,761 |
| 200,117 | −1 | 4 | 1,024 | 25–72 | 24–71 |
| 200,029 | +1 | 4 | 1,024 | 25–72 | 24–76 |

For the signed quotient the first rectangle and two extra
noncyclic cases lacked a positive-character prime. Add the
existing positive-character controls $(x,y,m,\sigma)=(24,9,8,-1)$
and $(30,3,8,-1)$ from the [rotation panel](gfn_family_four_sign_rootgate.md).
The resulting 100 reduced inputs include 14 negative-character
primes, one positive-character prime and six noncyclic quotients.
All 32,320 signs respected change of representative by G and
every doubling identity held, including 154 zero observations.
Direct Euler powering independently checked the signs on primes.
On all six noncyclic cases g was prime. The two evaluations at
the opposite roots of two modulo g reproduced the norm symbol.

Use the [one-thread environment](gfn_family_four_flags.md#reproduction).

~~~sh
probe gfn_family_four_sign_layers.py
~~~

One low-priority M4 thread used 1.86 CPU / 1.89 wall seconds
on the initial complete check. The final replay with image
multiplicities and both local roots took 1.79 CPU / 1.81 wall
seconds and 105,693,184 bytes peak resident memory.
Development extra. No accelerator or target test.
