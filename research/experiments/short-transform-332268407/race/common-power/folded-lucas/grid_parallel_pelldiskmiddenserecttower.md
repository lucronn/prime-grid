# A simultaneous radical for an entire ring-class orbit

A second layer reaches every smooth conductor in the
[previous construction](grid_parallel_pelldiskmiddenserectspecial.md).
First adjoin roots of unity, then take one radical. Its conjugates
give an entire cyclic orbit by evaluating one polynomial. In a small
example the [replay](grid_parallel_pelldiskmiddenserecttower.py) recovered
all 64 class roots in four groups of 16, with one radical and one
table per group. Their reductions matched an independent calculation
of the integer class polynomial.

I chose a conductor that works for **all** the current rectangle's
prime labels. To force it uniformly using simultaneous radical equations
over the original field enlarged by smooth roots of unity, the following
bounds apply.

* For one radical, constructing the radicand by ordinary binary field
  arithmetic from inputs of logarithmic height at most 332,277,508 bits
  takes at least **83,069,341 layers**. Powers of roots of unity may be
  supplied free.
* If each radicand has logarithmic height at most 332,277,508 bits,
  at least **1,538,322 radicands** are needed together. Their orders
  can be chosen independently and made arbitrarily large with primes
  two and three.

These are bounds on algebraic representatives. Direct modular
evaluation, additional nested noncyclotomic radicals, or a construction
valid only at isolated candidates can fall outside them. The small
experiment checks the orbit reconstruction with its coefficients
already obtained. No prize-scale candidate was classified.

## A conductor chosen for the size of the grid

Let \(K=\mathbf Q(\sqrt{-3})\). Write \(R_f\) for the ring class
field over K of the order \(\mathbf Z+2f\mathcal O_K\), with
\(f=2^a3^b\). Recall from the
[projective group and intersection calculations](grid_parallel_pelldiskmiddenserectspecial.md#the-full-single-layer-of-radicals)
that \(E=R_{12}=\mathbf Q(\zeta_{24},\sqrt[3]2)\).
For any smooth m and \(f=12m\) we have
\[
 \operatorname{Gal}(R_f/E)\cong C_m,\qquad
 R_f\cap E(\mu_\infty)=E.
\]
Here \(\mu_\infty\) denotes all roots of unity. For \(q>3\) prime,
complete splitting in \(R_f\) is equivalent to \(q=u^2+3f^2v^2\)
for integral u and v.

Take \(m=2^{83048000}3^{13485}\). Then \(m>2^{83069373}\).
On the [rectangle](grid_parallel_pelldiskmiddenserectangle.md),
\(n=1+3t^2\) with \(t=2^{a/2}3^{(b-1)/2}\),
\(a\ge166096406\), \(b\ge104795165\). Thus \(f\mid t\) and
\[
           3f^2 > 2^{166138754}>\sqrt n .
\]
Every prime label splits completely in \(R_f\). Conversely forcing
every prime divisor to split proves primality. Also \(m\mid n-1\),
so a prime label supplies the required m-th roots of unity.

## One radical and its inverse transform

Set \(L=E(\zeta_m)\), and let \(\sigma\) generate
\(\operatorname{Gal}(LR_f/L)\). This group is cyclic of order m.
The normal basis theorem supplies \(X\in LR_f\) for which the m
conjugates are linearly independent over L. Form
\[
  Y_j=\sum_{k=0}^{m-1}\zeta_m^{-jk}\sigma^k(X),\qquad
  Y=Y_1,\quad A=Y^m .
\]
In fact any X with \(Y\ne0\) suffices. Then
\(\sigma Y_j=\zeta_m^jY_j\), so \(A\in L\), \(LR_f=L(Y)\) and
\(b_j=Y_j/Y^j\) lies in L. The whole orbit follows from
\[
        \sigma^k(X)=\frac1m\sum_{j=0}^{m-1} b_j(\zeta_m^kY)^j .
\]
The single equation \(Y^m=A\), together with a degree-one reduction
of L, forces splitting in \(R_f\) away from bad primes. Specifically,
at an unramified prime splitting in L where m and A are units, a
root in the residue field implies trivial Frobenius on Y. The roots
are distinct there. The radicand must be available at that prime.
The inverse transform would also need its coefficient table or a way
to evaluate the corresponding polynomial implicitly.

## Cost of every simultaneous set of radicals

Allow \(L=E(\zeta_N)\) for any smooth N divisible by m. Take
nonzero \(A_1,\ldots,A_r\in L\), and let
\[
 M=L(B_1,\ldots,B_r),\qquad B_i^{d_i}=A_i,\qquad d_i\mid N.
\]
We ask that almost every rational prime admitting the equations
simultaneously at a degree-one reduction of L split completely
in \(R_f\). All orders, constants and the field L may depend on
the target size. This uniform requirement implies \(LR_f\subset M\).
Indeed an automorphism fixing M in a common finite Galois closure
occurs as Frobenius at infinitely many primes, choosing the prime
upstairs to give the specified element by Chebotarev. Its restriction
to M supplies a degree-one reduction of all the displayed equations.
It must fix \(R_f\) by the requirement. This argument allows any
fixed finite list of exceptional primes.

Write \(h(x)\) for the absolute logarithmic Weil height in bits. Then
\[
 \boxed{\displaystyle
 m\ \le\ \prod_{i=1}^{r}
    \min\{d_i,\ \max(1,\lceil20r h(A_i)\rceil)\}.}
\]

### Uniform height gap in the orbit field

The prime five is unramified throughout \(LR_f\). It is inert in
K, and over the rationals the ring class extension has conjugation
acting by inversion. Consequently Frobenius at five on \(R_f\)
always lies in the conjugation coset and squares to the identity.
On \(\zeta_N\) its square acts by exponent 25. These restrictions
specify the same automorphism \(\tau\) of \(LR_f\) at every place
above five.

For \(x\ne0\) in \(LR_f\) outside the roots of unity, \(x^{25}-\tau x\)
is nonzero by iteration. At each place above five its absolute value
is bounded by
\[
  5^{-1}\max(1,|x|)^{25}\max(1,|\tau x|).
\]
For integral x this is reduction by Frobenius. For \(|x|>1\), we have
\(|\tau x|=|x|\ge5\) by unramifiedness. At other places omit \(5^{-1}\)
and use an additional factor two at archimedean places. The product
formula with normalized local weights gives
\[
          h(x)\ge\frac{\log_2(5/2)}{26}>\frac1{20}.
\]
In particular a single primitive radical Y above has \(h(A)>m/20\).
The height gap also applies to ratios of carefully chosen products of
roots, even when the roots individually lie outside \(LR_f\).

### Packing the simultaneous exponents

The abelian group \(\operatorname{Gal}(M/L)\) has separating
characters \(g\mapsto gB_i/B_i\). They generate its full character
group by finite abelian duality. Pull back the m characters of
\(\operatorname{Gal}(LR_f/L)\). For each character k choose an
exponent vector \(0\le a_{ki}<d_i\) representing it. Then
\(X_k=\prod_i B_i^{a_{ki}}\) lies in \(LR_f\), since the character
is trivial on \(\operatorname{Gal}(M/LR_f)\).

For distinct k and j, \(X_k/X_j\) is outside L. It cannot be a
root of unity since \(LR_f\cap E(\mu_\infty)=L\). Thus
\[
 \frac1{20}< h(X_k/X_j)
       \le\sum_i h(A_i)\left|\frac{a_{ki}}{d_i}-\frac{a_{ji}}{d_i}\right|.
\]
Partition coordinate i of the unit cube into
\(\max(1,\lceil20r h(A_i)\rceil)\) equal half-open bins.
Two vectors in one box would give an upper bound of at most
\(1/20\), which proves the product bound by counting the nonempty
coordinate bins.

At \(H=332277508\), let \(r_0=\lceil83069373/54\rceil=1538322\).
If \(r<r_0\) and all radicands have height at most H, the product
is bounded by \(2^{54r}\) because \(20Hr_0<2^{54}\), too small.
For one radicand of height above \(m/20\), a binary arithmetic
circuit using addition, subtraction, multiplication and division
has output height at most \(2^d(H+1)-1\) at depth d, by the height
inequalities. As \(20(H+1)<2^{33}\), the stated depth bound follows.

## A higher-layer example over 433

Set \(m=16\), so \(f=192\) lies outside the previous single-layer
tower since \(192\nmid288\). The calculation uses
\(\mathbf F_{433}[w]/(w^{16}+5)\) and \(\zeta_{16}=151\) in the base
field. The prime 433 equals \(1+3\cdot12^2\) and is one modulo 48,
so it splits completely in L. Its ring class above \(R_{12}\) has
order 16 at \(R_{192}\) since repeated squaring of
\(1+12\sqrt{-3}\) increases the second coordinate's binary valuation
by exactly one per step. Thus its Frobenius supplies the generator
\(\sigma\) used in the finite-field example.

To generate sample X values, start at the 2-isogeny edge \(r=-16\)
from \(j=0\). For six rounds use both signs of
\[
       v^2=r+64,\qquad s=(v-8)^2/(v+8),\qquad r\leftarrow s.
\]
The endpoint is \(X=(r+256)^3/r^2\).
[Edge recurrence](grid_companion_cmshort.md#the-two-product-recurrence)

FLINT constructed the integer class polynomial of discriminant
\(-3\cdot128^2\) independently. Its 64 distinct roots after reduction
matched the 64 endpoints. These invariants belong to \(R_{64}\);
adjoining E gives \(R_{192}\), since the simultaneous projective
kernels impose the least common multiple of 64 and 12. The replay
used \(X\mapsto X^{433}\) for the orbit action. Each of the four
orbits gave \(Y_1\ne0\). The four reduced values of A were
141, 263, 168 and 206. The coefficients \(b_j\) reduced to the
base field, and the inverse transform returned every orbit member.
The run took 0.017 CPU seconds. These radicands are nonsquares at
433, consistent with Frobenius having full order 16 there.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserecttower.py
~~~
