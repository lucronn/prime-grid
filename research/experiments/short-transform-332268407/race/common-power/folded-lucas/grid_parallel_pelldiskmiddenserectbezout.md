# One fixed product counts primitive pairs on every grid

A single product of two series gives the exact prime bit at every
position on the [smooth rectangle](grid_parallel_pelldiskmiddenserectangle.md).
This replaces the [26 layers of square corrections](grid_parallel_pelldiskmiddenserectprimitive.md)
by two extra variables. On 1,638 small labels the result corrected
all 46 errors in ordinary representation parity.

I tried using much shorter periods and changing the inner region to
a rectangle. The resulting rejection test kept all 153 primes and
rejected **661 of 666 composites** on a separate panel. The test
still needs the outer representations. Looking for them by scanning
the ordinate takes over \(2^{166096403}\) iterations per prize
label. Direct prime testing was faster even in the small experiments.

[One-thread replay](grid_parallel_pelldiskmiddenserectbezout.py) ·
[Earlier tests by levels](grid_parallel_pelldiskmiddenserecttrit.md)

## A Bézout equation with a uniform cutoff

Let \(n=24L+1\) and use \(x,y>0,\ x^2+3y^2=n\).
Then \(x\) is coprime to six and \(y\) is divisible by four.
For each offset \(k^2\le18L\) count integral pairs satisfying
\[
           xu+3yv=k,\qquad u^2+3v^2\le18L .
\]
Writing \(g=\gcd(x,y)\), the answer is **\(g[g\mid k]\)**.
Indeed \(\gcd(x,3y)=g\), so solvability requires and suffices that
g divide k. A step between solutions is \((3y/g,-x/g)\).
The integer \(r=xv-yu\) changes by \(-n/g\) at each step. Since
\[
             n(u^2+3v^2)=k^2+3r^2,
\]
the allowed interval is exactly \(|r|\le(n-1)/2\) on the integers.
Its squared endpoint before rounding is
\(n(n-1)/4-k^2/3\), between \((n-1)^2/4\) and \((n+1)^2/4\),
strictly below the latter. Thus the interval contains g complete
periods of the progression.

Use the formal series
\[
 \begin{aligned}
 A&=\sum_{\substack{x>0,\ (x,6)=1\\ u\in\mathbb Z}}
          X^{(x^2-1)/24}Y^{u^2}Z^{xu},\\
 B&=\sum_{\substack{w>0\\v\in\mathbb Z}}
          X^{2w^2}Y^{3v^2}Z^{12wv},\qquad
 C_L(k)=[X^L Y^{18L} Z^k]\frac{AB}{1-Y}.
 \end{aligned}
\]
At fixed X and Y degrees the dependence on Z is a finite Laurent
polynomial. Setting \(y=4w\) gives
\[
      C_L(k)=\sum_{x^2+3y^2=n,\ x,y>0} g[g\mid k].
\]
At \(k=1\) this counts just primitive representations. By the
[Eisenstein allocation](grid_parallel_pelldiskmiddenserectprimitive.md#primitive-pairs-give-the-prime-bit)
their number is \(2^{\omega(n)-1}\) at every grid label. All prime
divisors split and no grid label is a proper prime power, so
\[
       C_L(1)\bmod2=[n\text{ prime}].
\]
For any \(n=1\bmod24,\ n>1\) outside the grid, discard perfect powers first.
Any inert prime divisor forces both coordinates divisible by that
prime, giving zero primitive pairs. A prime in this class splits.
Thus the test remains exact on this broader panel.

At every [survivor after trial division](grid_parallel_pelldiskmiddenserectcatalog.md)
the whole range \(1\le |k|\le2^{28}\) gives the same integer as
\(k=1\), since no nontrivial g can divide k. Outside the screen an
example is \(4753=7^2\cdot97\). The coefficients at 0, 1 and 7 are
9, 2 and 9. There are three positive representations with gcds
1, 1 and 7.

For the grid, \(L=2^{166096403}3^{104795164}16^i81^j\). Put
\(F=\sum_{h\ge0} C_h(1)q^h\) over the binary field. Taking sections
\(U_bF=\sum_{h\ge0}[q^{bh}]F\,q^h\) for the 26 address bits gives
the same [shared count and address procedure](grid_parallel_pelldiskmiddenserectprimitive.md#summing-every-address-without-a-mask).
For example, apply \(1+U_b\) for each
\(b=16^{2^r},81^{2^r}\) with \(0\le r<13\). The coefficient at
\(2^{166096403}3^{104795164}\) is then the parity of the entire
grid's prime count. The product and sections specify a query.
Computing F at the required precision remains open.

## Which shorter periods preserve primes?

Write \(M=n-1=3t^2,\ t=2^{a/2}3^{(b-1)/2}\).
Cauchy–Schwarz gives
\(|xu+3yv|\le\sqrt{3nM/4}<M-1\) for \(n\ge25\).
Thus reading \(1\bmod M\) in the Z variable is exact.
Shortening this period arbitrarily can even lose primes. For
\(n=193\) the count changes from one to four at period 64.

Instead choose \(m=3tf\) with \(f=1,2,3,4,6,8,9\).
Keep the ellipse above or replace it by the box
\[
                 |u|\le3t/2,\qquad |v|\le t.
\]
Count \(xu+3yv=1\bmod m\) in the chosen region for every positive
representation and sum. **An even sum proves compositeness.** At a
prime the only outer pair is \((1,t)\). The congruence forces
\(u=1\bmod 3t\), hence \(u=1\), and then \(f\mid v\). The permitted
v form a symmetric set containing zero, of odd cardinality.
All seven periods use at most 166,138,758 bits each throughout the
grid. The full M has at least 332,192,813 bits.

For the box, each outer pair needs only two floor sums. Let
\(h=\gcd(x,m)\). Since every prime dividing m divides \(6t\) and
n is coprime to \(6t\), we have \(\gcd(3y,h)=1\).
Choose the least \(v_0\ge-t\) solving \(3yv_0=1\bmod h\). Use
\(v=v_0+jh\le t\) for \(j\ge0\). With \(d=m/h\), define
\[
 r_j=(x/h)^{-1}\left((1-3yv_0)/h-3yj\right)
\]
using any integer inverse modulo d. For \(R=3t/2\) the contribution is
\[
 \sum_j\left(1+\left\lfloor\frac{R+r_j}{d}\right\rfloor+
                \left\lfloor\frac{R-r_j}{d}\right\rfloor\right).
\]
The Euclidean algorithm evaluates each sum of floors of affine
arguments in \(O(\log m)\) arithmetic steps. On the smooth grid
\(f=1\) reduces exactly to ordinary parity. Here \(x\) is a unit
modulo \(3t\), so each v admits one u. Neither endpoint can occur
since \(3\mid R\). This contributes \(2t+1\) per outer pair.

## Checks

The direct product joins exponents of Z before inspecting any target
labels. On the 1,638 non-power integers \(n=73\bmod120\) through
196,608 it matched direct gcd checks and FLINT, with 555 primes.
A broader comparison covered all 8,044 non-powers above one congruent
to one modulo 24 in the same range, including 2,172 primes. All
matched FLINT. A further 509 offset counts agreed with the gcd formula. One run
took 12.22 ms for the product including off-panel coefficients and
0.132 ms for FLINT on the selected integers.

Direct enumeration at 21 smaller labels checked the full cyclic
counts against the second method, and the box counts against the
floor sums. Dividing M by 2, 3, 4, 6, 8, 12 or 16 changed the prime
bit on 6, 8, 3, 6, 9, 7 or 9 labels respectively. These trials used
\(4\mid t,\ 4\le t\le210,\ t=\pm2\bmod5\), excluding perfect powers.

The separate short-period panel uses positive multiples of 12 below
24,576 with \(t=\pm2\bmod5\). Each row counts composites remaining
after all factors through the indicated column. All primes survived.

| t interval | Region | Primes | Composites | 1 | 2 | 3 | 4 | 6 | 8 | 9 |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 12–3,071 | Ellipse | 24 | 78 | 44 | 22 | 10 | 4 | 3 | 2 | 1 |
| 3,072–6,143 | Ellipse | 25 | 78 | 48 | 27 | 12 | 6 | 2 | 2 | 0 |
| 12–3,071 | Box | 24 | 78 | 8 | 4 | 1 | 0 | 0 | 0 | 0 |
| 3,072–6,143 | Box | 25 | 78 | 7 | 1 | 1 | 1 | 0 | 0 | 0 |
| 6,144–24,575 | Box | 104 | 510 | 53 | 36 | 21 | 14 | 11 | 7 | 5 |

The five composites surviving all seven box checks have the following
divisors. A separate direct sum verified 10,000 signed floor sums.

| t | n | Divisor |
|---:|---:|---:|
| 8,448 | 214,106,113 | 13 |
| 12,948 | 502,952,113 | 2,221 |
| 15,588 | 728,957,233 | 919 |
| 16,848 | 851,565,313 | 19 |
| 22,728 | 1,549,685,953 | 997 |

The two smaller panels together took 296 ms with the ellipse and
23.4 ms with the box. The largest box panel took 244 ms against
0.221 ms for FLINT. These timings include finding the outer pairs.
Once all outer pairs are known, one can test primality by counting
them directly. Applying this method before forming the pairs would
require a separate fast evaluation of the series.

On 35 smooth controls \(t=2^i3^j\le160000,\ i\ge2,\ j\ge1,\ i+j\)
odd, the seven primes passed both the base-five proof and FLINT.
One of 28 composites passed ordinary parity,
\(1+3\cdot23328^2=7^2\cdot33318097\). The box counts for the first
three factors were 139,971, 69,987 and 46,658. The third rejected it.
The broader panel's rejection rate cannot be extrapolated to the
much deeper sieve at prize size.

## Can a few frequencies reproduce the exact window?

Fix any primitive outer pair at prize size. Suppose
\(W(k)=\sum_{\nu=1}^D c_\nu z_\nu^k\) over a field with all
\(z_\nu\ne0\), with \(W(1)\ne0\) and \(W(k)=0\) for every
\(|k|>2^{28}\) attained in the ellipse. These are termwise
requirements on a projection. They allow arbitrary weights inside
the central band. Then **\(D>2^{166096405}\)**.

Start at the permitted solution for \(k=1\). In the scaled coordinates
\((u,\sqrt3v)\) the ellipse is a disk of radius \(R=3t/2\).
Let \(a\ge b\) be the absolute coordinates. Along the larger coordinate
toward and through zero there is length \(a+\sqrt{R^2-b^2}\ge R\).
An integral step has length at most \(\sqrt3\), so we have
\(J=\lfloor\sqrt M/2\rfloor\) steps. Each changes k by the same
nonzero integer. From step \(2^{28}+2\) through J all values of W
are zero. Combine equal mode ratios on this progression. For d
remaining modes, d consecutive samples have a Vandermonde matrix
with distinct nonzero nodes, times an invertible diagonal matrix.
Thus D successive zeros would force \(W(1)=0\), and
\(D\ge J-2^{28}>2^{166096405}\).

For the exact coefficient at the known pair \((1,t)\) the bound
is stronger. Let \(S=\{i+3tj:0\le i<t,\ 0\le j\le t/2\}\).
For every difference of members of S, one plus that difference
is attainable since \(|u|\le t,\ |v|\le t/2\) suffice.
The matrix \(W(1+s-s')\) is a nonzero multiple of the identity
when the weight selects only 1. Each mode has rank one, so
\(D\ge |S|>M/6>2^{332192810}\).
That pair can be subtracted explicitly. The first bound applies
to any other primitive pair as well. Neither bound rules out a
calculation using cancellations only after summation.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectbezout.py
~~~
