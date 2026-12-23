# Choosing a point first

Drawing a uniform two-square point generates a valid direction on a
fresh [affine row](grid_affine_signs.md) without enumerating direction
classes. Its prime probability is **1.00000477504 times** that of a
uniform screened label, within \(9\cdot10^{-12}\) on the multiplier.
Requiring coprime coordinates keeps the multiplier below **1.000004782**.
These ratios concern the first label. Generating a point and proving
primality have separate costs. [Replay](grid_affine_point_rate.py)

## Sampling

Use the row parameters \(X,W,q,P,K\), with \(Y=75800000\) the screen
cutoff. Put \(L=qW/2,\ S=8L,\ a=1+4L+SK,\ b=a+SK\).
For each \(p\mid L\) choose a uniform point of norm one modulo p.
Use \((1-t^2,2t)/(1+t^2)\) for finite t with nonzero denominator,
plus \((-1,0)\) at infinity. The inverse slope is \(y/(1+x)\).
Combine the choices by CRT with \(x=1\) or \(3\bmod4\) equally likely
and \(y=2\bmod4\).

Choose a uniform tile of side \(4L\) in a square of whole tiles covering
\([0,\sqrt b)^2\). Lift the residue pair into that tile. Retry unless
\(a\le n=x^2+y^2<b\) and \(\gcd(n,P)=1\). Then
\(A=(n-1-4L)/S\) lies in \([K,2K)\). Every accepted pair has the same
probability. Every prime label has exactly one such pair, by uniqueness
of the sum of two squares for primes congruent to one modulo four.
Thus the multiplier is the number of accepted labels divided by the
number of accepted points.

## Counting at prize size

Write \(\chi(p)=(-1/p)\) for the Legendre symbol,
\(F_D=\prod_{p\mid D}(1-\chi(p)/p)\) for odd D and
\(C(D)=D/\varphi(D)\). The quarter-annulus has area \(\pi SK/4\).
There are \(2LF_L\) residue pairs modulo \(4L\), giving a main count
\(\pi K F_L/4\). For \(p\mid P\), the fraction of pairs modulo p
whose norm vanishes is
\[
 h_p=1-(1-1/p)(1-\chi(p)/p).
\]
Indeed the zero set consists of two lines for split p and the origin
for inert p. The screened main count is therefore
\(\pi K F_{LP}/(4C(P))\). Complete periods give \(K/C(P)\) screened
labels with absolute error at most P.

For a finite error bound, truncate inclusion-exclusion at orders 59
and 60. Each intersection uses tiles of side \(s=4Ld\) with
\(d\le Y^{60}\). Tiles crossing the boundary lie within \(\sqrt2s\)
of the two arcs or axes. Those strips have total area below
\(100s\sqrt X\). The relative counting error for any residue set is
below \(200s/\sqrt X<2^{-55145800}\).
Since \(\sum h_p\le2\log C(P)<3.42\), the sum of intersection
fractions is below \(\exp(3.42)\), and the two main bounds differ
by at most \(3.42^{60}/60!<2^{-165}\) times the raw main count.
Dividing by the label count gives
\[
 \left|\frac{\#\text{screened points}}{\#\text{screened labels}}
       -\frac{\pi}{4}F_{LP}\right|<2^{-145}.
\]

For a shared prime divisor \(Y<p\le2^{20000000}\) of x and y,
the same count with tile side \(ps\) gives relative mass \(1/p^2\)
up to negligible error. Such a divisor is coprime to \(2LP\).
The sum over all odd integers above Y is at most \(1/(2(Y-1))\).
For larger p there are at most \(K/p^2+1\) labels divisible by
\(p^2\), each with at most \(\tau(n)\le2^{(N+2)/26}\) points since
every prime divisor exceeds \(2^{26}\). Summing through \(\sqrt{3X}\)
and dividing by the screened point count costs less than \(2^{-1000}\).
Including all errors, the fraction lost is below \(1/(2(Y-1))+2^{-100}\).

## Checks

The replay multiplies the factors through 100,000 exactly. For each
of the remaining 4,428,906 odd wheel primes it uses the first three
logarithm terms, flooring \(2^{61}/(j p^j)\) before applying signs.
The total log error is below
\(4428906(3/2^{61}+1/100000^4)<5.81\cdot10^{-12}\).
The 512-bit factors of q change the product by less than \(2^{-492}\)
in relative terms. Arb gives \(0.9999952250\pm2.04\cdot10^{-11}\)
points per screened label.

With \(W=6\) and a single prime q, exhaustive enumeration gave one
point for each of 321,881 primes independently identified by FLINT.

| q | N | Y | Screened labels | Screened points | Coprime points | Primes |
|---:|---:|---:|---:|---:|---:|---:|
| 1,019 | 28 | 19 | 5,635 | 5,403 | 5,341 | 1,657 |
| 4,093 | 34 | 47 | 72,764 | 71,741 | 71,480 | 22,030 |
| 16,381 | 40 | 127 | 955,417 | 939,021 | 937,776 | 298,194 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_point_rate.py
~~~
