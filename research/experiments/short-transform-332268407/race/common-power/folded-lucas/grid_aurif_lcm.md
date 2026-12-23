# Common powers on the signed quartic grid

The [6,902,298 survivors](grid_aurif_pixels.md) require at least
**147,424,646,819,518 bits** in a common multiple of their shortened
exponents and **466,979,011,303,067 bits** in a common multiple of
their moduli. These bounds allow all repeated factors to be removed.
A single full-grid binary power using these common multiples would
write a minimum of 58,372,376,412,884 bytes per squaring under a
fixed-width, one-write-per-step model. At 320 GB/s that alone takes
over **852,748,344 years**. The estimate applies to that explicit
powering scheme. [Replay](grid_aurif_lcm.py) · [T4 specifications](https://www.nvidia.com/en-us/data-center/tesla-t4/)

## Order and local overlap

Write
\[
 T=\pm2^{625a}5^{625b+312},\quad
 N=f(T)=25T^4+25T^3+15T^2+5T+1,\quad
 E=(N-1)/6250=|T|\,|H(T)|/1250 ,
\]
where \(H(X)=5X^3+5X^2+3X+1\). The [size proof](grid_aurif_tower.md)
gives \(|T|\ge 2^A,\ A=83{,}048{,}224\). Thus
\(\log_2|H(T)|>3A+2\), \(\log_2 N>4A+4\), and
\(\log_2(|T|/1250)>A-11\).

The predicted right-hand side of the tower test has order 6,250
at each prime divisor of \(N\). Raising that comparison to \(L/E\)
preserves its full order exactly when \(\gcd(L/E,10)=1\). Since
\(H(T)\) is coprime to 10,
\[
 v_2(E)=625a-1,\qquad v_5(E)=625b+308.
\]
Hence a common \(L\) preserves the full predicted order for everyone
only at identical \((a,b)\), leaving at most the two signs. The
cost estimate grants the use of a common exponent even when the
proof would require extra work.

For distinct inputs \(T,U\), write \(U/T=u/v\) in lowest terms,
\(v>0\), and \(h=\log_2\max(|u|,v)\). Then
\[
 g=\gcd(H(T),H(U))\mid (u-v)
 (5u^6+7u^4v^2+4u^3v^3+7u^2v^4+5v^6).
\]
Indeed \(v^3(H(U)-H(T))=(u-v)T G(T)\), where
\[
 G(X)=5(u^2+uv+v^2)X^2+5v(u+v)X+3v^2.
\]
Since \(T\) is a unit modulo \(g\), the quotient
\(g/\gcd(g,u-v)\) divides both \(H(T)\) and \(G(T)\). Their polynomial
resultant is 25 times the displayed sextic. The factor 25 is a unit
modulo \(g\). The sextic is positive by \(u^6+v^6\ge 2|u^3v^3|\).
Its coefficient sum is 28 and \(|u-v|\le 2^{1+h}\), so
\(\log_2 g<6+7h\). At \(U=-T\) the displayed multiple has
absolute value 40 and \(g=1\).

For a group of \(m\) signed inputs, the valuation of a product minus
the sum of all pairwise minima is at most the maximum valuation.
The smooth part is coprime to every cubic value. Consequently
\[
 \log_2\operatorname{lcm}_i E_i >
 A-11 + m(3A+2) - \sum_{i<j} c_{ij},
\]
where \(c_{ij}=0\) for opposite signs of one cell, and otherwise
\(c_{ij}=6+7h_{ij}\). The whole grid has \(h\le625(37{,}834+511)\)
by the displacement bound below. The horizontal and diagonal steps
multiply the magnitude by \(2^{625}\) and \(40^{625}<2^{3327}\).

| Pair | Signed pairs on mask | Lower bound on log₂ LCM |
|---|---:|---:|
| Any distinct pair | 23,820,855,389,253 | 413,578,180 |
| Opposite signs, same cell | 1,670,125 | 581,337,561 |
| Horizontal step (1,0) | 5,509,793 | 581,333,180 |
| Diagonal step (3,1) | 5,692,849 | 581,314,266 |

On the 32 consecutive cells starting at \((132858,8)\) horizontally,
the 32 surviving signed inputs give a lower bound of 8,033,432,365.
On the 32 cells from \((132863,6)\) in direction \((3,1)\), the
36 survivors give 8,904,134,705. These are examples drawn from the
saved mask.

## Bounding repeated prime powers across the full grid

Take a list of integers \(Y_i\), either the cubic magnitudes or the
moduli. A layer \(p^e\) contributes weight \(\log_2 p\), and its
multiplicity is the number of entries divisible by \(p^e\).
Let \(D_j\) be the sum of weights for layers with multiplicity at
least \(j\). Then \(D_1=\log_2\operatorname{lcm}_i Y_i\), and
\(\sum_j D_j=\sum_i \log_2 Y_i\).

Partition the parameter grid in the coordinates \((i,b)\) into \(k\)
boxes of width at most \(w\) and height at most \(r\), where
\[
 a=132876-\lfloor b\log_2 5\rfloor+i,\qquad
 k=\lceil512/w\rceil\lceil16295/r\rceil .
\]

- **Cubic.** There are at most three roots modulo each relevant
  \(p^e\). For \(p\ne2,5,7\) this follows by simple lifting since
  the discriminant is \(-140\). At 7 the roots are 1 and 4, and only
  the simple root 4 lifts to 49. The primes 2 and 5 are excluded.
  More than \(3k\) hits give two in the same box with the same
  \(T\bmod p^e\). They occupy distinct cells since opposite signs
  differ by a unit. Their displacement \((s,d)=(\Delta a,\Delta b)\)
  satisfies \((2^s5^d)^{1250}=1\bmod p^e\) after squaring the ratio.
- **Modulus.** Since \(f(T)f(-T)=\Phi_5(5T^2)\), every layer dividing
  \(f(T)\) has \((5T^2)^5=1\bmod p^e\). Opposite signs at a single
  cell are coprime because their difference is \(10T(5T^2+1)\) and
  \(5T^2\) has order 5 modulo every prime divisor. More than \(k\)
  hits therefore give two different cells in one box with
  \((2^s5^d)^{6250}=1\bmod p^e\).

Orient a displacement so \(d>0\), or \(d=0,s>0\). Writing
\(2^s5^d=X/Y\) in lowest terms, each such layer divides the nonzero
integer \(X^z-Y^z\) for \(z=1250\) or \(6250\) respectively. For
each displacement the sum of distinct layer weights is at most
\(z\log_2\max(X,Y)\), including repeated powers of the same prime.

When \(d=0\), summing this log height before multiplying by \(z\)
costs at most \(F(w-1)\), where \(F(t)=t(t+1)/2\). For
\(1\le d<r\), put \(C_d=\lceil d\log_2 5\rceil\), obtained exactly
from the bit length of \(5^d\). The possible values of \(s\) are
contained in \([-C_d-w+1,-C_d+w]\). The log height is at most
\(\max(C_d,C_d+s,-s)\). Summing over that interval gives
\[
 B(w,r)=1250\left[F(w-1)+\sum_{d=1}^{r-1}
 \left(2wC_d+F(w-1)+F(\max(0,w-C_d))\right)\right].
\]
Thus \(D_{3k+1}\le B\) for the cubic and \(D_{k+1}\le5B\) for the
moduli. The replay keeps the smallest available upper bound as \(j\)
increases, using each distinct balanced partition size on each axis.
The count of survivors is the only mask detail needed for these
whole-grid inequalities.

| List | Lower bound on sum of logs | Retained layers \(j\le t\) | Upper bound on \(\sum_{j>t}D_j\) |
|---|---:|---:|---:|
| Cubic | 1,719,670,785,060,852 | 6 | 835,122,904,143,750 |
| Modulus | 2,292,894,389,284,200 | 3 | 891,957,355,375,000 |

Subtract the tail and divide by \(t\), since each retained \(D_j\)
is at most \(D_1\). The cubic LCM divides the exponent LCM. The
fixed-width cost counts one squaring per exponent bit after the
leading bit and uses 365-day years.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_aurif_lcm.py
~~~
