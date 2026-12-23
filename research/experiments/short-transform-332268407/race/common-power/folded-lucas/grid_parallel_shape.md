# A Gaussian grid with two lines per split prime

A recursive sieve screened **1,048,576 distinct prize-size candidates**
through two million in **37.1 to 43.1 ms** on one low-priority Apple
CPU thread, including construction of the primes and line equations.
Scanning those same lines one row at a time took 204.2 to 230.8 ms
including setup. The two methods gave identical masks in every run.
There are **116,708 unresolved positions** on this grid.
[Native sieve](grid_parallel_shape.cpp) · [Proof checks and replay](grid_parallel_shape.py)

The speedup concerns screening. The grid differs from the product
grid in both labels and proof arithmetic. Two sets of 12,288 reduced
labels produced 628 primes on this grid and 631 on an affine control.
There is no demonstrated improvement in prime density.

## Coordinates and proof

Take \(0\le x,y<1024\) with
\[
 m=166096406,\quad R=2^m,\quad u=3+6x,\quad v=1+6y,\quad
 A=1+Ru,\quad B=2^{m/2}v.
\]
The Gaussian norm is
\[
 N=A^2+B^2=R^2u^2+R(2u+v^2)+1 .
\]
Both \(u^2+1\) and \(2u+v^2\) are below \(2^{26}\). Recovering the
two base-R digits of \((N-1)/R\) determines positive u and then
positive v, proving uniqueness. The bounds
\(2^{2m+3}<N<2^{2m+26}\) put all the labels above \(10^{100000000}\).
We have \(v_2(N-1)=m,\ N\equiv17\bmod24\).

Each label satisfies the deterministic criterion
\[
 N\ \text{prime}
 \quad\Longleftrightarrow\quad
 \gcd(A,v)=1 \quad\text{and}\quad
 B\,3^{(N-1)/4}\equiv-A\bmod N .
\]
For a prime, \(A+iB\) is a primary Gaussian prime. It reduces to
\(1-i\) modulo three since \(m/2\) is odd. As in the
[quartic sign calculation](grid_parallel_roottower.md#the-square-on-the-grid),
the quartic symbol of three reduces to \((1-i)^2=i\bmod3\).
In the field modulo \(A+iB\) this says \(3^{(N-1)/4}=-A/B\).
A common prime of A and v would have square dividing N. The sieve
through two million already rules this out on the remaining labels.

Conversely the gcd makes B a unit modulo N. Squaring the test gives
the ordinary Euler value minus one. At each prime divisor p the
order of three is then divisible by R. The following argument shows
that the resulting congruence \(p\equiv1\bmod R\) rules out a composite
even though \(R<\sqrt N\).

## A shorter supplied witness

Take any \(\lceil(2m+26)/3\rceil\le s\le m\) and put
\(Q=2^s,\ c=2^{m-s}\). The smallest usable s is **110,730,946**.
For a supplied z it suffices to verify
\[
             \gcd(A,v)=1,\qquad Bz^{2^{s-2}}\equiv-A\bmod N.
\]
This forces \(z^{2^{s-1}}=-1\bmod N\), hence \(Q\mid p-1\) at each
prime divisor p. A composite splits as
\((1+Q a)(1+Q b)\) with \(a,b>0\) since \(N=1\bmod Q\).
Comparing with the known expression for N gives
\[
                a+b+Q ab=c(2u+v^2)+Q c^2 u^2 .
\]
Here \(c(2u+v^2)<Q\) and \(c^2u^2+1<Q\) by the choice of s.
Thus \(ab\le c^2u^2\) and \(a+b\le ab+1<Q\).
Both digits must agree separately. Their discriminant would be
\[
              (a-b)^2=c^2 v^2(v^2+4u),
\]
impossible because \(v^2+4u\equiv5\bmod8\). This also proves
sufficiency for the ordinary Euler criterion with \(s=m\).

At a prime one can take \(z=3^{(N-1)/Q}\bmod N\). Producing z by this
route still requires all the prefix arithmetic preceding the shorter
verification. The sieve and the proof have different costs.

## Two lines and a recursive enumeration

Two and three never divide a label. At \(p\equiv3\bmod4\) an odd
prime divides the norm exactly when it divides both A and v. This
gives a single pair of congruences, and no hits for \(p>6139\).
At \(p\equiv1\bmod4\), take \(i_p^2=-1\bmod p\) and
\(\tau=2^{-m/2}\bmod p\). The two lines are
\[
 x\equiv a y+b\bmod p,\qquad
 a=\pm i_p\tau,\qquad b=(a-\tau^2-3)/6\bmod p .
\]
These follow by solving \(1+Ru=\pm i_p 2^{m/2}v\).
The implementation finds \(i_p\) by raising trial bases to
\((p-1)/4\) until their square is minus one.

Write S for the side. On a line with \(p>S\) retain
\(0\le x<S,\ 0\le y<H\), initially \(H=S\). Reverse y and adjust
the offset when needed to obtain \(0<a\le p/2,\ 0\le b<p\).
The zero-wrap part \(x=ay+b\) is immediate. The remaining wrap
counts t satisfy \(1\le t\le T=\lfloor(a(H-1)+b)/p\rfloor\).
The first admissible y for each t and its x are
\[
 y_0=\lceil(tp-b)/a\rceil,\qquad x_0=(b-tp)\bmod a .
\]
For \(a\le S\), each t supplies at least one hit. Emit consecutive
values until x leaves the strip or y reaches H. For \(a>S\) there
is at most one hit per t. Find exactly the valid t by recursing on
\[
                x\equiv(-p)(t-1)+(b-p)\bmod a ,
                \qquad 0\le t-1<T .
\]
The modulus at least halves, coprimality preserves a nonzero slope,
and unrolling gives \(y=(x+tp-b)/a\) before undoing reversal.
Thus each line needs logarithmically many frames plus output work,
with at most one inverse step per preceding frame for each emitted
point. Small primes use ordinary row scans in both implementations.

## Measurements and controls

The native code used four rotations per build. Each table row gives
the setup and median marking times in milliseconds. The final ratio
charges the same setup once to each method.

| Build | Setup | Row scan | Recursive | Marking ratio | With setup |
|---|---:|---:|---:|---:|---:|
| 1 | 28.939 | 201.839 | 14.166 | 14.25× | 5.35× |
| 2 | 24.349 | 179.854 | 12.776 | 14.08× | 5.50× |
| 3 | 24.072 | 195.810 | 15.088 | 12.98× | 5.615× |

There were 149,238 line or inert-prime records, 653,987 recursive
frames and 2,241,264 point visits, including repeated visits.
A control checked individual lines through 4,096 at \(m=30\).
A second control evaluated the original norm directly at 64 prize-size
positions against a separate prime sieve. The survivor ID digest uses
sorted \(1024x+y\) as little-endian unsigned 32-bit integers.

~~~text
a1e973d6474033e03ba5558b6ec82174c9aca3e4656a81d0d617121d1df08f2f
~~~

For uniformly independent x and y residues, the local survival
fraction at a split prime is \((1-1/p)^2\), since the two lines
intersect once. At an inert prime it is \(1-1/p^2\). Dividing their
product through two million by ordinary affine survival over the same
primes above three gives **0.954879261**. This local calculation does
not measure prime frequency among actual survivors.

At each reduced m, 64 positions per axis were spread across the full
coordinate range. The control used
\(1+2^{2m}(1+6(1024^2+1024x+y))\).
All primality classifications came from FLINT and matched independent
Euler checks. Every Gaussian label also matched the signed test both
directly and through the shorter supplied witness.

| m | s | Gaussian primes | Gaussian survivors through 251 | Control primes | Control survivors through 251 |
|---:|---:|---:|---:|---:|---:|
| 26 | 26 | 233 | 1,163 | 218 | 1,229 |
| 30 | 29 | 209 | 1,160 | 192 | 1,214 |
| 34 | 32 | 186 | 1,172 | 221 | 1,247 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u grid_parallel_shape.py
~~~
