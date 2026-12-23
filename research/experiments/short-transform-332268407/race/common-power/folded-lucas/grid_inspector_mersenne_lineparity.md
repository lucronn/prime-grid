# A minimum disjoint cover for the Mersenne lines

The [line sweep](grid_inspector_mersenne_lines.md) can select an
entire direction before lifting its square root. Every point then has
exactly one direction, so recovery uses only two integer divisions
for each sign of W. A second reduction generates the positive
constants directly in disjoint progressions.

At \(m=8\) these changes reduce 13,231 primitive directions to
9,667. For exponents 37 through 47 they reduce 45,902 lines to
22,374 with all 42 points recovered once. The dimension of the outer
loop is still exponential. Among masks depending only on the
direction and required to count every odd slope once modulo two,
the number of selected directions is minimal.
[Replay](grid_inspector_mersenne_lineparity.py)

## Slope classes

Let \(B=2^m,\ m\ge2\). Take odd residues t modulo \(B^2\), identifying
opposites, for \(B^2/4\) classes. The directions are positive coprime
odd pairs \(u,v<B\). Define
\[
 \ell=\lceil\log_2\max(u,v)\rceil,\qquad
 S(u,v)=\{t:tu=\pm v\bmod 2^{m+\ell}\}.
\]
This set has \(2^{m-\ell}\) classes. Level zero is \((1,1)\)
and level one is empty.

Every class occurs. Among the \(B+1\) distinct multiples
\(0,t,\ldots,Bt\bmod B^2\) there is a circular gap of length
at most \(B^2/(B+1)<B\). Hence \(b t=\pm a\bmod B^2\) with
\(0<a<B\), \(1\le b\le B\). Equality \(b=B\) would force \(B\mid a\).
Divide \((b,a)\) by its gcd g, with \(h=\nu_2(g)\). The reduced
pair is odd on both sides and the congruence holds modulo
\(2^{2m-h}\), sufficient since \(\ell\le m-h\).

Consider two different directions with levels \(i\le j\).
A shared class forces the determinant or the sum of cross products
to be divisible by \(2^{m+i}\). The determinant has smaller absolute
value and cannot vanish by primitivity. If \(j<m\) the sum is
strictly less than \(2^{m+i}\) as well. Thus only level m can overlap
another direction, and the sum in this case must be exactly
\(2^{m+i}\). In particular all lower sets are disjoint and each
top set consists of a single class.

## Selecting the top directions without a point

Keep all lower directions. For a top direction \((u,v)\), a partner
\((a',b')\) of level i satisfies \(u b'+v a'=2^{m+i}\).
Multiplying its entries by \(2^{m-i}\) gives
\[
                        u b+v a=B^2 .
\]
The bottom direction gives \(a=b=B\) precisely for \(u+v=B\).
Discard the top direction then. When \(u+v<B\) keep it.
Every other partner would require \(0<a,b<B\).

For \(u+v>B\) test the largest \(a<B\) satisfying
\(a=B^2 v^{-1}\bmod u\). It is positive and minimizes
\(b=(B^2-va)/u>0\). If \(b\ge B\), keep the direction.
Otherwise this interior solution is unique. Two solutions ordered
by a would differ by at least u in a and at least v in b in the
opposite direction. The first would give
\[
 B^2=u b+v a < uB+v(B-u)=B^2-(B-u)(B-v),
\]
which is impossible.

Conversely any interior solution has
\(\gcd(a,b)=2^h\) since that gcd divides \(B^2\).
The reduced pair has level exactly \(m-h\). A smaller level
would make the reduced sum strictly smaller than \(2^{2m-h}\).
Thus when \(a,b\) are even there is a lower partner and we discard
the top direction. When both are odd the two top directions cover
the same class. Keep the one with lexicographically smaller
\((\max,\min)\). The sorted pairs are distinct since neither
\(2uv\) nor \(u^2+v^2\) can equal \(B^2\) modulo four.

This rule also preserves simultaneous transposition of all directions.
For a recovered point, \(t=y/x\bmod B^2\) belongs to the chosen
direction exactly when the appropriate relative sign makes
\(2^{m+\ell}\mid W=uY-vX\).
The two relative signs cannot both work. Reversal of both signs
then makes \(C=uX+6vY>0\) uniquely. Conversely the congruence for C
and the norm equation force \(2^{m+\ell}\mid W\).
Keeping integral
\[
                 X=(uC-6vW)/D,\quad Y=(vC+uW)/D,
                \qquad D=u^2+6v^2,
\]
therefore recovers each positive point once, including \(W=0\)
when its sign is tried only once. Toggling the output for
\(\gcd(X,Y)=1\) gives the [exact prime bits](grid_inspector_mersenne_multiorbit.md#primitivity-without-replaying-a-hit).

## Size and optimality

Let \(c_i\) count all directions at level i. The number of top
directions retained and the total retained are
\[
 T_m=B^2/4-\sum_{i<m}2^{m-i}c_i,\qquad
 R_m=T_m+\sum_{i<m}c_i.
\]
Each class outside the lower sets needs one top direction.
Each disjoint lower set needs at least one direction even for
an XOR cover. The selection attains both minima. Counting all odd
pairs at lower levels bounds their coverage by
\[
 B+\sum_{i=2}^{m-1}3\cdot4^{i-2}2^{m-i}
  =3B^2/16+B/4,
\]
so \(T_m\ge B^2/16-B/4\). This argument concerns a universal
cover of slopes. Algorithms using only slopes that actually occur
on the target norms may have further savings.

By Möbius inversion, the raw primitive count below a power of two X is
\[
 \sum_{\substack{d<X\\d\ {\rm odd}}}\mu(d)
           \left\lfloor\frac{X-1+d}{2d}\right\rfloor^2
   =\frac{2}{\pi^2}X^2+O(X\log X).
\]
Here \(\sum_{d\ {\rm odd}}\mu(d)/d^2=8/\pi^2\).
Taking successive differences gives
\(c_i=3\cdot4^i/(2\pi^2)+O(i2^i)\) for \(i\ge2\).
Consequently
\[
 R_m=\left(\frac14-\frac1{\pi^2}\right)4^m+O(m^2 2^m).
\]
The limiting fraction retained is \(\pi^2/8-1/2\), about 73.37%.

## A signed progression for the constants

Write \(s=m+\ell,\ Q=4^s\). For exponents \(A\le p\le P\)
with \(A\ge4m+1\) choose an integer \(H\ge1\) satisfying
\(A\ge 2s+2H+3\). Lift a single root
\[
                 r^2=-D\bmod 2^{2s+2H+2}.
\]
The base congruence \(C^2=-D\bmod 2Q\) has two opposite classes
modulo Q. Thus every positive candidate has exactly one expression
\(C=|r+kQ|\) with signed k. Impose \(C^2<D2^P\) by restricting k
to an integer interval. A necessary condition for a point is
\[
 \boxed{\displaystyle
 k=0\bmod4^H
 \quad\text{or}\quad
 k=5r\cdot4^j\bmod 8\cdot4^j,\quad 0\le j<H.}
\]
To prove it write
\[
 Z=\frac{C^2+D}{2Q}=\frac{r^2+D}{2Q}+rk+\frac Q2 k^2 .
\]
The first term is divisible by \(2^{2H+1}\).
If \(4^H\nmid k\) then \(\nu_2(Z)=\nu_2(k)<2H\).
From \(3W^2=D2^{p-1}-QZ\) this valuation must be even, say \(2j\).
After division by \(4^{s+j}\) the power-of-two term is zero
modulo eight. The square term forces \(Z/4^j=5\bmod8\).
In the expansion only \(rk/4^j\) survives modulo eight.
Since \(r^{-1}=r\bmod8\), this gives the stated condition.
If no positive H is available, use the original root modulo
\(2Q\) and all signed shifts.

The progressions are disjoint. Every complete block of
\(2\cdot4^H\) consecutive k has
\[
                   2+\sum_{j=0}^{H-1}4^{H-1-j}
                    = (4^H+5)/3
\]
survivors, approaching one sixth of its length. Their parity is
always odd. The retained directions also have odd cardinality since
only \((1,1)\) is fixed by transposition. Thus simply taking one
complete such block per retained direction gives constant parity.
Actual interval endpoints and the remaining norm and integrality
conditions carry information essential to this sweep.

## Verification

All slope classes for \(m=2,\ldots,8\) occurred exactly once.
At \(m=8\), 6,340 top and 3,327 lower directions covered 16,384
classes. Each of 186 complete blocks at \(H=3\) gave 23 of 128
positions, matching direct evaluation of Z at every signed shift.

The new sweep, the original sweep and a separate integer square
loop agreed on all points in eight overlapping ranges. Each range
had no duplicates. The primitive parities agreed with Lucas–Lehmer
after checking the exponents. One low-priority single-thread M4 run
gave the following results.

| Odd exponents | Original lines | New lines | Points | Original CPU ms | New CPU ms |
|---|---:|---:|---:|---:|---:|
| 13–17 | 59 | 23 | 6 | 0.092 | 0.064 |
| 29–41 | 11,668 | 6,962 | 11 | 16.041 | 12.452 |
| 33–47 | 45,902 | 27,859 | 42 | 71.975 | 57.217 |
| 37–47 | 45,902 | 22,374 | 42 | 62.586 | 50.864 |

The replay uses the original line solver after pruning. It still
loops over the raw odd pairs before choosing directions. The full
checks took 1.075 CPU seconds excluding imports.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_mersenne_lineparity.py
~~~
