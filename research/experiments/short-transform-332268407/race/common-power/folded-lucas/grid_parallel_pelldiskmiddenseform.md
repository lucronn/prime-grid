# Two fixed forms and five more empty layers

For the [dense grid](grid_parallel_pelldiskmiddense.md) the cutoff in
the [fifth-power identity](grid_parallel_pelldiskmiddenseimplicit.md#isolating-the-high-part)
can now be reduced from **83,048,208 to 83,048,203**. A congruence
test using primes through 277 excluded five more complete layers at
the prize exponent.

On two subgrids, changing to the positive forms \(x^2+19y^2\) and
\(x^2+91y^2\) gives **2,828 additional known contributions** at this
cutoff. The independent variable-field derivation gives the same
initial pair for both square classes. [Composition across the whole row](grid_parallel_pelldiskmiddensecompose.md)

| Multiplier k | Upper contributions | Trial and archive survivors | Possible marks including extras | Forced cancellations |
|---|---:|---:|---:|---:|
| \(s^2\), earlier calculation | 8,461 | 1,184 | 1,224 | 7,237 |
| \(19s^2\) | 1,941 | 198 | 222 | 1,719 |
| \(91s^2\) | 887 | 116 | 121 | 766 |
| Total | 11,289 | 1,498 | 1,567 | 9,722 |

The [archive masks](grid_parallel_pelldiskmiddensereuse.md) require
at least 2,485 cancellations among the new contributions. The low
layers still have exponential range, and their aggregate remains open.

[Replay](grid_parallel_pelldiskmiddenseform.py) ·
[Packed full-row filter](grid_parallel_pelldiskmiddenseform.cpp)

## Two subgrids

Let \(q=332192812,\ m=q/2,\ u=q/4,\ Q=2^q,\ H=2^{27}\),
\(k=1+30j,\ K=1+30(H-1)\) and \(N=1+Qk\). Use
\[
  d=19,\quad j=31+76t,\qquad\text{or}\qquad
  d=91,\quad j=3+364t .
\]
These are exactly \(j=3\bmod4\) with \(d\mid k\). Where both apply
use 19 for odd \(v_{19}(k)\) and 91 for even \(v_{19}(k)\).
Use the original fifth power outside their union.

On either progression the mark equals the parity of the count
\[
             x^2+d y^2=4N,\qquad x,y>0.                         \tag{1}
\]
The identity also holds for smaller positive q divisible by four.
Indeed both field discriminants are \(-d\). The reduced forms are
\([1,1,5]\) for \(-19\), and \([1,1,23],[5,3,5]\) for \(-91\).
In the second case a principal ideal of norm coprime to seven has
square norm modulo seven, by writing its generator in the maximal order.
An ideal of norm five has nonsquare norm there. Its class is the only
other class, so every ideal of norm \(N=1\bmod7\) is principal.
For \(-19\) this already follows from class number one.

Each generator is \((x+y\sqrt{-d})/2\), with x and y of equal
parity, automatically imposed by (1). The only units are \(\pm1\).
Conjugation and negation leave one positive representative per pair
of conjugate ideals. Axes are impossible since N is a nonsquare and
coprime to d. Thus (1) counts half the ideals. No ramified prime divides
N. An inert prime to odd exponent gives zero ideals. Otherwise their
number is the product of \(e+1\) for the split prime powers of exponent e.
If \(N=P v^2\) with P prime, then \((-d/P)=(P/d)=(N/d)=1\) by reciprocity.
The positive count is therefore odd exactly when \(N=P v^2\) and
\(v_P(v)\) is even, the [mark criterion](grid_parallel_pelldisklog.md#compressing-the-marks).

## The upper part of each new form

Keep \(2^{u+1}\mid y\). Put \(X=x/2,\ Y=y/2,\ a=v_2(Y)\).
For \(a\ge m\) one has \(X^2=1\bmod Q\), forcing \(X=1\) since
\(\sqrt N<Q/2-1\). This gives exactly
\[
                  k=d s^2,\qquad Y=2^m s .
\]
All such labels belong to the intended subgrid. Both d are three
modulo eight, so \(j=3\bmod4\). The overlap rule preserves both sets,
and the old square labels have \(j=0\bmod4\).

For \(u\le a<m\), put \(c=a-u\). Then \(v_2(X^2-1)=2a\).
Write \(X=\epsilon+2^{2a-1}r,\ Y=2^a s\) with \(\epsilon=\pm1\)
and r, s odd positive. Substitution gives
\[
 d s^2=2^{m-2c}k-2^{m+2c-2}r^2-\epsilon r .                    \tag{2}
\]
Writing \(A=2^{2a-1}r\), we have \(A^2\le Qk+2A\) and \(8A<Q\),
so the integer \(4A^2/Q=2^{4c}r^2\) is at most \(4k\).
Thus \(0\le c\le8\) and \(-\epsilon r=d\bmod8\) by (2).
Also \(X^2=1\bmod15d\). The d part follows from \(d\mid k\).
Modulo three and five, both d are unit squares and the only way
two squares add to \(N=2\) is \(1+1\).

Take \(k=k_0+120dt\) on the progression. For every odd prime
\(p\nmid 30d\) divide (2) by \(d\,2^{m-2c}\) modulo p. Since
\(m-2c\) is even, the necessary condition is that \(120(t+b)\)
be a square, including zero, with
\[
 b=\frac{2^{m-2c} k_0-2^{m+2c-2}r^2-\epsilon r}{120d\,2^{m-2c}}
      \pmod p .
\]
One packed periodic mask per prime gives this test after shifting by b.
The replay filters both entire progressions before breaking their tie.
It eliminates every pair using primes at most 157.

| d | Labels | Signed r values at c from 0 through 8 |
|---:|---:|---|
| 19 | 1,766,023 | 889, 223, 56, 13, 4, 1, 0, 0, 0 |
| 91 | 368,731 | 372, 91, 24, 7, 2, 0, 0, 0, 0 |

These masks covered 2,277,393,854 pairs in about 0.32 CPU seconds
after preparing the masks. At \(q=12,c=0\) on the first 4,096 labels
of each progression the masks retained 400 and 359 projected squares,
matching explicit square tests. Separately (1) agreed with direct
\(5x^2+12y^2=N\) counts at all 384 labels checked for \(q=4,8,12\).

## The full-row cutoff

The [projected equation](grid_parallel_pelldiskmiddensebelow.md#project-the-two-odd-coordinates)
for the original fifth power at \(a=u+c\) requires
\[
 z^2=F(1+30j)-G,\qquad
 F=25\cdot2^{q-2a-2},\quad G=5w+2^{2a}w^2.
\]
The necessary conditions are
\(2^{4c+2}w^2\le25K,\ w=3\bmod8,\ w=0,\pm1\bmod5,\ w\ne2\bmod3\).
Since F is a square, modulo each prime \(p\ge7\) it is necessary
that \(30(j+b)\) be square for \(b=(F-G)/(30F)\bmod p\).

Use the same test first modulo \(M=7\cdot11\cdot13\cdot17=17017\).
The 1,512 allowed residues of \(30t\) being square are translated by
\(-b\bmod M\), giving progressions \(j=r+Mt\). For each further
prime through 277 precompute the packed masks of
\(30(h+Mt)\) square for every h modulo p. On each progression use
\(h=r+b\bmod p\) and intersect these masks through its last t.

| Offset c | Values of w | Surviving pairs |
|---:|---:|---:|
| 7 | 1 | 0 |
| 6 | 4 | 0 |
| 5 | 16 | 0 |
| 4 | 62 | 0 |
| 3 | 248 | 0 |
| 2 | 991 | 0 |
| 1 | 3,966 | 0 |
| 0 | 15,864 | 0 |

The eight levels cover 2,838,973,382,656 projected pairs. One low-priority
thread spent 16.53 CPU seconds on the last level. At \(q=44\), the first
\(2^{17}\) labels at offsets 3 and 4 and the first \(2^{21}\) labels at
offset 5 gave 18, 1 and 134 survivors. Direct integer square tests
agreed for each w. Levels 5 through 7 at prize depth also agree with
the earlier independent 2-adic calculation. Above these levels the
[high-valuation argument](grid_parallel_pelldiskmiddenseimplicit.md#isolating-the-high-part)
leaves only \(a=m-1\), with \(k=s^2\). This proves the cutoff at u.

## Weighted contributions

The new terms occur only in class 3 of the
[four-class prefix](grid_parallel_pelldiskmiddenseprobe.md#four-classes-on-a-shorter-prefix).
The corresponding words for 19 and 91 are 0x3ccdec7 and 0x26b5872,
giving 0x1a786b5 together. For the entire grid the
[216-bit tail](grid_parallel_pelldiskmiddense.md#the-216-coefficients)
from the two new sets is

~~~text
950b0ae5e117712d1d0f6e42eee10211b008000447bcf6b50b772a
~~~

Adding the original square contribution gives

~~~text
fd9f82aa2bfa14e4e2a2dedb04a4df5056e88a4b4ec3b2a41b5ca4
~~~

Polynomial remainder and forward impulse recurrence agree for both.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenseform.py
~~~
