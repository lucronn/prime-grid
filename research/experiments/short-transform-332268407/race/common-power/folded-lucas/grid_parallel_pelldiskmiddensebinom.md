# Divisor sections for the four binary readings

A direct calculation of the [four class words](grid_parallel_pelldiskmiddenseprobe.md#four-classes-on-a-shorter-prefix)
uses constant working storage. It agreed on all **520 bits** with five
independent full-width norm sweeps. It was 2.57 times as fast at \(q=4\)
and 2.34 times as slow by \(q=20\). On the prize grid the part from
426,829,784 divisor pairs with smaller member at most 20,971,520 took
0.88 CPU seconds. Two implementations returned the same four partial
words, in class order from zero through three.

~~~text
3784c21 3fcb79d 1e93cd8 0fd2480
~~~

The missing pairs have both members above 20,971,520. All 104 bits
still need this correction. Omitting it at \(q=20\) changed 49 bits.

[Replay](grid_parallel_pelldiskmiddensebinom.py) ·
[Two native implementations](grid_parallel_pelldiskmiddensebinom.cpp)

## A logarithmic derivative with rational sections

Let \(q\) be a positive multiple of four, \(Q=2^q\), \(N_j=1+Q(1+30j)\).
Let \(T=5\cdot2^{22}\), with \(j=4t+g,\ 0\le t<T,\ 0\le g<4\).
Each \(N_j\) is odd and 17 modulo 120. Its [mark](grid_parallel_pelldisklog.md#compressing-the-marks)
is the parity of \(\tau(N_j)/2\), where \(\tau\) counts divisors.
The number is two modulo three, so in each unordered factor pair
exactly one member is one modulo three. Thus in characteristic two
\[
 P(z)=\prod_{d=1\bmod6,\ 5\nmid d}(1+z^d),\qquad
 m_j=[z^{N_j}]\frac{zP'(z)}{P(z)}
     =[z^{N_j}]\sum_{d=1\bmod6,\ 5\nmid d}\frac{z^d}{1+z^d}.
\]
For fixed class g the whole series becomes
\[
 M_g(X)=\sum_{t\ge0}m_{4t+g}X^t
       =\sum_{d=1\bmod6,\ 5\nmid d}\frac{X^{r_{d,g}}}{1+X^d},
 \qquad r_{d,g}= -N_g(120Q)^{-1}\bmod d .
\]
Take least nonnegative residues. Every coefficient involves only the
divisors of the corresponding label, so the infinite sum is defined.
All denominators have odd exponent, however large q becomes.

## Recovering all bit weights at once

Substitute \(X=1+Y\) after truncating \(M_g\) to degrees below T.
The constant coefficient gives the parity bit. Coefficient \(2^i\)
gives bit i of the XOR of the marked t values by Lucas's theorem.
The truncation must precede this substitution since \(1+X^d\) vanishes
at one. For any retained progression \(t=a+ds,\ 0\le s<n\), the
contribution to bit i is
\[
       \sum_{s=0}^{n-1}\left\lfloor\frac{ds+a}{2^i}\right\rfloor\bmod2.
\]
Thus the calculation needs no table of labels. For large n use the
Euclidean algorithm. In the floor sum with denominator m remove
the whole multiples of m from d and a, at costs
\(\lfloor d/m\rfloor\binom n2\) and \(n\lfloor a/m\rfloor\).
For the reduced residues set \(dn+a=mn'+a'\).
Interchanging the two counting axes gives the same sum with parameters
\((n,d,a,m)\leftarrow(n',m,a',d)\). In fact, for heights \(1\le h\le n'\)
the number of s satisfying \(ds+a\ge mh\) is
\(\lfloor(m(n'-h)+a')/d\rfloor\). Stop if \(n'=0\).
The implementation uses direct XOR for progressions of at most 512
terms and checks both algorithms on 400 generated progressions.

For an efficient finite sum orient each factor pair by its smaller
member d instead of its residue modulo three. Include every d coprime
to 30, solving \(j=-(1+2^{-q})30^{-1}\bmod d\), and require
\[
 j\ge \left\lceil\frac{\lfloor(d^2-1)/Q\rfloor}{30}\right\rceil .
\]
This is precisely \(d^2<N_j\). The retained j progression splits
into four t progressions of step d. Through \(d=T\) at prize size
the lower bound is zero. For \(d>T\) at most one t per class remains,
so the progression compression ends there. A full scan reaches
\(\lfloor\sqrt{N_{4T-1}}\rfloor\), which grows as \(2^{q/2}\) for
fixed T.

## Checks

The logarithmic derivative and Lucas substitution were tested on 320
labels at \(q=4,8\). The smaller-divisor algorithm also agreed with
direct counts of \(5x^2+12y^2\) at \(q=4,8,12\) on those labels.
For the whole 83,886,080-label prefix, the independent comparison
used a [norm sweep](grid_parallel_pelldiskmiddense.cpp) then a
[packed XOR](grid_parallel_pelldiskmiddenseprobe.cpp).
One low-priority thread recorded the following CPU seconds, excluding
compilation and I/O.

| q | Largest d | Pairs | Direct | Sweep plus XOR |
|---:|---:|---:|---:|---:|
| 4 | 200,662 | 311,640,381 | 0.04307 | 0.110528 |
| 8 | 802,648 | 342,651,049 | 0.05050 | 0.122843 |
| 12 | 3,210,595 | 373,661,973 | 0.07052 | 0.108619 |
| 16 | 12,842,380 | 404,673,172 | 0.15203 | 0.135494 |
| 20 | 51,369,522 | 435,685,393 | 0.40137 | 0.171756 |

At \(q=20\), the cutoff \(d\le T\) omitted 10,721,133 pairs.
The complete and truncated words were respectively

~~~text
2af6383 0c4158e 092d03f 18c13c3
34778fe 093bad4 18786bb 25c96c1
~~~

At \(q=332192812\) a second implementation checked every partial
contribution through \(d=T\). It used positive modular powers,
extended Euclid, substitution of each root into the original
congruence and an explicit XOR over every j hit.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddensebinom.py
~~~
