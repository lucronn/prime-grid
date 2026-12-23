# Smaller extractions for the mixed square product

Splitting exponents modulo 48 lowered the median time to build and
multiply the [mixed series](grid_proth_mixearly.md) from 10.10 ms to
**0.95 ms** on a reduced test. At the full parameters this version
keeps **less than 8.29%** of the unpruned monomial pairs. A second
version needs only two coefficient readings with two bits each.
It kept less than 9.11% of the pairs and took 1.16 ms in the small
test. Both agreed on all 1,399 test labels including 413 primes.

The saving concerns the square-series computation. Each pruned input
at prize size still contains over \(2^{166096418}\) terms. No
prize-size primality was decided. [Replay](grid_proth_mixpell.py)

## Two coefficients capped at three

Write \(B=2^{332192807}\), and use these endpoints for the two
[mixed lists](grid_proth_mix.md).
\[
 P=805306367 B+1,\qquad L=2147483650 B-1,\qquad N=3758096374 B-1.
\]
Positive targets are \(17\bmod48\) and at most P. Negative targets
are \(31\bmod48\) in \([L,N]\). Here \(2P<L\) and \(N<8L\).

Use the positive counts \(A,D,C\) from the
[five-bit proof](grid_proth_mixearly.md). For positive targets they
count \(x^2+y^2=n\) with x odd, \(x^2+2y^2=n\), and
\(x^2-2y^2=n\) with \(x>2y\). For negative targets replace the first
two forms by \(x^2+3y^2\) and \(x^2+6y^2\). All variables are positive.

Take \(T=A+D\). For a positive target put \(m=4^j n\) for the largest
\(j\ge0\) with \(m\le P\), and \(H=P\). For a negative target use
\(m=n,\ H=N\). Take
\[
 R=\#\{(x,y)>0:x^2-2y^2=m,\ 2y^2\le H\}.
\]
Whenever 4 divides the norm both coordinates are even. Dividing
through by \(4^j\) therefore bijects these solutions with those at
the original norm and cap \(H/4^j\). The Pell unit intervals have
successive boundaries \(2y^2/n=0,1,8,\ldots\). Each orbit contributes
exactly one point per interval. Since \(1\le H/m<8\), this gives
\(C\le R\le2C\).

The exact test is
\[
                 n\text{ prime}\iff T=2,\quad R\in\{1,2\}.
\]
At a prime \(A=D=C=1\). Conversely a pass gives \(C>0\) and at least
one of \(A,D\) positive. Every prime divisor occurring to odd exponent
therefore splits in at least two of the three fields, hence in all
three since the splitting signs multiply to one. This forces both A
and D positive, so \(A=D=1\). The ideal counts are products of
\(e+1\) over split prime powers, divided by two. There is exactly
one prime to odd exponent and that exponent equals one. Every extra
prime would have even exponent and be inert in both imaginary fields,
so it would split in the real field and give \(C\ge3\). This
contradicts \(R\le2\).

Both readings can saturate at three. If T is read first, every value
other than two permits immediate rejection.

## One product and the residue split

Use \(X(z)=\sum z^{x^2}\) over \(1\le x\le\sqrt{2N}\), pruned below.
The second factor has these terms, with coefficients one. The bound
in each row applies separately to each unshifted absolute exponent.

| Exponents | Restrictions | Cap |
|---|---|---:|
| \(16j^2,\ 8j^2,\ 18-8j^2\) | \(j>0,\ 3\nmid j\) | \(P\) |
| \(3u^2\) | \(u>0,\ u=3,5\bmod8\) | \(N\) |
| \(6u^2,\ 6-2u^2\) | u positive odd | \(N\) |

The positive conditions on j follow from \(n,m=2\bmod3\). In
\(x^2+3u^2=n\) the negative target is 15 modulo 16. Thus \(x^2=4\)
and \(u^2=9\bmod16\). The other restrictions follow modulo eight.

Read T at n and R at \(m+18\) for the positive sign or \(m+6\) for
the negative sign. These are all compatible residue pairs
\((x^2,\text{second exponent})\) modulo 48, obtained by enumerating
the eight square residues. They include exactly the intended terms.

| Reading | Index modulo 48 | Pairs |
|---|---:|---|
| Positive T | 17 | (1,16), (9,8), (33,32) |
| Negative T | 31 | (4,27), (25,6) |
| Positive R, \(j=0\) in \(4^jn\) | 35 | (1,34), (25,10) |
| Positive R, \(j=1\) | 38 | (4,34) |
| Positive R, \(j\ge2\) | 2 | (16,34) |
| Negative R | 37 | (1,36), (33,4) |

The five-bit version uses no rescaling or shifts, and restores
weights \(2,3,2\) per row of forms. Its two ordinary readings use
the same pairs. Add (1,16), (25,40) for the positive real term and
(1,30), (33,46) for the negative real term. The repeated (1,16)
shares a product. This leaves eight products compared with eleven
above. In either version split each factor by writing the exponents
as \(48a+r\), then multiply in the a coordinate. A pair of residues
with sum at least 48 contributes a shift of one.

Retain just these possible square ranges in X. Each cutoff follows
from \(x^2\le n\) for a positive form, \(m<x^2\le m+H\) for a real
form, and the corresponding pairs.

| \(x^2\bmod48\) | Range for \(x^2\) |
|---:|---|
| 1 | \([1,2P]\) or \([L,2N]\) |
| 33 | \([1,P]\) or \([L,2N]\) |
| 9 | \([1,P]\) |
| 4, 25 | \([1,N]\) |
| 16 | \([1,2P]\) for the two readings only |

## Size and direct checks

Divide term counts by \(W=2^{166096403}\), so \(B=2W^2\).
The following normalized counts are within 0.001. The last column
counts all pairs within the retained products divided by the number
of pairs in the original full product, before any degree truncation.

| Product | X terms / W | Y terms / W | Pair fraction |
|---|---:|---:|---:|
| Original five-bit | 122,606.629 | 111,786.404 | 1 |
| Split five-bit | 59,314.364 | 86,469.240 | < 0.0829 |
| Split two readings | 68,773.670 | 86,469.240 | < 0.0911 |

For example, x has eight residue classes modulo 48 with square 1.
The corresponding count is
\((\sqrt{2P}+\sqrt{2N}-\sqrt L)/6\) up to endpoint rounding.
Each finite residue interval differs from its density times length
by at most 48. The unit adjustments to endpoints contribute less
than two per square root. After dividing by W these errors total
less than \(10^{-6}\). The replay rounds each normalized square
root down to six decimals and allows 0.001 per count in the pair
bounds. Pair counts measure the work of a direct sparse cross-product.
The timing uses dense polynomial arithmetic inside each residue class.

At \(P=24065,\ L=66559,\ N=109567\) the replay checks every allowed
residue in both ranges. It compares the two raw coefficients with
direct counts of integer points, the split five-bit coefficient with
the unpruned polynomial, and both decisions with FLINT primality.
Timing used nine rounds rotating the three methods, one CPU thread
and polynomial arithmetic modulo \(2^{31}-1\). The total weight of
the second factor bounds every coefficient below that modulus.

| Sign | Checked | Scaled | T = 2 | Primes |
|---|---:|---:|---:|---:|
| Positive | 502 | 125 | 319 | 168 |
| Negative | 897 | 0 | 481 | 245 |

## Comparison with ordinary primality tests

On a second run the build and multiply times were 9.898 ms before
the split and 0.948 ms after it. Charging the pruned version for
building the series, multiplying and reading all decisions gave
these median CPU times in nine rotating rounds. The split version
received the two passing scores for each position in advance.

| Inputs | Primes | Split five-bit | FLINT primality | Separate Proth and Riesel tests |
|---|---:|---:|---:|---:|
| All 1,399 allowed residues in the ranges | 413 | 1.145 ms | 0.098 ms | — |
| 24 entries of the reduced mixed progressions | 7 | 0.894 ms | 0.002 ms | 0.012 ms |

All decisions agreed. Even granting free score preparation, the
pruned method took about 11.7 times the FLINT time on the larger
control. The observed tenfold gain measures an improvement over the
original series implementation. These small integers fit in one
machine word, so the timing ratios apply only to this control.
The full-size obstruction comes from the term counts above.
Keeping the two high indices separate also encounters a
[rank bound](grid_proth_mixdigits.md).

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B grid_proth_mixpell.py
~~~
