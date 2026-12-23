# Five optimal prime divisors on the 100-million-digit grid

The [Prime Grid viewer](<../../../../../../Explore Prime Grid.html>)
supplied the 11,323 primes that could divide these candidates in its range.
Extending the screen from one million to 536,838,145 eliminated **3,425,967**
more signed candidates. **6,902,298 remain unresolved.** Two algorithms
agreed on every position.

The best five additional prime divisors after the one-million screen
eliminate **628,607** candidates together. This maximum holds even if
the five primes can be arbitrarily large. The strongest one,
**25,918,751**, marks diagonals that repeat every 65 columns.
[High-resolution overlay](<../../../../../figures/Prime Grid diagonal 25918751.png>) · [Plot source](grid_aurif_view.py)

## The diagonal rule

On the [quartic grid](grid_aurif_tower.md) the input is
\[
 5\le b\le16299,\quad a=132876-\lfloor b\log_2 5\rfloor+i,\quad
 0\le i<512,\quad T=\pm2^{625a}5^{625b+312},
\]
\[
 N=f(T)=25T^4+25T^3+15T^2+5T+1.
\]
The prime \(q=25918751\) is at zero-based column 16,330 and row
15,592 in the original 32,767-wide viewer. Its reflected copy is
at column 16,436 and row 17,174. On the **parameter grid** with
horizontal coordinate \(a\) and vertical coordinate \(b\), move three
columns right and one row down. The move multiplies \(T\) by \(40^{625}\),
which is 1 modulo \(q\). The number \(u=2^{625}\) has order 65 modulo
\(q\), checked by powering to 65, 13 and 5. Consequently
\[
 T\equiv\pm 5^{312}u^{a-3b}\pmod q.
\]
Testing the 65 values gives the exact strike rule. Every marked input
is composite since it is much larger than \(q\).

| Sign of \(T\) | \(a-3b\bmod65\) | Raw hits | After algebraic exclusion | After primes to 1M | After all smaller primes |
|---|---|---:|---:|---:|---:|
| Positive | 21, 47 | 256,705 | 201,266 | 139,927 | 113,694 |
| Negative | 8, 60 | 256,708 | 201,270 | 139,744 | 113,746 |
| Total | | 513,413 | 402,536 | 279,671 | 227,440 |

The plot covers \(132925\le a\le133054,\ 5\le b\le28\). Its first panel
uses the congruence and verifies each pixel by direct substitution.
Of the 192 marks, 74 are new after the algebraic screen and all smaller
primes.

## Maximum number removed by up to five further primes

Start with the 10,328,265 signed candidates surviving one million.
The six highest **raw** counts over all larger primes in the viewer
were 513,413, 208,575, 142,004, 113,128, 109,427 and 52,555. The first
five give the following results. Adding in this order attains the unique
optimum at each step.

| Prime | Individual removals | Extra removals | Union | Next best union within these five |
|---:|---:|---:|---:|---:|
| 25,918,751 | 279,671 | 279,671 | 279,671 | 140,453 |
| 2,800,001 | 140,453 | 136,574 | 416,245 | 364,963 |
| 2,350,001 | 87,562 | 83,927 | 500,172 | 482,572 |
| 2,950,001 | 68,995 | 65,749 | 565,921 | 563,319 |
| 6,100,001 | 66,545 | 62,686 | **628,607** | — |

The [overlap calculation](grid_aurif_stripes.py) recomputes the
one-million screen and assigns each signed input a five-bit pattern
using the quartic roots. It sums the observed frequencies for all
32 subsets, accounting for every overlap. Every prime outside these
five has at most 52,555 raw hits, by the viewer scan and the bound
below. If a set of \(k\le5\) primes uses \(j>0\) outside primes,
its union is at most the best \(k-j\) total in the table plus
\(52555j\). Every marginal increase is greater than 52,555, proving
optimality. This addresses divisibility by individual primes.

## A bound for every prime above the viewer

A prime \(q\) dividing either sign must satisfy \(q=1\bmod6250\).
Indeed \(r=5T^2\) has order 5 since \(f(T)f(-T)=\Phi_5(r)\) and
\(5\nmid N\). As \(r=(2^{2a}5^{2b+1})^{625}\), the base in parentheses
has order 3125. The divisor \(q\) is odd. Also the signs cannot both
give a zero, since \(f(T)-f(-T)=10T(r+1)\ne0\bmod q\).

Put \(U=2^{6250},\ V=5^{3125}\) modulo \(q\). Each hit satisfies
\(U^aV^{2b+1}=r^5=1\). Let \(p\) be the order of \(U\),
\(h=|\langle U,V\rangle|\), and \(s=h/p\). In the quotient by
\(\langle U\rangle\), the image of \(V\) has order \(s\), so
\(s\mid2b+1\). Thus \(s\) is odd and all possible rows lie in one
class modulo \(s\). Within each such row the possible columns lie
in one class modulo \(p\).

If \(h\le170\), then \(q\) divides one of the 170 integers
\[
   \gcd(2^{6250h}-1,5^{3125h}-1).
\]
The largest gcd has 496 bits. Exact products of verified primes
reconstructed all 170 integers. Among 305 distinct primes,
57 were 1 modulo 6250. The largest prime in the entire list was
66,675,001. The [replay](grid_aurif_stripes.py) checks the prime
labels individually by trial division through their square roots.

Thus any \(q>536838145\) has \(ps>170\). Its total hit count is at most
\[
 \left\lceil512/p\right\rceil\left\lceil16295/s\right\rceil
 \le \mathbf{49152}.
\]
For \(p\ge512\) there is at most one hit per row. For each \(1\le p<512\)
use the least odd \(s>170/p\). The largest bound occurs at \(p=1,s=171\).
This proves a limit on any one further prime, independent of its size.

## Shared calculation on the viewer

The viewer's own progression sieve scanned \(1+6250j\) for
\(1\le j\le85894\). FLINT independently verified its list.
The [screen](grid_aurif_pixels.py) uses [six-row blocks](grid_aurif_pixels.cpp)
to avoid visiting each of 8,343,040 unsigned cells for each prime.

For block \(j\) take \(b_j=5+6j\) and its first exponent
\(a_j=132876-\lfloor b_j\log_2 5\rfloor\). Define
\[
 X_j=2^{625a_j}5^{625b_j+312},\qquad Y_{u,v}=2^{625v}5^{625u}.
\]
Every unsigned input is \(X_jY_{u,v}\) with \(u=b-b_j\) from 0
to 5 and \(v=a-a_j\). The drop in the first exponent within a block
is either \(\lfloor u\log_2 5\rfloor\) or \(\lceil u\log_2 5\rceil\).
This gives 512 relative columns at \(u=0\) and at most 513 for each
other \(u\). Test the equality
\[
 3125X_j^{10}=Y_{u,v}^{-10}\pmod q .
\]
These two lists have 2,716 and 3,077 entries. Consecutive block starts
lose 13 or 14 powers of two. Consecutive relative columns multiply by
\(2^{625}\). The program keeps all equal entries, drops padding, and
checks \(r\ne1\) before evaluating the sign. Of 17,983,405 equalities
on actual grid cells, 3,967,435 had \(r=1\), leaving 14,015,970
incidences across 9,161 primes. Repeated hits count once in the mask.
Matching used about 0.61 CPU seconds on one thread, excluding setup,
the viewer, compilation and verification.

The [independent check](grid_aurif_recheck.py) computes four roots
of \(f\) in each prime field with FLINT, includes their negatives, and
[walks all rows](grid_aurif_recheck.cpp). It agrees on the individual
counts of the largest six primes above one million, total incidences
and the four full mask digests at 1M, 5M, 10M and the viewer limit.

| Prime cutoff | Positive remaining | Negative remaining | Total |
|---|---:|---:|---:|
| 1,000,000 | 5,164,138 | 5,164,127 | 10,328,265 |
| 5,000,000 | 4,636,238 | 4,636,278 | 9,272,516 |
| 10,000,000 | 4,417,976 | 4,418,341 | 8,836,317 |
| 50,000,000 | 3,929,105 | 3,929,086 | 7,858,191 |
| 100,000,000 | 3,768,375 | 3,768,186 | 7,536,561 |
| 536,838,145 | 3,451,433 | 3,450,865 | **6,902,298** |

The [saved mask](grid_aurif_pixels.bits) stores four cells per byte
in increasing \(b\), then \(i\), starting in the low bits. Bit 0
of each pair is positive, bit 1 negative, and a set bit indicates
a survivor. The SHA-256 values are listed for the 8,343,040-byte
unpacked mask and 2,085,760-byte packed file respectively.

~~~text
bc6e0a779bd34a6b5e800f0d94992d2bbe75410a2a611de65a0d0a326b701735
817ed32d28ab0b8276d9da7f5b0a1707886a3cf4e422dfbf4ac57cab72e5b2fe
~~~

## Do the patterns select likely primes?

The [row rankings](grid_aurif_bands.md) were frozen at one million.
On fresh divisors above ten million through the viewer limit, 581,585
of 742,245 previously selected candidates survived. Matching the other
rows on sign and \(b\bmod3\) predicts 583,606.14. The observed yield
is 0.99654 times that reference. The bottom rows gave 508,219 against
506,847.94 expected. These observations measure further sieve survival.
They provide no demonstrated single-prime enrichment. Two additional
proposals also gave zero extra cuts under the stated assumptions.
[Power substitutions](grid_aurif_substitute.md) · [Joint residue comparisons](grid_aurif_units.md)

For the same cost per full test, the shorter list reduces exhaustive
work by a factor of 1.496 compared with the one-million list.
The shortened test still needs at least 332,192,889 binary squarings
per candidate. An implementation writing one full residue to device
memory at each step would write at least 41,524,113 bytes each time.
Even at 320 GB/s this takes at least 43,106 seconds per candidate.
At most 731 such tests fit in 365 days, ignoring all reads, arithmetic,
setup and proof verification. With equal independent probabilities,
731 attempts would require at least \(1-2^{-1/731}\simeq0.09478\%\)
prime probability apiece for a 50% chance. The grid has no validated
probability estimate at this size. This bandwidth calculation concerns
the stated implementation and leaves other algorithms open.
[Device bandwidth assumption](grid_census_detect.md#how-much-work-does-the-first-answer-require)

## Reproduction

Run the first command once for each script name below. The default
screen compares the packed file if present. Its optional --record
argument creates a new file with exclusive access.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with matplotlib==3.11.2 --python 3.12 python -B -u grid_aurif_pixels.py
~~~

* grid_aurif_pixels.py recomputes the full screen and held-out comparison.
* grid_aurif_recheck.py verifies the four checkpoints by the row walk.
* grid_aurif_stripes.py verifies the period bound and five-prime optimum.
* grid_aurif_view.py regenerates the illustration.
