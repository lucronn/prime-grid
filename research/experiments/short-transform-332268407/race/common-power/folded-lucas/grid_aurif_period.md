# Finding the strongest repeating divisor beyond the Prime Grid

The prime **2,888,050,001** eliminates 2,651 of the 6,902,298 signed candidates left by the [viewer scan](grid_aurif_pixels.md). Every other prime between 536,838,145 and one trillion eliminates at most 2,020 of those candidates. This comparison covers every prime in that interval, including primes too large to appear as pixels in the original viewer.

Applying all 60 primes selected by the period cutoff removes **24,218 distinct candidates** and leaves **6,878,080 unresolved**. This screen targets large patterns. Other primes in the same range can remove smaller groups. The [new mask](grid_aurif_period.bits) records the original checks plus the 60 selected divisors.

[High-resolution diagonal](<../../../../../figures/Prime Grid diagonal 2888050001.png>) · [Plot source](grid_aurif_period_view.py) · [Geometry and sign proof](grid_aurif_lattice.md) · [Scan](grid_aurif_period.cpp) · [Mask and replay](grid_aurif_period.py)

## Reading the new diagonal

For each grid coordinate put \(y=2b+1,\ X=2^{625a}5^{625b+312}\). The two candidates use \(T=\pm X\) and \(N=25T^4+25T^3+15T^2+5T+1\).

* Calculate \(x=(a-119y)/979\). A fractional value excludes a hit from this divisor.
* For integer \(x\), the matching sign is \(-(-1)^x\chi(y)\), where \(\chi\) on residues \(0,1,2,3,4\bmod5\) is respectively \(0,1,-1,-1,1\). Zero leaves both signs clear.

There are 8,522 integer sites, including 1,704 with sign zero. Each of the two signs has 3,409 hits. The earlier mask retains 1,323 positive and 1,328 negative matches. For example the positive candidate at \((133209,8)\) and the negative one at \((132944,11)\) are composite.

The image magnifies the lattice by choosing a basis of two grid displacements,
\[
 (a,b)=(133020,36)+u(-140,57)+v(-113,53).
\]
Their determinant has absolute value 979, so these are coordinates on the full solution lattice. They give \(x=127-14u-13v\). The sign simplifies to \((-1)^v\chi(3-u+v)\), repeating after five horizontal or ten vertical moves. Direct modular substitution checked all 784 sites in the displayed square. Among the 628 matches, 230 were newly eliminated.

## Why just 60 divisors need the grid comparison

At any prime divisor \(q\) the residue \(2^{2a}5^y\) has order 3125. Thus \(q=6250k+1\). Write \(U=2^{6250}, V=5^{3125}\bmod q\). The joint period \(h\) is the least positive integer with \(U^h=V^h=1\), and divides \(k\) since 5 is a square modulo \(q\). Every matching pixel satisfies \(U^a V^y=1\).

For every prime above the viewer, the [lattice bound](grid_aurif_lattice.md) gives
\[
 m\le\max\big(2020,\ 2+\lfloor16685055/h\rfloor\big)
\]
for its total number of raw hits \(m\). In brief, triangles of hit points have area at least \(h/2\). Two exact displacement gcds exclude the long collinear exceptions. Any prime with more than 2,020 hits must have \(h\le8264\). The scan covers \(h\le8267\), including a margin of three. It is sufficient to find the best divisor if the winner exceeds 2,020.

For \(85895\le k<160000000\), sieve \(6250k+1\) using prime divisors up to one million. The progression contains **15,034,310 primes**. For each \(k\), a simultaneous sieve of small prime powers computes
\[
 D_k=\gcd(k,\operatorname{lcm}(1,\dots,8267)).
\]
Any qualifying \(h\) must divide \(D_k\). If the two powers fail to return 1 at \(D_k\), discard this prime. Otherwise strip factors of \(D_k\) while both powers still return 1. Once a factor cannot be removed, its remaining multiplicity is necessary. Stop when these required powers have product over the cutoff.

Only **60** primes require checking the grid, a 250,572-fold reduction in the number of divisor-to-grid comparisons rounded to the nearest integer. The progression and order tests still visit all 15 million primes. The measured scan took 2.75 CPU seconds, followed by 0.30 CPU seconds matching positions on one low-priority thread. The comparison count concerns finding a dense divisor. It gives no corresponding speed factor for full primality tests.

An [independent implementation](grid_aurif_period_check.cpp) allowed composites through a filter of primes below 1,000. For 32,359,752 possible divisors it listed 371,231,476 pairs with \(h\mid k,\ h\le8267\) by visiting multiples of each \(h\). Using reciprocal reduction for modular arithmetic, it found 66 provisional pairs. [Exact order walks and FLINT](grid_aurif_period_check.py) verified 60 primes. Both scans produced identical bytes for the sorted decimal records with a space between \(q,h\) and a newline after each pair. SHA-256 was
~~~text
a276ad3548f810718092075c435d823f7ad23cb74ecf8e37cae9f74107f260d5
~~~

| Prime among the 60 | Period | Raw signed hits | Hits against original mask |
|---:|---:|---:|---:|
| 2,888,050,001 | 979 | 6,818 | 2,651 |
| 2,905,300,001 | 1,709 | 3,907 | 1,675 |
| 625,075,001 | 2,273 | 2,937 | 1,211 |
| 1,394,662,501 | 2,254 | 2,959 | 1,098 |
| 1,235,312,501 | 2,950 | 2,433 | 964 |
| 2,016,037,501 | 2,906 | 2,298 | 947 |
| 593,593,751 | 3,275 | 2,043 | 852 |
| 84,581,962,501 | 3,374 | 1,978 | 733 |

The second row ranks second among the 60 tested patterns. The bound on untested patterns is 2,020. Only the first row is certified as the overall winner in the stated interval. When processing the 60 in increasing prime order, seven matches for the winner already appeared at smaller divisors.

## Verified survivors and search cost

The primary implementation matched inverse tenth powers to column residues and checked both quartics. The independent replay used all four roots of the quartic modulo each prime and their negatives, then reduced the two exponents separately by their guaranteed periods. Both found **68,174** raw incidences and identical results at all **8,343,040** sites. Of the 60 divisors, 44 hit a surviving sign. Their 24,254 incidences include 36 repeated removals.

Positive and negative counts remaining are 3,439,394 and 3,438,686. The [packed mask](grid_aurif_period.bits) has the same row-major format as the earlier mask, four sites per byte starting at the least significant pair, positive in bit 0 and negative in bit 1 of each pair. Its 2,085,760 bytes have SHA-256
~~~text
2cda21bb3a0a5a1e0d1cca53969a274ac9fa4ecef694a8fa2f2f4f8d8f8d23dd
~~~

Every removal has an explicit proper divisor, so the number \(P\) of prime labels is preserved. Under uniform sampling without replacement and \(P>0\), the expected location of the first prime among \(n\) labels is \((n+1)/(P+1)\) by symmetry of the gaps. The expected test count thus improves by exactly \(6902299/6878081=1.00352104\ldots\) for any such \(P\). This calculation assumes equal test costs. The prime count and the chance this grid contains a winning prime are unknown.

The [residue model](grid_aurif_period_model.md) projects fewer than 93 additional potential sites on average from continuing this same period cutoff beyond one trillion. The [Fourier calculation](grid_aurif_fourier.md) bounds the use of sums of the visible roots for an additional equality test.

## Offline replay

Run the following in this directory. Replace the last filename with grid_aurif_period_check.py for the independent period scan, grid_aurif_lattice.py for the geometric certificate, or grid_aurif_period_model.py for the model. Plotting with grid_aurif_period_view.py additionally uses matplotlib 3.11.2 and the installed viewer fonts.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_aurif_period.py
~~~
