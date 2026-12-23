# A cubic residue screen and its exact coverage ceiling

A predetermined list of 53,364 larger primes removed **57,366**
positions from the [6,494,721 surviving labels](grid_parallel_pelldiskmiddenserectmore.md).
That leaves **6,437,355**. The saving for a complete sweep is 0.8833%
of the remaining tests, a factor of 1.00891. The strongest 1,000
divisors in this list can remove at most 7,694 positions, even with
perfect knowledge of all overlaps.

The selected primes lie between \(2^{24}\) and \(2^{26}\).
The complete trial cutoff is still \(2^{24}\). The extension used
4.33 CPU seconds in the native loop and 0.43 seconds in Python,
excluding compilation and reconstruction of the starting mask.
A transposed replay gave the same digest. No full-size primality test
was needed for these exclusions.

[Python replay](grid_parallel_pelldiskmiddenserectceiling.py) ·
[Native matching](grid_parallel_pelldiskmiddenserectceiling.cpp) ·
[Grid definition](grid_parallel_pelldiskmiddenserectangle.md)

## Selecting primes whose bands repeat

Write \(a=166096406+4i,\ b=104795165+4j,\ n=1+2^a3^b\) with
\(0\le i,j<8192\). Select primes
\[
 p=u^2+243v^2,\qquad 2^{24}<p<2^{26},\qquad p=7,31\bmod36.
\]
Here v is positive and odd and u is positive and congruent to
2, 4, 14 or 16 modulo 18. Enumerating these coordinates gave
281,787 norm pairs and 53,364 distinct primes. For every p the
replay verified that both two and three are cubes. With
\(m=(p-1)/6\), coprime to six, it follows that
\[
          4^m=(-3)^m=1\bmod p,\qquad 16^m=81^m=1\bmod p .
\]
In fact \(-3\) is a square because p is one modulo three and
is a cube since three is. Thus \(4,-3\) belong to the subgroup
of order m. Writing \(x=a/2,\ y=b\), a hit means
\(4^x(-3)^y=1\bmod p\). Both axes can range freely modulo m
because their strides two and four are coprime to m.

The strongest observed divisor was
\(21140719=1886^2+243\cdot269^2\). Its period shortens by another
factor of 113 to 31,181. The band is
\[
              i=23889+598j\bmod31181 .
\]
There are 210 hits on the starting mask. The first four are
\((5266,21),(397,65),(2191,68),(227,169)\). The origin of the
congruence is outside the grid. The replay checked the modular
origin and both translations, then reproduced every masked hit
from full Python power tables. At this prime, 31,181 is prime
and \(16^{31181}=1\bmod p\), so each row has just one possible
column class.

### Why the form selects both cubic residues

For a prime \(p=1\bmod3\), take \(p=X^2+3Y^2\) and
\(\omega=(-1+\sqrt{-3})/2\). In the Eisenstein integers write
\(\pi=X+Y\sqrt{-3}\). It reduces to one modulo two because X and
Y have opposite parity. Choose its primary associate
\(\pi'=\pm\omega^k\pi=a'+b'\omega\), with \(a'=-1\bmod3\) and
\(3\mid b'\). By cubic reciprocity \((2/\pi')_3\) is the reduction
of \(\pi'\) at the inert prime two, thus \(\omega^k\).
Consequently two is a cube precisely when \(3\mid Y\).

In that case \(b'=\pm2Y\). The supplementary cubic laws give
\((\omega/\pi')_3=\omega^{(p-1)/3}\) and
\(\left(\frac{1-\omega}{\pi'}\right)_3=\omega^{2(a'+1)/3}\). Since
\(3=-\omega^2(1-\omega)^2\), substituting
\(p=a'^2-a'b'+b'^2\) gives \((3/\pi')_3=\omega^{2b'/3}\).
Hence both are cubes precisely when \(9\mid Y\), which is the
claimed form. The replay also enumerated ordinary primes with the
two congruences in the first and last intervals of width 524,288.
Direct cube tests gave exactly the same sets of 591 and 518 primes.

## Exact best coverage at each divisor budget

Of the 53,364 primes, 32,207 hit the starting mask. Of those,
17,882 hit just one position. The 57,625 incidences had only
259 duplicates after counting each position once. Connect two
active primes when they hit a common position. Component sizes
were as follows.

| Primes in component | Number of components |
|---:|---:|
| 1 | 31,697 |
| 2 | 245 |
| 3 | 4 |
| 4 | 2 |

For each component enumerate every subset, retaining the largest
union \(F(k)\) at each size k. The successive differences
\(F(k)-F(k-1)\) were nonincreasing for every component, checked
explicitly. Across components the position sets are disjoint.
Consequently the sum of the largest k differences is an upper
bound attained by taking the corresponding prefix length in each
component, breaking ties in favor of earlier differences. Choose
the optimizing subset at that length independently for each
component. This establishes the following exact maxima.

| Divisor budget | Maximum positions removed |
|---:|---:|
| 1 | 210 |
| 10 | 616 |
| 100 | 2,110 |
| 1,000 | 7,694 |
| 4,096 | 18,018 |
| 10,000 | 31,053 |
| 32,065 | 57,366 |

Covering at least 50%, 90%, 99% and 100% of the available exclusions
requires respectively 8,815, 26,329, 31,492 and 32,065 divisors.
These ceilings apply to the stated list on this exact starting mask.

## How far could continued screening go?

For an estimate, treat \(4,-3\) as independent uniform elements of
the subgroup of order m at each selected prime. Because x and y
are coprime, the map \((U,V)\mapsto U^xV^y\) is onto that group.
A hit then has probability \(1/m=6/(p-1)\). Multiplying the
survival rates independently across the actual list gives these
forecasts.

| Cumulative through | Selected primes | Forecast removed | Actual removed |
|---:|---:|---:|---:|
| \(2^{25}\) | 18,295 | 29,459 | 29,390 |
| \(2^{26}\) | 53,364 | 57,597 | 57,366 |

The prime density of the selected family is \(1/54\). Indeed over
\(K=\mathbb Q(\zeta_{36})\) adjoining the cube roots of two and
three has degree nine. Their classes are independent since a cube
relation would put a real cube root of \(2^i3^j\) for a nonzero
pair modulo three in the abelian extension K. Its degree-three
real field is nonnormal, which is impossible. In the resulting
Galois group of size 108, each of the two residues 7 and 31 modulo
36 has one lift fixing both cube roots. These elements also fix
the cube roots of unity, so they commute with every automorphism.
Chebotarev gives the density.

This suggests a cumulative survival factor \((24/k)^{1/9}\) when
extending just this family from \(2^{24}\) to \(2^k\), using the
reciprocal-prime sum with coefficient \(6/54\). The usual generic
small-prime model for **all** trial primes gives \(24/k\) by
Mertens' product. Both columns below are extrapolations from the
same 6,494,721 starting positions.

| Cutoff bits k | All-prime model remaining | Selected-family model remaining |
|---:|---:|---:|
| 26 | 5,995,127 | 6,437,215 |
| 32 | 4,871,041 | 6,290,402 |
| 48 | 3,247,360 | 6,013,298 |
| 64 | 2,435,520 | 5,824,124 |
| 128 | 1,217,760 | 5,392,409 |
| 256 | 608,880 | 4,992,696 |

Halving the remaining count in these models takes a 48-bit cutoff
for the broad screen or a 12,288-bit cutoff for the selective
family alone. Even ignoring the cost of screening, a 110,000-fold
reduction under the broad model would require a **2,640,000-bit
trial cutoff**. These are heuristic cost projections. They do not
establish a prime probability for this particular grid.

## Replay and mask

Every incidence was rechecked by direct modular substitution.
The first pass matched column powers of two against inverse row
powers of three with the minus sign. The second pass transposed
those roles. The branches \(3\mid a\) and \(3\mid b\) now contain
3,531,041 and 2,906,314 positions. Their combined row mask has
SHA-256, with column zero at the low bit of each row,

~~~text
6669e908500583a2e5befbd54a25758d6d02a4fd752b86210e878513ca3f7f34
~~~

The Python callable **survivors(base=None, transpose=False)** accepts
the previous packed row integers and returns the new ones. By default
it regenerates the previous mask. To reuse that mask on disk, pass
**--base** followed by its path. The replay checks the old digest.
Append **--transpose** for the other orientation.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectceiling.py
~~~
