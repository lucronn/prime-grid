# Can lower generalized Fermat levels select a prize-sized prime?

On 14,602 prize-size candidates, a lower-level pattern initially picked
bases with a **47.36%** survival rate versus **44.45%** for other bases.
After screening out target divisors at the same 32 primes used to pick
the bases, survival through the rest of the sieve was **59.39% versus
59.49%**. Even complete information about every lower-level divisor
gives at most **1.001466×** further enrichment after the existing 56-bit
screen under the independent local-residue model below.
[Offline replay](grid_external_reuse.py)

## Public coverage

These readings are from December 18, 2026, 21:03 UTC.

* PrimeGrid listed 213,449,925 completed generalized Fermat work units.
  The explicit level 23 row had 25,324 completed, with largest completed
  base 206,460. That number has 44,584,076 digits. The leading base
  207,110 has 44,595,527 digits. The active Proth and Seventeen or Bust
  leading edges were 1,501,573 and 14,448,389 digits. The published
  results page offered two raw Twin Prime Search datasets at exponents
  195,000 and 333,333. None of those pages supplied full generalized
  Fermat residues.
  [GFN counts](https://www.primegrid.com/stats_genefer.php) ·
  [Fronts](https://www.primegrid.com/server_status_subprojects.php) ·
  [Published data](https://www.primegrid.com/pubresults.php)
* The Lifchitz probable-prime ranking reported 303,576 probable primes.
  Its largest entry was \((10^{8177207}-1)/9\), with 8,177,207 digits.
  Its fourth-ranked entry, the Wagstaff number
  \((2^{15135397}+1)/3\), had 4,556,209 digits.
  [PRP records](http://www.primenumbers.net/prptop/prptop.php)

Even granting arbitrarily many full unit-group states modulo odd
integers of up to 44,595,527 digits, every element has order below
\(2^{148143135}\) in its individual group. The order of a tuple is
the least common multiple. Its power-of-two part therefore stays below
that bound. A successful ordinary Proth witness at any 100-million-digit
prime \(N=k2^s+1\), k odd and \(k<2^s\), instead has that part equal to
\(2^s\), with \(s\ge166096404\). This rules out a direct group
homomorphism taking the archived elements to that witness. It leaves
other ways of using their numerical values open.
[Order-transfer background](../../cofactor/reuse/transfer/proof.md)

## Direct check on the prize grid

Let \(F_i(b)=b^{2^i}+1\), \(L=2^{24}\), with even b from the
[saved product grid](../../gfn24/products/summary.json).
Every target \(F_{24}(b)\) has at least 100,000,042 digits.
The replay verifies the archive digest and all 8,010 saved first
divisors, then marks a base if any of \(F_{15},\ldots,F_{23}\)
has a divisor among the first 32 primes of the form \(2Lk+1\).
These primes range from 167,772,161 through 11,173,625,857.
It recomputes the lower and target divisibility patterns locally.

| Lower levels | Bases | Survive 32 target checks | Survive through \(2^{56}\) | Unconditional | After 32 checks |
|---|---:|---:|---:|---:|---:|
| At least one hit | 3,486 | 2,780 | 1,651 | 47.36% | 59.39% |
| No hit | 11,116 | 8,305 | 4,941 | 44.45% | 59.49% |

There were 3,914 lower-level base/prime hits. Each protects its base
against that same prime at the target level because
\[
 \prod_{i=15}^{23} F_i(b) = (b^L-1)/(b^{2^{15}}-1).
\]
The replay directly confirmed a lower-level divisor for each hit.
The target's own 32 checks remove 3,517 bases. At each trial prime,
the target check takes just the single power \(b^L\bmod q\) already
used in reconstructing lower-level hits. Predicting survival in the
remaining interval gave no measured gain. Survival counts concern
composite exclusions, with primality of the remaining labels open.

## Upper estimate for further divisibility information

Suppose residues of b at different odd primes are independent and
uniform. This gives exact local counts for b uniform modulo a product
of those primes and a heuristic for the small, fixed product grid.
For prime \(q\ge2^{56}\), the target has at most L roots modulo q.
Every root belonging to any lower level from 0 through 23 is disjoint
from those target roots. A report that q divides one lower level
therefore multiplies modeled target survival by at most
\(1/(1-L/q)\). A report that q divides none can only lower the rate.

All distinct lower-level hits divide \(b^L-1<2^{21L}\). At most
\(21L/56\) of them can reach \(2^{56}\). The log of the combined
uplift is consequently at most
\[
 \frac{21L}{56}\frac{L}{2^{56}-L}
 = 0.001464843751\ \text{(rounded upward)}.
\]
This is a bound on the product of local survival ratios. Interpreting
that product as relative prime density is a modeling assumption.
It covers flags and functions of lower-level divisibility at the same
base. Extra information encoded in modular powering residues falls
outside this argument.

For an exact small control the replay enumerated all 50,881 classes
modulo \(17\cdot41\cdot73\) for \(L=4\). The target has four roots,
the lower levels together have three roots at each chosen prime.
All eight lower-hit patterns gave the predicted conditional rates.

The replay took 1.84 CPU seconds on one low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B grid_external_reuse.py
~~~
