# Two new shift-four bands for the shared screen

## Protocol before opening either band · December 21, 2026

Reproduce the original shift-four grid and the first 3,600,000
ascending 40-bit survivors. Apply the [earlier two replays](gfn_progression_holdout.md#holdout-results)
to recover the 3,271,642 distinct D surviving through 44 bits.
Require the stored SHA-256 and the eight inherited prefix counts
before computing any later strikes. For \(N=(16D)^{2^{23}}+1\)
every prime divisor q has order condition
\(\operatorname{ord}_q(16D)=2^{24}\). Include every prime
\(q=1+2^{24}k\) in \(2^{44}<q<2^{46}\). Keep the next band
unopened for future work.

* Reconstruct each full 2,400 by 2,400 join with a low-priority
  single CPU thread. Use scaled integer arithmetic, a batch
  inverse and a separate whole-base direct check for every match.
  Recheck complete joins by individual Python powers at ranks
  1, 2, 3, 257, 1,025, 8,193, 16,385 and the last rank in each
  band. Cross-check prime positions with FLINT. Collect each
  band’s raw count and the [ordered triple fold](gfn_progression_transfer.py)
  before deduplication for independent comparison with the
  device output. Require exact agreement in these checks.
* Report the two first-hit counts and survivors at each of the
  eight original cutoffs. Record hashes of the prime list,
  first-k array and both surviving D lists, plus a directly
  confirmed example per band. Preserve every unresolved survivor.
* Compare observed deletions amongst the rows entering each
  band and cumulatively with the depth estimate
  \(1-b_{\rm start}/b_{\rm end}\) and local estimate
  \(1-\prod_q(1-1/(2k))\). As in the earlier test flag
  absolute cumulative errors exceeding .10 percentage points
  overall or .15 on any prefix. Report the signed deviations
  for each band. These overlapping prefixes test transfer
  at these depths only. This calculation adds no independent
  discovery credit to a campaign already charging these bands.

## Measured removals

The [CPU replay](gfn_wave_transfer.py) reproduced every frozen
prefix and the earlier 44-bit hash. It identified **141,839**
distinct composites, leaving 3,129,803 unresolved at 46 bits.
The local and depth forecast errors were −.005979 and −.012419
percentage points. The largest absolute cumulative errors on
the eight prefixes were .027304 and .033744 points rounded up.
Both transfer criteria passed.

| Interval | Prime q | Raw triples | Distinct removed | Observed % | Local % | Depth % |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 44→45 | 67,741 | 128,392 | 72,067 | 2.202778 | 2.217953 | 2.222222 |
| 45→46 | 132,620 | 126,496 | 69,772 | 2.180665 | 2.171598 | 2.173913 |
| 44→46 | 200,361 | 254,888 | 141,839 | 4.335407 | 4.341387 | 4.347826 |

| Original prefix | Entering | New 45 | New 46 | Leaving |
| ---: | ---: | ---: | ---: | ---: |
| 500,000 | 454,326 | 10,034 | 9,566 | 434,726 |
| 1,000,000 | 908,806 | 20,031 | 19,266 | 869,509 |
| 1,500,000 | 1,363,239 | 29,932 | 28,939 | 1,304,368 |
| 2,000,000 | 1,817,561 | 40,089 | 38,676 | 1,738,796 |
| 2,500,000 | 2,272,183 | 49,865 | 48,391 | 2,173,927 |
| 3,000,000 | 2,726,370 | 60,106 | 57,996 | 2,608,268 |
| 3,500,000 | 3,180,654 | 70,050 | 67,863 | 3,042,741 |
| 3,600,000 | 3,271,642 | 72,067 | 69,772 | 3,129,803 |

The CPU join uses one cached \(p^{2^{23}}\) per distinct
small prime p in the factorizations of x and \(16y\). These
powers are assembled with multiplicity, followed by the
[existing batch inverse and whole-base checks](gfn_class_screen.cpp).
This avoids evaluating the same power repeatedly and lets
the large run fit in a single short local pass. The signs
of the inverse keys, the left-major order, and all duplicates
enter the same comparison as before. Each reported hit was
checked by 23 modular squarings of \(16xy\) using ordinary
integer remainders. Independent complete joins with Python
integer powers at the sixteen sampled positions matched all
14 and 10 triples in the two bands.

For D = 52,112,023,535, the first progression prime dividing
N is 22,230,935,273,473. For D = 52,105,743,349 it is
56,437,749,317,633. Both first-hit checks begin with the
smallest progression prime. Raw folds cover all pairs,
including duplicates and products outside the frozen list.

~~~text
TRANSFER 45 128392 e71fa3d5238deea9
TRANSFER 46 126496 e474c1de137d42d6
~~~

| Array, little endian | SHA-256 |
| --- | --- |
| D through 44, u64 | fb4682404a96cc46b95fa832a144faee867c0e3721f05a592ad22e69f6d33c35 |
| New prime q, u64 | 0236a7d5dae08dd7362fc3f69dde0df26f2abd88d6102194a9c69fae2050885f |
| First new k per D through 44, u32, zero for absent | 69d27f23197a9bcbdb920d86bf39686b51b0e27a21b0388d1b9047008cc9fa3e |
| D through 45, u64 | 58e48bf6c05f1c420f2a00991e92591d26bc45f44a568e22392782539af1a6df |
| D through 46, u64 | 153a6e8f4157a93aea89bf8844b21ebf27cf1c336f22664dc3893c75fdb03412 |

On an M4 the full replay used 45.64 CPU / 44.95 wall seconds,
peak RSS 335,413,248 bytes. The earlier census took 26.1459 s.
The new stage including all direct checks, hashes and compilation
took 18.0759 s, of which the join used 16.1988 s.

## Matched CPU timing protocol after the census

Test the shared input powers against the original independently
powered axes. Use four 512-prime windows per band, starting at
the integer floors of 1/8, 3/8, 5/8 and 7/8 of the band’s count
in zero-based rank. Warm both binaries on the first 512 primes
in each band, then run each window twice in opposing orders.
Time from process launch to receiving the complete output stream,
including all parsing, per-process initialization, direct checks
and writes. Compare bytes on every run. Charge both compilations
and common axis and prime preparation separately. Require at
least 25% lower aggregate time and a win in both orders and
each window, even after including preparation and compilation
at this workload. This is a local timing on a subset of the
already measured bands. It cannot measure device throughput.

### Timed result

All 4,096 scored positions gave byte-identical streams in the
two versions and both orders, including 5,823 raw hits counted
once per position. The grouped CPU path ran faster in all eight
windows and both orders. The worst ratio of paired totals in
any one window was .379 rounded up. The timing criteria passed
even when charging the common generation of both axes, the
entire two-band prime sieve and all FLINT checks, plus the
respective compilation and warmup to each path.

| M4 seconds | Original | Shared |
| --- | ---: | ---: |
| Common input preparation | .531897 | .531897 |
| Compilation | .533878 | .459342 |
| Warmups | .357159 | .117868 |
| Original first, eight windows | 1.452301 | .476653 |
| Shared first, eight windows | 1.442654 | .506973 |
| Scored windows | 2.894955 | .983626 |
| Charged total | 4.317889 | 2.092733 |

The measured saving was 66.0228% (2.94315×) for scored windows,
51.5334% (2.06328×) with those setup charges. The workload
ends when the raw stream arrives. Reconciliation to surviving
D, the 44-bit reconstruction and primality tests are separate
from this comparison. All eight pairs used the same M4. The
timing run used 6.07 CPU / 6.65 wall seconds, peak RSS
121,896,960 bytes.

### Reproduction

Use the [single-threaded Python 3.12 environment](gfn_ring_probe.md#resources-and-reproduction)
with Clang and the existing sibling quartet header. Both paths
compile in temporary directories. The first command also checks
the earlier census. The second replays just the paired timings.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_wave_transfer.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_wave_transfer.py --timing
~~~
