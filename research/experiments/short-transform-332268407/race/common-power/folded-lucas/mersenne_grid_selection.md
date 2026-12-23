# Do the prime patterns select better Mersenne candidates?

I tested the colored grid around every exponent on the [previous list](principal_mersenne_sign_returns.md).
Exact patches learned from eight smaller known Mersenne prime exponents
missed all 14 larger discoveries at every size from 7 by 7 through 13 by 13.
The small sample leaves uncertainty about other rules. I found **no
validated improvement in discovery odds** from this method.

Separate divisibility checks and reuse of public results eliminated
**25,335** candidates, leaving **7,321,880** exponents in the local
interval. These are partially screened candidates. The [T4 reference
calculation](packed_prefix.md) already assumes much deeper screening,
so it still projects about 110,663 GPU-years for a 50% chance of discovery.

[Grid replay](mersenne_grid_selection.py) · [Independent enumeration](mersenne_grid_check.py) · [Grid detail](<../../../../../figures/Prime Patterns.png>) · [Separate proof reuse calculation](construction_low_degree.md)

## A restriction on the actual numbers

Extend the grid upward at its original width \(W=32,767\), keeping 1 at
the original center. One step up and right adds
\(D=W-1=32,766\). Every five consecutive cells on that diagonal include
a multiple of 5. Any run of four primes all greater than 5 therefore visits
the residues \(1,2,3,4\) modulo 5, in that order.

**No prize-size Mersenne number \(M=2^p-1\) with p prime can be a member
of such a run.** The following table uses the periods 4, 3 and 12 of
2 modulo 5, 7 and 13. Here \(D=6\bmod455\), with remainders
\(1,-1,6\) respectively.

| p mod 12 | M mod 5 | M mod 7 | M mod 13 | Forced position | Composite neighbor in the proposed run |
|---:|---:|---:|---:|---:|---|
| 1 | 1 | 1 | 1 | 1 | \(7\mid M+D\) |
| 5 | 1 | 3 | 5 | 1 | \(7\mid M+3D\) |
| 7 | 2 | 1 | 10 | 2 | \(7\mid M+D\) |
| 11 | 2 | 3 | 6 | 2 | \(13\mid M-D\) |

The proof applies as soon as \(M>3D+13\), which holds at \(p=17\).
The replay checks every smaller prime p separately. It also enumerates
the 455 possible step residues and all four positions for each p class.
For 32 residues, at least one neighbor is always divisible by 5, 7 or 13.
For widths \(2^m-1\), this particular obstruction applies precisely when
\(m\equiv3\bmod12\) by the period of 2 modulo 455. Width matters. At
width 31 the four cells 67, 97, 127, 157 are prime and \(127=2^7-1\).

The Mersenne numbers with prime \(p>5\) also occupy only eight columns.
With zero-based x starting at the left, \(x\equiv16,385-2^p\bmod W\).
Since \(2^{15}=1\bmod W\), the eight units modulo 15 give columns
1, 8,193, 14,337, 16,129, 16,257, 16,369, 16,381 and 16,383.
These restrictions apply to composite Mersenne numbers as well.

## Using the pattern around p instead

The input is the original indexed PNG, SHA-256
\(\mathtt{cb98d8f1ec5c481472ba87847ed15b4cca82ffce130e76cf1653e15e4a5ef7a6}\).
On the 7,347,215 prior candidates from 335,544,235 through 500,000,000,
34,767 exponents are members of four-prime runs. Their sorted
little-endian uint32 digest is
\(\mathtt{77d5bac91f9db553bae8f0f8e88e2d5a304a6fb303c9f0c7eee67ba08aa84dcd}\).
A separate enumeration sieved four simultaneous progressions, checked
the edge of the grid and recovered the same membership digest.

| Exponent color | Slot 1 | Slot 2 | Slot 3 | Slot 4 |
|---|---:|---:|---:|---:|
| \(6k+1\) | 4,559 | 4,541 | 4,537 | 4,742 |
| \(6k-1\) | 3,945 | 4,316 | 4,025 | 4,102 |

If a pool of N entries has K winners and a subset of size m contains
k of them, the ratio of one-draw success rates for uniform draws is
\(Nk/(mK)\le N/m\) when \(K>0\). Even assigning all winners to the
four-run subset allows at most 211.33 times the uniform rate.
Adding position and color permits at most 1,862.42 times for the
smallest of those eight classes. For a factor of 110,000 a uniform
subset could contain at most 66 entries. These are finite-population
bounds on selection alone, with equal per-test costs.

## Wider square neighborhoods

A patch records the center color and every prime pixel in an odd square
centered on p. Exterior cells count as dark. Knowing p modulo 6 determines
the color of any prime neighbor, since the offset at \((x,y)\) is
\(-x-32,767y\) and each cell tested exceeds 3. Thus the bit representation
is lossless for these colored patterns. Faint guides in the illustration
are excluded. For a 13 by 13 patch there are 56 possible bright positions
besides p once the center color is fixed. Smaller squares are prefixes.
The replay checks 257 positions against direct independent primality tests.

The [existing GIMPS split](../../ll-prefix/screen.py) yields eight earlier
known Mersenne prime exponents whose entire arithmetic neighborhood exceeds
3 and 14 known exponents above ten million. Controls are the 2,083
archived verified PRP negatives and 77 additional explicit composite
cases. The fixed lookup rule accepts a patch if any of the eight earlier
exponents has exactly that patch. The six sizes share data and the
historical sets are small. The results are descriptive.

| Side | Distinct patterns in prior list | Smallest nonempty class | Prior entries accepted | Later positives accepted / 14 | Composite controls accepted / 2,160 |
|---:|---:|---:|---:|---:|---:|
| 3 | 16 | 5,439 | 5,515,789 | 11 | 1,634 |
| 5 | 386 | 8 | 1,233,093 | 2 | 357 |
| 7 | 28,549 | 1 | 103,354 | 0 | 27 |
| 9 | 1,025,194 | 1 | 2,368 | 0 | 2 |
| 11 | 4,775,900 | 1 | 42 | 0 | 0 |
| 13 | 7,132,396 | 1 | 0 | 0 | 0 |

### Giving a lookup table all the answers

For each patch j let \(a_j\) count its later positives and \(c_j\) its
entries on the prior list. For the fewest admitted entries at a required
historical recall, keep a cost vector initialized with \(F(0)=0\) and
other costs infinite. At each pattern update in descending order of k
using
\[
 F(k)\gets\min(F(k),c_j+F(\max(0,k-a_j))).
\]
This enumerates whole-pattern acceptance rules, with the benefit of
already knowing all 14 later discoveries.

| Side | Minimum prior entries to cover 7 of 14 | Minimum to cover all 14 |
|---:|---:|---:|
| 3 | 2,969,511 | 6,585,724 |
| 5 | 411,214 | 3,275,720 |
| 7 | 20,449 | 209,468 |
| 9 | 75 | 986 |
| 11 | 0 | 61 |
| 13 | 0 | 0 |

At side 9 the 14 distinct patterns have sorted costs
\(2,2,5,14,15,18,19,41,41,54,73,94,151,457\).
A second program sieves the interval directly, intersects the required
positions, tests every remaining position literally, then tries all
3,432 choices of seven patterns. It omits the earlier sparse-word
exclusions, giving a superset whose total still equals 986. Thus all
14 multiplicities agree. The minimum of 75 caps uniform one-draw
enrichment at 97,962.87 times on this frozen list for any such rule
covering at least seven historical cases. If the historical fraction
is used as a proxy for recall, the maximum empirical enrichment under
that constraint is only 48,981.44 times. The seven least costly patterns
give \((7/14)\times7,347,215/75\), and the mean cost per covered
case can only increase as more patterns are added. This recall constraint is a
diagnostic. Historical recall does not guarantee future recall. At 11
and 13, zero means the matching patterns are absent from the candidate
list, so that lookup produces no testable candidate.

## Two further screens

If q is a prime factor of \(2^p-1\), the order of 2 is p, so
\(q=2bp+1\) and \(q=\pm1\bmod8\). After the earlier \(q<34p+1\)
screen, \(34p+1\) requires \(p=7\bmod12\), while \(38p+1\) requires
\(p=5\bmod12\). These follow from the condition modulo 8 and excluding
multiples of 3. The intervening \(36p+1\) is 5 modulo 8. This establishes
coverage through \(q<40p+1\) for the surviving list.

The position in a run has a built-in relation to these tests.
The first slot has \(p=1\bmod5\), forcing \(5\mid34p+1\). The third has
\(p=3\bmod5\), forcing \(5\mid38p+1\). To see whether run membership
helped after eliminating such effects, I fixed both sets of run members
among prime pairs before computing either power. Expected hits use the
overall hit rate among eligible pairs at the same step.

| q | Eligible pairs | Run members | All hits | Expected run hits | Actual run hits |
|---|---:|---:|---:|---:|---:|
| \(34p+1\) | 234,211 | 1,080 | 13,613 | 62.77 | 69 |
| \(38p+1\) | 219,487 | 1,126 | 11,717 | 60.11 | 68 |

Run members had slightly more exclusions at both steps. The differences
are 0.81 and 1.05 standard deviations under sampling without replacement
within each eligible set. They measure two specific divisibility events.
Every exclusion passed separate FLINT and Python powers and a Lucas
trace check. A separate direct sieve applied the old screens only to
the hits and reproduced the combined digest.

## Public results for the three rarest historical matches

I looked up all nine matches for the three lowest-cost 9 by 9 patterns.
PrimeNet reported factors for six. Among those, \(368019317\) was already
in the \(38p+1\) screen. The remaining five are additional verified
exclusions. All seven published factors pass primality, divisibility
and trace checks. The three other entries had trial depth 76 with no
primality result in the December 18 UTC reports.

| Historical exponent | With known factors | Untested |
|---:|---|---|
| 32,582,657 | [338056517](https://www.mersenne.org/M338056517), [368019317](https://www.mersenne.org/M368019317), [368220617](https://www.mersenne.org/M368220617), [438550997](https://www.mersenne.org/M438550997) | [460022657](https://www.mersenne.org/M460022657) |
| 57,885,161 | [478814321](https://www.mersenne.org/M478814321) | [356472821](https://www.mersenne.org/M356472821) |
| 136,279,841 | [429531701](https://www.mersenne.org/M429531701) | [473666771](https://www.mersenne.org/M473666771) |

| Set | Count | SHA-256 on sorted little-endian uint32 |
|---|---:|---|
| Both direct screens | 25,330 | f953a5a3423ca6fe1c075c667a147b582f2731750d1211989f127d5fa191696f |
| After both screens | 7,321,885 | 692f47554f33e9c528043b5ff34d95d146a67ae4d767af9829693546cf1ba80a |
| Additional PrimeNet exclusions | 5 | 9ce49e8d395c4a2f001c32329397f38c3d681ca578c310256fee1ebcf46419ca |
| Remaining | 7,321,880 | 45ee2c13f7533ddaa5e1059db756653215310e9b7bfc1a5eede21413735a625e |

The final sum is 3,057,175,205,191,278. The full replay took 22.4 CPU
seconds, including 16.0 seconds rebuilding the earlier list. The
independent neighborhood enumeration took 2.2 CPU seconds. Both use
one low-priority thread and local data.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B mersenne_grid_selection.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B mersenne_grid_check.py
~~~
