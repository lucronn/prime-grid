# A million boards beyond the 115 million cutoff

We found prime divisors for **627,643 of 41,000,000 distinct
100-million-digit candidates**. The other 40,372,357 still
need primality tests. Every marked entry on **531,048 boards**
passed through 153,380,000.

- Inspect the **only** board where five numbers in the original
  line of 13 fell. Select a coral cell to see its least divisor.
  [Shift 88,941](https://lucronn.github.io/prime-grid/magic/#scan-88941)
- The two boards with seven confirmed composites have two
  affected seeds in common, 15,143,827 and 15,263,957.
  Use Next to switch between them.
  [Shift 11,208](https://lucronn.github.io/prime-grid/magic/#scan)
  · [Shift 481,415](https://lucronn.github.io/prime-grid/magic/#scan-481415)
- All 41 entries passed on **21 consecutive boards**, the
  longest run in this sample. That is 861 distinct candidates.
  [Shift 777,608](https://lucronn.github.io/prime-grid/magic/#scan-777608)
  · [Shift 777,628](https://lucronn.github.io/prime-grid/magic/#scan-777628)

## Protocol fixed before the scan · December 24, 2026

Use the [115M construction](prime_thirteen_magic_wheel.md)
unchanged at **every** shift k from 1 through 1,000,000 on its
41 marked positions. The intervals for distinct seeds do not
overlap and the stride is positive. This gives 41,000,000
distinct 100,000,000-digit integers. The original exclusion
through 115,000,000 applies to all. Check every prime above
that cutoff through 153,380,000. A separate calculation of
the added product predicts about 1.53% of positions struck.
The locations of the strikes and the histogram are unseen.

1. Compare two implementations of the same screen. Both share
   the expensive construction, prime stream, remainder tree
   and affine coefficients. The control already solves one
   congruence for a million shifts per site and prime. Test
   whether a 32-bit approximation with a proved error margin
   avoids enough exact reductions to pay for its setup.
   Alternate the order by batch. Require identical triples
   (prime, seed, shift) including repeated strikes. Require
   at least 5% lower total CPU including construction and
   selection for a speed claim, with lower kernel CPU in both
   orders and in the final band above 140 million. Time the
   common costs once and charge in full to both methods.
2. Compare the original uniform sample of 4,828,022 jobs with
   a uniform sample after removing proved composites. Use
   the smallest integer quota keeping at least the same
   discovery coverage for every possible fixed prime count.
   Require at least 1% fewer jobs. Separately price the
   extension including the independent run. Require an
   independent reconstruction and agreement on all event
   digests, distinct removals, board counts and examples.
   A screen gain applies only against stopping at 115 million
   on this family. It cannot reduce an unrelated estimate.
3. Record the full histogram of distinct positions lost per
   board and the first shift attaining each count. These are
   examples picked after screening. They supply no evidence
   for a ranking rule. Leave every unstruck entry unlabeled.

Use a single low-priority CPU thread. Limit each program to
120 CPU seconds. Stop on any mismatch. Include startup,
verification, memory and costs separately. Use no GPU and
run no primality tests on these large inputs.

## What the sieve proved

The 2,050,980 new primes produced 632,465 divisibility
records. Counting a candidate once even when it had multiple
divisors leaves 627,643. The histogram counts distinct
eliminated sites among the 41 marked on each board.

| Sites eliminated | Boards | First shift |
| ---: | ---: | ---: |
| 0 | 531,048 | 4 |
| 1 | 339,278 | 6 |
| 2 | 104,650 | 1 |
| 3 | 21,454 | 44 |
| 4 | 3,184 | 769 |
| 5 | 351 | 818 |
| 6 | 33 | 2,294 |
| 7 | 2 | 11,208 |

The original line remained intact on 818,062 boards and
the square on 870,097. Both passed together on 745,603.
Three positions are shared between the two. On shift 88,941
the line lost rows 2, 8, 10, 11 and 13 counting from the top.
The other 36 marked positions on that board passed.

| Row | Original seed | Least divisor of the lifted number |
| ---: | ---: | ---: |
| 2 | 14,963,653 | 137,341,219 |
| 8 | 15,143,833 | 117,207,799 |
| 10 | 15,203,893 | 134,057,881 |
| 11 | 15,233,923 | 144,282,767 |
| 13 | 15,293,983 | 145,549,757 |

## Was one five-hit line surprising?

**About one per million is expected.** This is a check
after seeing the boards. Choose a starting shift uniformly
from 1 through $10^{25000}-999999$ and inspect one million
consecutive shifts. The table gives expected counts for that
experiment using the actual prime divisors in the new band.
The observed column uses the first million consecutive shifts.

| Event | Expected per million | Observed |
| --- | ---: | ---: |
| All 13 clear | 818,615.557 | 818,062 |
| Exactly five struck on the line | 0.947008 | 1 |
| At least five struck on the line | 0.966906 | 1 |
| All 41 clear | 531,946.118 | 531,048 |
| Exactly seven struck anywhere | 2.587461 | 2 |
| At least seven struck anywhere | 2.768279 | 2 |

Each new prime forbids distinct shifts at distinct sites.
The slope in the congruence below is nonzero and all seeds
are distinct modulo p. In a full period, the probability
that m specified sites all pass is

$$
C_m=\prod_{115000000<p\le153380000}(1-m/p).
$$

The product runs over primes. For n sites the probability
that exactly j are struck follows by inclusion-exclusion
over which of those j also survived,

$$
P_{n,j}=\binom{n}{j}\sum_{i=0}^j(-1)^i\binom{j}{i}C_{n-j+i}.
$$

For the actual finite interval, write L = 2,050,980 and
$H=10^{25000}-999999$. Truncating the two Bonferroni
bounds at orders 23 and 24, each CRT progression incurs
a rounding error below one in its count. The absolute error
in each $C_m$ is at most

$$
2(mL)^{24}/H + (m\sum_p 1/p)^{24}/24! < 2.6\cdot10^{-29}
$$

for $1\le m\le41$, uniformly in the location of the
interval. Take $C_0=1$. This suffices after multiplying by
the binomial coefficients above. Sum the single-board
probabilities over the million offsets by linearity of
expectation. This avoids assuming independence of the
boards or even of the positions on one board.

For reproducibility, enclose $\sum_p p^{-d}$ between
$s_d/2^{150}$ and $(s_d+L)/2^{150}$ using the following
integer sums $s_d=\sum_p\lfloor 2^{150}/p^d\rfloor$ in
order from d = 1 to 5.

~~~text
21973104115253472616153162986209057215434388
166081433645313086438552455929921840
1263968099664288102256991414
9684977880104469491
74703693279
~~~

For $-\log C_m$ multiply each enclosure by $m^d/d$ and
sum. The omitted tail lies between zero and
$L(m/Q)^6/[6(1-m/Q)]$ for $Q=115000000$. Arb at 230 bits
enclosed the two exact-hit expectations at 0.94700818341922
and 2.587461094970 within $10^{-11}$. A separate odd sieve
with six terms, decimal scaling and repeated differences
reproduced the rounded table. The two checks cost 1.37 and
1.16 M4 CPU seconds. These frequencies describe the sieve,
with primality of every survivor still open.

## How to check a million shifts at once

Using $F,A,r,M$ from the [construction](prime_thirteen_magic_wheel.md#why-every-board-works),
the integer at seed n and shift k is

$$
N_n(k)=1+F(An-r+Mk).
$$

For a new prime p dividing F all remainders are one.
Otherwise $FM$ is invertible and the only forbidden shift
modulo p is

$$
k\equiv u+wn,\qquad u=(Fr-1)/(FM),\quad w=-A/M\pmod p.
$$

Since every new prime exceeds a million, that residue gives
either one shift in the sample or none. A shared product
tree reduces the 166-million-bit primorial tail to the new
primes. The direct control evaluates the residue for each
of 84,090,180 prime and site pairs. All divisibility results
are exact. Each triple specifies a full integer by its seed
and shift without writing 100 million decimal digits to disk.

### A 32-bit approximation with an exact fallback

Let $B=2^{32}$, $C=10^6$, $d=n-n_0$ with the smallest marked
seed $n_0$, and $x=(u+wn_0)\bmod p$. Take w in $[0,p)$.
Compute

$$
z=(\lceil Bx/p\rceil+d\lceil Bw/p\rceil)\bmod B.
$$

Before reducing modulo B the rounding error is nonnegative
and strictly less than $1+d$. For a true hit, the exact
phase after removing whole turns is $Bk/p$ with
$1\le k\le C$. Even at the maximum d of 360,372,
$BC/115000000+1+d<B$. The rounding cannot cross the next
turn for a hit. Therefore we need exact evaluation only at
$z\le\lfloor BC/p\rfloor+1+d$. This also accounts for
spurious small values caused by wraparound on other inputs.
The implementation checked 984 boundary cases and matched
the direct control on every observed event.

## Cost and independent checks

The control and the approximation shared 6.141957 CPU seconds
of construction and prime preparation, 2.374938 of coefficient
calculation and 0.238806 of grouping and selection. The table
charges these costs in full to both alternatives.

| M4 CPU seconds | Direct | 32-bit filter |
| --- | ---: | ---: |
| Through 140M, direct first | .057374 | .027544 |
| Through 140M, filter first | .052221 | .026049 |
| Above 140M, direct first | .028601 | .013803 |
| Above 140M, filter first | .030553 | .013973 |
| All site reductions and collection | .168749 | .081369 |
| Total for each alternative | 8.924450 | 8.837070 |

The last calculation ran 2.07× as fast inside the loop.
The **0.98%** measured total saving fell short of the 5%
gate. The export replay gave 9.009424 versus 8.917039 CPU
seconds. Retire this optimization as a source of material
end-to-end savings on these boards.

The [independent replay](prime_thirteen_magic_scan_check.py)
rebuilt the original seeds, prime product and rounding
multiplier with a segmented odd sieve and Arb intervals.
It combined F before reducing down a separate tree. For
all 84,090,180 pairs it substituted the computed root back
into the original expression. No p divided F. Both event
digests and all eight groups agreed with the [main
scan](prime_thirteen_magic_scan.py). Total process costs
include startup and the comparisons.

| Program | CPU seconds | Elapsed seconds | Peak RSS in bytes |
| --- | ---: | ---: | ---: |
| Main, both alternatives | 9.26 | 9.45 | 507,478,016 |
| Independent replay | 12.69 | 12.95 | 476,692,480 |
| Additional replay for browser export | 9.34 | 9.50 | 507,166,720 |

## How many full tests this saves

Given an unknown fixed number X of primes in the pool, all
X lie among the $S=40,372,357$ survivors of $K=41,000,000$.
For a uniform sample of $n=4,828,022$ distinct candidates
from K, draw $t=\lceil nS/K\rceil=4,754,113$ distinct
survivors uniformly instead. If $X>S-t$ the new sample
cannot miss. Otherwise the two miss probabilities satisfy

$$
\prod_{j=0}^{X-1}\left(1-\frac{t}{S-j}\right)
\le
\prod_{j=0}^{X-1}\left(1-\frac{n}{K-j}\right).
$$

This follows term by term from $t/S\ge n/K$ and $S\le K$.
With one fewer test the guarantee fails for $X=1$.
For five actual primes both chances round to 46.55%.
For six they round to 52.84%. X could be zero. The old
sample size came from a [density assumption](prime_thirteen_magic_wheel.md#search-cost).
The coverage comparison requires no independence of prime
locations, only uniform sampling without replacement and
correct complete tests.

This saves **73,909 full tests (1.5308%, 1.01555×)** at
equal or greater coverage versus stopping at 115 million.
The screen and independent replay cost 21.95 M4 CPU seconds
including the two alternatives. At equal price per second,
the break-even cost per avoided job is below .30 milliseconds.
If a completed primary including retries costs T, the
comparison is $4,828,022T$ against $4,754,113T$ plus the
screen. Add the same budget for delivering a successful proof
and an independent replay to each. Actual T, witness costs,
delivery reliability and X remain unmeasured. The [known
prime power](prime_thirteen_magic_wheel.md#why-every-board-works)
still permits Pocklington verification. No proof was run.

The two sieve implementations remove exactly the same
numbers. The 1.53% comes from depth alone. The separate
fourth-power campaign retains its conditional 91,887.629500
T4-year estimate. Credit zero saving against that estimate.
The next cost to address here is forming the common residues.

## Reproduction and viewer data

Use Python 3.12, NumPy 2.5.5, python-flint 0.9.0 and
gmpy2 2.3.2. Run each command with one thread.

~~~sh
nice -n 19 python -B prime_thirteen_magic_scan.py
nice -n 19 python -B prime_thirteen_magic_scan_check.py
nice -n 19 python -B prime_thirteen_magic_scan.py --viewer
~~~

Sort triples (prime, seed, shift) lexicographically and encode
each field as an unsigned little-endian 32-bit integer. The
SHA-256 digests are

- All events · 3b0ba36e710450097c1c5ee272a376112c000a0066f0f867f8fe3b0b56abdadb
- Least divisors · 86b305b65a9888ce4e7791fa5192d2a47bc7d649084d24b986595092ad8c5b09

The eight examples are inside the [viewer](prime_thirteen_magic_lift.html#scan).
Other shifts use a 4,184,317-byte file on demand. It contains
the 627,643 least divisors ordered by shift then seed,
encoded in Base64. Each record has a one-byte shift increment
from the previous record, starting from zero. The next four
bytes hold $64(p-115000000)+i$ in little-endian order, where i
is the zero-based rank of the seed among the 41 in ascending
order. Decoding all records reproduced the least-divisor digest.
