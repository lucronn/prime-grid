# Exact message limits on tiny residue grids

One bit from each of four seeds raises the best one-test hit probability
from **16/64 to 29/64** in a two-column example. With three tests the
same bit budget attains the full-information optimum of 43/64. A second
example separates one and two bits exactly. These are finite controls
for the [disclosure model](gfn_discovery_channels.md). The small moduli
and dense survival events give no estimate of prime enrichment.

## Four targets

Fix the public history. Each of X₁, X₂, Y₁ and Y₂ is an independent
uniform pair of bits. Target (i,j) wins if Xᵢ+Yⱼ avoids 1 modulo 2 in
both columns, equivalently if the two vectors are equal. A sender
observes its own vector only and sends one bit simultaneously with
the others. The decoder can choose any t of the four targets.

| Tests t | Fixed set | Balanced bits | Arbitrary bits | Full vectors |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 16/64 | 28/64 | 29/64 | 43/64 |
| 2 | 28/64 | 42/64 | 42/64 | 43/64 |
| 3 | 37/64 | 43/64 | 43/64 | 43/64 |

For one test, X₁ and Y₁ can send the indicator of 01, and X₂ and
Y₂ the XOR of their bits. For two and three tests every seed can
send the XOR. Among the 256 assignments there are 84 misses even
with full information. Equal X vectors give 4 choices and 9 ways
for the Y vectors to miss both. Distinct X vectors give 12 choices
and 4 ways to miss both.

The [optimizer](gfn_discovery_channels_grid.py) partitions the complete
assignments by the tuple of messages. In each part it selects the t-set
whose **union** of wins covers the most assignments. These maxima add
because the decoder can choose a different set for each tuple. Binary
feedback before the first hit gives only failures, so the tested set on
that path suffices. Fixing all random coins gives a deterministic rule.
A randomized rule averages these scores and cannot exceed their maximum.
Complementing any bit just permutes the decoder table, leaving 8⁴ = 4,096
maps to check. The balanced restriction keeps three maps per sender.

## Two targets with a four-bit input per seed

Let X and Y each contain two independent uniform residues modulo 4.
Choose one of A = X+Y and D = X+cY. A target wins when neither of its
two entries equals 2. Each wins on 144 of the 256 states.

| c | Fixed | Affine bit each | Arbitrary bit each | Full vectors |
| ---: | ---: | ---: | ---: | ---: |
| −1 | 144/256 | 168/256 | 172/256 | 188/256 |
| 2 | 144/256 | 168/256 | 184/256 | 207/256 |

The affine column checks every XOR of a subset of the four input bits,
up to complementation. For the arbitrary-bit optimum let d(x,y) be
the indicator of an A win minus the indicator of a D win. For every
y the sum over x is zero because X enters both forms with coefficient
one. Fix the set S of X symbols sending one and put

    h(y) = sum of d(x,y) for x in S.

Even with all of Y revealed, the two X messages give opposite signed
advantages h(y) and −h(y). The gain above always choosing D is the sum
of |h(y)|. A single Y bit giving the sign of h attains that bound. Thus
checking all 2¹⁵ sets S up to complementation solves the full 2³⁰-map
problem. Direct enumeration of both senders agrees in each corresponding
one-column case.

* For c = −1 each seed sends whether its first odd coordinate equals 1.
  The bit is zero if neither coordinate is odd. Choose A for unequal
  bits and D for equal bits.
* For c = 2, X sends whether both coordinates are nonzero and at least
  one is odd. Y sends whether both are even and at least one is nonzero.
  Choose A for equal bits and D for unequal bits. Conditioning on a D win
  raises the probability of both X coordinates being odd from 1/4 to
  4/9. All 64 such states are among the 144 D wins.

For c = −1 **two bits per seed suffice for the exact full-vector score**.
Encode each vector by an ordered pair with both entries in {1,3}.
Keep two odd entries unchanged and replace two even entries by (1,1).
With just one odd entry s, use the following completions.

| Odd position | X code | Y code |
| ---: | --- | --- |
| First | (s,s) | (s,4−s) |
| Second | (4−s,s) | (s,s) |

The decoder maximizing coverage in each of the resulting parts wins on
188 states. This matches the full-information upper bound and the
one-bit optimum proves minimality for equal integer budgets.

## Controls outside the assumptions

For c = −1, letting one sender see both seeds lets it send whether A
wins. Choosing D otherwise achieves 188/256 with one joint bit, above
172/256 for the two separate bits. Copying the first column into the
second keeps each individual column uniform but makes every local
message a function of a single residue. The one-column enumeration
gives 14/16 for one bit each and 12/16 for a fixed choice. Both exceed
their independent-column counterparts.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_discovery_channels_grid.py
~~~

The final one-thread M4 run used .20 CPU and .21 elapsed seconds,
21,118,976 bytes peak RSS. Including pilots and separate witness
calculations the total was .94 CPU and 1.11 elapsed seconds.
