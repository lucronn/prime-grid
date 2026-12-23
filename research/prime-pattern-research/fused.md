# Fusing the shared Proth chain · 2026-12-16

## Protocol

Use the [shared Proth population](shared.md) with the same sieve, witness,
prime-density model, and optimistic workload. Test whether omitting
intermediate writes can evade the one-year lower bound. Permit arbitrary
block lengths and changing partitions. Compare two literal formats.

* Write only the starting fraction for each block. All arithmetic and
  state inside a block are free. Evaluate maximum gaps of 1 to 16
  squarings, and find the first gap at which writes alone cease to
  reject a one-year search.
* Write a single fraction containing the **exact penultimate power**
  in each block before the last square and possible reduction. This is
  an alternative count of one materialized operand per block. Allow
  arbitrary gaps. Charge every operand once even if several groups consume
  it. Permit the last square and reduction to be fused without writing
  the larger unreduced square.

Reject a representation if compulsory writes at 320 GB/s exceed a
365.25-day T4-year. Compute the bound for ordinary and Eisenstein
fractions, fixed grouping and up to 64 incoming and outgoing groups
per block. Search window lengths 1–128 to sharpen valid inequalities.
Exhaust every block composition on a small Proth chain and compare the
inequality to actual dense bit lengths. Independently enumerate ragged
partitions with a reproducible seed. Charge the same complete candidate
trajectories as the [original experiment](shared.json). There is no
learned predictor, held-out label tuning or assumption of prime inputs.

## Sliding windows cover unequal block lengths

There are \(m=332192804\) states including the seed. Let \(B=18865889\)
be the optimistic number of complete candidate paths for 50% modeled
odds. Write \(s=1\) for rationals and \(s=2\) for Eisenstein fractions.
For a reduced fraction, let \(H\) be the log base two of the larger
absolute numerator and denominator, using the norm instead of absolute
value for Eisenstein integers. Literal storage costs at least \(H/s\)
bits. The [cubic character and overlap arguments](shared.md) give
\(H\ge1\) everywhere and

\[
 K=(m-s)B-261724569600
 \le \log_2\operatorname{lcm}_{j\text{ on these paths}}N_j-sB .
\]

Each candidate follows consecutive blocks. A block begins with a
shared fraction representing the appropriate residue, makes \(g\ge1\)
squarings, and hands its candidates to the next blocks. A candidate
can change groups at any boundary. Different groups may reach their
boundaries at different steps. Count the final output as a separate
one-state block. Assume at most \(r\) incoming and \(r\) outgoing
nonexact intersections per block. An exact transition means equality
as fractions before modular reduction. All consumers of a shared
source register contribute to that block's outgoing count.

Insert *virtual* states inside each block at each step, the exact
unreduced powers of its starting fraction. Their heights double each
time. This is a mathematical interpolation only. The first format
need never compute or store those values. Let \(V\) be the sum of
the heights of the charged fractions, one per block. Two bounds hold.

| Charged fraction | Total of virtual heights including block starts, at most | Total nonexact edge weight, at most |
| --- | ---: | ---: |
| Start, all \(g\le G\) | \((2^G-1)V\) | \(r(2^G+1)V\) |
| Exact operand before the final square, unbounded \(g\) | \(2V\) | \(3rV\) |

For the first column of bounds, sum geometric progressions of heights.
For the second, charge \(2H_{\rm source}+H_{\rm destination}\) at
each nonexact transition between adjacent virtual states. Only block
boundaries can contribute. The charged penultimate height dominates
the start height of its own block.

For every window of \(w\) raw transitions, one of two facts holds.

1. If all candidates see a nonexact transition, assign each to its
   first such edge. The assigned sets are disjoint. Their lcms have
   product divisible by the full lcm. The cross-product on each
   edge is nonzero, and the log of its magnitude or norm is at most
   the edge weight plus \(s\). Thus the window's edge weights sum
   to at least \(K\).
2. Otherwise some path doubles its height \(w\) times. The height
   sum at the last state is at least \(2^w\).

Write \(bV\) for the height bound in the table and \(raV\) for the
edge bound. Sum over **all** \(m-w\) windows. Each edge occurs at
most \(w\) times and each ending layer occurs once. This yields

\[
  \text{bits written}\ \ge\ \frac{V}{s}
  \ \ge\ \frac{(m-w)K}{s\left(wra+bK/2^w\right)} .
\]

This holds for adaptive partitions and arbitrary schedules under the
stated storage model. It charges one fresh literal materialization to
the measured tier per block, including the final value. Other costs
are set to zero. Streaming reductions, on-chip retention, implicit
descriptions and paths rejected early can have different costs.

## Results

At 320 GB/s the following write times alone are required. Numbers in
the two time columns are rounded down to three decimals. The last
column reports where the start-only lower bound first drops below a
year. Crossing it gives no algorithm to reach that rate.

| Representation | r | Exact penultimate, any gaps, years | Start at every step, years | First possible start-only gap |
| --- | ---: | ---: | ---: | ---: |
| Rational | 1 | 162.511 | 165.645 | 9 |
| Rational | 64 | 2.864 | 2.926 | 3 |
| Eisenstein | 1 | 81.255 | 82.822 | 8 |
| Eisenstein | 64 | 1.432 | 1.463 | 2 |

At \(r=64\), the penultimate bound uses \(w=45\). This rules out
materializing a final unreduced operand on every block even with
unlimited fusion. The start-only bound leaves a question about the
cost of actually producing the next small fraction. The baseline
assumes the [NVIDIA T4](https://www.nvidia.com/en-us/data-center/tesla-t4/)
at 320 GB/s, a hardware scenario rather than a measured sustained rate.

**A separate early obstruction for one group.** Grant the entire
batch one resident fraction using up to \(C=2^{37}\) bits (16 GiB).
Its height is at most \(sC\). At step \(t\) the original integer
\(X=5^{2^t}\) has \(\log_2 X>2^{t+1}\), already too large at
\(t=36\). A different fraction \(a/b\) must satisfy
\(\operatorname{lcm} N_j\mid |a-Xb|\) or divide the norm of
that difference. Yet the log size is at most
\(s(C+1+5\cdot2^{t-1})\) using \(\log_2 5<5/2\).
This is too small throughout steps 36–51 for rationals and 36–50
for Eisenstein fractions. A fully resident one-group schedule must
therefore cross at least one gap of 17 or 16 steps respectively.
Multiple groups and out-of-core storage are separate models.

**Checks.** Run `python3 -B fused.py`. For \(m=12,j=0\) the code
exhausts the 1,024 possible segmentations. For \(m=28,j=256,\ldots,267\)
it builds 128 independent schedule draws with seed 20261216 and gaps
from 1 to 5. At each start it uses a common integer residue modulo the
group lcm. Direct modular powering checks each last operand, and each
transition is checked against the intersection lcm. All measured
literal lengths met both inequalities, with observed maximum nonexact
degrees from 3 to 7 among the random schedules. The checks exercise
ordinary integer trajectories. The Eisenstein extension follows by
the norm argument. A second calculation with exact fractions reproduced
all four thresholds and both forbidden step ranges. Apple M4, Python
3.14.6, 1.66 s wall, 0.31 s CPU, 18.2 MiB peak RSS. No candidate labels
or GPU work were required.
