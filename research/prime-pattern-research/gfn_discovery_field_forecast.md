# Can shared base primes predict which candidates to skip?

## Protocol before opening the 42-bit band · December 22, 2026

The [sibling rule](gfn_discovery_parity_siblings.md) pooled at most
27 related bases that shared all five variable primes. Here each prime
gets its own loss rate using every candidate carrying it. A persistent
excess of divisibility on a subset of the 58 primes could concentrate
future eliminations in predictable cells. Fresh power coordinates at
successive moduli would erase that signal.

Start with the 4,701,323 canonical cells surviving 32 bits. At a cut
b let a_i be the initial count containing field prime i and c_i the
count still present. Score a surviving cell by the sum, over its five
field primes, of floor(2³² (a_i−c_i)/a_i). Flag the largest floor(n/20)
scores among n survivors within each multiplier d. Resolve ties by
increasing (2654435761 × row-major cell index + 20261222) mod 2³².
This would reserve about 95% of candidates for testing. Rebuild the
40-bit and 41-bit masks and record both prediction hashes before the
first 42-bit census. Use 40→41 as a retrospective direction check,
41→42 as the sole new validation. Preserve 43 bits for confirmation.

Count distinct new eliminations Y and those flagged H. For each d
write f_d for the flagged fraction. Set E = sum(f_d Y_d). Require
H/E ≥ 1.05 on the new data, a positive retrospective excess, a
one-sided [model-based Cantelli bound](gfn_discovery_parity_siblings.md#dependence-assumption-for-this-comparison)
≤ .05 and an upper tail ≤ .005 among 8,191 within-d label shuffles
using PCG64 seed 20261222600 + b and add-one correction. Use the
actual number of ordered same-family pairs at each cut. Compare
recall, excess, discarded survivors and retained survivor rate to
matched random selection and direct screening. Report the full
inventory and the added screen and scoring costs. Apply the existing
prime progression screen to all cells. Check all progression primes
independently, every raw match by direct powers, three sample joins
in Python and all retained cells by independent reverse join.

For a sensitivity, suppose the measured flagged and retained removal
fractions imply constant relative log hazards continuing through
the entire remaining range. Estimate the implied relative prime yield
under the [size-conditioned law](gfn_size_conditioning.md). Compare
with a transient effect ending at 42 bits. Price a genuine 5% change
in prime probability at the current depth including screening, retry,
proof and replay costs. The new census tests short-range prediction.
It supplies no positive labels. Keep every unresolved candidate and
give no discovery credit without direct validation of prime enrichment.
Use low-priority single-threaded host jobs and the existing receipts.

### Frozen predictions

The first scoring run used 5.73 M4 CPU seconds including inventory,
1.065 wall seconds for both predictions and 195,444,736 peak resident
bytes. Field counts at 32 bits ranged from 43,499 to 951,106.
The 40-bit selection flagged 189,249 cells and the 41-bit selection
flagged 184,596. Their little-endian packed row hashes in order are

~~~text
1aa2a4c0e22edad7c8c8e95eb78a7a1a96c0fef7db7a170a1f5c3e28f521e6f3
334bd66e687f525afe44e1f658f01423c1c42f6814b1c9e257f43fd9126c4e1e
~~~

For the sensitivity use the negative log survival fractions within
each group divided by that in the entire observed band. Project the
group counts at 42 to the common depth using (42/depth) raised to
each ratio. Compare the retained group's implied singleton rate
with the count-weighted rate on the two projected groups. Also
report the ideal limit if every flag were an unrecognized composite.

## Result on the held-out band

The new ranking failed. Across 61 multipliers it flagged 184,596 of
3,692,511 eligible candidates. It would have discarded 180,235 cells
still unresolved at 42 bits. Keep all 3,603,715 unresolved candidates
for the next stage. The [forward census](gfn_discovery_field_forecast.py)
and [reverse join](gfn_discovery_field_reverse.py) agreed on both
prediction masks, each count and the final mask.

| Cut | Distinct eliminations | Flagged hits | Matched expectation | Ratio | Recall | Upper shuffle tail |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 40 → 41, retrospective | 93,085 | 4,678 | 4,653.49 | 1.00527 | 5.0255% | .35376 |
| 41 → 42, held out | 88,796 | 4,361 | 4,439.09 | .98241 | 4.9113% | .89453 |

On the new band the 8,191 matched shuffles had mean 4,440.40 and
standard deviation 63.96. The deficit from the exact expectation
was 1.22 such deviations. The preregistered 5% increase would
require at least 4,662 hits. The one-sided Cantelli bound was 1.
The small deficit supplies little evidence for reversing the rule.
The retained group had 3,423,480 survivors versus 3,423,558.09
expected at random. Screening first and then retaining the same
3,507,915 candidates could fill every slot with a 42-bit survivor.

There were 36,605 progression primes in the new band, 173,735
raw grid matches and 89,883 hits on previously live cells. Removing
1,087 repeated hits gives 88,796 new composites, 2.404759% of the
starting set. Both implementations checked every match by direct
powers and agreed with three complete Python joins. The packed
row-major 42-bit survivor mask has SHA-256
`73d3cb3efa5893a91e2070a167fa1a276f271dae3e9d155054e7d251177a549c`.

Under the proposed extrapolation of relative hazards the retained
group's modeled prime rate is .984779 times the pooled rate. A
transient effect gives 1. Even assuming every flag is composite
gives only 1.053314 at the same projected counts. A hypothetical
5% prime premium in the old budget would lower the quota to
1,515,303 and save 4,479.18 T4-years after skipping flags.
At the original rate that quota gives only 48.3262% modeled delivery.
The screen supplied composite labels only. Credit zero enrichment.

## Reproduction

Use the [offline environment](gfn_discovery_prefix42.md#reproduction)
on a single low-priority thread. The M4 validation replay took
12.26 wall seconds, 11.94 CPU seconds and 285,655,040 peak resident
bytes. The 42-bit pass took 1.89 wall seconds and scoring both
cuts took 1.11. The separate reverse run took 8.74 CPU seconds
and 181.6 MB peak memory. GPU and Colab usage were zero. The
43-bit outcome band is still reserved.

~~~sh
python -B gfn_discovery_field_forecast.py --validate
python -B gfn_discovery_field_reverse.py --band42
~~~
