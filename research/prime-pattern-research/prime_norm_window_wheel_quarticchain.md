# Longer dependent quartic squares

## Protocol frozen before timing · December 20, 2026

Check whether the [short product gain](prime_norm_window_wheel_quarticlimb.md)
persists on a fresh starting integer over 96 dependent steps.
Use the 100,000,022-digit modulus with \(a=83048220,t=-1,v=1\)
and its two field pairs. Seed mt19937_64 with 20261220678,
draw thresholds then balanced digits, fix the last threshold
at zero and the high digit at half radix minus one. Repeat
the 16 mixed scales of the second trial six times without
a reset. Generate fresh GMP digests at steps 1, 2 and 96.
Require all three host paths at step 1 and all nine device
digests, plus exact final array and top trit matches on
every timed and diagnostic visit.

Keep control, aligned and limb. Take the six lexicographic
orders followed by the six in reverse sequence. Give each
arm a full warmup after all transfers. Keep every round.
Require the limb pooled time, median paired ratio, both
halves and both lead orders to improve against control
and against aligned separately. Report aligned versus
control, sampled clocks, first versus last six, stage
diagnostics and spills. A reversal fails the corresponding
transfer claim. Observe how the slower of the three pooled
rates per arm across inputs, largest setup and largest build
affect the [shared calendar](prime_norm_window_wheel_quarticlimbcost.py).
Keep the fallback, proof, reserve and screening charges.
The new test repeats a modulus with new initial data and
has 96 distinct steps. A full primary takes over 332 million.

Use one low-priority local thread. The expected GMP cost
is about 85 CPU seconds before skipping redundant unpacking.
Allow one supervised T4, the existing 150 s work window
and release reserve. Estimated trial work at 13 ms per
square is 56.16 s for the three arms including the reference,
warmup and diagnostic runs, plus the build and transfers.

## Result

All three host paths agreed with GMP on the first square.
The T4 matched all nine checkpoint digests at steps 1, 2
and 96. All 36 timed chains and three diagnostic runs
matched their complete reference digit arrays and top trits.
The independent GMP run used 81.78 CPU and 82.72 wall seconds
on the M4, peak RSS 2,032,533,504 bytes. The three host replays
used 6.17 CPU and 7.01 wall seconds with 508,116,992 bytes peak.

| Arm | Mean ms/square | Median | Min | Max | Mean sampled SM MHz |
| --- | ---: | ---: | ---: | ---: | ---: |
| Control | 12.989933 | 13.009462 | 12.867251 | 13.107782 | 1256.88 |
| Aligned | 12.907401 | 12.908154 | 12.791247 | 13.033625 | 1252.50 |
| Limb | 12.536088 | 12.526939 | 12.433707 | 12.657645 | 1283.12 |

Each arm timed 1,152 squares over 12 repetitions of the
same 96-step chain. All three pairwise comparisons won
12 of 12 rounds. The slowest limb visit beat the fastest
visit of either other arm. Savings below are percentages.

| Comparison | Pooled | Paired median | First six | Last six | Baseline leads | Baseline trails |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Limb vs control | 3.4938 | 3.4633 | 3.4341 | 3.5529 | 3.4016 | 3.5860 |
| Limb vs aligned | 2.8767 | 2.8705 | 2.7791 | 2.9734 | 2.8211 | 2.9324 |
| Aligned vs control | .6353 | .5895 | .6738 | .5973 | .5459 | .7247 |

The memory clock was 5000 MHz. Weighting visit times by
the mean SM clock sampled just before and after each visit
leaves 1.475% saved against control and .500% against aligned.
In the two pairs where limb had a lower sampled clock than
control, it saved 3.402%. Clocks between samples are unknown.
No warnings or spills appeared. Registers matched the prior
second input, including 102 in the new middle kernel.

| Diagnostic ms | Recode | Project | Forward | Middle | Inverse | Interpolate | Carry |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Control | .42663 | 1.38592 | 2.46014 | 3.63178 | 2.54734 | 1.45708 | 1.23934 |
| Aligned | .42700 | 1.37029 | 2.41544 | 3.59821 | 2.51647 | 1.48333 | 1.23256 |
| Limb | .42706 | 1.39695 | 2.28648 | 3.53089 | 2.40612 | 1.40312 | 1.23591 |

Using this assignment alone, the [full calendar](prime_norm_window_wheel_quarticlimbcost.py)
at 1.6 ns gives 298,560.08 years for control and 289,069.76
for limb, including 937.99 years of additional waiting for
release six in the latter. The maximum pooled rates and
setup and build across all three trials still come from
the original pilot. Keep **290,324.77 years** at the
conditional .500083251 score. The [screening comparison](prime_norm_window_wheel_quarticfrontier.md)
checks how much of a future GPU gain the CPU could absorb.
No complete primality test was run.

## Supervision and offline replay

The first allocation request returned Service Unavailable.
After 64.41 s the controller had reconciled the request
with no assigned endpoint or report. A fresh account check
also showed zero assignments. The retry received one T4.
The build took 36.520 s, the trial 61.225 s and the total
request through release 112.912 s with 17 meter checks.
The successful request carried .041401 estimated CU. The
controller also reserved .023615 CU in its elapsed estimate
for the unsuccessful request. Both recorded zero metered
change. A fresh account check showed zero assignments and
zero rate. Report SHA-256
`df82f910721445acc9389f2d7e06bb61ebf6ac9ecbb78a03911b09f26c0fc338`.

The validator rejected 13 malformed synthetic logs. All nine
earlier modes passed offline checks on their archived reports.
Run the following locally with the project's GMP, FLINT and
NumPy dependencies. The last two consume existing archives.

~~~sh
python -B prime_norm_window_wheel_quarticlimb.py --chain --reference
python -B prime_norm_window_wheel_quarticlimb.py --chain --host
python -B prime_norm_window_wheel_quartict4.py --limb-chain --verify 36d5775b85c04a209fd567f4149ab61e
python -B prime_norm_window_wheel_quarticlimbcost.py bbd3736e334a464b80252f0eeed18ae0 --confirm 2a3db0a29f91420a8f1e202eada3676f --chain 36d5775b85c04a209fd567f4149ab61e
~~~
