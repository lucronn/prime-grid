# Trimming the shared-multiplier screen after the 40-bit census

## Protocol before timing · December 23, 2026

Use [the archived fourth-power census](gfn_family_four_even_census.md)
and the two reduced axes selected by [the pruning rule](gfn_family_four_prune.py).
Compare arm 2 of the [shared-multiplier host](gfn_family_four_mark_host.py)
with the same join on those axes. Reuse the authenticated 34-copy
graph. Preserve the original order and arithmetic, including all
82 forward seed ladders, 77 inverse seeds, table capacity, gate
and twelve-unit tag search. Remove discarded terminal entries,
unused transforms and each product with no remaining consumer.
Report graph sizes and construction time separately. Check the
symbolic monomial and scale at every retained terminal.

* Use one binary for both arms. Verify an undefined-behavior
  instrumented build against a separate optimized timer. Require
  both archived 36- and 40-bit triple digests. Filter all control
  triples by the retained addresses and check exact equality to
  the compact outputs after renumbering. Compare every shallow
  synthetic hit to direct powers, all terminal keys at the first
  passing position of every window to their individual powers,
  and every mask count, pass count and pass hash to the separate
  integer gate. Test the old arithmetic and table boundaries.
  Require an intentionally wrong right input to change the
  reduced key hash. Stop on discrepancies.
* Use the synthetic 5C scale for all timing. Take panels
  24 through 27 of the [window schedule](gfn_discovery_fingerprint_t4.py).
  Each has 16 disjoint 8,192-position windows with actual
  widths 73–85 bits. Check disjointness from panels 0–23.
  Warm both arms. At each window run both in the scheduled
  order and then in reverse, inverting the first order on the
  last two panels. Include masking, gate, powers, tags, joins,
  confirmations and hit processing. Check every timed summary
  against the instrumented build. Report the two-arm setup
  measurement separately from the per-window rate.
* Require lower aggregate CPU and elapsed time on both panel
  pairs for a host saving. Report each panel, paired groups,
  pooled time and worst bit width. Use one low-priority M4
  thread. The output concerns cost per equal span of screening
  primes. A campaign comparison also needs enough distinct
  surviving candidates, the cost of selection, the full proof
  schedule and an independent timing check on target hardware.
  Keep actual screening at 40 bits or below.

## Measured result

On the M4, trimming the axes cut CPU time per window by
**3.8992%** and elapsed time by **3.8768%**. Both panel pairs
passed the predeclared comparison. The optimized binary used
the same arithmetic for both grids.

| Grid | Pairs | Distinct survivors at 40 bits | Tags per gate pass | Internal products | Transformed slots | Plan bytes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 2,675² | 7,155,625 | 4,093,353 | 5,350 | 1,672 | 699 | 80,700 |
| 2,448² | 5,992,704 | 3,672,287 | 4,896 | 1,668 | 696 | 75,208 |

Only four internal products disappear because the selected
terminals still use almost all the inputs of the old graph.
The [replay](gfn_family_four_prune_host.py) traces both operands
backwards from the selected terminals, renumbers the live
products in their original order and leaves the scale slot
and the 159 seed positions in place. The compact plan SHA-256 is
`bd8df122ff914d5e525c6ff971c9fa6ea92dda911bbc40bd0aff7661c87521b6`.

The retained 40-bit stock per unit of timed CPU work is .933535
times the original, since the available inventory shrank faster
than the time per window. A gain therefore depends on excess
supply on the larger grid. This comparison prices the same
number of progression positions under both choices. It provides
a host sensitivity for late work only. The smaller grid first
requires the original shallow census.

### Controls

The full graph reproduced the [published digests](gfn_family_four_even_census.py)
for the progression primes and all ordered triples. The reduced
graph reproduced the filtered and renumbered original triples
entry by entry. These are address hits, including duplicates.

| Cut above 32 bits | Primes | Full hits | Reduced hits |
| --- | ---: | ---: | ---: |
| 36 bits | 289 | 760,010 | 635,958 |
| 40 bits | 4,858 | 1,505,438 | 1,259,254 |

Through 40 bits the full and reduced tables made respectively
107 and 97 additional negative probes. The two reduced triple
digests, at 36 and 40 bits in order, are

~~~text
4b68f7e7d687ac77e002234ac7126102ad62ad31c2a2ff33d36e6ba331ca8e75
b4211f203f24270aef963a85ab0fcbc9b7082294c58ab752e0b36c8575fdd855
~~~

The synthetic shallow window had 552 passing positions. Full
and reduced arms confirmed 461 of 472 and 397 of 406 probes
respectively. Direct arithmetic gave the same ordered lists.
All 64 high windows together had 19,207 passing positions,
385 and 332 probes, and zero true hits per sweep. The
[independent gate](gfn_family_square_host.py) agreed on every
pass count and digest. The two direct-power key digests per
window covered 665,990 terminal evaluations across shallow
and high windows. Replacing the first reduced right terminal's
raw operand with the plain seed for two changed its digest.
The inherited arithmetic and table boundary checks passed,
as did the undefined-behavior instrumentation.

### Timing evidence

Each row covers two visits per arm to each of 16 windows.
An initial warmup for each arm was excluded. Pooled times
are sums of unrounded nanosecond records from the timer.
The CPU clock has microsecond resolution in this run.

| Panel | Full CPU µs | Reduced CPU µs | Full elapsed ns | Reduced elapsed ns |
| --- | ---: | ---: | ---: | ---: |
| 24 | 429,338 | 412,911 | 430,298,751 | 414,153,874 |
| 25 | 431,957 | 415,469 | 432,705,252 | 416,353,877 |
| 26 | 429,377 | 412,826 | 430,326,500 | 413,698,000 |
| 27 | 439,814 | 421,805 | 440,736,457 | 422,635,250 |
| Pooled | 1,730,486 | 1,663,011 | 1,734,066,960 | 1,666,841,001 |

| Reduced / full | First pair | Second pair | Pooled | Worst panel | Worst width |
| --- | ---: | ---: | ---: | ---: | ---: |
| CPU | .961784290 | .960238889 | .961008064 | .961829534 | .966925148 |
| Elapsed | .962345190 | .960129510 | .961232201 | .962479842 | .968827801 |

The least favorable width was 78 bits on both clocks.
CPU totals there were 111,807 and 108,109 µs, elapsed totals
111,871,833 and 108,384,542 ns. Widths 83–85 each occur twice
per panel. The physical distribution of late positions can
weight widths differently. A single M4 run gives no device
speedup measurement.

### Setup and reproduction

Loading and authenticating the existing survivor list and
selecting the axes cost .566426 CPU / .679724 elapsed seconds.
The marked graph took .304503 CPU seconds. Building the
additional unused original graph required by the comparison
harness took .299237 CPU seconds. Trimming the marked graph
cost .007682 CPU / .007695 elapsed seconds. Loading all plans
and the control and preparing the masks together took .017757
CPU / .017827 elapsed seconds in the optimized executable.
The per-window times exclude these setup costs, compilation,
process startup, and the separate correctness checks.

Use the [original 40-bit file](gfn_family_four_even_census.md#replay)
and the [shared host environment](gfn_family_four_mark.md#reproduction).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 \
  OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project \
  --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 \
  --python 3.12 python -B -u gfn_family_four_prune_host.py live.bin
~~~

The one-thread run including setup, compilation and audits
used 15.11 CPU / 15.86 elapsed seconds and 379,256,832 bytes
peak resident memory. No GPU, Colab, or terminal labels.
