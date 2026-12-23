# Can a common window of survivor ranks be skipped?

## Protocol before fitting phases · December 21, 2026

The [affine bound](gfn_discovery_family_gap.md) leaves finite
windows open. If residual divisibility clusters near a common
position within ascending runs of roughly equal expected prime
count, a few common intervals might identify rows to skip.
A competing explanation is that a fitted phase follows random
fluctuations in the report positions. The [archived historical
groups](gfn_discovery_history_gaps.md#results-on-historical-reports)
are retrospective data with known aggregate outcomes. Use the
same 27-bit screen, exclusions, group sizes and order. Validate
the rank and stratum hashes. Use n=16 to fit one interval and
n=17 for transfer. Preserve n=18. Count historical reports,
leaving unreported positions unresolved.

Each group has c positions in ascending order. For phase
\(a\in[0,1)\) skip the next \(\lfloor c/10\rfloor\) positions
after rank \(\lfloor ca\rfloor\), wrapping around. Ranks
start at zero. Fit by minimizing the number of previously
occupied groups left empty, then missed reports, then a.
Transfer this single rational phase unchanged. Use a sweep
of exact endpoints with simultaneous changes applied together.
After transfer, fit again with the n=17 labels exposed for
an upper bound. Independently check the oracle extrema.

Use the same quotas and within-group label shuffles as in
the gap study, with a one-sided exact occupied-group test.
Use 8,191 whole-block bootstrap replicates from PCG64 seed
20261221734 for the transfer gain over the shuffle mean.
Require p below .025, a positive lower 95% endpoint and at
least the occupied groups and retained reports of the 30-bit
priority control to advance. The stronger objective is to
retain every occupied group. Report recall, lift and failures
against both priority and deeper controls. A training optimum
carries no significance claim.

In a separate oracle calculation, allow any union of up to
k circular arcs of normalized rank \(i/c\), selected after
seeing every report on that level. Require at least one
report per previously occupied group. Allow redistributing
the aggregate savings among groups. Bound saved jobs for
k=1, 4 and 8, and determine the minimum k permitting 10%
of all jobs to be removed. First protect the singleton phases
and optimize the remaining open gaps. Branch on keeping any
one hit of a lost multiple-report group. Stop at 2,000 nodes
per problem and give a certified interval if needed. Test
the optimizer against exhaustive finite cases including ties,
wrap and groups sharing a phase. Do not interpret oracle
savings as transferable. Use low-priority, offline, single-core
checks with charged census, preparation and decision work.

## Additional control after the first transfer

The single n=16 phase transferred to 417 occupied groups at
n=17. Its conditional upper tail was .02054, with a positive
block interval. The 30-bit control kept all 436. Before
examining a combined rule, freeze \(a=1255/4471\). On the
same n=17 groups, extend to 29 bits. Within each group of
v survivors skip the next \(\max(0,v-c+\lfloor c/10\rfloor)\)
after \(\lfloor va\rfloor\) in ascending survivor order with
wrap. This keeps the old quota, idling any unfilled slots.
Use PCG64 seed 20261221736 for the block interval. Require
the same promotion criteria as before. Reconstruct every
rank and quota with the independent packed NumPy sieve.
Measure also the fraction surviving through 29 and 30 bits
inside and outside the original 27-bit discard window.
This second use of the reports diagnoses a mechanism on the
same labels. It cannot independently confirm a discovery.

## Measured transfer

At n=17 the fitted phase kept **417 of 436 occupied groups**
and 579 of 630 reports. This was 10.605 groups above the
conditional shuffle mean. The 30-bit priority control kept all
436 groups and all 630 reports using 82,052 fewer tests.
Retire the single-window rule for these historical panels.

| Power and search | Tests | Kept | Missed | Recall | Lift over shuffle | Occupied | Lost single / multiple |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16, fit at 27 | 67,631,871 | 1,737 | 166 | 91.28% | 1.01417 | 1,302 | 71 / 5 |
| 17, transfer at 27 | 39,954,396 | 579 | 51 | 91.90% | 1.02115 | 417 | 18 / 1 |
| 17, oracle refit at 27 | 39,954,396 | 582 | 48 | 92.38% | 1.02644 | 418 | 16 / 2 |
| 17, transfer after 29 | 39,954,396 | 615 | 15 | 97.62% | 1.00976 | 430 | 6 / 0 |

The [priority control](gfn_discovery_history_gaps.md#results-on-historical-reports)
at n=16 kept 1,724 reports in 1,281 groups at 27 bits and
1,902 in 1,377 at 30 bits. At n=17 the priority controls at
27 and 29 bits kept 568 in 409 and 605 in 427. Among the
4,438,884 positions in the original n=17 discard window,
4,132,427 survived 29 bits and 3,987,277 survived 30 bits.
The respective survival fractions of 93.09608% and 89.82611%
compare with 93.10119% and 89.82061% outside that window.
The small difference changes direction.

For a group with v live ranks, h reports and d omitted,
a shuffle misses the group with probability
\(\binom{d}{h}/\binom{v}{h}\). Convolution of the resulting
Bernoulli laws gives the inclusive occupancy upper tail.
Bootstrap whole base blocks for the gain in percentage
points of the 869 groups versus that conditional mean.

| Transfer | Shuffle mean | Upper tail | Gain, pp | 95% block interval, pp |
| --- | ---: | ---: | ---: | ---: |
| 27 bits | 406.39504 | .020536 | 1.22036 | .38563 to 2.03081 |
| 29 bits | 426.43547 | .155663 | .41019 | −.14237 to .88891 |

The first p-value compares against uniform within-group
shuffles. It uses one frozen rule in a repeatedly examined
archive. It carries no adjustment across earlier studies.
The 29-bit extension reuses these reports. Neither comparison
supplies an independently confirmed increase in prime frequency.
The n=18 data remain reserved.

## Exact oracle costs

For a skipped run of d positions following rank
\(\lfloor ca\rfloor\), a report at i is lost for
\(a\in[(i-d)/c,i/c)\) modulo one. Sweep the endpoints,
updating every tie before scoring. At zero use the direct
rank predicate. The lexicographic optima at n=16 and 17
are respectively \(1255/4471\) and \(7663/25686\).
A second calculation characterized the event of losing
an occupied group directly. For a last lost report p put
\(D=\max_r((p-r)\bmod c)\) over reports r in that group.
If \(D<d\), its loss interval is
\([(p-d)/c,(p-D)/c)\) modulo one. These disjoint last-report
events reproduced the minima. A third check evaluated the
possible minima at zero and at every report exit.

For a union of arbitrary arcs, protect every phase with a
singleton report. Between consecutive protected phases
\(x<y\), adding one to y at wrap, the open gap contains
\[
 \sum_c n_c(\lceil cy\rceil-\lfloor cx\rfloor-1)
\]
jobs for group multiplicities \(n_c\). Each permitted arc
lies in one such gap. The k heaviest gaps give an exact
upper bound when other groups are ignored. If this choice
loses a group, every feasible choice protects at least one
of that group's reports. Branch on each of its phases,
retaining the best feasible cost. This covers all solutions
and terminates because each branch adds a protected phase.
The largest gaps between *all* reports give a feasible
starting value.

| n | Allowed arcs | Maximum jobs saved with every group preserved | Percent saved | Test-count speedup |
| ---: | ---: | ---: | ---: | ---: |
| 16 | 1 | 509,120 | .67752% | 1.00682× |
| 16 | 4 | 1,898,877 | 2.52695% | 1.02592× |
| 16 | 8 | 3,617,874 | 4.81453% | 1.05058× |
| 17 | 1 | 1,165,870 | 2.62623% | 1.02697× |
| 17 | 4 | 3,506,117 | 7.89786% | 1.08575× |
| 17 | 8 | 5,696,325 | 12.83150% | 1.14720× |

At n=16 the 7,514,498-job target requires at least **19 arcs**,
and a feasible 19-arc solution saves 7,623,298 jobs. At n=17
the 4,439,328-job target requires **six arcs**, and six can
save 4,666,992. The exact optima requested above used at
most 15 search nodes each. Counting all 119,538,257 positions
includes groups with no historical reports. The one-arc
solutions still omit six and eleven reports from multiply
occupied groups. These are post-label upper bounds with free
redistribution of the total quota. A real search must choose
its arcs without the labels.

## Reproduction and cost

Run [the driver](gfn_discovery_history_arcs.py) using the
[offline command prefix](gfn_discovery_middle_rates.md#reproduction)
from this directory. It compiles the existing packed C++
census in a temporary directory and verifies the snapshot,
stratum and rank hashes. An independent reconstruction in
NumPy matched the n=17 ranks and all three survivor totals.
Exhaustive tiny-circle comparisons passed 192 multi-arc
optima and 64 fixed-quota sweeps. Independent loss-polynomial
calculations gave .020535875834642182 for the original
transfer, and a separate rolling last-report calculation
matched both single-gap maxima.

The final one-core M4 run used 5.66 user and .54 system
seconds over 23.08 elapsed seconds. Census build and replay
took 5.12 and 5.57 elapsed seconds. Fitting and evaluation
used .036 CPU seconds, transfer including controls .051,
oracle calculations .068, deeper reconstruction 2.794,
and combined scoring .007. With the preliminary run, parent
cost was 7.78 CPU / 24.86 summed elapsed seconds, peak
144,654,336 bytes. Independent checks used 4.52 CPU /
10.77 summed elapsed seconds. No physical labels or cloud
work in this comparison.

The [physical depth study](gfn_discovery_history_gaps_price.md)
already charges additional screening, retries, proof and
independent replay. This experiment gives no transferable
saving. Keep [the two conditional 50% budgets](gfn_wave_grant_limit.md#result)
at 112,535.807783 and 113,653.136004 T4-years, 1×.
A different window feature needs a source of information
about future strikes that survives the matched deeper screen.
