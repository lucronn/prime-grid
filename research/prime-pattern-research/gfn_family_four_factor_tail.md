# Can shared factors tell us which candidates to leave until last?

## Retrospective protocol before fitting · December 24, 2026

The [line test](gfn_family_four_lines.md) used spatial neighbors.
Here two cells can be related even on different rows, columns and
diagonals. Use the additive multiplicities of odd primes in the
parameter $z=xy$. They are available from the two small axis tables.
They can correlate with the same modular screen through shared
powers. Predicting a later screen requires any correlation to
persist across different sets of screening primes.

* Use distinct products from the [released census](gfn_family_four_even_census.md)
  for $P_n=(4z^4)^n+1$. At $n=2^{21}$ fit on the transition from
  32 to 36 bits. Split the 32-bit products by alternating blocks
  of 4,096 in ascending z. Each block receives weights fitted
  only on the opposite half. Within each training half center the
  failure flag by integer part of $z/2^{30}$ and $v_2(z)$.
  Score each odd prime by the sum of those residuals over all
  its occurrences, divided by the square root of the occurrence
  count plus one. Count repetitions. Sum the weights for every
  occurrence in z and round to millionths. Check the decomposed
  axis scores by directly dividing sampled z. Include a fit
  with shuffled failures in each stratum, PCG64 seed 20261224731.
* Predict the omitted tail on the 36-bit list. Use 405,102 out
  of 1,937,681 as the omission fraction, corresponding to the
  [illustrative 1% price target](prime_thirteen_four_fresh.md#how-much-enrichment-would-move-the-total-cost).
  Within each valuation use consecutive batches of 4,096 sorted
  products as in the price classes. Round cumulative quotas down
  across batches. Defer the highest scores. Use identical random
  priorities for ties, shuffled fit and uniform control with
  seed 20261224732. Freeze the digests before loading the
  40-bit list. Measure survivors deferred and composites
  identified by the direct screen at the same quota.
* Reuse the scores at $n=4$ on the released every-eighth
  subsample of 40-bit survivors, after its own 14-bit and
  16-bit screens. Keep the same batches as the full 40-bit
  pricing inventory, using seeds 20261224733 and 20261224734.
  Compare with deferring known 16-bit failures first at the
  earlier cut. Recover the earlier [proved list](gfn_family_four_yield.md)
  and verify its digest after freezing both selections.
* Use 19,999 matched draws and 9,999 bootstrap resamples of
  height regions defined by the first z of each batch. Count
  lower tails for the deferred group. Require fewer survivors
  than matched expectation at the physical cutoff and fewer
  proved primes at the deeper reduced cutoff, both with one-sided
  p below .025 and 95% block upper ratios below one. Also require
  at least 3.9% fewer proved primes in that tail to pursue the
  model. Count missed primes if the deferral were permanent.
  Score smaller cases as retrospective controls only. Keep
  the unreleased screens and all confirmation sets sealed.

## Shared-factor results

The two halves trained on 2,524,715 and 2,527,232 products
respectively. The 81 odd primes ranged up to 431. Scores were
available for all 4,542,689 survivors of the 36-bit screen.
The 949,718 products deferred by this ranking included **93,938**
of the 449,336 products removed in the next screen. The conditional
mean was 93,940.52. Direct screening could place all 449,336
known composites in those slots, respecting every batch quota.

| Outcome in deferred group | Slots | Matched mean | Factors | Permuted fit | Uniform draw | Factor ratio and 95% interval | Lower p |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Pass at 40 bits | 949,718 | 855,777.48 | 855,780 | 856,201 | 855,539 | 1.000003 [.999368, 1.000667] | .50650 |
| Proved prime at n = 4 after 14 bits | 46,201 | 1,821.82 | 1,813 | 1,873 | 1,808 | .995158 [.960844, 1.029524] | .41010 |
| Proved prime at n = 4 after 16 bits | 40,521 | 1,821.49 | 1,814 | 1,869 | 1,877 | .995888 [.959056, 1.032458] | .42540 |

The [factor implementation](gfn_family_four_factor_tail.py)
uses the first eligible z of each nonempty batch at that cut
to define the resampling region. The two outcome types share
products and axis factors. The randomization compares the
ranking with exchangeable labels within each batch. The block
intervals assume approximately independent height regions.
The reduced minimum of zero missed primes shown by the program
assumes access to the outcomes. The observed 16-bit screen
at the 14-bit quota deferred **854** proved primes, retaining
7,859 of 8,713 in 174,789 slots. The factor score retained
6,900. After extending the starting screen to 16 bits the model
would still miss 1,814 primes by permanently omitting that tail.
Both predictive gates failed.

## Follow-up fixed after the 16-bit comparison

Test whether the deferred group can be filled entirely with
proved composites on the same reduced panel. Starting at 14
bits, record each integer cutoff through 19 bits. Compare one
pooled quota with the 1,002 individual batch quotas. Measure
all batches still short and the unavoidable number of unresolved
products needed to fill their quotas. Cross-check every survivor
by two methods. Generate forbidden residues with roots of unity
and separately take exact gcds of each candidate with products
of eligible primes. Recover the same certified prime digest on
the 14-bit and 18-bit lists using the identical Euler check.
Time the two lists in alternating order in blocks and charge the
faster complete 18-bit sieve to its reduced replay. Report both
sieve prices. Only compare work after common 14-bit screening.
A reduced replay uses the existing proof records. An extrapolation
to the prize family would also have to pay for deep screening.

## Direct screening and the price of extending it

On these **220,990 reduced inputs** the first integer cutoff that
supplied the pooled quota was 18 bits. Both exact methods
agreed on every pass and exclusion through all five extensions.
At 18 bits the 48,477 exclusions exceed the 46,201 required,
but 336 batches still have too few exclusions. Keeping the
per-batch quota would defer 1,421 unresolved products, even
with an optimal assignment. An unresolved product could still
be composite. At 19 bits this deficit falls to 87.

| Cut | New screening primes | Survivors | Composites removed since 14 | Pooled deficit | Batches short | Sum of deficits |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 15 | 99 | 206,747 | 14,243 | 31,958 | 1,002 | 31,958 |
| 16 | 189 | 193,823 | 27,167 | 19,034 | 1,001 | 19,038 |
| 17 | 345 | 182,689 | 38,301 | 7,900 | 908 | 8,132 |
| 18 | 672 | 172,513 | 48,477 | 0 | 336 | 1,421 |
| 19 | 1,281 | 163,324 | 57,666 | 0 | 30 | 87 |

The [paired replay](gfn_family_four_tail_depth.py) recovered
all 8,713 certified primes in the same order. Extending from 14
to 18 bits removed 21.9363% of Euler checks. The full replay
took 12.3842 CPU seconds. The root table cost .4437 seconds
and the remaining checks took 9.6593 seconds, together 10.1030
seconds or **18.42% less CPU time** (1.226×). Using the separate
prime-product gcd implementation cost 2.4775 seconds for screening,
giving 12.1369 seconds total (2.00% saved). These figures cover
the extension and Euler check only. They exclude the common
inventory, earlier screens and original proof generation. The
14-bit starting point was chosen to reuse the certified list.
The gain is relative to stopping the screen at that point.

For a scaling check use the simple survivor fraction b/d after
extending a b-bit screen to d bits. At b = 14 the illustrative
20.9065% omission calls for d about 17.70. Starting at 84.5
bits the analogous endpoint is about **106.84 bits**. That
would expand the numeric range by about 5.29 million times.
The extra range alone rules out applying the observed CPU
percentage directly to an already deeply screened campaign.
The available [pricing model](gfn_family_four_stream.md)
ends at 85 bits. A substantially cheaper way to process a
whole interval of screening primes would change this comparison.

## Reproduction

Use either checked inventory from the [census](gfn_family_four_even_census.md#replay)
and the [same single-thread setup](prime_thirteen_four_bins.md#reproduction-and-resources).
The first program verifies its inputs and freezes its rankings
before joining outcomes. The second checks both ways to
identify composites, then compares the two complete lists.

~~~sh
nice -n 19 python -B gfn_family_four_factor_tail.py live.bin
nice -n 19 python -B gfn_family_four_tail_depth.py live.bin
~~~

On one low-priority M4 thread, the first analysis took 22.94 CPU
and 23.56 wall seconds with 840,548,352 bytes peak resident.
Training and feature extraction including reconstruction used
3.483 CPU seconds. The full-size factor ranking used .170 CPU
seconds. The depth check took 27.63 CPU and 28.10 wall seconds
with 221,216,768 bytes peak resident.

## Additional comparison planned after the replay

Start at the stronger 16-bit baseline and compare it to the
18-bit screen on the independently constructed inventory.
Recheck the earlier lists using products through 14 bits then
the residue method to 16. Charge two additional bits of root
screening to the deeper arm. Alternate the order of the two
proof paths every 4,096 inputs. Use the existing independent
base-two and Pocklington implementation for both lists. Require
identical full lists and the earlier certified digest. Report
additional screening and proof time after the common 16-bit cut.
The two arms share cases, so this checks arithmetic and cost
on the same panel.

### Proof results

Extending the 16-bit cutoff to 18 bits removed **21,310 out
of 193,823** remaining inputs. Both paths classified all
their remaining inputs and proved the same 8,713 primes.
The 16-bit path took 10.7568 CPU seconds. The extension
cost .3239 seconds, then classification and proof cost
9.7323 seconds, for 10.0562 seconds or **6.51% less**
(1.070×) after the common cutoff. The [second proof](gfn_family_four_yield_check.py)
uses the known factorization of the predecessor. This
measurement concerns the smaller fourth powers on one M4.
At full size the screen, proof arithmetic and independent
verification have different prices.

~~~sh
nice -n 19 python -B gfn_family_four_tail_depth.py check-live.bin --certificates
~~~

The complete additional run took 23.12 CPU and 23.59 wall
seconds with 159,039,488 bytes peak resident. Both ordered
prime lists and the preceding Euler replay match SHA-256
`823c855942720397d35073eebec47683526cbd8cb50675c1415c03c17fe15740`.

### Repeat from the public checkout

The independently constructed inventory reproduced all ten
selection digests, all deferred counts and all five survivor
digests. The 14-to-18-bit Euler replay saved 17.89% including
root screening. The 16-to-18-bit proof comparison took
11.0471 seconds at 16 bits and 10.2846 seconds including the
extension at 18 bits, a **6.90%** CPU saving. Both paths proved
the same 8,713 primes. This repeat measures timing variation
on the same hardware and inputs. Wall times for the three
runs were 23.30, 28.34 and 24.05 seconds respectively.
