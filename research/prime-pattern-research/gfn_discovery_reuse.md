# Can the original screen pay for alternative bases?

## Protocol before the alternative sieve · December 22, 2026

Use the 61 frozen replacements in the
[geometry study](gfn_discovery_fibers.md#reproduction) and its 2,478,899
distinct new bases. Keep only the first eligible row in original
greedy order per replacement base, excluding all 5,801,814
originals. Compare against recomputing the entire original screen.
The original grid is known through 42 bits. Keep 43 bits and all
reserved small-power labels sealed.

* Test whether the fresh population alone still has 1,591,069 jobs
  after screening to 42 bits. Record canonical masks before reading
  new outcomes. Verify new and overlapping populations separately,
  all progression primes and all reported hits by direct arithmetic.
  Use independent reversed joins on the new list. Compare fresh
  survivor counts and digests at 32, 40, 41 and 42 bits. Charge
  original work separately. Retain every unresolved job.
* Give the reuse policy every original hit for free, even after
  the first hit on that candidate. At each prime q ask whether
  **any** original candidate was struck. If so, allow all strikes
  at that q on the fresh population for free. More restrictively,
  count transfers requiring the same five-set. Compare both with
  direct checks of the same candidates. Report removal recall and
  surviving population at each depth, including on the final
  41→42 band starting with common survivors. The test concerns
  exact eliminations by known prime divisors. It gives no primality
  labels to the survivors.
* Bound the possible eliminations from all matching primes beyond
  the planned 82.232432-bit screen under the existing independent
  field-lift model, holding all signs and multiplier powers fixed.
  Include the entire 8,419,276 alternative menu, any adaptive
  subset, and all original bases. Check coincident and disjoint
  multiplier powers separately. Compare a direct pair calculation
  on reduced cyclic groups with the analytic bound. Require fewer
  than .01 expected additional eliminations to retire the transfer
  mechanism. Preserve the distinction between fixed actual
  arithmetic and expectations under the model.
* Price new inventory using the archived primary, retry, screen,
  proof and verification charges. Give the alternative every
  cheapest possible job and a separate inverse-height sensitivity.
  Require the identical unrounded nominal delivery score. Compare
  the allowance with a second full 5,350-key screen and with a
  shared screen. Use offline, low-priority single-threaded CPU
  runs only. No Colab or GPU work.

### Frozen masks before computing outcomes

The combinatorial rank and integer-product check both give 2,478,899
fresh bases, occupying 1,984 rows and all 2,675 columns. SHA-256
over the 2,675 rows packed separately, low bit first, gives

* Fresh (both implementations)
  `e7b5a26536eaf80f8330f859a77aed958d4582d020169419f9325d4650616ea2`
* Overlap (primary)
  `dace2711a2dbe1f907f8473e693c361afe2cefe62a526fdc11102ee0ab83d350`

Compare every overlap result with its original owner at each cut.

## Actual survivors and removals

The [paired census](gfn_discovery_reuse.py) and [independent check](gfn_discovery_reuse_check.py)
agree on every fresh survivor mask. **1,539,407** fresh bases remain at
42 bits, **51,662 short** of the current primary quota. The shortage
first appears at 41 bits. Survival was 62.10043% on the fresh bases
and 62.11359% on the originals. The proportional forecast missed by
326 candidates. This measures small-prime avoidance only.

| Through bits | Original | Overlap | Fresh | Fresh after any old hit only | Fresh after same five-set hits only |
| ---: | ---: | ---: | ---: | ---: | ---: |
| Before | 5,801,814 | 2,257,323 | 2,478,899 | 2,478,899 | 2,478,899 |
| 32 | 4,701,323 | 1,828,191 | 2,007,992 | 2,007,992 | 2,442,157 |
| 40 | 3,785,596 | 1,472,818 | 1,617,327 | 1,617,327 | 2,441,858 |
| 41 | 3,692,511 | 1,436,755 | 1,577,465 | 1,577,487 | 2,441,858 |
| 42 | 3,603,715 | 1,402,619 | 1,539,407 | 1,540,350 | 2,441,858 |

The overlap column is a subset of the originals. Each overlap
matched its original outcome at every cut, even when the owners
used different pairs of fields. The replacement table including
overlaps retains 2,942,026 candidates. Pooling the two tables gives
5,143,122 distinct candidates at this depth. The planned cutoff
is 82.232432 bits. Deep supply and prime yield remain open.

For a candidate \(C^N+1\) with even C and \(N=2^{21}\), every
prime divisor q forces C to have order \(2N\) modulo q. The
progression sieve and FLINT agreed on all 74,910 primes
\(q=1+2Nk<2^{42}\). The broad rule queries the fresh list at
every q that hit any original, including hits on previously removed
originals. The narrow rule also requires the identical set of five
variable primes. The following counts start each band from the
direct survivors at its lower cutoff.

| Band | All q | q with old hits | Direct removals | Broad removals | Broad recall | Narrow removals |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Through 32 | 96 | 96 | 470,907 | 470,907 | 100% | 36,742 |
| 32–40 | 19,492 | 19,492 | 390,665 | 390,665 | 100% | 248 |
| 40–41 | 18,717 | 18,702 | 39,862 | 39,840 | 99.94481% | 0 |
| 41–42 | 36,605 | 35,553 | 38,058 | 37,137 | 97.58001% | 0 |

Cumulatively the broad rule recovers 938,549 of 939,492 removals
(99.89963%) while still querying **73,843 of 74,910** primes
(98.57562%). It misses 943 already demonstrated composites.
The narrow rule recovers 37,041 (3.94266%). Cumulative counts
include later hits on jobs missed in an earlier band. Query
fractions measure counts of primes, with no timing weights. In
particular the 100% recall through 40 bits required every q.

Counting repeated eliminations, fresh strikes / broad / narrow
were 519,627 / 519,627 / 37,022 through 32, then
535,823 / 535,823 / 307, 61,634 / 61,597 / 0, and
60,348 / 58,868 / 0. Direct powers checked every emitted
hit. The primary run used ranks of five-sets for ownership
and a column table above 32 bits. The independent run used
whole integer products for ownership and a row table above
32 bits, with ordinary modular division. Both used the
original greedy axes and the same frozen replacement table.

~~~text
32 a5644efb32d868e8f9fe748244d045a6de7f948e393d920c310eea13f459a6da
40 9761161eec270ae15c9d4d30951c46d750de1fbf195f61ea1fe23128842546c1
41 51f4d53f5a65ab9e113b1bccfae71e1a6f66fc76903e9df88d015322de72770c
42 65ce5f47e59fac8678d5be2fdf935438f9174d3ecfc23511cee84b114179d11c
~~~

## Why the high recall is unlikely to extend to expensive jobs

Consider the full menu of \(n=8,419,276\) outside bases against
\(m=5,801,814\) originals. Grant both lists every shared prime
hit for free, including on discarded candidates. Count pairs
with a common hit beyond \(B=2^b\). The number of distinct
jobs rejected by direct reuse in either direction separately
is at most this pair count.

Use the [random higher-coordinate model](gfn_discovery_parity_grid.md#dependence-on-repeated-five-sets)
for the 58 variable field primes. At each q above B, fix the
multiplier powers and field signs. Conditional on this information
and the observed shallow outcomes, assume the Nth powers of those
58 primes are independent and uniform in their respective classes
of size k inside the cyclic group of size 2k. This assumption about
unseen residues is essential. Actual residues of the fixed inputs
are deterministic.

* Distinct five-sets have a private variable each. Fixing all
  other variables leaves at most one solution for each private
  coordinate, so the probability both are struck is at most
  \(1/k^2\).
* For the same five-set S and different multipliers d and e,
  simultaneous hits require \(q\mid d^N-e^N\). Even when this
  happens the hit probability is at most \(1/k\). Since
  \(0<|d^N-e^N|<2^{10N}\), at most \(\lfloor10N/b\rfloor\)
  distinct such primes exceed B for a given pair. Each outside
  base has at most 61 originals with the same S. This divisor
  count holds for the actual integers.

Put \(K=2^{b-22}\). Summing over every integer \(k\ge K\),
including values giving composite moduli, bounds the expected
pair count by
\[
 n\left(\frac{m}{K-1}
       +\frac{61\lfloor10N/b\rfloor}{K}\right).
\]
The bounds are 0.720174 above 70 bits, 0.010579 above 76,
and **0.000156294 above 82**, rounded up. The last one covers
the entire tail beyond the planned screen. By Markov's inequality
it also bounds the modeled probability of even one shared hit
there. Every adaptive subset is covered by counting the whole
fixed menu first. This is a bound before looking at the higher
residues. It needs no independence across q.

The [cyclic check](gfn_discovery_reuse_price.py) exhausts 4,448
panels with \(2\le k\le7\), both signs of the shared product
and private variables, and every pair of multiplier offsets.
It enumerates the private choices separately for each shared
value. Equal offsets for identical sets exceed the independent
bound in 216 panels. An independent review checked the pair
count and the scope of conditioning.

## Price at the original delivery score

The [archived phase sums](gfn_discovery_resident_price.py)
reproduce **95,750.485438 T4-years** at 1,591,069 jobs and
3,169,437 retry grants. The assumed per-job chance is one in
2,274,945.245. Independent gross discovery is 50.31107%.
Supply, recovery and delivery charges bring the score to
50.008899%. Reducing yield by 1% gives 49.660167% at this quota.
The [connected T4 trial](gfn_discovery_signed_middle.md#connected-t4-result-and-sanity-check)
covered 6,364 of 332,504,890 steps on one known composite.
Full-run speed, deep survival, and prime odds drive the projection.

Give the combined original and frozen replacement grids free
additional inventory. Hold the [prefix policy](gfn_discovery_prefix42.md)
fixed, including its shortage allowance, screen depth, phase
discounts, proof, independent replay and retry pricing. Even
optimistically allow the archived schedule to work on new
multipliers. For base \(C=eS\), the total step count increases
with C at fixed e. Setting C to the strip floor L gives
\[
 \left\lfloor\log_2
 \frac{L^{N-2}e^2}{2\prod \mathrm{small\_powers}(e)}\right\rfloor
\]
steps, of which \(Nv_2(e)-1\) are plain. Directed logarithms
give the cheapest job at e = 512 with 313,318,139 mixed steps
and 18,874,367 plain. The historical phase prices enter first,
then the fixed discount on the guaranteed steps. Even before
screening, e = 512 can supply at most 873,821 distinct bases.
Allow all of those, then up to 23,267 outside the old multiplier
range at the e = 640 price, then unlimited remaining jobs at
the e = 544 price. This deliberately overstates cheap supply.

As a sensitivity only, let the nominal probability scale by
333,192,839 divided by candidate bit length. Give every proposed
job the most favorable length of 332,192,807. The original
42-bit inventory already has length at most 332,825,253 from
the [41-bit census](gfn_discovery_height_blocks.py). Apply that
common worst length to the control as well. Start at the
necessary gross quota after fixed debits and check every count
up to the first recovery-adjusted score reaching the original
unrounded target. These give 1,586,294 jobs and 3,159,948 grants
for the proposal versus 1,589,314 jobs and 3,165,950 grants for
the control. Keeping the original rank cutoffs and shortening
the last block by 1,755 removes at least the all-cheapest price
of those jobs. The pilot and integration bills fall by at least
103.676440 and 103.739008 T4-years respectively. This gives a
conservative upper bound on the inverse-length control cost.

| Fixed policy | Control ceiling | Combined cost floor before extra screening | Maximum saving | Maximum fractional saving | Speedup ceiling |
| --- | ---: | ---: | ---: | ---: | ---: |
| Flat odds | 95,750.485439 | 95,690.154744 | 60.330694 | 0.063009% | 1.000631× |
| Inverse bit length | 95,646.808998 | 95,407.866548 | 238.942449 | 0.249818% | 1.002505× |

An independent full 5,350-key screen at the existing tariff
costs 74.035672 early, 1,383.520112 late, and 56.576902 setup,
or **1,514.132687 T4-years** before additional preparation.
The early charge includes its 25% integration margin. The late
charge includes both 25% reserves. Breaking even would require
avoiding at least 96.01549% of this second cost at flat odds or
84.21918% under the sensitivity. If all early and setup work
is shared, at most 3.774017 or 14.947164 extra milliseconds
per late window fit before margins. These bounds compare against
a full second screen. An incremental implementation would need
a measured marginal cost and a justified supply calculation.

**Decision.** Retire direct transfer of shared prime hits as a way
to skip full tests on this menu. Credit zero speedup. The experiment
leaves shared arithmetic for screening different bases open.
For scale, a 1% saving across the original campaign would require
957.5 T4-years. Even the favorable inventory ceilings fall short.
The larger opportunity is in the cost or frequency of full powers.

## Reproduction and resource use

Use the [offline environment](gfn_discovery_trits.md#validation-and-resources)
with assertions enabled. The primary command uses temporary
builds of the existing inventory join. The independent checker
compiles a temporary copy of the reversed join with the starting
bound lowered to 32 bits.

~~~sh
python -B gfn_discovery_reuse.py --census
python -B gfn_discovery_reuse_check.py 442,446,452,448,454,458,460,464,466,470,476,472,478,482,494,518,520,524,496,526,506,508,512,514,542,550,554,532,530,556,536,538,544,572,580,578,584,548,560,586,562,568,566,574,604,602,610,608,614,590,592,596,620,622,626,628,632,634,638,640,644 --through 42
python -B gfn_discovery_reuse_price.py
~~~

| Final run on Apple M4 | CPU seconds | Elapsed seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Paired census | 25.94 | 28.78 | 331,792,384 |
| Independent fresh census | 21.16 | 22.79 | 159,678,464 |
| Cyclic and price audit | 2.05 | 2.09 | 79,478,784 |

Runs used one low-priority CPU thread at a time. GPU use and
Colab expenditure were zero. The original 43-bit outcomes and
reserved five-set labels 7–15 stayed sealed.
