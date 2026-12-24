# Can 13-cell patterns help fill the last uncertain slots after a direct screen?

## Retrospective protocol before scoring · December 24, 2026

Use the [released fourth-power panel](gfn_family_four_factor_tail.md)
of 220,990 distinct z at 14 bits. It contains every eighth product
from the original [40-bit inventory](gfn_family_four_even_census.md)
that passes the reduced 14-bit screen for $P_4=(4z^4)^4+1$.
Two earlier proofs agree on the 8,713 primes. The comparison reuses
these outcomes. The primary question is whether fewer of them are
lost by ranking **only the unresolved positions** after the 18-bit
screen. Also report the 19-bit result as a nested sensitivity.

* Keep the [four-direction score](prime_thirteen_four_bins.md#predicting-with-excess-prime-counts)
  and its original shuffled-label control. The inputs are six
  reflected pairs in each direction on the earlier 36-bit grid.
  Recover the weights on the archived 514,950 power-two training
  products at odd zero-based indices. All power-four evaluation
  indices are multiples of eight. Verify disjointness and the old
  10% and 90% hit counts. Use no other power-four panel.
* Reconstruct the 1,002 batches of up to 4,096 original products
  ordered by z within each two-adic valuation. Carry the original
  batch identifiers into the reduced 14-bit panel. Round the
  cumulative omitted fraction $405102/1937681$ down at each batch
  boundary. This sets 46,201 omissions. Assign known composites
  first. At 18 bits this leaves 1,421 uncertain slots across 336
  batches. At 19 bits it leaves 87 across 30 batches.
* Defer the least favored survivors in each batch. Use one common
  random priority per 16-bit survivor for ties, shuffled training
  and the uniform control, PCG64 seed 20261224813. Freeze all
  18-bit selections before extending to 19 bits. Freeze both
  before recovering any power-four prime flags. Require the
  archived ordered prime digest and check every positive survives
  both screens.
* Compare the observed number of deferred primes with independent
  uniform sampling without replacement inside each batch. Compute
  the exact mean, variance and lower tail by hypergeometric
  convolution. Check both moments independently. Report the
  perfect-information minimum and the pooled-quota minimum.
  Count every surviving position deferred as a test saved only
  in an optimistic ceiling with no ranking cost.
* Require fewer prime losses than both concrete controls and an
  exact lower tail below .025 on the primary comparison to consider
  the score further. Matching complete prime recall additionally
  requires zero lost primes. This is an exploratory reanalysis.
  Shared axis keys and previously inspected outcomes limit
  inference to new panels. Run offline on one low-priority thread.

## How many tests could a perfect residual ranking save?

At 18 bits the four directions deferred **67 of the 8,713 primes**.
Uniform selection in the same batches would defer 72.49 on average.
At 19 bits the direction ranking lost slightly more primes than
expected. The shuffled fit lost fewer primes than the direction
ranking at both cuts. The ranking missed both checks at 18 bits.

| Bits | Survivors | Known composites since 14 bits | Short batches | Uncertain slots | Pooled deficit | Oracle losses | Maximum test reduction |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 18 | 172,513 | 48,477 | 336 | 1,421 | 0 | 0 | .823706% |
| 19 | 163,324 | 57,666 | 30 | 87 | 0 | 0 | .053268% |

For each batch with omission quota $q$ and $r$ known composites,
the remaining number of choices is $k=\max(0,q-r)$. Summing k
and dividing by all survivors at the same cut gives the final
column. This is a ceiling for this particular quota rule, with
free scoring and perfect knowledge of which survivors are
composite. Pooling all batches would fill the entire omission
quota from the known composites alone. It changes the distribution
of work across batches.

| Bits | Rule | Lost primes | Retained | Recall | Loss / uniform mean | Uniform lower tail |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 18 | Four directions | 67 | 8,646 | 99.2310% | .92422 | .273642 |
| 18 | Shuffled fit | 51 | 8,662 | 99.4147% | .70351 | .003601 |
| 18 | Seeded uniform | 85 | 8,628 | 99.0244% | 1.17251 | .941967 |
| 19 | Four directions | 5 | 8,708 | 99.9426% | 1.14803 | .731642 |
| 19 | Shuffled fit | 1 | 8,712 | 99.9885% | .22961 | .062036 |
| 19 | Seeded uniform | 4 | 8,709 | 99.9541% | .91843 | .557363 |

The unusually low loss of the shuffled fit on the primary panel
is an exploratory control result. Both depths use the same fit,
products and priorities, and the smaller panel is nested inside
the larger one. Selecting a rule based on these outcomes would
need a separate test. All evaluation products and their odd parts
are disjoint from the training products. The original list spans
less than a factor of two, so distinct entries cannot be powers
of two times the same odd part. All evaluation labels had already
featured in the [earlier comparison](prime_thirteen_four_bins.md#predicting-with-excess-prime-counts).

### Exact uniform comparison

In a batch with m survivors, h primes and k uncertain slots, a
uniform set loses j primes in $\binom{h}{j}\binom{m-h}{k-j}$
possible ways. The [replay](prime_thirteen_residual.py) convolves
those integer counts across batches and divides by the product
of $\binom{m}{k}$. Each tail includes the observed count. This
calculates the distribution of a randomized policy conditional
on the known labels. Independence applies to draws across batches.
The oracle loss sums $\max(0,k-m+h)$ over the same batches.

The code checks the total mass and both moments by direct sums
of $kh/m$ and $kh(m-h)(m-k)/(m^2(m-1))$, taking zero variance
for batches of size one or smaller and skipping empty draws.

| Bits | Mean prime losses | Variance | Standard deviation |
| ---: | ---: | ---: | ---: |
| 18 | 72.493902 | 66.454826 | 8.151983 |
| 19 | 4.355275 | 4.046054 | 2.011480 |

Permanently skipping the direction ranking's deferred products
reduces recall at both cuts. Keeping them for later testing
preserves the work required to classify the full panel. The
replay supplies no reduction at equal discovery odds for the
100-million-digit search.

## Reproduction

Use the [released 40-bit census](gfn_family_four_even_census.md#replay)
and [offline environment](prime_thirteen_four_bins.md#reproduction-and-resources)
with single-threaded numerical libraries.

~~~sh
nice -n 19 python -B prime_thirteen_residual.py live.bin
~~~

The replay recovered the two archived scores of 893 and 7,824
prime hits in the top 10% and 90% selections at 16 bits. The
ordered positive list matched the [two prior proof paths](gfn_family_four_factor_tail.md#proof-results).
Each selection hash below starts with the survivor bytes, then
appends the binary SHA-256 digests of the three deferred survivor
lists in table order. All lists use ascending little-endian
unsigned 64-bit z.

~~~text
18 bits   75e57c327c40586148ad0be155a0b99456364feb0a7a703b0975260c1067bc33
19 bits   18fbd1ee997d9efc5ac68b7dd9a4355e2bf15215eaa9e39afd13d14b4639e6e7
Primes    823c855942720397d35073eebec47683526cbd8cb50675c1415c03c17fe15740
~~~

The single-threaded M4 run took 40.05 CPU seconds and 40.90
elapsed seconds with peak resident size 569,147,392 bytes.
Reconstructing the score took 17.092 CPU seconds, including
the training replay and checks. Selecting and checking the
three lists took .176 seconds at 18 bits and .171 seconds at
19 bits. Recovering the earlier labels took 15.822 seconds.
GPU usage was zero.

## Transfer protocol before scoring · December 24, 2026

Test the original shuffled-label fit once on the [released
second power-four panel](prime_thirteen_four_fresh.md#fresh-power-4-result).
Its 973,880 products surviving to 16 bits exclude every eighth
source product and all earlier power-two panel products. The
43,744 prime outcomes and earlier top-tenth results are public.
This check is retrospective, with shared axes and training data.

* Keep the weights, batch definitions, quota fraction and screen
  order fixed. Recompute the cumulative quotas on this panel's
  1,111,112 products at 14 bits. Use only the 18-bit cutoff.
  If all quotas fill from known composites, stop there.
* Use a new common priority per 16-bit survivor with PCG64 seed
  20261224814. Freeze all three omission lists before recovering
  any labels. Verify the earlier survivor and selection hashes,
  ordered prime digest and three top-tenth hit counts.
* Require the shuffled fit to lose fewer primes than both the
  original four directions and the seeded uniform control and
  to have an inclusive exact lower tail below .025 against the
  within-batch uniform law. Also require zero losses to match
  complete recall. Judge this panel alone.

### Transfer outcome

The shuffled fit's low loss **failed to replicate**. It deferred
78 primes against a uniform expectation of 78.914747. Its
inclusive exact tail, rounded to 40 significant digits, was
0.4874944092930742330233000719782591482139. It also lost two
more primes than seeded uniform selection. The exact variance
was approximately 73.808106, with standard deviation 8.591164.

| Rule at 18 bits | Lost primes | Retained | Recall | Loss / uniform mean | Uniform lower tail |
| --- | ---: | ---: | ---: | ---: | ---: |
| Four directions | 84 | 43,660 | 99.8080% | 1.06444 | .745340 |
| Shuffled fit | 78 | 43,666 | 99.8217% | .98841 | .487494 |
| Seeded uniform | 76 | 43,668 | 99.8263% | .96306 | .395358 |

The 18-bit screen removed 243,696 products since 14 bits, enough
to cover a pooled target of 232,295 omissions. Applying the
original quotas left 195 of 1,002 batches short by 1,554 products
in total. Even free, perfect ranking could save at most **0.179153%**
of the 867,416 surviving tests under this rule. The minimum
possible loss with perfect information was zero. Neither
ranking justified dropping survivors.

~~~sh
nice -n 19 python -B prime_thirteen_residual.py live.bin --transfer
~~~

The command checks the [three archived selection lists](prime_thirteen_four_fresh.md)
and their 4,379, 4,253 and 4,352 hits. All 43,744 earlier
positives survived the 18-bit screen. The same combined hash
format as above gives the following digests.

~~~text
18 bits   ce318b2599396ca81064c9e30ca8a63edc375d8d71151d5f0b616e89e82c1558
Primes    25d6f56da399270d47e7ce3372947a6cd50b14af2de354f83d434a79c51fc8ac
~~~

The second replay took 105.23 CPU seconds and 106.57 elapsed
seconds on one low-priority M4 thread, with peak resident size
614,072,320 bytes and zero GPU use. Score reconstruction used
16.800 CPU seconds, selection and checks 1.705 seconds and
recovery of the archived labels 76.830 seconds.
