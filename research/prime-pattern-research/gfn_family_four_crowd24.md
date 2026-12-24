# Can residue class sizes predict survival at the next cut?

## Protocol before computing the features · December 24, 2026

For $P=(4z^4)^N+1$, $N=2^{21}$ and $z=xy$, take the
[public 32-bit survivors](gfn_family_four_even_census.md)
on the 2,675 by 2,675 grid. Keep the earliest row-major
address for each distinct product. Label the same board
with survival at 36 bits, as in the [line test](gfn_family_four_lines.md).
All numbers have at least 100 million digits. Both intervals
are public, so this is a retrospective test of factor survival.
It spends no fresh prime or held-back sieve outcomes.

Fix 16 primes $q=1+2^{24}k$ by zero-based ranks
$\lfloor j(r-1)/15\rfloor$, $0\le j\le15$, among the r
progression primes strictly between the first two cuts.
Group by $C=(4z^4)^N\bmod q$. There are at most $2k$
nonzero classes. For each class count m initial and a
surviving products. A compatible class has
$C^k=(-1)^k\bmod q$. Check that the actual struck class
$C=-1$ has no survivor. Verify the class table and scores
by ordinary modular powers on a small board and verify
the real strikes independently by matching the two axes.

If shared arithmetic relationships carry over to new divisors,
small classes may avoid large strikes, or excess survival among
classmates may persist. The null model with independent choices
of the struck class at different primes gives no direct reason
for either prediction. With n initial and L surviving products
rank the L rows in two prespecified directions.

* Prefer smaller $\sum_q 2k(m-1)$.
* Prefer larger $\sum_q 2k[(a-1)(n-1)-(m-1)(L-1)]$.

Both scores omit the center. The multiplier adjusts for
the mean size $n/(2k)$. Stratify by height and valuation
$(\lfloor z/2^{30}\rfloor,v_2(z))$ and shuffle for ties and a
random list using PCG64 seed 20261224071. Take half rounded
down in each stratum. Freeze a SHA-256 digest of the three
packed lists before reconstructing the released 40-bit
outcomes. Reuse the line test's matched hypergeometric
control with 19,999 draws and 9,999 resamples of whole
height blocks. Require 1% relative enrichment over the
matched mean, a lower 95% endpoint above one and an upper
tail below .025 for each of the two planned directions.
Complements are diagnostic. Report recall and cost versus
the direct 36 to 40 bit sieve, including preprocessing.
At most about 11% relative lift is available even to
perfect selection for this endpoint. A result must also
beat direct screening in cost for the same survivor yield,
replicate and transfer to primality before campaign credit.

On the **same fixed 32-bit inventory** measure compatible
multiplicities, collisions and the variance of removals
if exactly one compatible class is drawn uniformly at
each of the 16 primes. Include zero counts. Compare total
one-gate variance with the independent row benchmark.
Bound the variance of distinct survivors allowing multiple
strikes, using independent draws across primes and the
actual classes. These statistics test the relevance of
shared classes for stock uncertainty within the panel.
Do not use them to infer unscreened prime probabilities.
Use one low-priority local CPU thread.

## Results

On 4,542,689 distinct 36-bit survivors, neither rule
reached its matched expectation of 2,046,597.695 survivors
at 40 bits. Each list had 2,271,257 places. Direct
screening filled every place with a survivor and found
449,336 definite removals. Of the 4,093,353 remaining
products, the two scores omitted 2,047,137 and 2,046,788.
The prime outcomes of the retained and omitted rows are
unresolved. **Neither rule supports skipping a full test.**

| Planned list | Survived | Recall | Matched lift | 95% block interval | Upper p |
| --- | ---: | ---: | ---: | ---: | ---: |
| Random | 2,046,489 | .499954 | .999947 | .999619–1.000254 | .63360 |
| Less crowded | 2,046,216 | .499888 | .999813 | .999501–1.000159 | .88315 |
| More surviving peers | 2,046,565 | .499973 | .999984 | .999699–1.000293 | .54120 |

The two complements had lifts 1.000186 and 1.000016,
with one-sided p of .11755 and .45990. The 343-stratum
randomization had mean 2,046,598.54 and SD 321.60. It
assumes exchangeability within strata. Resampling 49 height
blocks preserves local clustering but different blocks
can share axes. The intervals are descriptive and pointwise.
The list digest in random, crowding, peer order was

~~~
58245101716793acbfc8af6334bbc108bbbfc16905d1b85799d238bc92a17917
~~~

### What the classes measured

For the [independent class-draw calculation](gfn_family_four_bucket_variance24.md),
use the pre-panel counts $m_c$, including empty compatible
classes, $M=\sum_c m_c$, and $\mu=M/k$. A single gate has
variance $V_q=\sum_c m_c^2/k-\mu^2$. Striking each compatible
row independently instead gives $\mu(1-1/k)$. Equality of
two class keys correlates their strikes positively, while
distinct compatible classes cannot be struck together.

The 16 gates gave 42,765,607,180 unordered within-class
pairs, counting a pair separately at each gate. Uniformly
assigning each compatible row to a class independently gives
42,765,482,743.82 in expectation. The variances of the
individual gate counts summed to **33,478.942**, or .990651
times the independent-row benchmark of 33,794.892. For
example k = 1,825 gave 2,069.02 against 1,383.55. The real
targets gave 33,951 strikes against a model mean of
33,856.223. Only 33,873 distinct products were hit.

The aggregate variance just reported counts repeat strikes.
For distinct survivors the joint histogram bound with the
two trial centers gives variance at most 836,755.773 and SD
below 914.744 under independent uniform class choices.
This bound omits information about intersections. The
[exact small checks](gfn_family_four_bucket_variance24.py)
include a pair of panels with identical histograms but
different variances. Next use the upper tail of strikes
including repeats to lower-bound distinct stock directly.

### Replay and cost

Run the [driver](gfn_family_four_crowd24.py) and its
[compiled helper](gfn_family_four_crowd24.cpp) with the
[existing census dependencies](gfn_family_four_even_census.md#replay).
Use the following offline command on the M4 with one thread
for each numerical library.

~~~sh
/usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_family_four_crowd24.py
~~~

Direct powers agreed for 4,096 cells, 3,169 scored centers
and all 16 tables on a small rectangular input. Retaining
one struck center triggered rejection. The independent
two-axis scan agreed on every real struck count and the
archived 40-bit digest after all 4,569 further primes.

Total 11.64 CPU / 12.53 elapsed seconds, peak RSS
650,575,872 bytes. Public training, address assignment and
axes took 3.652 CPU seconds. The builds took .527 and .572.
On the existing board the two features took .820, ordering
with address alignment and matched controls .910, and the
panel audit .412. Direct next-band screening and deduplication
took 2.897. Ranking alone bought an unverified list. Adding
the same direct screen would cost another 2.897 seconds
at the measured full-grid rate. No GPU or cloud usage.
The survival result changes neither the assumed terminal
yield nor any proof or independent verification charge.
