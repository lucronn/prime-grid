# Diffusion over six modular projections of the Proth quotient

## Protocol set before scoring

For a [sieved](proth_cm58wrapprefixrank.md) input
\(n=1+29(3073+6i)^2 2^{2u+1}\) the rational number
\[
                 R=(3^{(n-1)/2}+1)/n
\]
is an integer exactly for a prime. This follows from Proth's
theorem and the quadratic character of 3 for \(n=17\bmod24\).
Project R into the six fields of orders 263, 347, 359, 383,
467 and 479. Each denominator is invertible because of the
initial sieve. For a field of order \(p\) encode the least
nonnegative residue \(x\) by \(\lfloor 8x/p\rfloor\).

Use three steps of independent lazy random walk on each of six
cycles of length eight. Each step moves by −1, 0 or 1 with
probabilities 1/4, 1/2 and 1/4. Diffuse the training histograms
of primes and all survivors, then rank by their ratio, with
smaller indices first on ties. Check all cells have positive total
mass. The score estimates the probability of a prime source given
a noisy observation. At evaluation, use the observed six bins as
the query. Use no prime labels from the evaluation sets for fitting.

| Split | Inclusive u | First index |
|---|---:|---:|
| Training | 61–84 | 5,485,109 |
| Holdout | 112–143 | 23,817,211 |
| Replication | 202–233 | 45,521,107 |

Use 4,096 successive indices per exponent and sieve through
131,072. Take twelve per exponent. Hash both lists before evaluating
either. Use the exact matched hypergeometric law within each
exponent. Compare with a shuffled training target, random picks,
and random picks after a deeper sieve through 262,144. The planted
target requires each of the first two coordinates to be in {0, 1}.
Use seed 2026122013. Check the base-three decisions on selections
with FLINT. Advance the predictor only with at least 1.5 times
matched expectation, upper-tail probability at most 0.01 and
more hits than the deeper sieve expectation on **both** splits.

For a second test at the real exponent, freeze the same scores
before checking any fresh trial factors. Extend the sieve from
805,312,502 through 813,701,110, the end of a previously inspected
interval. Among survivors after this extension, take the highest
scoring tenth (round down, ties by increasing index). Measure
how many of those have a factor in each of the next two disjoint
intervals of length \(2^{26}\), relative to a uniform tenth.
Use the same initial population for both, counting each affected
index once per interval. A successful prime ranker might show
fewer future exclusions. This is a secondary check for those
specific divisors. Only direct divisibility can exclude candidates.
[Replay](proth_cm58wraptorus.py)

## Additional check after seeing the first two results

The first two blocks together had 75 hits versus 60.61 expected
(one-sided tail 0.03349). Neither passed the stated thresholds.
To check whether an apparent 24% gain repeats, keep the trained
model fixed for one larger, separate comparison. Use 512 groups,
with \(u=128,\ldots,191\) repeated at eight disjoint 4,096-index
blocks starting at \(62{,}900{,}000+4096j\), \(0\le j<8\).
Pair each of twelve picks per group with a random survivor
drawn without replacement outside the picks in that group.
Use seed 2026122014, freeze before testing, and test only these
two lists. Under random assignment of prime labels within each
group, conditional on the unordered outcomes of each pair, the
directions of discordant pairs are independent fair coins.
Report the one-sided exact binomial tail and both hit counts.
This check uses a new set of indices and reuses some exponents.

## Measured results

Training used 28,681 survivors, of which 4,508 were prime.
Both independent implementations returned the same ordered
selections on the first two sets. One iterated single steps and
the other applied the integer kernel \(1,6,15,20,15,6,1\)
separately to each coordinate. Both checked all 768 decisions
against independent primality tests. The planted target was
recovered on every one of its 768 picks.

| Measurement | Holdout | Replication |
|---|---:|---:|
| Bit lengths | 285–347 | 466–528 |
| Survivors | 38,346 | 38,359 |
| Primes | 3,742 | 2,314 |
| Diffusion hits in 384 | 50 | 25 |
| Matched expectation | 37.449 | 23.161 |
| Ratio | 1.335 | 1.079 |
| One-sided tail | 0.02177 | 0.37577 |
| Shuffled training hits | 45 | 17 |
| Random hits | 44 | 26 |
| Deeper sieve hits | 46 | 26 |
| Deeper sieve expectation | 39.637 | 24.531 |

In the larger check the model found **501 primes in 6,144 picks**
and the matched control found **474 in 6,144**. The two sides
both hit in 44 pairs. Of the 887 discordant pairs, the model won
457 and lost 430. The one-sided exact probability is
\(2^{-887}\sum_{j=457}^{887}\binom{887}{j}=0.19134\).
All 12,288 Proth decisions agreed with FLINT. The larger trial
does not establish an advantage. Even the initial two-block
tail probability is for this one model among many previously
investigated rankings.

## Full-size factor check

From the incoming 11,275,849 labels, 5,690 had a factor through
813,701,110 in the first extension. All 262,144 cells were
occupied by the remaining 11,270,159 candidates. The top 1,127,015
were chosen with an integer cross-product check at the cutoff.

| Trial factors, lower bound excluded | Distinct hits | Top tenth hits | Expected | Standard deviations |
|---|---:|---:|---:|---:|
| 813,701,110–880,809,974 | 43,130 | 4,385 | 4,313.0 | +1.16 |
| 880,809,974–947,918,838 | 39,746 | 3,928 | 3,974.6 | −0.78 |

The two sets intersect in 161 indices. Standard deviations use
sampling without replacement. The direction changes between
intervals. No ranking decisions were used for removing labels.

The [extended scan](proth_cm58wrappartition.cpp) visited 6,925,400
primes, with 3,462,229 split primes and 530,245 raw incidences.
All 88,773 incidences on the incoming mask passed direct modular
divisibility. A separate modular-root implementation reproduced
the ordered pairs and the final mask. There are **88,405 additional
proven composites**, **55,921,420 total** and **11,187,444 unresolved**.
The [packed mask](proth_cm58wraptorus.bits) uses one for a survivor
and low bit first. The first 5,690 exclusions are included in the
88,405, as is the [projection witness](proth_cm58wraptransfer.md)
at index 21,505,679.

## Effect on the search estimate

Use the [previous equal-probability model](proth_cm58wrappartition.md)
with mean 1.78825, 2,300,000 T4 seconds per test, one independent
verification and 1,000 seconds setup. The required trial count for
50% declined from 4,370,655 to 4,336,388 (0.784%) through direct
factor exclusions. This gives 316,264 T4-years on this family.
At mean 1.5 the corresponding figures are 5,169,697 and 377,039.
These are model estimates. No prize-size prime has been identified.

For a diagnostic, normalize the two diffused class histograms by
their training totals. Over every cell the largest fitted
prime-to-composite likelihood ratio is
\[
 B=862794603861/600634345318=1.4364723\ldots.
\]
Any further class-independent Markov transition on these
distributions preserves the inequality \(P\le BQ\) pointwise,
by summing against its nonnegative transition probabilities.
At prior \(p=1.78825/11187444\), assuming the class distributions
transfer, the largest marginal probability assigned by this
model is \(pB/(1-p+pB)\). Even twelve such marginals sum to only
0.000276%. To get their sum to 50% would require a peak likelihood
ratio of at least \((1-p)/(23p)>272003\). This constrains the
probabilities assigned by the fitted model. A different observation
or a new estimator could have different behavior.

## Reproduction

The SHA-256 entries below cover the two primary rankings, the
paired selections, the full-size top-tenth mask, the sorted
(prime, index) pairs, the updated survivor mask and the packed
file. Indices and primes are little-endian uint32. Rankings use
exponent then rank order. Paired selections use block then
exponent with twelve ranked followed by twelve controls. Unpacked
masks use one byte per raw index.

~~~text
683af613f5b8260d01002be9ca7eb6b0cd48754276fbcf60f41df3f5f96372aa
6720f65781d487a85760c682fb262bfc57f9902a9f15a869fab2fafdb29cc0f0
5dfe927cb78c0e99bf837315ed1daf97948c62f95a224d261a8d1a4095345a87
3a3202a664c228f483f9b4d7b994eef5aa8927aa0229e18434ad890fe0ff68ff
c23b0cf0d5939e9d5c4d678f261095d2e50bf91a3aaa91717d9185d2091c2191
f169fcd8f6cd8befcf7b6211beceae953c3af4171ec67ed4d58b2e88920a429e
27638311e05e86b98dc51ccdf86e78a96b867466d1fe9c686728d2223da19842
~~~

The full replay took 13.87 seconds elapsed, including compilation
and archive checks, with 421,773,312 bytes peak resident memory.
Each program ran single-threaded at low priority. Earlier runs
and independent checks were additional. No GPU or Colab was used.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wraptorus.py --mask
~~~
