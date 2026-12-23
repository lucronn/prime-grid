# Prime Grid sanity check, December 18

The 104-million-digit strip contains **123,067 unresolved candidates**. Screening ruled out 1,178,692 composites. Among 376,708 distinct smaller examples, picking the positions of prime pixels produced 1,233 primes against 1,219.08 expected. The direction of the difference reversed on replication. Restricting the search to these pixels would have missed 6,293 of 7,526 proven primes.

The rough model below gives **about 1.7%** for at least one prime anywhere in the large strip under independent outcomes. This estimate concerns only this strip. A perfect way to rank the positions would still depend on the strip containing a prime. The one-year, 50% objective remains open.

[Replay](grid_parallel_sqcheck.py) · [Original strip and Lucas proof](grid_parallel_sqfold.md) · [Merged screen](grid_parallel_sqchain.md) · [Installed Prime Grid](<../../../../../../Explore Prime Grid.html>)

## Full-size checks

Use \(T=2\cdot3^{25},\ a=109051904,\ Y=3^a,\ n_j=TY^2-(1+jY)^2\), with even \(|j|\le1,301,758\). All 1,301,759 labels have 104,061,970 to 104,061,975 digits. Replaying the earlier screen gave 149,053 labels through four million, 124,468 through 80 million and 123,067 after additional verified divisors. The SHA-256 of the merged mask was again `df3586ed75b0ba0f80be775f3ea6c025200c09e846227d5542f5dd74b2b70aba`.

I separately read the odd pixels from the installed viewer, using each integer once because both halves repeat the same values. A prime-counting recurrence using floor quotients confirmed the totals of 4,669,382 primes through 80,000,000 and 28,191,098 through the last pixel, 536,838,145. For a prime \(q\ge5\) to divide a target, six must be a square modulo q. I evaluated all seven targets at each of the 14,095,033 eligible primes by computing \(Y=(3^{13})^{2^{23}}\bmod q\) and checking \(((T-j^2)Y-2j)Y=1\bmod q\). A separate modular power and substitution into the original equation verified each hit. The deeper check applies to these seven targets alone.

| Prime pixel \(T-(1+j)^2\) | j | Target divisor through 536,838,145 |
|---:|---:|---:|
| 16,345,877 | −1,301,754 | 55,826,717 |
| 31,966,877 | −1,301,748 | Unresolved |
| 94,450,157 | 1,301,722 | 20,567,923 |
| 110,070,797 | −1,301,718 | Unresolved |
| 297,512,861 | 1,301,644 | 119,645,237 |
| 453,706,661 | −1,301,586 | 57,713,639 |
| 510,975,917 | 1,301,562 | Unresolved |

## Test on smaller targets

Replace 25 with \(f=13,15,17\). Use \(24\le a\le128\) with \(e=f+2a\) prime. The first sample uses \(a=0\bmod4\), omitting multiples of 16 at \(f=17\). The replication uses \(a=2\bmod4\) with \(f=15,17\). The smaller f=13 replication strips duplicate earlier f=17 values. Different parameters can yield exactly the same integer, so the program compares the full integers against the previous 36 controls and each other. It excluded 67 repeated targets from the first sample and 16,065 from the replication.

The viewer and FLINT agreed on all 11,608 source values, including 1,358 prime pixels. Each target screen through 719 matched a gcd with the corresponding primorial. For each survivor, the two-checkpoint calculation agreed with FLINT's probable-prime check. Every positive also passed the exact single-label Lucas test. In that test a pass implies a prime divisor \(p=\pm1\bmod Y\). A proper split would force \(T\) to be a square by comparing coefficients, which excludes all composite positives.

| Distinct targets | All | Surviving | Prime | Primes picked by prime pixels | Matched expectation |
|---|---:|---:|---:|---:|---:|
| First 29 strips | 194,564 | 50,877 | 4,208 | 905 | 873.50 |
| Next 19 strips | 182,144 | 47,561 | 3,318 | 328 | 345.58 |
| Combined | 376,708 | 98,438 | 7,526 | 1,233 | 1,219.08 |

In each strip with c survivors, s primes and k selected, the comparison picks k uniformly without replacement. Its mean is \(ks/c\) and variance is \(k(c-k)s(c-s)/(c^2(c-1))\). The reference standard deviations below use independent draws across strips. They describe the random comparison, with no assumption that prime labels in a strip are independent.

| Rule | Picks | Primes | Expected | Reference SD | Difference in SD |
|---|---:|---:|---:|---:|---:|
| Source pixel prime | 15,620 | 1,233 | 1,219.08 | 30.09 | +0.46 |
| Source mark | 16,957 | 1,362 | 1,320.22 | 31.19 | +1.34 |
| Folded parity | 37,029 | 2,718 | 2,758.93 | 37.58 | −1.09 |

A mark is an odd half-divisor count on a source with \(3\nmid 1+j\). The folded rule uses the parity of all marks in the normalized class at width \(2^{v_2(a)}\). The two mark rules coincide at prize size. The source mark led 944 to 900.38 in the first sample and returned 418 against 419.84 on replication. No rule showed a repeatable advantage.

## A scale estimate for this strip

For \(q>3\), the quadratic in \(j/2\) has \(1+\chi(q)\) roots, where \(\chi=(6/\cdot)\) has conductor 24. Conditioning the Bateman–Horn local-density heuristic on passing all primes through B gives an estimated probability per survivor of

\[
 \frac{H(B)}{\log n},\qquad
 H(B)=\prod_{q\le B}(1-1/q)^{-1}
      \prod_{q>B}\left(1-\frac{\chi(q)}{q-1}\right).
\]

For the second product divide each term by \(1-\chi(q)/q\). The residual factor is \(1-\chi(q)/((q-1)(q-\chi(q)))\). Its tail has absolute log below \(1/(B-1)\) by summing \(1/(q(q-2))\) over all integers above B. The remaining product equals \(1/(L(1,\chi)\prod_{q\le B}(1-\chi(q)/q))\). The eight residue classes and \(\log(5+2\sqrt6)/\sqrt6\) give the same L-value. Floating-point sums over viewer primes give \(H(80{,}000{,}000)\approx32.41146\). Undoing the excluded roots between 719 and 80 million gives \(H(719)\approx11.88837\). On the two small samples the formula predicted 4,176 and 3,436 primes, against 4,208 and 3,318 observed.

The estimate at 80 million is about \(1.35\times10^{-7}\) per survivor. Multiplying by 124,468 gives 0.01684 expected primes. The extra 1,401 confirmed composites can be removed without losing any primes, so the earlier cohort models the same event. Independent outcomes give \(1-(1-p)^{124468}\approx1.67\%\). Even allowing dependence, the union bound gives less than 1.69% if the modeled marginal probabilities hold. The short interval with enormous fixed coefficients lies far beyond the small tests, so the actual presence of a prime remains unknown.

## Two additional checks on shortcuts

* Requiring six simultaneous square roots gives a separate family of over four billion 111-million-digit numbers. Only one in 64 classes of potential prime divisors qualifies, but each qualifying prime outside the fixed scale rules out 64 parameter residues. The resulting modeled improvement is about 0.225% against the same small-prime screen. [Construction and controls](grid_parallel_sqsplit.md)
* The elliptic calculation can express a group parity as one valuation. It worked on three reduced examples. Recovering the answer by forming the separate products at full size requires more than \(2^{345686395}\) ternary places of absolute precision. Computing the quotient directly remains open. [Valuation and reduced examples](grid_parallel_sqelliptic.md)

## Timing check

The joint and individual tests reproduced all 2,673 small decisions, including 196 primes, and 45 joint products. At 1,835 bits the replay took 21.35 ms for seven binary Lucas tests, 13.13 ms for individual checkpoints and 39.66 ms for one joint calculation. The 1.63× gain compares the two individual implementations. The explicit joint residue at full size exceeds 5.317 TB. Even one complete write per tripling at 320 GB/s would take over 114.9 years. A shorter supplied certificate passed 22,426 small checks, but generating it by the existing method already costs more than the two-checkpoint test. [Short certificate](grid_parallel_sqseed.md)

The archived T4 verifier reproduced 27.401922131 seconds for 4,096 steps. Linear extrapolation gives 26.11 days at Mersenne exponent 337,223,773. The 110,663 T4-year scenario assumes 1,546,929 independent Mersenne tests at the leading modeled odds. It gives no timing for the quadratic strip. The new viewer and holdout replay took 13.83 seconds locally at low priority, using one numerical thread and no Colab compute. [T4 check](../../broad-screen/cuda/verify.py) · [Mersenne odds](../../broad-screen/ranking.json)

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqcheck.py
~~~
