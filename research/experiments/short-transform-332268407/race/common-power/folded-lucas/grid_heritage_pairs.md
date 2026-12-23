# Does a second prime on the diagonal help select the next one?

On 4,915,200 new pairs, the viewer's diagonal predicted **44,522** prime
destinations. Matching the effect of small divisors gave an expectation of
**44,449.50** with a reference standard deviation of **98.71**.
With the same 85,865 picks, checking more divisors directly found
**52,532** ordinary primes.

On the separate 100-million-digit quartic list, extending trial division
removed **257,143** composites. Checking a second candidate at primes
that struck two supplied **9,807** extra removals over a one-hit limit.
That is 0.1364% of the starting list.

[Replay](grid_heritage_pairs.py) · [Independent sieve](grid_heritage_pairs.cpp) · [Screening method](grid_heritage_bands.md) · [Direct Mersenne schedule](grid_census.md)

## Visualizer and fresh rows

I ran the installed [Prime Grid](<../../../../../../Explore Prime Grid.html>)
worker on both halves, starting at displayed ↘ diagonal 31,881.
It tested 9,818,625 placements through width 150. The winning band
ended up at 34,191, width 150, with 30,702 matches above the middle,
six on the middle row and 29,471 below. The middle six cross the fold.
A separate progression sieve confirmed the 60,179 matches.

The shift is \(2310=2\cdot3\cdot5\cdot7\cdot11\). Moving this distance
preserves divisibility by all five primes. The [earlier row test](grid_full_score.md)
ended at index 229,376. I continued both signed progressions through
245,760 with the same geometry, width, shift and fitting data.
All endpoints were checked both by FLINT and by progression sieving.

Of the 4,915,200 fresh pairs, 165,723 cleared all primes through 719
at both ends. The 44,449.50 reference mean randomly re-pairs those
survivors within signed lines and blocks of 256 rows, conditioning
on each block's two counts of primes. The observed difference was
0.73 reference standard deviations. This comparison allows the
prime density to change between blocks.

| Rule on these survivors | Picks | Ordinary primes |
|---|---:|---:|
| Uniform selection from the whole panel, expected | 85,865 | 44,507.85 |
| Source pixel is prime | 85,865 | 44,522 |
| Frozen score from 272 bit interactions | 85,865 | 44,595 |
| Destination clears the next 256 primes through 2,657 | 85,865 | 52,532 |

The last rule removed 25,332 composites while keeping all 85,902 prime
destinations. It used a seeded permutation to take 85,865 of the 140,391
remaining positions. The picking budget holds the number of destinations
constant. The cost of obtaining a source label can differ from the cost
of screening a destination. These are ordinary integers below \(2^{33}\).

## How much work did shared hits remove?

For \(Y=2^{27}, A=2^{458270}(2^{82589933}-1)\) take
\(n_v=1+(Av)^4,\ 1\le v<Y,\ (v,6)=1\).
Start with the 7,189,692 positions clear through Y. At each new
prime \(Y<q<2Y\) classify hits against that fixed starting list.

| Distinct positions eliminated | Count |
|---|---:|
| Only by primes hitting one survivor | 236,879 |
| Only by primes hitting two survivors | 19,620 |
| By both kinds | 644 |
| Total | **257,143** |

There were 10,145 double hits, covering 20,264 distinct positions.
Keeping only the smaller live v for every double hit, plus all single
hits, would leave 6,942,356 positions. Keeping both leaves **6,932,549**.
Taking both therefore improves the prime fraction by a factor of
1.001415 if the starting list contains any primes. The whole new
interval improves that fraction by 1.037092. All prime candidates
survive, as every trial divisor is smaller than every candidate.

The independent code sieves all odd integers and takes square roots
twice modulo each eligible prime. It matched both complete survivor
checksums, and the two implementations produced byte-identical files
of all 391,353 raw pairs including the old survival flags. The Python
replay tested each q for primality and independently checked each hit.

For a hit v and a distinct partner w, the [two-label argument](grid_heritage_bands.md#how-often-two-candidates-share-a-strike)
gives \(w^2=-v^2\bmod q\). Since \((Av)^2\) is a square root of
minus one, the partner must be the odd representative of
\(\pm A^2v^3\bmod q\). Also \(A^2(w-v)^2=\pm2\bmod q\).
The integer \(m=(v^2+w^2)/(2q)\) satisfies \(m=1\bmod4\) and
\(m=q\bmod3\) since \(qm=1\bmod3\). **Both** classes 1 and 5
modulo 12 occur. Among double hits their counts are 5,071 and 5,074.
Requiring the first class alone would lose over half the double hits.

## How much information can all future double hits provide?

The following bound concerns a model of survival under trial division.
Keep the actual set of \(N=6,932,549\) positions after \(Q=2Y\).
At each prime \(Q<q<Y^2,\ q=1\bmod8\), draw a uniform nonzero
coefficient modulo q independently, common to all positions at that q.
Reveal the pair if two positions are struck and a blank otherwise.
Even with every report available for free, selecting a position from
these reports improves its probability of clearing the interval by
a factor **below 1.059679** relative to a fixed position in this model.
The actual coefficient A is fixed. The calculation addresses only this
source of information and this randomization.

At q a fixed position is struck with probability \(p_q=4/(q-1)\).
It has at most one possible partner. A pair can share at most one q
because q must divide \((v^2+w^2)/2<Y^2\), and no larger prime can
be shared. Let \(t_q\) count possible pairs at q. The pair events are
disjoint, so the chance of a report is \(t_q p_q\). The expected
number U of positive reports satisfies
\[
 \mu=E[U]\le(4/Q)\binom N2<358077.
\]

For a fixed transcript the local chances still multiply, since each
report depends only on that prime's coefficient. At a blank q with
no possible partner for the selected v, its strike probability
becomes \(p_q/(1-t_qp_q)\), at least its original risk. At other q
the survival ratio is at most \(1/(1-p_q)\). There are at most
\(N-1+U\) of these other q, uniformly over the final choice of v.
Use the smallest possible primes to bound the product.

Let \(q_i\) enumerate primes above Q congruent to one modulo eight.
Two sieves verified \(q_N=824982017\) and the rounded sum
\[
 \sum_{i<N}\left\lceil2^{50}\frac4{q_i-5}\right\rceil
 =63309113269215.
\]
As \(-\log(1-p_q)\le4/(q-5)\), this sum divided by \(2^{50}\)
bounds the log ratio contributed by the first \(N-1\) primes.
The rest contribute at most \((1+4/(q_N-5))^U\) as a factor.
Independence gives \(E[(1+x)^U]=\prod_q(1+x t_qp_q)\le e^{x\mu}\).
Combining these bounds and evaluating with interval arithmetic gives
the quoted ceiling.

As a check on conditioning, use multipliers below 32 coprime to six
and primes 73, 89, 97, 113. Grouping all 68,124,672 possible coefficient
assignments into 36 transcripts gives 56,754,432 clear assignments for
each fixed position and 62,925,568 for the best position chosen from
each transcript. This smaller instance has a different population and
a different ratio, 1.108734.

## Discovery budget

The [screened-density heuristic](grid_heritage_supply.md#what-would-have-to-become-faster)
uses \(\prod_{p\le Q} p/(p-1)\) divided by \(332192866\log 2\).
The product rises from 33.33285 to 34.56738. Under independent
outcomes the new 50% projection is **4,617,158** full quartic tests
versus 4,788,162 previously. At 332,192,811 squares and the optimistic
6.689922 ms Mersenne timing applied to every quartic square, that is
about **325,371 T4-years**. Fourteen tests give about 0.000210%.
The fixed list has exactly the same primes before and after screening.
The two estimates for the whole list agree to 64.68% after rounding.

The separate direct Mersenne replay gives 2,032,617 tests in the
cost-ranked prefix, 165,479 T4-years and a one-year modeled chance of
0.000623%. Both projections extrapolate measured timings, assume
prime densities and omit proof and independent verification.
The [shared prefix](grid_heritage_shared.md) and [pooled test](grid_heritage_pool.md)
were checked on reduced cases. Their large common residues make them
uneconomic at the target size.

## Replay

Run from this directory. To compare both implementations' CSV output,
first run the [band launcher](grid_heritage_bands.py) with the option
`--pairs` and a fresh path, then pass the same option and path to the
command below. The independent reconstruction also works on its own.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_pairs.py
~~~
