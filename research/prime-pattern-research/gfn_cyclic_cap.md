# A smaller paid test budget from random selection on overflow

## Protocol · December 21, 2026

The [current campaign](gfn_warp_soak.md#repricing-the-campaign)
charges a very small probability that the count of 83-bit
survivors exceeds the paid quota. Instead cap actual work
at C, and if \(T>C\) survive, omit \(T-C\) cyclically
consecutive surviving ranks with a fresh random start.
Run the rest in the original order. Declare all omissions
unresolved. Estimate only the probability of losing a
first prime. Compare to the complete original budget,
including screening, recovery, verification and audit.

An independent exploratory calculation suggests about
112 T4-years of savings at the original .500087571661
score floor by admitting 190 extra positions before
the 83-bit screen. Test that calculation. Also require
**at least the exact previous net score** for the final
comparison at each density. The final gate requires
at least 100 T4-years saved at each matched score,
even charging one additional T4-day for the random
draw, rearrangement and replay. Use the same sustained
6.450033048 / 6.313053088 ms phase rates, widths,
prefix supply laws and recovery assumptions. No new
device work or prime labels.

* Use the original quotas and the proposals with 190
  extra positions. Recalculate the n-dependent paired
  removal bound, conditioned fill and gross discovery,
  incident pressure and all cost components. Compare
  the first passing C and the preceding integer for
  each proposed list. Also give a direct matched result
  with the original quota if feasible. Keep the original
  risk debit, charge a fresh 128-bit offset's rounding
  and account for the exact integer selection procedure.
* Condition on every other gate and replace one
  progression prime at a time. Prove an additive
  bound on the expected excess over C from the pair
  probabilities. Equalize independent means by convexity.
  Compute a directed upper bound on binomial excess,
  independently of the pilot's normalized PMF recursion.
  Check small exact joint laws including dependence
  and equal marginals but differing tails. Verify the
  cyclic choice for all small lists with holes, flags
  and caps, including a first prime after the wrap.
* Check managing the real number of positions as well
  as hypothetical padding, post-cut width and valuation
  discounts, short lists, early stops and all checkpoint
  risk inequalities. No assumption of independent
  primality labels given the 83-bit list. Keep the
  one-year objective and the outstanding supply and
  density uncertainties visible.

## Selecting on overflow

The [previous plan](gfn_progression.md#retaining-the-original-discovery-model)
constructs an intended ordered list after 79 bits,
before any 79–83 outcome is inspected. Keep that
construction with quota n, using the [measured 44-bit
inventory](gfn_progression_holdout.md#holdout-results)
of 3,271,642 and the conditional supply law. Preserve
every intended index. Each later confirmed divisor
makes its row a zero-work composite. Count the actual
remaining rows T, including unresolved rows.

For \(T\le C\) keep them all. Otherwise draw a fresh
uniform 128-bit integer independent of all gates and
prime flags. Save it for replay. Beginning at its
residue modulo T, omit \(T-C\) consecutive surviving
ranks cyclically. Omitted candidates remain unresolved,
with no primality assertion. Process the kept rows
in their original order. The [implementation](gfn_cyclic_cap.py)
takes a replayable draw and scans the list once. The
extra charge is one T4-day for selection, recording and
replay.

With a uniform start, conditional on every gate and
flag, each particular surviving row is omitted with
probability \((T-C)_+/T\) when T is positive. The
128-bit residue probabilities differ from \(1/T\)
by at most \(2^{-128}\) each. The probability of
omitting the original first prime, if there is one,
is therefore bounded in expectation by
\[
 \mathcal D=\frac{E[(T-C)_+]}{C}+\frac n{2^{128}} .
\]
No prior about which of the remaining rows is prime
enters this step. It gives no credit for a later prime
when the first is omitted. It also treats all cyclic
intervals identically regardless of the pattern of
correlated flags inside them.

## An upper bound on expected excess

Condition on the 79-bit construction. For bounding T
only, pad a short intended list to n with arbitrary
unused distinct rows from the original 3.6 million
before examining any later lifts. The count surviving
the later gates in this fictitious list dominates T.
The hypothetical rows consume no jobs and take no
part in the random selection.

At each \(q=1+2^{24}k\) from the later interval,
\(k\ge K=2^{55}\), the [fixed-sign lift model](gfn_sign_prefix.md#conditional-law-and-variance)
assigns hit probabilities zero or \(1/k\). For rows
i and j the joint probability is at most \(g_{ij}/k^2\),
where g is the gcd of their two-row minors. Fresh
lifts are independent across q. Replace just one
column at a time by independent row hits with the
same marginal probabilities. Given the rows that
pass all other columns, write r for their number
and J for hits among them in this column.

If \(r\le C\) the excess is zero under either law.
Otherwise
\[
 (r-C-J)_+=r-C-J+(J-(r-C))_+ .
\]
The first two terms have equal expectations in both
laws. The last lies between zero and \(\binom J2\)
because \(r-C\) is a positive integer. The excess
expectation under the original column can therefore
exceed the independent one by at most its expected
number of hit pairs. By the [neighbor bound](gfn_progression_holdout.md#joint-count-width-and-recovery-budget),
\(\sum_{j\ne i}(g_{ij}-1)\le34912\). Over all columns
the one-sided cost is at most
\[
 \delta=\frac{n(n-1+34912)}{2(K-1)}
\]
in units of **rows**, using all integer k above the
cutoff in the inverse-square sum. This argument
uses the joint arithmetic only for the count.
The true prime flags need never be replaced along
with the columns.

After all replacements the surviving row indicators
are independent. The [pooled certificate](gfn_sign_pairs.md#repricing-after-the-44-bit-census)
bounds the mean fraction removed on **every** padded
list of this size by at least
\[
 \rho_n=\left\lfloor 10^{12}(1-e^{-H/2})
            (1-2\cdot3600000\,A_*/n)\right\rfloor10^{-12}.
\]
Here H is the pooled lower bound on the harmonic mass
of the later progression primes and \(A_*\) the upper
bound on mean quadratic-sign shortfall. Recompute the
formula when changing n. The cap uncertainty is covered
by the original simultaneous estimates.

For independent Bernoulli probabilities p and q with
fixed sum, the conditional expectation of a function
of their count plus a fixed background r has a term
\(pq[f(r+2)-2f(r+1)+f(r)]\). The other terms depend
only on the sum. Equalizing p and q thus increases
the expectation of the convex function
\(f(r)=(r-C)_+\). Iterate averaging the largest and
smallest probabilities and use continuity. Monotonicity
then permits increasing the common probability to
\(1-\rho_n\). With \(X\sim{\rm Bin}(n,1-\rho_n)\),
\[
 \boxed{\mathcal D\le
 \frac{E[(X-C)_+]+\delta}{C}+\frac n{2^{128}}.}
\]
The model bounds the mean excess, even when the
chance of some overflow is appreciable.

### Directed arithmetic and controls

Start at \(j=C+1\) above the binomial mean, using
log gamma and log probabilities in 192-bit Arb balls.
Accumulate \((j-C)\Pr(X=j)\) and recur by the decreasing
ratio \((n-j)(1-\rho_n)/((j+1)\rho_n)\).
For first omitted mass m and an upper ratio r the
remaining expectation is at most \((n-C)m/(1-r)\).
Stop below \(10^{-34}\) mass and require the remainder
below \(10^{-22}\) row. Round the combined score loss
upward at \(10^{-20}\).

A separate prime-researcher normalized the modal mass
to \(10^{47}\), used integer floor and ceiling
recurrences 3,300 indices on both sides and bounded
the omitted masses by the last outward endpoints
times the remaining counts. Normalizing with both
denominator bounds gave widths below \(10^{-20}\)
row. The results agreed for the primary cutoffs and
the preceding integers.

The exact controls examined 1,280 four-row joint laws
and caps, uniformly mixing two arbitrary strike masks.
Against independent strikes of the same marginals
94 cases had greater expected excess and 178 had
less. All pair-cost and equalization inequalities
held. Exhausting all hole, unresolved and prime
flags through seven positions, every cap and every
cyclic start gave 108,291 selections, including 3,654
wrapped omissions retaining a first prime. Appearances
were identical for all surviving ranks. Two full-size
scans of 1,670,831 synthetic ranks took about .2 M4
CPU seconds together. These checks measure the
selection rule, with no new physical prime outcomes.

## Delivery at the original checkpoints

For each intended checkpoint k there are at most
\(\min(k,C)\) paid initial jobs before or at that
checkpoint. Keep the [first-prime distribution](gfn_prefix_recovery.md#first-prime-distribution)
on the original indices, including the previous
replacement error. Conditional on the flags, the
random choice and actual workload, the incident
bound must hold for the kept jobs. If the original
first prime is kept, its delivery uses no more work
than that bound. Otherwise charge its entire lost
success. The 13 checkpoint differences in failure
probabilities are nonnegative and sum to at most
one. Hence a single debit \(\mathcal D\) suffices
for the whole weighted delivery probability. No
independence of the event of overflow and a prime
is needed.

The [conditioned budget](gfn_progression_budget.py)
still bounds the width savings and additional plain
blocks of **any** paid sublist using the original
suffix and valuation caps. The discounted cost
increases with list size throughout this range,
so price at C even for shorter lists. Use the paired
recovery rule at C plus 5,000 retries, recalculate
every prefix pressure, and retain the original
\(3.6\cdot10^{-8}\) screening and sampling debit in
full, including its former overflow allowances.
Charge all previous incident, terminal, proof,
independent verification and audit reserves. The
screen covers the whole fixed inventory, so exposing
190 additional intended ranks costs no additional
progression bands. The old lower mean supply is
1,677,600, above both new quotas. The same conditional
prefix model applies. Expected shortage bounds from
the price packing increase from 19.486 to 19.629 rows
nominally and from 61.590 to 63.238 at .99 density,
rounded upward where needed.

## Results at matched success

The first comparison uses the original common floor
.500087571661. Each reported C passed and \(C-1\)
failed. The pilot omitted the new one-day fee. The
following prices include it.

| Density | Intended n | Removal lower | Paid C | Modeled score | T4-years |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1,653,856 | .046717742883 | 1,577,258 | .500087573588 | 112,456.500 |
| 1 | 1,654,046 | .046717800785 | 1,576,879 | .500087677260 | 112,429.931 |
| .99 | 1,670,641 | .046722807257 | 1,593,232 | .500087576632 | 113,576.331 |
| .99 | 1,670,831 | .046722864002 | 1,592,874 | .500087583303 | 113,551.234 |

For the final comparison meet or exceed the **previous
unrounded score** for each density. Use both original
quotas as controls. The first two numeric columns after
C show the preceding score and the score at C. These
are neighboring checks. The discrete retry limits may
change nonmonotonically, so these checks make no global
optimality claim.

| Density | Intended n | Paid C | Score at C−1 | Score at C | T4-years |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1,653,856 | 1,577,594 | .500087958260326 | .500087958323960 | 112,480.055 |
| 1 | 1,654,046 | **1,576,881** | .500087897350278 | **.500088116578015** | **112,430.071** |
| .99 | 1,670,641 | 1,593,577 | .500088064704527 | .500088064782183 | 113,600.517 |
| .99 | 1,670,831 | **1,592,877** | .500088014695312 | **.500088229122109** | **113,551.444** |

The two exact comparison targets round to
.500087958318802 and .500088064753291. On the two
expanded lists the binomial mean upper bounds are
1,576,772.6085 and 1,592,764.9905. The expected excess
terms are 62.580488312668 and 61.849918591925 rows,
with replacement penalties below .000039 and .000040.
Total omission debits are .00003968627124166632
and .00003882908607740071.

### Campaign price

At the [sustained rates](gfn_warp_soak.md#repricing-the-campaign)
the expanded nominal schedule removes 1,596 paid jobs
and 3,172 retry starts. The .99-density schedule removes
1,602 and 3,184. Both retain the prior 44-bit census
and conditional 79-bit and 83-bit assumptions.

| Quantity | Nominal | .99 density |
| --- | ---: | ---: |
| Retry starts | 3,141,242 | 3,173,030 |
| Slow retry allowance | 1,013,792 | 1,022,679 |
| Initial T4-years | 109,560.874345 | 110,670.351476 |
| Retry T4-years | 1,175.542607 | 1,187.438585 |
| Fixed T4-years | 119.125625 | 119.125625 |
| Screening T4-years | 1,574.525874 | 1,574.525874 |
| Additional selection T4-years | .002738 | .002738 |
| Previous total | 112,541.953522 | 113,663.747280 |
| New total | **112,430.071188** | **113,551.444298** |
| Saved T4-years | **111.882334** | **112.302982** |
| Saved percentage | .099414% | .098803% |
| Speedup | 1.000995128× | 1.000989005× |

An independent accounting used first-prime block masses
in reverse order and differences in paid slots. At these
caps the width discount changes by the second width
per job and the block discount by six. It reproduced
both matched totals and both original-quota controls.
This validation shares the existing moment and
checkpoint-risk functions. The savings are projected
at equal or better modeled odds. The physical lists
through 79 and 83 bits, incident rates, prime density
and full-run timing remain unverified. No additional
timing improvements are multiplied in. Even the lower
screening component alone exceeds one T4-year.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_cyclic_cap.py
~~~

Two low-priority M4 runs, including adding the
original-quota matched comparisons, used 3.97 CPU /
4.20 wall seconds, peak RSS 76,775,424 bytes. The
independent binomial pilot, integer replay and final
price checks used 1.73, .76, 1.65 and 1.80 CPU
seconds respectively. A previous covariance refinement
used .48 seconds separately. No new GPU or cloud
work, no target test and no qualifying discovery.

The [EFF award listing](https://www.eff.org/awards/coop)
and [rules](https://www.eff.org/awards/coop/rules)
returned HTTP 200 on December 21. The $150,000 prize
for a first discovery of at least 100 million decimal
digits remains listed. Priority requires documenting
the UTC time of the first deterministic proof of the
specific integer. Provide the reproducible certificate,
screening and proof methods, code available for free
publication, hardware, software, computing time and
one contact. A claim requires the citation and abstract
of the already published paper in a refereed journal
with EFF-approved peer review. EFF may require
independent verification.

The next price test should bound the value of a
partial 84th band, charging the progression work
and measuring its sign exposure before changing
the paid quota.
