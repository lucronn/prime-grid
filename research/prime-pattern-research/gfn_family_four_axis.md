# Can prime-rich rows predict primes at a different power?

## Protocol before fitting · December 24, 2026

The [overlay experiment](gfn_family_four_overlays.md) used early
screening outcomes. The [same-base experiment](gfn_family_four_transfer.md)
used a smaller prime at exactly the product under test. Here use
proved primes at **other** products in the same row and column.
If a shared input improves prime yield, an excess learned from
one set of partners should recur with new partners. Test on the
[released reduced panels](gfn_family_four_yield.md) of
$P_n=(4z^4)^n+1$ with $z=xy$. These outcomes have appeared in
prior experiments. This is a retrospective study.

* Take the first row-major address of each distinct z from the
  2,675 by 2,675 grid. Use the original zero-based indices of
  the [40-bit inventory](gfn_family_four_even_census.md) for
  the split. Train at n = 2 on odd indices after the archived
  14-bit screen. Test at n = 2 on indices 2, 4 or 6 modulo 8
  and at n = 4 on multiples of eight. Require disjoint inputs
  and odd parts. Verify all screen and certified prime digests.
* In each training stratum $(\lfloor z/2^{30}\rfloor,v_2(z))$
  let p be the mean of the prime indicator I. Give each row
  and column the score $\sum(I-p)/\sqrt{1+\sum p(1-p)}$ over
  its training examples. Rank by descending sum of the two
  scores rounded to millionths. Check the sums by independent
  grouped counts and the addresses by direct lookup. Use the
  same procedure on labels shuffled within training strata
  using PCG64 seed 20261224800. Include a uniform control.
* Apply the existing direct screen through 16 bits to both test
  panels, keeping the 14-bit comparison for context. Use the
  same strata in each panel. Freeze all choices before joining
  either test outcome. Within stratum size m, select the first
  $\lfloor9m/10\rfloor$ as the primary test, and $\lfloor m/2\rfloor$
  as a diagnostic for a smaller pool. Shuffle once per panel for
  ties and the uniform control with seed 20261224800 + 100n + b
  at depth b. Compare direct screening and ranking separately
  at a common half quota on the 14-bit list.
* Against exact matched uniform expectation report recall,
  misses, lift, 19,999 conditional hypergeometric draws and
  9,999 resamples of height blocks using seed 20261226800 +
  100n + 2b + 1 for the primary fraction and one less for half.
  Also check the sensitivity of the excess to removing any one
  row or column at fixed ranks and matched weights. Hold the
  fitted model fixed. Shuffle tests assume exchangeability
  within strata, block intervals assume representative blocks.
  Sharing inputs across blocks can affect those assumptions.
* Pursue the predictor further only if both 16-bit primary
  comparisons save at least 1% of full tests per recovered
  prime, beat both controls, have an upper tail below .025
  and a 95% lower lift limit above one. Also measure setup,
  ranking and replay CPU time. Treat training as free for the
  statistical gate. A practical saving requires independent
  validation, charging training, supply, proof and replay.
  Use one low-priority thread and only published outcomes.

## Independent model check planned before scoring

For the prize power $N=2^{21}$, give a policy every smaller
power-of-two pilot on all 4,093,353 products, including the
same product and all aliases. Extend the [shared-coordinate
model](prime_thirteen_four_cross.md) by recording lower-power
events. Bound how much these observations could change the
joint law of the final winning set, allowing correlations
within each fresh screening column. Compare with the loss
of a single job at the 84.375-bit depth under the stated
prime-rate assumptions. Check small dependent examples and
the numerical bound independently. This is a test of what
the probability model can explain.


## Timing protocol frozen after building the selections

The 16-bit control removed 54,624 and 27,167 inputs before
label recovery. Time the existing [direct extension](gfn_family_four_sign_temporal.py)
against paying for base-three Euler on every 14-bit survivor.
Use only the two evaluation sets above. Warm each method on the
first 2,048 rows of each panel. Partition the sorted list into
eight consecutive chunks of equal size up to rounding. Apply the
direct extension once per chunk in arm B, including all setup,
and charge the same Euler routine on every retained input. Arm A
runs Euler on the whole chunk. Use A first on chunks 0, 3, 5, 6
and B first on the other four. Reverse the order for replication.

Require identical ordered output per chunk, both evaluation
digests and a separate check on the count of omitted
tests. Require CPU and elapsed savings on both panels and each
half, including the repeated direct-screen setup. Report both
orders, charge the common preparation separately and keep all
readings. This measures replay of known labels. Grant no change
in the projected prize budget for faster replay on small inputs.


## Follow-up after the first timing

Despite 54,624 fewer Euler calls, repeating setup in eight
chunks raised n = 2 CPU time by 10.11%. The n = 4 replay
saved 7.34%. Repeat the original eight-chunk protocol in reverse.
Also run a separate paired trial with **one** batch per panel.
Warm as before. Compare exactly A and B on the whole list in
order AB on n = 2 and BA on n = 4. Reverse both on the second
inventory. Keep setup, filtering and collecting each result in
the timed path. Require the same two positive digests and test
counts, plus lower complete CPU and wall time for each power
in both orders for a reproducible host saving. Report common
preparation separately. This tests the available batch sizes
on this computer.

## Prime yield

The row and column score picked **138 fewer** primes than
matched expectation at n = 2 and **34 more** at n = 4 in
the primary comparison. At n = 4 the score beat shuffled
training by nine primes in 174,287 slots. Both comparisons
failed the replication rule, even with free training.

The [replay](gfn_family_four_axis.py) used 587,518 training
positions including 46,041 primes. All 4,093,353 distinct
inputs were checked against their assigned products. A second
lookup verified the earliest address every 4,096th product.
Integer counts per key and stratum reproduced the training
residual and variance sums. The archived full prime lists
had 92,470 and 8,713 members and the evaluation sets had
34,848 and 8,713. Recovery matched both certified hashes.
The frozen selections had the following SHA-256 digest.

~~~text
83f655b0a3c8c998a25e717d23a9f4e547609f85e43011f78abe8940972012c3
~~~

| Power | Bits | Share | Slots | Matched primes | Axis picks | Shuffled fit | Random picks | Axis gain | 95% gain interval | Upper p |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 16 | 90% | 348,662 | 31,349.62 | 31,212 | 31,269 | 31,384 | −0.439% | −0.861 to −0.001% | .99510 |
| 4 | 16 | 90% | 174,287 | 7,835.15 | 7,869 | 7,860 | 7,860 | +0.432% | −0.226 to +1.078% | .11030 |
| 2 | 16 | 50% | 193,697 | 17,415.91 | 17,195 | 17,294 | 17,425 | −1.268% | −2.249 to −0.221% | .99305 |
| 4 | 16 | 50% | 96,825 | 4,352.75 | 4,373 | 4,404 | 4,306 | +0.465% | −1.751 to +2.643% | .33140 |
| 2 | 14 | 90% | 397,814 | 31,350.52 | 31,215 | 31,271 | 31,283 | −0.432% | −0.862 to +0.002% | .99420 |
| 4 | 14 | 90% | 198,730 | 7,835.64 | 7,872 | 7,865 | 7,810 | +0.464% | −0.284 to +1.184% | .09805 |
| 2 | 14 | 50% | 221,017 | 17,417.62 | 17,185 | 17,298 | 17,418 | −1.336% | −2.312 to −0.300% | .99535 |
| 4 | 14 | 50% | 110,408 | 4,353.19 | 4,382 | 4,412 | 4,380 | +0.662% | −1.633 to +2.948% | .26710 |

With m rows, h primes and k picks in a stratum, the uniform
expectation is $kh/m$. The program checks the sum as an exact
fraction. For primary picks at n = 2 the model retained 89.57%
of primes and missed 3,636. At n = 4 it retained 90.31% and
missed 844. Tests per recovered prime rose .441% at n = 2
and fell .430% at n = 4 relative to matched random expectation.
Deleting the contributions of any single key left the first
excess between −141.13 and −106.33 and the second between
+32.74 and +40.15. The 14- and 16-bit panels are nested.
The deficit at n = 2 gives no evidence for reversing the
ranking across both powers.

At the common 14-bit half quotas, giving priority to those
passing through 16 bits found 19,931 and 4,980 primes.
Over both panels that is **24,911** in 331,425 slots versus
**21,567** using the axis score and **21,770.81** expected
at random. The direct control breaks ties using the same
random order as the other methods. Extending the screen
itself retained every prime. The subsequent half quota
discarded some of them.

## Time to recover all the known positives

The [paired benchmark](gfn_family_four_axis_time.py) recovered
every one of the 43,561 proved evaluation primes. At n = 2,
extending the screen removed 54,624 of 442,195 Euler calls.
At n = 4 it removed 27,167 of 220,990. The combined reduction
was **81,791 of 663,185 calls**. Time depended on the size of
the individual tests and how often the screen was started.

| Chunks | Order | n | A CPU s | B CPU s | A elapsed s | B elapsed s | CPU saved | Elapsed saved |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | First | 2 | 5.683610 | 6.258434 | 5.769418 | 6.284313 | −10.11% | −8.92% |
| 8 | Reverse | 2 | 5.900102 | 6.490895 | 6.002724 | 6.632936 | −10.01% | −10.50% |
| 8 | First | 4 | 12.364189 | 11.457130 | 12.521789 | 11.548579 | +7.34% | +7.77% |
| 8 | Reverse | 4 | 12.481643 | 11.664273 | 12.656001 | 11.845714 | +6.55% | +6.40% |
| 1 | First | 2 | 5.866060 | 5.811980 | 5.962834 | 5.962641 | +0.92% | +0.003% |
| 1 | Reverse | 2 | 5.763212 | 5.821709 | 5.805932 | 5.986964 | −1.02% | −3.12% |
| 1 | First | 4 | 12.477128 | 12.236344 | 12.644638 | 13.406326 | +1.93% | −6.02% |
| 1 | Reverse | 4 | 12.998898 | 11.591093 | 13.474725 | 11.946319 | +10.83% | +11.34% |

With eight chunks both n = 4 halves improved on both clocks
in both orders. Each n = 2 half became slower. One batch
reduced the n = 2 penalty but failed the consistency test.
These comparisons include the direct screen and Euler calls.
They exclude common input preparation and the original proofs.
The [prize-size calculation](gfn_family_four_batch.md) uses
the existing device charges independently.

## A limit on transferring all smaller-power results together

The [same-base bound](gfn_family_four_transfer.md#limit-on-using-all-the-smaller-powers-together)
assumed observations on other products gave no extra information.
Here allow arbitrary joint use of every product. The result is
conditional on the [shared-coordinate assumptions](prime_thirteen_four_cross.md)
and a separate model of which final survivors are prime.

Fix all information through $X=356472542425\cdot2^{46}$.
Use $M=4093353$ distinct products including those outside the
eligible set. In any finite extension use independent columns
$q=1+2^{24}t$, $t\ge T=X/2^{24}$. Within each column keep
the same random coordinates for shared inputs. A target strike
on i requires $C_i^N=-1\bmod q$ with $C_i=4z_i^4$. Give the
observer every flag $q\mid C_j^n+1$ for dyadic $n<N$, on every
j, also identifying n. A flag forces $C_j^N=+1\bmod q$ since
$N/n$ is even. Thus **all smaller powers together** occupy at
most one target output on j. The two signs cannot coincide on
the same product.

Assume the [primitive odd-part law](gfn_family_four_even.md#arithmetic-and-inventory).
The chance of either prescribed output is at most $1/t$ per
product. On distinct products the joint probability of any two
prescribed outputs is at most $256/t^2$, by the [two-row
minor bound](gfn_family_four_twist.md#inventory-and-independence-checks).
Conditional on the coordinates, allow arbitrary local marks
distinguishing the smaller powers. Require independent draws
across q, with other pilot information outside these columns
fixed or independent of this experiment. Give each target an
independent hidden terminal coin, independent of the columns.
Let W be the set passing all columns and its own terminal coin.
Assume $\Pr(i\in W)=p_i\le h=4.6\cdot10^{-7}$. Set ineligible
probabilities to zero. Interpreting pilot primality via flags
requires covering all relevant pilot columns, with any other
information subject to the same independence condition.

### A bound for the entire transcript

Write Y for the complete pilot transcript. Replace each column's
pilot record in turn by an independent copy with its original
joint distribution across products. Condition on every other
column and all terminal coins. Let R contain the products that
would win without the current column. Only the target strikes
on R can matter. Write U for their set and V for the current
pilot record. For any statistic f of W and Y in $[0,1]$, its
conditional value is a function $g(U,V)$. Subtract

$$
g(U,0)+g(0,V)-g(0,0)
$$

where 0 means an empty set or a blank record. The expectation
of these three terms agrees in the two laws because the
marginals agree. The remainder has magnitude at most two
and vanishes whenever either argument is blank. The probability
of two nonblank arguments is at most $|R|(M-1)256/t^2$ in
the original column and $|R|M/t^2$ after copying. Moreover
$E|R|\le Mh/(1-1/t)$, since the current column is independent
of the rest. Summing over every integer $t\ge T$ gives

$$
\operatorname{TV}((W,Y),\mathcal L(W)\otimes\mathcal L(Y))
\le \frac{2[256(M-1)+M]Mh}{T-1}
< 2.650\cdot10^{-9}.
$$

This controls any event involving the modeled prize and pilot
outcomes. For a policy capped at 1,565,000 tests, the expected
number used changes by **less than .0042 of one test** if
the same policy receives independent pilot data with exactly
the original marginal distribution. Divide its test count
by the cap to apply the bound. It compares the information
in the pilot data with the same prior knowledge held fixed.

### Can a policy skip one job at equal odds?

Assume at least K eligible rows have $p_i\ge4.4\cdot10^{-7}$
and $K\le1565000$. Under copied pilot data, fix the record
and independent policy coins. Follow the path of successive
binary failures. Discovery within the cap is equivalent to a
win somewhere on that fixed list. For any fixed list, replacing
target strikes with independent ones changes the success
probability by at most $256/(T-1)$. Indeed, with other columns
and coins fixed, a singleton potential winner has the same
strike chance. For two or more potential winners, killing all
requires killing a fixed pair, with probability at most
$256/t^2$ in either law. Sum over columns as in the
[earlier replacement proof](prime_thirteen_four_trials.md#replacing-the-prime-columns).

With independent target draws, taking the K highest true
prior probabilities beats every shorter list by at least
$4.4\cdot10^{-7}(1-h)^{1565000}$. Even replacing the power
by $1-1565000h$ gives $1.23244\cdot10^{-7}$. This exceeds
the pilot bound plus twice the fixed-list error. Thus no
K−1 policy using these pilots and binary feedback matches the
gross odds of that K-list in this model. The true priors at
prize size are unknown. A mechanism revealing systematic
differences in those priors or dependence of the terminal
coins would require its own evaluation.

The [exact check](gfn_family_four_pilot_bound.py) used three
related products u, v and uv from independent uniform squares
at N = 4. The first attempted positive control with 97 and 193
had no pilot flags. It now tests the zero case. The pairs
(97, 257), (193, 257) and (257, 577) gave strictly positive
gains for both one and two selections. For example, access
to both pilot records at 257 and 577 gained 17/4096 for one
pick. All 64 conditioned checks and the independent-product
reconstructions passed. Rational and Decimal calculations
agreed at prize scale.

## Reproduction

Use the [two public inventories](gfn_family_four_even_census.md#replay)
and [single-thread environment](prime_thirteen_four_gaps.md#price-and-replay).
The first command freezes the selection digest. The second
also recovers the evaluation labels and compares predictions.

~~~sh
python -B gfn_family_four_axis.py live.bin
python -B gfn_family_four_axis.py check-live.bin --labels
python -B gfn_family_four_axis_time.py live.bin
python -B gfn_family_four_axis_time.py check-live.bin --reverse
python -B gfn_family_four_axis_time.py live.bin --batches 1
python -B gfn_family_four_axis_time.py check-live.bin --batches 1 --reverse
python -B gfn_family_four_pilot_bound.py
~~~

The fitting run used 7.48 CPU seconds to recover training
outcomes, .084 to fit and verify and .301 for all four sets of
selections including controls. The full label replay used
33.58 CPU / 33.71 wall seconds with 401,604,608 bytes peak
resident memory. The evaluation digest for n = 2 follows
from the verified full-panel digest by the fixed index split.
The timing trials used 38.18 / 38.57, 39.17 / 40.04,
38.97 / 40.71 and 38.83 / 40.14 seconds respectively,
including common preparation of 1.02, 1.08, 1.12 and 1.07
CPU seconds and warmups. The exact bound took .21 / .23
seconds. Initial freeze, digest checks and repeats extra.
All runs used a single low-priority M4 thread. No GPU, paid
compute or new prize outcomes.
