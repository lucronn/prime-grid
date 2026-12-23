# Sixteen primes from four factors

In [Prime Grid](<../../../../../../Explore Prime Grid.html>),
open the arrow next to **Trace ×5 ray**. Choose **16 primes · factor
steps**. Each click multiplies or divides the distance from 1 by a
single factor. The last click returns to 31.

[All 24 magnified primes and their overlaps](<../../../../../figures/Sixteen primes by factor steps.png>) ·
[Grid search](grid_radial_box.py) · [Independent scan](grid_radial_box_check.cpp) ·
[New primes and divisors](grid_radial_box_transfer.py) · [Prediction and final mask](grid_radial_box_model.py)

Starting at 31, take any subset of 2, 11, 67 and 71. Multiply 30 by
those factors, then add 1. **All 16 results are prime.** Replacing 71
by 46,751,251 gives a second set with eight new primes.

The [shared order test](grid_radial_common.md) extends this pattern
to batches containing both primes and composites. It also gives a
probability bound and timings on 920,562 smaller labels.

The two divisor searches below proved **424 more** of the [previous
4,788,964 prize candidates](grid_radial.md) composite. The remaining
**4,788,540** still need primality decisions. Use
**grid_radial_box_model.remaining_mask()** for the updated mask.
The new exclusions remove 0.00885% of the preceding list.
The later [351-prime scan](grid_radial_crowd.md) removes 15 more,
leaving 4,788,525. Its replay supplies the updated mask.

## The matched pixels

Each row below uses one a. The two 16-prime sets share the first
column of primes. The largest number on the original grid is 536,838,145.

| a | 1 + a | 1 + 71a | 1 + 46,751,251a |
|---:|---:|---:|---:|
| 30 | 31 | 2,131 | 1,402,537,531 |
| 60 | 61 | 4,261 | 2,805,075,061 |
| 330 | 331 | 23,431 | 15,427,912,831 |
| 660 | 661 | 46,861 | 30,855,825,661 |
| 2,010 | 2,011 | 142,711 | 93,970,014,511 |
| 4,020 | 4,021 | 285,421 | 187,940,029,021 |
| 22,110 | 22,111 | 1,569,811 | 1,033,670,159,611 |
| 44,220 | 44,221 | 3,139,621 | 2,067,340,319,221 |

The [image replay](grid_radial_box_view.py) aligns a 17 × 9 window on
each prime, reflecting the grid where it crosses the middle. FLINT
checked all 3,672 pixels, including the 2,448 supplied by the viewer.
The green central pixel is the only offset at which all 24 labels
are prime. Of the other 152 offsets, six match all three primes in
exactly one column of the figure. The other 146 give no triple match.

### Scope of the maximum

For positive integers c and w consider every label \(1+cd\) with
\(d\mid w\). Require \(cw\le536838144\). The two halves display the
same labels in reverse, so each set is counted once.

| Number of divisors of w | Complete sets of that size |
|---:|---:|
| 10 | 6 |
| 12 | 30 |
| 16 | 1 |
| Any other size at least 10 | 0 |

The unique maximum in this family has \(c=30,\ w=104654=2\cdot11\cdot67\cdot71\).
It uses all divisors of w, a stronger condition than choosing some
arbitrary multipliers.

The viewer search packs its prime flags at odd labels. If c is odd,
\(c+1\) forces \(c=1\). All divisors of w other than 1 must then
be even, so w is a power of two. The divisor 8 fails. For even c,
the least w with at least ten divisors is 48. Append prime powers in
order of increasing prime. When appending \(p^j\) every earlier divisor
d supplies the additional test \(1+cdp^j\). A failure also rules out
every higher exponent of p with this prefix.

If the current divisor count is b, each extra prime factor counted
with multiplicity increases it by a factor of at most two. For
\(s=\max(1,\lceil\log_2(10/b)\rceil)\), the next prime must satisfy
\(p^s\le536838144/(cw)\). For \(b\ge5\), \(w\ge12\), so even single
remaining primes are bounded by \(536838144/24\). The search used
3,729,231 extra pixel probes after the first labels.

The independent C++ program started from the opposite end, checking
28,191,097 odd prime endpoints \(2t+1\). For each prime power in t,
retain the largest exponent e for which \(1+2t/p^j\) is prime for
every \(1\le j\le e\). Each possible w divides the product of the retained
powers. Only 57,636 such products had ten or more divisors. Testing
the remaining mixed divisors gave the identical 37 triples. The
Python replay compares the lists and checks all 436 prime appearances.

## Extending the pattern

Let \(A=30\{d:d\mid1474\}\) be the eight values in the table. Search
for r such that all eight \(1+ar\) are prime. For each prime p and
each a coprime to p, cross out one progression
\(r=-a^{-1}\pmod p\). Merge coinciding progressions. All numbers
here exceed the trial divisors.

Starting at 27,280,412 we tested \(2^{23}=8,388,608\) values of r.
The only eight-way matches were 28,831,436, 29,944,539, 30,176,867,
31,229,009, 31,801,067, 34,163,728 and 34,758,822. Each r was
composite. A composite multiplier still gives eight more primes, but
can put additional divisors in w that have yet to be checked.

| Screen through | Possible eight-way matches |
|---:|---:|
| 7 | 4,793,490 |
| 31 | 303,727 |
| 251 | 9,718 |
| 4,096 | 424 |

The remaining 424 starts took 1,284 short-circuit FLINT primality
calls. In one low-priority run, screening and confirming the seven
matches took 0.0545 CPU seconds. Eight complete independent line
sieves and their intersection took 0.241 seconds. This comparison
covers finding simultaneous hits on these small numbers. A single
prime search cannot discard a label when a different label is composite.

Now require r itself to be prime. Across the first three consecutive
blocks of the same size, 56 of 25,165,824 starts survived the combined
screen. The 217 final primality calls left only **46,751,251**.

There is one short common proof of the eight new primes. Verify r by
trial division, set \(W=44220\), and form the 286-bit integer
\(M=\prod_{a\in A}(1+ar)\). The replay obtains
\[
          2^{Wr}\equiv1\pmod M,\qquad \gcd(2^W-1,M)=1 .
\]
For every prime divisor of M, the order of \(2^W\) is exactly r.
Such a divisor is at least \(r+1\). Each label is smaller than \(r^2\),
so each is prime. Direct trial division independently verified all
16 members of the second set. At prize scale a product over all current
survivors would take more than 198 TB. The [shared address product](grid_radial_chirp.md)
and [weighted count](grid_radial_euler.md) also face expensive input calculations.

## Predicting one missing pixel

Hold out \(1+660r\). In the first block the rule “at least four
of the other seven are prime” picked 27,388 primes against 25,754.78
expected, a ratio of 1.0634. Within the subset that passed trial
division through 4,096 the same rule picked 27,388 against 27,435.38,
a ratio of 0.9983.

A prime p can eliminate both \(1+ar\) and \(1+660r\) at the same r
only when \(p\mid a-660\) and \(p\nmid660\). Across all seven a, the
only such primes are **7 and 13**. The corresponding rules are

* Skip \(r=3\bmod7\). This eliminates a multiple of 7.
* Skip \(r=9\bmod13\). This eliminates a multiple of 13.

In particular, prime pixels at \(a=30\) and \(a=22110\) together
imply both checks. They leave the other five pixels unconstrained.

### A second prediction on fresh data

We ranked all 128 exact bright/dark patterns with a complete-period
model. The model's top unscreened choice was **only 30 and 22,110
bright**, the remaining five dark. After screening the target for
7 and 13, the model instead preferred seven dark pixels.

The test used odd r from 52,446,237 through 60,834,843. None of its
eight label sequences reuse a label from the first three blocks.
A collision would require a ratio of two strides strictly between
1 and 3. The only such ratio here is 2, forcing this r to be even.
The matched mean uses the same number of picks in each block of 4,096
odd starts, uniformly among the eligible starts there.

| Target screening | Prediction | Picks | Target primes | Matched mean | Ratio |
|---|---|---:|---:|---:|---:|
| None | Two bright | 47,672 | 10,188 | 8,088.92 | 1.25950 |
| None | Direct 7 and 13 checks | 3,318,570 | 711,605 | 563,028.20 | 1.26389 |
| 7 and 13 | Two bright | 47,672 | 10,188 | 10,223.49 | 0.99653 |
| 7 and 13 | All dark | 957,064 | 209,936 | 205,218.70 | 1.02299 |
| Through 4,096 | Two bright | 16,830 | 10,188 | 10,197.98 | 0.99902 |
| Through 4,096 | All dark | 346,639 | 209,936 | 210,041.04 | 0.99950 |

The raw prime rate was 16.97%. Two bright pixels raised it to 21.37%.
The direct checks raised it to 21.44% and retained every prime. Of
92 new prize-list exclusions in this block, the two-bright rule would
have identified only two.

### What a spacing model can recover

Use a uniform residue r modulo the product of the trial primes.
For each of the eight a use the trial limit
\(\lfloor\sqrt{1+a\cdot35669019}\rfloor\) from the first block.
Each subset of required passes has probability equal to the product
of the local allowed fractions by the Chinese remainder theorem.
If conditioning on a target pass at p, remove its forbidden residue
from the sample space there. The largest p with a shared forbidden
residue between any two of the eight columns is 491. Beyond it, k
active tests have allowed fraction \(1-k/p\) before conditioning.

Subset inversion gives the probabilities of the 256 exact outcomes.
For each of 128 partner patterns compute the conditional target pass
probability divided by the baseline. Any randomized selection rule
based on those flags has a ratio that averages these values with
nonnegative weights. Arb interval arithmetic verifies the maxima.

| Target screening | Largest model ratio | Pattern |
|---|---:|---|
| None | 1.24491581 | Two bright |
| 7 and 13 | 1.02716900 | All dark |
| Through 251 | 1.00092336 | All dark |
| Through 4,096 | 1.00003868 | All dark |

These ratios describe complete residue periods. The displayed
ranges are short parts of those periods and give separate measurements.

### A bound for adaptive neighbor searches

Apply the same model to a common random translation of the remaining
Proth addresses t. Use any finite group of trial primes above the
old continuous cutoff \(B=18005071521\), omitting already checked
primes. Equivalently keep the old screens fixed by translating by a
random multiple of their product. Each new prime eliminates at most
one address because it exceeds the entire address span and the
coefficient of t is invertible. Every address has the same probability
\(1/p\) of being that address, independently across p.

In this model any adaptive order of testing distinct addresses has
the same joint law of outcomes as the original order, even revealing
the first new divisor at each miss. After any answers, the unqueried
addresses are still exchangeable. The replay exhausts 85,085 translations
for four smaller positions, verifying 501 distinct first-divisor
outcomes under every permutation and an adaptive ordering.

For a fixed target, even full first-divisor reports on the other
\(k=4788539\) addresses can improve its conditional survival probability
by a factor of at most \(\exp(k/B)<1.000266\). Indeed fix one possible
report. At a prime p used in that report, conditioning on target
survival increases the chance of the specified strike from \(1/p\)
to \(1/(p-1)\). At each other p, requiring that none of the still-live
reported addresses are struck becomes weakly less likely. There are
at most k specified strikes. Multiply the likelihood ratios, using
\(p/(p-1)\le\exp(1/B)\), then average over reports for any decision rule.
This controls predictions within the random-translation model. The
actual Proth addresses have a fixed origin.

## New divisors of prize-size candidates

For \(N_t=1+(2+3t)2^{332192807}\), \(0\le t<2^{26}\), each tested
prime q exceeds the largest multiplier. Its only possible multiplier
is \(-2^{-332192807}\bmod q\). Check the range, the residue 2 modulo
3, and the previous mask. Both rows of divisor primes were checked
with the HTML progression sieve using wider inverse storage for
the larger numbers and independently by Python sieves.

| Divisor prime q | Primes checked | Distinct new exclusions | Remaining |
|---|---:|---:|---:|
| \(1+660r\), first block | 1,456,430 | 332 | 4,788,632 |
| \(1+660r\), odd r in fourth block | 711,605 | 92 | 4,788,540 |

The continuous trial cutoff remains 18,005,071,521. Beyond it these
are two selected progressions. For example, the two-bright choice
\(r=57070091\) gives \(q=37666260061\) and \(t=5553359\).
The 100,000,007-digit number \(1+16660079\cdot2^{332192807}\)
is composite. The full integer and this small calculation both gave
remainder zero.
\[
 2^{332192807}\bmod q=12147507964,\qquad
 1+16660079\cdot12147507964=5372937q.
\]

The [first](grid_radial_box_transfer.pairs) and [second](grid_radial_box_model.pairs)
lists store t as a little-endian 32-bit unsigned integer followed by q
as a little-endian 64-bit unsigned integer. Every exclusion is rechecked
by positive modular powering and FLINT primality testing. The final
packed mask uses low bit first. Its SHA-256 is
**47785b9f812a3105a1f447a53d1c3f62466c9f5711bb2833afad6fb9df861ca3**.

### Replay

Run from this directory with Node, clang++, RTK and the installed
Python environment. The first script compiles the independent checker
in a temporary directory. The model script loads the first divisor list.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_radial_box.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_radial_box_transfer.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_radial_box_model.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --with matplotlib==3.11.2 --python 3.12 python -B -u grid_radial_box_view.py
~~~
