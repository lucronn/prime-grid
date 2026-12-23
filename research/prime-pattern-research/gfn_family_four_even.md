# Sharing the fourth-power screen across even and odd inputs

## Protocol before the new screen and timings · December 23, 2026

The [18-term curve](prime_thirteen_arcs.md) avoids all prime
divisors through 41, which the current prize family already does.
A [quadratic substitution](gfn_family_arc.md) into the fourth
power also has limited stock. Instead exploit the fact that
two is a square at every possible prime divisor. Use the
[twisted fourth power](gfn_family_four_twist.md) with more
even inputs. Freeing the two-adic valuation changes the length
of the plain phase and can change the cost per job.

* Fix \(N=2^{21}, C=4z^4, z=xy\). Use the original intervals
  [805000,838956] and [732181,763064]. Keep all composites
  coprime to three except multiples of sixteen. Take the first
  2,675 on each side by largest prime factor and then by value,
  restoring ascending order. This matches the incumbent's table
  capacity. Geometry-only pilots at 2,679 and 2,700 showed about
  5.9–6.0 million distinct eligible products using 83 seeds.
  Compare with 214 seeds in the previous 2,500² design.
* Deduplicate z. Use the same height and rotated-field product
  guards. Exclude cases whose odd part is one or a perfect power
  to ensure primitive exponent vectors. Recompute the 32-bit
  list by two implementations, verify the sorted values and
  actual strikes, and use fresh 85-bit harmonic proposals with
  seeds 20261223921 and 20261223922. Use 2^20 proposals per
  sample, a Chernoff exponent of 27, and the previous uniform
  higher-coordinate model with the contribution of two fixed.
  Recalculate the two-row minor bound, per-cell variance and
  expected shortage with the actual range of two-adic shifts.
  Require both conditional mean floors above 1,670,000 and a
  shortage bound at most 500 jobs. Stop a favorable price
  comparison if these criteria fail. Treat the new list as an
  alternative campaign because some public shallow inputs overlap.
* Use the same product graph heuristic, six-product tags and
  batch inverse as the prior fourth-power screen. Check all
  positions, mask and pass digests, sampled complete keys and
  the entire synthetic shallow join with direct powers. On the
  high panels use the synthetic fivefold control on both arms.
  Use windows(0), windows(1), then replication windows(2) and
  windows(3), each with 16 disjoint starts and 8,192 t per
  start. Use both forward and reverse orders on each window
  after an untimed warmup. Include the full masking, gates,
  graph, lookup, confirmation, sorting and collection. Audit
  with undefined-behavior checks before timing. Reject a wrong
  key, missed hit or false output. Report CPU and wall ratios
  against the incumbent, including the worst panel and width.
* Price all sixteenths of a bit from 82 through 85. Charge
  the maximum feasible primary list by actual two-adic class
  and height, full checkpoints and excess exits, retry, terminal
  proof, setup and independent replay. Keep the original sampling
  debit and incident assumptions, score targets and yield
  stresses. Reprice with both the measured CPU ratio of the
  worst panel and the earlier linked mixed-step spacing premium.
  Rerank when the mixed rate changes. Test 1% less yield on this
  family alone. A positive modeled saving after these two price
  checks warrants further arithmetic and screen work. Credit
  device time only with matched sustained execution, independent
  replication and validation of the supply and yield assumptions.
* One low-priority M4 thread per run, no new VM, GPU, Colab
  or reserved labels. Keep the incumbent conditional estimate
  of 93,490.705158 T4-years at .500089126765061 as reference.

## Outcome

Both censuses found **5,051,947** eligible z after the 32-bit cut.
The new screen crossed the [previous break-even ratio](gfn_family_four_twist.md#measured-host-screen)
on the M4. Using the slowest CPU panel as a proxy for the late
screen and the [static issue spacing](gfn_fourth_link.md) as a
proxy for eligible mixed operations gives 93,320.621 T4-years at
matched modeled delivery. The 170.084 T4-year margin is only
**0.182%**. A 1% relative yield loss in this family alone reverses
it. Keep the 93,490.705158 estimate pending independent device and
yield validation.

## Arithmetic and inventory

Write \(z=2^a w\) with odd w. The [order and irreducibility
arguments](gfn_family_four_twist.md#why-the-divisor-progression-works)
apply. For a potential prime divisor \(q=1+2^{24}t\), two is a
square, so \((z/q)=(w/q)\). Still require
\((w/q)2^{(q-1)/4}=(-1)^t\) modulo q. Of the 96 primes from
the wider progression below \(2^{32}\), 24 qualify and the
other 72 give zero hits. Omitting the power of two loses
543,520 of 906,094 distinct (q,z) strikes on eligible products.

The left and right factors use respectively 77 and 82 seed
primes, 82 jointly, with maximum 431. The 7,155,625 pairs
give 5,901,248 distinct products. The field bound rejects 41,
and the primitive-odd-part requirement rejects 480 more.
A perfect-power check on z alone would miss 245 exclusions.
Of 5,900,727 eligible products, 848,780 have a divisor in the
screen. The [independent heap merge](gfn_family_four_even_check.py)
and [sorted products](gfn_family_four_even.py) match. The former
checked 1,098,302 raw pair strikes by direct powers as well as
256,800 probes. The sorted little-endian unsigned 64-bit list has
SHA-256 3fdc19bf4b7927b53421af9d65254d0ccd30dcb89cef7765118d4716ed17d129.
The endpoints 589,412,950,000 and 640,079,089,663 give 100,000,048
and 100,300,478 digits by interval logarithms. The odd subset
overlaps the earlier pilot, so the two lists are alternatives.

The [conditional stock model](gfn_family_four_twist.md#inventory-and-independence-checks)
uses the odd prime valuation vectors of w after fixing the
two-part and the signs. The strip ratio below two ensures that
w determines z. Distinct primitive vectors are nonproportional,
with the gcd of their two-row minors at most 256. For each
e dividing this gcd, the possible multipliers of a fixed e-free
kernel now lie in up to seven intervals, one per a. The length
of each root interval is at most the original length, since
scaling down by \(2^{a/e}\) can only shrink it. Bound the count
by the smaller of seven times the old interval bound and the
total count of multipliers coprime to six up to the maximum
e-th root. Multiply by \(\min(\varphi(e),16)\) and subtract one.
The resulting ordered excess per cell is at most 13.384194.
Adding 1/4 on the diagonal gives 13.634194.

| Seed | Probable primes | Compatible | Upper | Mean floor at 85 bits | Shortage bound |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 20261223921 | 38,374 | 19,208 | 20,245 | 1,808,472 | 124.356 |
| 20261223922 | 38,040 | 19,138 | 20,173 | 1,815,091 | 118.683 |

Each sample used \(2^{20}\) proposals with accepted mass
\(1/(53t)\) per t. The prior Chernoff and Jensen calculation
gives joint sampling error at most \(2e^{-27}\) and a debit
of 125 jobs at demand up to 1,670,000. The second sign control
missed 9,434 and gave 9,362 false compatibilities without the
twist. Independence of higher coordinates and final yield remain
assumptions.

## Host benchmark

The [driver](gfn_family_four_twist_host.py) generated the graph
dimensions and [the C++ screen](gfn_family_four_twist_host.cpp)
ran both arms on synthetic 5C. The 80,428-byte graph took 0.487
CPU seconds to build. It uses 1,638 products, 699 conversions
including 358 on the left, and 5,350 tags. Before tagging,
excluding the inverse ladder, the old 6,536 modular operations
become \(82\cdot21+228+1638+341+18=3947\).
The timings include the ladder, conversions and tags. The shallow
test at \(t=2^{20}\) gave 552 passes, 473 checks and 461 exact
hits. The high panels gave 19,535 and 18,970 passes with
respectively 275 and 359 confirmations, all negative. All key,
mask, digest and undefined-behavior checks passed.

| Panel | Incumbent CPU s | New CPU s | CPU ratio | Wall ratio |
| --- | ---: | ---: | ---: | ---: |
| 0 | .414227 | .450950 | 1.08865 | 1.08766 |
| 1 | .411031 | .451561 | 1.09861 | 1.09858 |
| 2 | .409395 | .440938 | 1.07705 | 1.07714 |
| 3 | .414326 | .460750 | 1.11205 | 1.11679 |
| Pooled | 1.648979 | 1.804199 | 1.09413 | 1.09510 |

Each window covers four times the incumbent's physical divisor
range. The worst CPU ratio by width was 1.14660 at 83 bits.
The earlier odd-only design cost 1.59346 times the incumbent
on panels 0–1 in a separate run.

## Proof and conditional prices

In the [order proof](gfn_order_remainders.md), use the same
odd prime powers in W and the two-part \(2^{sN}\) with
\(s=2+4a\). The plain suffix now takes \(sN-1\) steps. For
a from 0 to 6, the respective surviving counts are 1,151,601,
1,288,891, 1,083,582, 850,057, 426,853, 186,991 and 63,972.
For first, median and last in each group 336 connected squares
and 378 checkpoint pairs passed. Reduced full-order tests
rejected 3,711 composites, accepted 227 primes and left 31
primes inconclusive.

The [price replay](gfn_family_four_even_cost.py) forms 1,237
blocks of at most 4,096 consecutive sorted entries within s.
For \(h=\lfloor N\log_2 C\rfloor\) take b as the floor of
\((h_{\rm first}-374)/2^{20}\) and T as \(h_{\rm last}-38\)
rounded up to a multiple of 16,384, capped at the overall top.
The bounds span 332,192,594…333,190,935. The 352 sorted
little-endian unsigned 32-bit tuples (b,T,s,count) have SHA-256
0b66ae532a155511e062e8951ac0d3556ce5a68141f6a7c3fbf6d79b92a10044.
Each block gets at least \((b-2s)1,047,024\) eligible mixed
and \((2s-1)1,048,234\) eligible plain steps. At b = 316 the
exit caps are 4,390, 9,846, 15,302, 20,758, 26,214, 31,670
and 37,126. Charge 2 ms each above 13,959. Independent replay
uses 27,420,482 products costing 2,916,162.386 modeled seconds.
Other fees follow the [prior tariff](gfn_family_four_twist.md#proof-and-pricing).

Recompute the most expensive feasible list at each rate.
An independent calculation using decimal arithmetic and
summation by parts agreed at all depths. Keeping the original
ordering overstates the benefit by 30.844 T4-years at the
stressed optimum.

| Late screen and arithmetic proxies | Best bits | T4-years |
| --- | ---: | ---: |
| Equal screen and ordinary arithmetic | 84.625 | 91,587.094 |
| Worst CPU panel, ordinary arithmetic | 84.4375 | 91,749.975 |
| Worst CPU panel, mixed spacing premium | 84.5 | 93,320.621 |
| Worst wall panel, mixed spacing premium | 84.5 | 93,327.372 |
| Worst CPU width, mixed spacing premium | 84.4375 | 93,368.324 |
| Worst CPU panel, premium also on plain | 84.5 | 93,450.351 |

The [retry audit](gfn_family_four_even_margin.md) corrected the
last row from 93,441.817. Stressed raw plain steps exceed the
old mixed rate and set the retry reserve in this case.

With the worst CPU panel ratio 1.1120471 and mixed multiplier
498989671330/489359784594, the best plan uses 388,736,063,997
windows, 1,548,551 jobs and 3,084,942 retry grants. Previous and
selected delivery scores are .500088999953543 and .500089224378295.
Accelerated, remaining, fixed and late charges are respectively
83,133.3920, 4,637.9734, 3,967.4919 and 1,581.7635 T4-years.
That is 33,762 fewer primary jobs and a modeled 1.001823× speedup.
Mixed work breaks even at 5.383762 ms against the proxy 5.372794.
At the proxy mixed rate the late ratio can reach 1.239706 after
reselection. With 1% less yield on this family alone the total is
94,244.775 T4-years. This sensitivity exceeds the entire margin.

## Reproduction

Use the [offline environment](gfn_discovery_prefix42.md#reproduction)
with Python 3.12, gmpy2 2.3.2, python-flint 0.9.0, NumPy 2.5.5
and clang++. Run separately with assertions enabled.

~~~sh
python -B gfn_family_four_even.py
python -B gfn_family_four_even_check.py
python -B gfn_family_four_twist_host.py --even
python -B gfn_family_four_even_cost.py
~~~

The four one-thread low-priority M4 runs took 3.42, 10.18, 12.76
and 8.14 CPU seconds, or 3.65, 10.28, 13.33 and 8.34 wall seconds.
Peak resident sizes were respectively 270,663,680, 95,944,704,
162,054,144 and 269,385,728 bytes. The independent price audit
added 5.93 CPU and 6.10 wall seconds, peak 268,992,512 bytes.
Pilots, regression checks and repeats were additional.
