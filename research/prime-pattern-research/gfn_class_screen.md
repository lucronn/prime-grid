# Checking the GFN class-selection budget against a deeper census

## Protocol · December 21, 2026

The [dyadic study](gfn_dyadic_panel.md) used survival 32/b
after 32 bits. At 44 bits an independent calculation gives
a progression product of .73637 instead of .72727. A change
this small can move the apparent 15-test crossing. The
independent verifier also needs more than three million
seconds in this family. Challenge both assumptions.

* Run a low-priority one-thread census of the **full**
  6,413,294 32-bit survivors through 40 bits. Use all
  4,858 additional progression primes. Match the previous
  4,096-member first-hit sample byte for byte. Compare a
  complete pair join on selected moduli with Python and
  verify each emitted hit by a fresh modular power. Check
  counts, first-hit digests and survival ratios at 36, 38
  and 40. Stop at 40 to limit compute. No power test on
  a full candidate. Compare with the exact progression
  product and the crude 32/b proxy.
* Regroup by \(D\bmod2^{18}\) on the actual 40-bit list.
  Compare its class-selection probability with the
  independent thinning model. Use constant total expected
  primes, independent labels on survivors and a true
  smallest-positive-class hint. Forecast beyond 40 with
  two laws, 40/b and the progression product through 44
  conditional on the census followed by 44/b. Also check
  the unconditioned 32/b law and the product through 44
  followed by 44/b on the original list. Treat every
  extrapolation as provisional. Compute neighboring
  crossings for 13 and 15 tests at gross .5 and after
  two .0020021 execution debits and one inconclusive
  allowance of 1e−10 against .500087571661. Show a
  −1% rate sensitivity. Quote the fraction of a perfect
  hint's hit probability that must be preserved at the
  first passing depth and a deeper control.
* Price one independently verified winner, plus checks,
  retries and protected boundaries, with the generic
  replay tariff. Contrast a second independently written
  implementation at the same protected price. Keep the
  original dispute and audit reserves as a separate case.
  Test the next higher k for each policy. The unknown
  predictor cost must fit the residue of each budget.
  No credit against the funded search model from any
  result that assumes knowledge of which classes contain
  primes.

## Actual supply

The [complete join](gfn_class_screen.cpp) builds \(x^L\)
and \(-(256y)^{-L}\) at each progression prime q, with
\(L=2^{23}\). Invert all right powers using one batch
with exponent \(2k-1\) on the root, \(q=1+2^{24}k\).
Verify every matching pair using division-based direct
squaring of the original base. The [driver](gfn_class_screen.py)
compares five complete joins with Python using one ordinary
modular inversion, intersects every hit with the original
sorted unique survivors, and keeps the smallest k per D.
The first attempted check compared discovery order and
stopped because Python reverses matching columns. Sorting
the comparison array reconciles these orders without
discarding any multiplicities. The 4,096 earlier first
strikes including zeros matched byte for byte.

A separate implementation generated the primes with FLINT,
used radix \(2^{40}\) and a split factor 16 on each axis,
inverted before powering, reversed the q traversal and
overwrote k. Both implementations found **2,276,930**
matching pairs and **1,216,269** distinct new exclusions.
The complete counts and all four hashes agreed.

| Depth | Distinct remaining | Observed fraction | Local product | 32/b |
| ---: | ---: | ---: | ---: | ---: |
| 32 | 6,413,294 | 1 | 1 | 1 |
| 36 | 5,766,325 | .89912064 | .89918936 | .88888889 |
| 38 | 5,473,238 | .85342072 | .85342257 | .84210526 |
| 40 | **5,197,025** | **.81035190** | .81023669 | .80000000 |

The local product is \(\prod_{2^{32}<q<2^b}(1-L/(q-1))\)
on the progression. The full-census fractions require no
sampling interval. The agreement is evidence about aggregate
survival through 40 bits. It cannot test independence at
larger depths or prime frequency among survivors.

SHA-256 in order, smallest k (zero if absent) on all 32-bit
survivors, ascending live D at 36, 38 and 40 bits, then the
40-bit size histogram by D modulo \(2^{18}\). First four
are little-endian uint32, last is uint64 including size zero.

~~~text
0efb9b494919aca2719ac536100a330e65d9409949586fd2c2c2edac28a03261
f1f52ea261a650379ffc89be6dd8de4f9b29507c4c7fd5c0995ba44087afea6a
f143beb73d8049dd11ec8b57a78768e5df269d0d047b7d229e1d6df77c2cbd30
9def477f9cda95730357512b7dc213ce93e96e7cca3e7ef4c15ae1d163c40820
05a486cacf2353b7e52474f641d71987093573b9b5e7dbc15ad55f2e94ac400f
~~~

## How far would a correct hint take us?

The 40-bit list occupies 262,142 classes, largest size 505.
Use \(P=1.781072417990198\cdot32/332192807\) per 32-bit
survivor. On the measured 40-bit inventory use
\(P'=P\cdot6413294/5197025\) per input. This fixes the
expected count, changing the probability of at least one
prime slightly under independent Bernoulli labels. The
[one-class formula](gfn_dyadic_panel.md#screening-only-the-indicated-class)
is evaluated here by first differences. The second
implementation integrated the binomial size directly.

| Tests | 32/b to 40 | Product to 40 | Actual sizes at 40 |
| ---: | ---: | ---: | ---: |
| 13 | .44785520 | .44479179 | .44530683 |
| 15 | .48318639 | .48023066 | .48074058 |
| 17 | .51299330 | .51011720 | .51057566 |

Only the class sizes are measured. All success probabilities
assume that a predictor reveals the identifier of the
smallest prime-bearing class. Equal marginal probabilities
and uniform hidden locations are additional assumptions.

Use the 71,547 progression primes between 32 and 44 bits to
obtain \(T_{43}=.753671174517,\ T_{44}=.736373455666\).
The conditional product \(T_{44}/T_{40}=.908837461037\)
uses the theoretical product in the denominator. For b above
44 multiply by 44/b. For comparison use b₀/b starting at
\(b_0=32\) or 40. These extensions interpolate a prior, with
no guarantee of the actual 45- to 56-bit population.
The charged planning threshold for the gross probability is
\(.500087571661+2(.0020021)+10^{-10}=.504091771761\).
This is separate from the pure .5 gross target.

First integer depth reaching gross half / charged target
in each case. Both adjacent scores are checked by the driver.

| Start and law | 13 nominal | 13 at 99% | 15 nominal | 15 at 99% |
| --- | ---: | ---: | ---: | ---: |
| 32, simple | 50 / 51 | 51 / 52 | 44 / 44 | 44 / 45 |
| 32, product | 51 / 52 | 52 / 53 | 44 / 45 | 45 / 46 |
| 40, simple | 51 / 52 | 52 / 53 | 44 / 45 | 45 / 45 |
| 40, product | 51 / 52 | 52 / 53 | 44 / 45 | 45 / 45 |

On the measured list with the conditional product, the
crossings have the following margins. The required fraction
is the charged threshold divided by the perfect hint's
probability. It measures retained success probability. It
cannot be interpreted as accuracy on arbitrary classes.

| Jobs and rate | Last failing | First passing | Required fraction | At 56 | Required at 56 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 13 nominal | .50221173 | .50658364 | .99508 | .52293317 | .96397 |
| 13 at 99% | .50328595 | .50752418 | .99324 | .51957004 | .97021 |
| 15 nominal | .50273112 | .50782229 | .99265 | .55441616 | .90923 |
| 15 at 99% | .49944535 | .50451539 | .99916 | .55093520 | .91497 |

At 15 jobs and 44 bits the original proxy overstated
the new nominal gross estimate by .002346, enough to
change the charged decision. The 45-bit 99% result depends
on how the screening model is conditioned. A selector
computed from the same fixed class labels alone has no
way to identify an occupied class under the independent
prior.

## Charging an independent verification

Full [recovery and dispute reserves](gfn_prefix_recovery.md)
alone cost 133.859707 T4-years before the screen and primary
work. The following one-year sensitivities stop on a
dispute, quarantine or exhausted retries. They fund one
winner and remove the long campaign's extensive reserves.
The base-three primary includes the [deterministic order
conditions](gfn_doubled_order.md). A PRP pass alone would
not suffice. Independent verification must reconstruct the
inputs and proof. Costs below are projections based on
[earlier device measurements](gfn_transition_budget.md).

At \(a=v_2(D)\), move \(a2^{23}\) mixed steps to plain.
Use 266,083,974 mixed and 67,108,863 plain before transfer.
The maximum a in the whole initial inventory is 28. Charge
5.390360982187437 and 5.554901164078655 ms per step,
44,745.770305 s of setup, checks, and three terminal copies,
plus 318 boundaries of 15.823010369 s each. This gives a
maximum 1,895,496.626648 s per primary, 1,851,457.891257 s
at the optimistic minimum length with no transfer. Charge
11,723.830834 s per retry including the boundary premium.
Keep 7,200 s for generation and ordering and an extra
3,600 s for the selected class screen. The latter is a
price assumption. At b=44 even a scan of 615 candidates
and every new progression prime needs at most 44,001,405
powers. A short M4 timing of one synthetic base extrapolates
to about 47 s over 615. The assumed hour above 44 bits
needs a separate check. The large remaining margins below
are shared by any extra screen work, predictor costs and
contingencies.

Use the [retry cap](gfn_clipped_pool.py) with zero dispute
slots, counting both primaries and any replay under the same
protected policy. On \(A=318n+J\) attempts, bound overloads
and eight consecutive incidents by
\(A[\max(.00622298^3/6,.000169825^2/2)+(1-e^{-.00622298})^8]\).
At 13 jobs the Bernstein retry failure and overload bounds
are .00035558 and .00016797. At 16 including a protected
replay they are .00038865 and .00020661. They fit the two
.0005 suballowances in the conditional execution model.
The generic replay is charged 5,753,913.594923 s, including
10% premium and terminal copies. Its reliability and all
trusted-state assumptions remain to be demonstrated.

| Independent path | Initial jobs | Retries | Total years | Spare seconds | Next count, optimistic years |
| --- | ---: | ---: | ---: | ---: | ---: |
| One generic replay | 13 | 48 | .981346 | 588,686 | 1.022988 |
| Separate protected implementation | 15 | 56 | .982181 | 562,319 | 1.019637 |
| Two generic powers | 10 | 40 | .980510 | 615,053 | 1.025967 |

The joint plan at 101,059.75 nominal T4-years still carries
the full proof and dispute budget. No predictive credit
is warranted. Next test a fixed-window implementation of
the independent base-three verification, including input
materialization, checking, table width and the full cost of
the remaining generic replays.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_class_screen.py
~~~

The two low-priority M4 runs, including the order check
that stopped, used 9.42 CPU / 10.08 wall seconds, peak RSS
329,973,760 bytes. The successful compiled join took 2.64 s
wall time. The independent complete census and forecast
used 2.71 CPU / 2.92 wall seconds, peak RSS 329,400,320
bytes. Separate shortlist and pricing checks through the
product sensitivity used 3.10 CPU seconds. No accelerator,
target prime label, proof attempt or cloud expense.
