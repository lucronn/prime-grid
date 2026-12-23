# Compiled cost of the five-field exchange

## Protocol · December 23, 2026

The [arithmetic audit](gfn_discovery_five_exchange.md) predicted
0.95% and 1.64% savings on two public control bases. Test whether
this survives compilation. Put the S preweight into the first split
so the output matrix uses uniform constants. Also bound the saving
from putting that weight into the output with free lane selection.
Use the same offline Clang sm_75 frontend. Compare the 15-bit square
with the exchange at a = 1 and 3, d = 484 and 538. Price a warp
visit once, then charge each wide multiply one additional visit.
Compare paired and straight-line dot products in both arms. Include
the rescaled 15-bit first conversion. Cover all eleven transform
fields, startup and the regular six-word transfer. Keep the wide
fallback and check its counterexample. Distinguish virtual work,
table traffic, storage and verification charges from elapsed time.

Require an improvement under both prices on both bases and
multipliers against the best matched controls before advancing this
implementation. Check connected full-size uniform outputs, the sign
at the predecessor seam, checkpoint scales and both terminal draws.
If the lead disappears, isolate the cost that would have to change.
Run one low-priority host job at a time, offline, using public
fixtures and unscreened geometry. No new labels or device spending.

## Matched compilation result

**The exchange fails the two-price test.** The best control also
benefits from short dot products. With explicit high products,
at the unit price and multiplier three, the carry saves 20.007324
weighted visits per coordinate. Moving the preweight into the
transform costs 45.312500. Even putting the weight on the output
with free lane selection costs 27.812500.

The [comparison](gfn_discovery_five_exchange_work.py) compiles
both arms for virtual sm_75 with Clang. The table uses explicit
high products, the better carry in each family at each price and
the uniform output. Both control bases give the same entries.
Positive numbers are fewer weighted visits per coordinate. Let
w price a wide multiply and charge the indicated additional amount
for each low 64-bit multiply-add. The last column replaces
specialized transform code with a runtime choice of field.

| w | Extra | Net at a = 3 | Percent | Peak | Reordered peak | Runtime net |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 0 | −25.305176 | −0.86108% | −33.076782 | −36.475220 | −48.305176 |
| 2 | 0 | −11.174316 | −0.34034% | −18.088989 | −21.721802 | −37.674316 |
| 1 | 1 | +5.697266 | +0.19081% | +5.754395 | +3.957520 | −57.115234 |
| 2 | 1 | +13.825195 | +0.41588% | +10.777588 | +10.015869 | −52.487305 |

For a = 1 the net improves by one visit and the peak differences
by 1.25. With zero surcharge the leading control uses precomputed
corrections. It has 36 low 64-bit multiply-adds in its loop.
Adding the surcharge changes the winning control. Comparing only
against the grouped control would show gains of 10.697266 and
18.825195 at zero surcharge for a = 3. The alternate LLVM high
product convention still gives the two primary losses. Backend
lowering can change the relative cost. A native T4 timing would
also depend on the dispatch, cache behavior and actual registers.

The model counts 65,536 regular warp visits, 512 startup warps,
the predecessor sign and all three phases of the eleven transforms.
The peak proxy takes the maximum assigned work on 40 blocks at
each of 142 epochs and assumes perfect middle-phase balance.
The reordered variant pairs the heaviest transform job with the
lightest carry job in each epoch, granting arbitrary permutations
within that epoch. This bounds what such permutations can do to
the model. Neither proxy measures elapsed time. The [transform
probe](gfn_discovery_five_exchange_wings.py) charges extra logical
root reads of 15 MiB per square for specialized uniform code and
21 MiB for runtime uniform code. Both store 264 MiB.

## Arithmetic checks

The [generated transfer](gfn_discovery_five_exchange_carry.cuh)
fed two consecutive full-size squares on each of three inputs.
The [native replay](gfn_discovery_five_exchange_native.py) with
undefined-behavior checks passed all 12,582,912 coefficient and
138,412,032 output-word comparisons. Both dense fixtures exposed
a wrong seam and 1,835,008 wrong lane scales per square. For
d = 638 forcing the narrow exit gave a wrong result once on the
first square. Use the narrow exit only with a proved bound below
\(2^{31}\). The earlier centered d = 538 regression passed too.

The [checkpoint replay](gfn_discovery_five_exchange_checkpoint.py)
tested 49,152 threshold cases and six additional digits on each
base. All 295 corruptions and a stale preweight were rejected
per base. Cold and fresh publication, the 3S witness at both
draws and the four offline boundary compilations passed.

Using the [existing scaled-chain checks](gfn_skip_scale_checkpoint.md)
at 1,582,313 primaries and 3,152,037 retry grants prices the
separate verification reserve at 1.332303164675 T4-years.
One extra millisecond at each mixed export would cost 10.977890
T4-years, or 21.939730 with refresh. These are sensitivities.
Retain the [timed implementation](gfn_family_column_middle.md)
and the prior conditional campaign estimate. A more informative
next experiment would remove a transform phase, including the
cost of preparing the weighted inputs.

### Reproduction

Use the offline environment and prerequisites from the
[arithmetic study](gfn_discovery_five_exchange.md), with assertions
enabled and one low-priority CPU thread.

~~~sh
nice -n 19 python -B gfn_discovery_five_exchange_native.py --uniform --case 484
nice -n 19 python -B gfn_discovery_five_exchange_native.py --uniform --case 538
nice -n 19 python -B gfn_discovery_five_exchange_native.py --uniform --case 638
nice -n 19 python -B gfn_discovery_five_exchange_native.py --centered --case 538
nice -n 19 python -B gfn_discovery_five_exchange_checkpoint.py --device-check
nice -n 19 python -B gfn_discovery_five_exchange_checkpoint.py --device-check --case 638
nice -n 19 python -B gfn_discovery_five_exchange_work.py
~~~

The three uniform runs took 15.81, 20.82 and 12.42 M4 CPU seconds.
The centered replay took 11.23, the two checkpoint runs 3.31 and
2.05, and the compiler comparison 21.24 CPU seconds. Peak resident
memory was 321,765,376 bytes. Pilots were additional. No device
time or new candidate outcomes.
