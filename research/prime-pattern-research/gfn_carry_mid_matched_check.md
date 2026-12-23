# Independent timing check of separated adjacent exchanges

## Protocol · December 21, 2026

Recompute the [matched retiming](gfn_carry_mid_matched.md) on
both compiled shifts and both multiplier orders. Require the
same regional gains, no crossing register hazard or wait,
no changed dependency barrier and one credited distance
assignment per selected pair. Check both original and
swapped minima before giving any credit.

The [checker](gfn_carry_mid_matched_check.py) reuses the binary
reader and branch visit weights. It independently parses the
arithmetic registers, including the upper half of a high
multiply's register-pair addend. It rejects exchanges of two
multiplies, conflicting writes or reads, and any pair whose
second site has an incoming wait. Regions containing an
interior branch, call or synchronization target are skipped.

For each order simulate the next readable time of every
register. At a write replace its time by the current issue
plus four. Compare each issue against its input times and
the preceding instruction's required spacing. For a fixed
distance vector reject an issue that arrives early. For a
free schedule use the earliest legal time. Use the
[endpoint reduction](gfn_carry_mid_exchange.md#what-crosses-an-arithmetic-boundary)
on free schedules to cap the gain over every entry and
exit register margin.

The three changed gaps have only **64** assignments to
consider for each minimum. Any gap exceeding four can be
shortened to four. Every edge spanning that gap still
has spacing at least four and every other edge is unchanged.
Search the triples in order of total width. Subtract the
swapped minimum from the original minimum, cap at the
endpoint guarantee, and retain the earliest maximizing
positive exchange per region. Then enumerate the full
one-to-fifteen gap range at the credited total width.
Verify a feasible assignment, changing only bits 41–44
of each affected high word in memory. Each nonempty
wait must still see precisely the same preceding sites.

## Single exchange

| Count or weighted gain | Lane-negative | Centered |
| --- | ---: | ---: |
| Live regions checked | 55 | 58 |
| Skipped for interior entry | 1 | 0 |
| Legal exchanges | 652 | 474 |
| Earlier finish in isolation | 53 | 40 |
| Better than physical retiming alone | 31 | 34 |
| Positive guaranteed gain | 31 | 34 |
| Selected pipeline / middle | 13 / 10 | 14 / 7 |
| Carry gain | 0 | 196,608 |
| Forward gain | 362,208 | 498,080 |
| Inverse gain | 312,928 | 312,928 |
| Middle gain | 856,064 | 675,840 |
| **Total distance gain** | **1,531,200** | **1,683,456** |

Both shifts and multipliers agreed on every chosen position,
the old and proposed triples and the gains. The matched
centered excess is **13,666,304**. Even allowing the centered
arm the isolated 14,085,920-unit improvement leaves an excess
of **1,263,840** against this lane-negative policy.
The hazard controls rejected a short register-pair delay,
a short multiply spacing, a crossed wait and all three
register conflict types. A wait before both sites passed.
These are explicit-register issue costs. No device timing
credit or binary changes.

## Multiple exchanges

Enumerate all nonempty subsets of the certified exchanges
in each region, requiring consecutive starts at least five
positions apart. Select the greatest sum of individual
credits. On ties take the smallest subset bit mask, assigning
the lowest bit to the earliest position. This omits the last
possible start whenever an equal score can be achieved
without it. The search found 38 and 82 admissible subsets
across the two sets of regions. The respective winners had
16 pipeline and 14 middle exchanges, and 17 pipeline and
13 middle exchanges.

Check the joint endpoint guarantee for every selected
permutation. Simulate three complete encodings per chosen
region. The first reduces the original distances by the
combined credit after swapping. The second retimes the
same windows optimally in their original order. The third
swaps the sites and shortens this retimed control by the
same credit. All passed. The table reports the credit and
the slack already available in the second encoding.

| Role | Lane-negative credit | Lane-negative slack | Centered credit | Centered slack |
| --- | ---: | ---: | ---: | ---: |
| Carry | 0 | 0 | 196,608 | 65,536 |
| Forward | 452,320 | 271,040 | 498,080 | 225,984 |
| Inverse | 491,744 | 134,112 | 536,448 | 134,112 |
| Middle | 1,081,344 | 360,448 | 1,126,400 | 225,280 |
| Total | **2,025,408** | 765,600 | **2,357,536** | 650,912 |

Charging just the exchange credits leaves the centered
arm **13,486,432** units higher. Its isolated optimum
still costs **1,758,048** more than the revised control.

## Reproduction

Use the [two existing binary trees](gfn_carry_mid.md#reproduction).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_carry_mid_matched_check.py "$one_root" "$four_root"
~~~

The final check cost .25 M4 CPU seconds and .28 elapsed,
peak RSS 32,784,384 bytes. Including the operand-format
pilot and single-exchange run, .49 CPU and .56 elapsed
seconds. No compilation, device or cloud work.
