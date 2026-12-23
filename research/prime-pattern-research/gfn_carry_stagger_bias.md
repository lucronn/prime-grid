# Rounding the negative terminal octet with a signed shift

The [bias change](gfn_carry_stagger_bias.py) passed the exact signed
checks for both shifts. **Retire these two compiled variants.** Both
lower the intended high multiply count while raising warp visits,
encoded distances and wait sites. Device elapsed credit stays at zero.

## Where the bias fits

Let R = 2³², K = R/4, B = K/2. The centered fold F subtracts
q times floor((x+B)/K) from x. The ordinary fold G subtracts
q times floor(x/K). If x+B fits a signed word, then

    G(x+B) = F(x)+B.

Both formulas round the half tie toward positive infinity. A signed
shift of the biased word by 30 gives the correct quotient on this
domain. The low multiply still needs compensation for the added B.

The [staggered schedule](gfn_carry_stagger.md) permits signed inputs
above 3B. Apply the change only **after** the Montgomery finish of
the negative octet. To bound its raw words, intersect each of the five
intervals [dK−B,dK+B−1] with the signed domain. Let X be the largest
absolute endpoint after subtracting dq. A wrapped factor is at most
Z = floor((qR/2 + X floor(q/2))/R). A row has eight ordered products
including at most seven wrapped factors. Every partial has magnitude
at most max(8X², X²+7XZ). Add qR/2 and divide by R for the raw cap.
The exact interval calculation over the eleven fields gives

| Quantity | Absolute cap |
| --- | ---: |
| Raw output | 1,245,826,610 |
| Raw plus B | 1,782,697,522 |
| Unbiased prefix plus next raw | 1,842,466,356 |

Use unsigned low-word arithmetic in the prefix addition, as the
intermediate *before* removing B can exceed signed width.

* The first negative raw word uses G after adding B in the finish.
  The six fields with terminal division subtract B from this result
  to recover the first prefix, then use F(previous+biasedRaw−B).
  Induction gives the exact original prefixes and ratio products.
* The other five fields use G on the remaining seven biased words.
  Their negative outputs have the common offset B. The final sum
  uses −B and the difference uses +B, restoring both inputs exactly.

## Counterexample to moving the bias into every signed butterfly

In field 1,085,276,161 use forward stripe base two, start two.
Set registers 0, 4, 8 and 12 to 527,612,781, 398, 512 and 0.
The actual first two roots contribute 540,883,729 and 542,116,226
to register zero, giving 1,610,612,736 exactly. At the next correction
the rounded quotient is +2. Narrowing x+B before the shift yields −2.
The correct fold is −559,939,586 and the damaged result is −513,802,238.
The difference is 4q−R. The [host check](gfn_carry_stagger_bias.cpp)
reconstructs the example with the generated stripe calls.

## Signed replay and native result

The host oracle expands all 64 ordered products per octet, uses exact
signed division of the Montgomery numerator, evaluates the original
unbiased prefixes and compares both signed outputs at every join.
It shares the encoded root tables with the generated code. A rotating
edge set including signed extrema and both sides of the outer ties
alternates with seeded full-word inputs. Separate raw vectors cover
the inner ties and extremes. On each shift, all 23,068,672 terminal
words agreed across 1,441,792 physical starts under Clang UBSan.

The [binary reader](gfn_carry_mid_cost.py) reconciles each compiled
listing with the cubin and both multipliers. Adding the bias changes
only the measured middle profile. Each row gives the change per
internal step against the corresponding schedule without bias.
Both shifts agree.

| Metric | Centered | Staggered |
| --- | ---: | ---: |
| IMAD.HI | −212,992 | −212,992 |
| IMAD | −24,576 | −24,576 |
| Signed right SHF | +188,416 | +188,416 |
| IADD3 | +294,912 | +204,800 |
| IMAD.WIDE | +270,336 | +180,224 |
| Total instruction visits | +741,376 | +561,152 |
| Encoded distance | +970,752 | +45,056 |
| Nonempty waits | +360,448 | +540,672 |

The high product reduction includes 188,416 shift replacements
and removal of one duplicate first prefix on 24,576 warps.
Every additional wide multiply uses immediate scale 8 or 16.
The centered comparison adds two scale-8 sites and four scale-16
sites per warp. The staggered comparison adds two of each.
These static counts assume immediate successful polls.

## Reproduction

Run the first line with the [offline single-thread Python
prefix](gfn_wave_bisect_price.md#reproduction). The second line
uses the returned root with pilot and replica subdirectories.

~~~text
gfn_carry_stagger_bias.py
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_carry_stagger_bias.py --native ROOT
~~~

The final local arithmetic run took 2.95 M4 CPU seconds and 3.44
elapsed, with 133,431,296 bytes peak RSS. Binary analysis took .29
CPU and .32 elapsed, with 33,325,056 bytes peak. Including local
probes and intermediate replays, the checks took 10.30 CPU and
12.30 elapsed. The [staggered comparison](gfn_carry_stagger.md)
accounts for the native builds separately.
