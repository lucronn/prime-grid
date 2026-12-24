# Does a cheaper signed screening graph retain its supply?

## Protocol before evaluating the selection · December 24, 2026

The [minimum cut](gfn_family_four_sign_closure.md) prices the
powered factors required by a set of signed candidates. Sharing
many factors might also change how often these candidates survive
a later screen. Test that possibility retrospectively on the
[published 36–38 bit windows](gfn_family_four_sign_window.md).
The endpoints and aggregate counts were already known when this
test was designed.

* Build the graph using only the 36-bit survivors. Keep the
  original charges of 813 per split basis and 459 per rational
  basis, including the shared-norm discount. Use the same
  [adverse demand and one percent buffer](gfn_family_four_sign_generators.md)
  of 1,561,312 projected jobs. At 36 bits the retention scenario
  is $288/683$. Seek the first sufficient cut on the same 1/64
  price grid for $\lceil(1561312+2)683/288\rceil$ signed survivors.
  The two extra units allow for flooring three weight totals.
* Rebuild the raw selected geometries from the primitive pairs
  and scale tags. Check both endpoint indices and both sign
  masks against the graph. Freeze this mask and print its
  digest before evaluating either later window. Continue on
  the same geometries without refitting. Rebuild the complete
  38-bit sign array and check its published digest.
* Report entry and survivor counts by first independent weight
  at 36, 37 and 38 bits. For each successive window and for
  36 through 38 together, compare survival to the whole entering
  population and to uniform picks matching the exact number
  of selected entrants at each weight. Also check projected
  supply at each cutoff using the same depth-ratio convention.
  Calculate thresholds with exact fractions.
* Require at least .99 times both control rates in **each** window
  for the retention guard. For an enrichment lead require at least
  1.01 times both rates in each window. The cumulative result is
  descriptive. This is a check on the selected inventory in two
  known windows. Candidates share factors, and survival through a
  shallow screen leaves prime yield and deeper retention open.
  Use one low-priority M4 thread with no later windows or GPU work.

## What survived the two windows

The cheaper inventory met the **.99 retention guard** in both
windows. Its relative lift against a control with the same weight
mix went from **+.00130351%** to **−.00689780%**. Both windows
missed the 1% enrichment threshold. The low-cost graph retained
94.9379% of its entrants across the two windows. The assumed
retention through 85.375 bits still requires testing.

At 36 bits the required stock was 3,702,700 signed candidates.
The adjacent prices 353/64 and 354/64 bracketed the first
sufficient selection, at 3,707,555. The best lower bound on
the cost was 6,173,127 word products per progression prime.
The selected graph cost 6,199,962 in that model. It used
62,357 directions, 14,729 scales and 22,348 scale tags.
It required 4,241 quadratic bases with 30,684 product nodes
and 965 rational bases with 14,237 product nodes. The two
sets of bases shared 588 primes.

Intersecting the selected primitive pairs with the selected
tags gave 2,602,606 raw geometries including earlier strikes.
Both indices and both sign bits agreed for every geometry.
The SHA-256 of the raw Boolean selection mask, in census order,
was `5d210e5c31981d5f0dae7fbc9fb115c06e678315d84e42ab9329725d87e67cb3`.
The full 38-bit sign array reproduced the published SHA-256
`6c04037d3ff2cb8a592e7fcb1014b669e76764b2b74a5353064463b200709170`.

| Depth | Selected k = 0 | Selected k = 1 | Selected k = 2 | Selected signs | Projected jobs | Above buffer |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 36 | 1,033,240 | 1,350,081 | 1,324,234 | 3,707,555 | 1,563,360 | 2,048 |
| 37 | 1,006,925 | 1,315,848 | 1,290,418 | 3,613,191 | 1,565,892 | 4,580 |
| 38 | 980,969 | 1,281,853 | 1,257,053 | 3,519,875 | 1,566,678 | 5,366 |

The projection at depth b floors the surviving count times
$8b/683$ separately for each weight. At 38 bits the three
contributions were 436,624, 570,546 and 559,508. The last
column subtracts the buffered demand of 1,561,312. All three
estimates concern the same fixed set of raw geometries.

| Window | Selected retention | Whole population | Matched by weight | Lift vs whole | Lift vs matched |
| --- | ---: | ---: | ---: | ---: | ---: |
| 36 to 37 | .9745481861 | .9745344961 | .9745354829 | +.00140477% | +.00130351% |
| 37 to 38 | .9741735214 | .9742405701 | .9742407226 | −.00688215% | −.00689780% |
| 36 to 38 | .9493790382 | .9494310430 | .9494321533 | −.00547747% | −.00559441% |

For each weight k, let $n_k$ be all entrants, $h_k$ their
survivors and $s_k$ the selected entrants. The matched rate
is $\sum_k s_k h_k/n_k$ divided by $\sum_k s_k$. The replay
recomputed these weights for the second window using the
selected signs still alive at 37 bits. The whole-population
counts at the three cutoffs were 5,026,918, 4,898,905 and
4,772,712. These comparisons describe overlapping populations
and share the original factor screens.

## Reproduction

Use the [one-thread environment](gfn_family_four_flags.md#reproduction)
with a C++17 compiler for the flow calculation. The
[window replay](gfn_family_four_sign_cutwindow.py) reconstructs
the geometry, cut, and both subsequent screens in memory.

~~~sh
probe gfn_family_four_sign_cutwindow.py
~~~

The M4 run took 29.61 CPU / 29.86 elapsed seconds with
522,928,128 bytes peak resident memory. The timing includes
the 36-bit inventory, flow build and selection, both subsequent
windows, and the comparisons.
