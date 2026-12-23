# Deferring the factor of two on odd coefficients

## Protocol · December 21, 2026

Take the [unconditional exchange](gfn_skip_wings.md) as the
control at both timing bases. Every odd coefficient in a
terminal octet has four unordered off-diagonal products. Compute
the sum once, keep both signed outputs without the second
correction and restore the omitted factor in the final pair
of inverse roots. Every later transform stride is even.

The anticipated saving is four half folds and one less doubled
operand per sibling pair of octets. Charge the odd-lane index,
root traffic and compiler scheduling on the full square.
Require the following checks before any timing proposal.

* Independently bound the terminal join, all four signed root
  modes, high quotient dot, packed slope and 14-bit draw error.
  Preserve the original carry and parity update.
* Exercise both external column pitches and the middle
  permutations. Verify a full signed geometric square on all
  eleven fields and two connected steps including ×3 at both
  bases. Deliberately omit odd restoration on a negative control.
* Compare the generated GPU machine code including all three
  column paths and the middle on the same two bases. Examine
  the dependent waits, spills, occupancy and load changes. Stop
  if the complete direct arithmetic no longer improves at either
  base. Match elapsed rates and full discovery prices before
  assigning a GPU-year saving.

## Layout sensitivity before selecting a worker

The first native builds lowered direct issues .2434–.2437%
but increased the fixed peak stall sum at ×3 on all 352
supports. Moving the earlier root planes by 32 bytes also
changed the forward kernel. Try two more placements, both
preserving the original exchange root positions. Put either
four packed records or 18 sparse records immediately before
the exchange roots. Sparse placement makes the final table
index the low and fifth lane bits masked by 17. Each warp
uses two 32-byte sectors for the four final roots in either
case. Check both timing bases. To choose the next hardware
candidate, prefer lower direct issue and stall sums across both
multipliers, then compare the peak and alternate paths. Keep
the tested unconditional exchange worker when selection is
ambiguous. The candidates still need a paired elapsed test.

## Forward address control

The two packed placements gave identical counts, while the
sparse placement improved direct peak stall sums on both
multipliers. The new low-bit mask guarding a forward-only
lookup is redundant because the forward start is already
one or two. Try returning a zero unused root at compile time
on the final inverse and restoring the original forward index.
Apply the same change to packed and sparse placements. Check
both builds at each point before choosing between them.

## Result · December 21, 2026

The [local proof](gfn_skip_middle_cut.md) works on signed
inputs with four half folds and two distinct doubles removed
per middle thread. Restoring the factor on alternate final
outputs consumes part of this saving. Across all ten native
builds the middle drops from 1,452 to 1,438 instructions.
The best direct total falls by .3245–.3249% compared with
the unconditional exchange. The alternate paths and fixed
peak estimates disagree on the preferred layout. Use the
unconditional exchange for the next device run.

### Signed arithmetic and compensation

The [implementation](gfn_skip_odd.py) keeps the even-mode
constants and computes a second pair for the odd half scale.
The [independent local checks](gfn_skip_middle_cut.py)
matched 80,256 ordered coefficients, 40,128 joins and 4,224
coefficients of direct length-32 squares. Suppressing the late
factor changed every one of those 132 squares. Simply dropping
the fold on full-scale rows admits eight overflow witnesses.

The odd partial sum, raw and join maxima are
1,383,247,522,218,197,601, 873,875,531 and 1,747,751,062.
At the final roots, the sums of signed caps divided by the
field moduli are 6.69714984 and 6.56181001 for the even sum
and difference, 7.13291108 and 6.48708226 for the odd pair.
Taking the maximum of all four caps **independently** in each
field gives a signed dot bound of 9,014,578,943,467,957,116
below 2^63. The bias is below .000711513. The 14-bit draw
argument error is below .000026524, within 2/65536.

Both physical pitches preserve lane parity. On the initial odd
layout and the spaced layout, geometric convolution matched
23,068,672 outputs each. Replacing both odd compensation roots
with the even pair changed all 11,534,336 odd outputs and
zero even ones in each run. In the tight variant, both timing
inputs passed the signed guard and connected ×3 and ×1 squares.
All nine wrap controls were detected. Peak sampled error was
.000009770505. These host checks sampled implementations of
the two indexing schemes. The five binaries per input were
checked statically.

### Placement and native compilation

Use four packed entries or 18 sparsely indexed entries before
the existing exchange roots. The first odd version puts them
after the exchange roots instead. Tight and spaced avoid a
forward mask by eliminating an unused inverse load at compile
time. Both helper register assignments passed the checked
shuffle paths. Registers per middle thread rise from 78 to
80 at the same modeled residency, and columns use 64. All
ten builds have zero stack, local and spill bytes. Barriers
match their controls.

| Layout | Direct visits ×1 | Direct visits ×3 | Reduction ×1 / ×3 | Direct peak stall wins ×3 | Both-helper peak issue wins ×3 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Unconditional exchange | 166,396,064 | 166,592,672 | Reference | — | — |
| Odd and packed | 165,990,560 | 166,187,168 | .243698% / .243410% | 0/352 | 312/352 |
| Sparse | 166,035,264 | 166,231,872 | .216832% / .216576% | 352/352 | 0/352 |
| Tight | 165,855,392 | 166,052,000 | .324931% / .324547% | 0/352 | 352/352 |
| Spaced | 165,900,096 | 166,096,704 | .298065% / .297713% | 134/352 | 134/352 |

The [native replay](gfn_skip_odd_native.py) requires the same
counts on both bases. All four direct issue reductions apply
to internal steps with column dispatch. Every direct variant
improves the equal-placement issue peaks. Sparse cuts total
encoded stalls by 1.744768% / 1.084090% and improves both
direct peaks at all placements. Its worst both-helper issue
peak rises .105461%. Tight cuts total encoded stalls by
1.127826% / .092956%, while increasing every ×3 direct
peak stall sum. Placement counts have no probability weights.
No device timing credit.

### Reproduction and resources

Use the [single-thread prefix and original native builds](gfn_skip_wings.md#reproduction-and-resources).
Run the following host checks.

~~~text
gfn_skip_middle_cut.py
gfn_skip_odd.py bounds
gfn_skip_odd.py geometric
gfn_skip_odd.py geometric --arm spaced
gfn_skip_odd.py guard --arm tight
gfn_skip_odd.py connected --arm tight
~~~

Run gfn_skip_odd.py stage --arm ARM --dir /tmp/odd-native
once for each of odd, packed, sparse, tight and spaced.
Use gfn_direct_sass.build on those ten directories with
the same guest compiler and toolkit as the control. Return
the compiled directories and run gfn_skip_odd_native.py
/tmp/all /tmp/odd-native with /tmp/all from the control
build. The checker pins all ten cubins and verifies all
generated sources.

| Selected M4 check | CPU s | Wall s | Peak bytes |
| --- | ---: | ---: | ---: |
| Independent local replay | 1.50 | 1.90 | 73,302,016 |
| Signed caps | .97 | 1.00 | 74,006,528 |
| Odd geometric | 6.46 | 7.16 | 187,596,800 |
| Spaced geometric | 7.03 | 7.62 | 188,071,936 |
| Tight guard | 4.46 | 5.42 | 159,727,616 |
| Tight connected | 19.44 | 20.66 | 358,334,464 |
| Native comparison | 2.61 | 2.81 | 97,927,168 |

Three single-core guest compilation batches took 4.68, 9.56
and 10.52 CPU seconds, 4.70, 9.61 and 10.57 wall seconds,
peak 256,032 KiB. Guest removed. Pilots, staging and
verification reruns are additional.
