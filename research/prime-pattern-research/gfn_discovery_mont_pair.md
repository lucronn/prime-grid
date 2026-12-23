# Two outputs from one wide product

## Protocol before the integrated tests · December 22, 2026

The [four-output obstruction](gfn_discovery_quartets.md) fixed the
high product and shift arguments. Change the reduction on both
arms of a forward butterfly. Compare a paired Montgomery step M,
the [signed correction](gfn_discovery_signed_branch.md#corrected-forward-pair)
D and the ordinary rounded skip S against the timed K implementation.
Keep the wrapping split, terminal square, inverse and dispatch fixed.
Two preliminary independent checks suggest seven M steps at depths
1, 3, 6, 9, 11, 13 and 15 suffice. A second proposal replaces five
of these with D, retaining M at 3 and 6. Check both against all 64
physical fields. Use depth zero for the first of the 17 layers.

* Optimize the nominal count for uniform layer schedules under the
  stated independent absolute bounds. First minimize non-skipped
  layers, then M layers. Check all smaller budgets and all placements
  at the winning budget. Include the cost of wide operations, the
  root table, signs and scale restoration. Compare with the previously
  tested signed arithmetic as well as K. Restrict the physical build
  to the proposed two-M version if it passes.
* Check the scalar formula by exact integer arithmetic, including the
  signed endpoint, reversed groups, carry ties and missing bias. Check
  a competing unscaled one-offset proposal on reachable inputs.
  Require strict bounds at every physical node, the same terminal
  gain, and unchanged dimensions for the root bank. Rebuild both
  witness and carry tables at the new scale.
* Use undefined-behavior checks on the complete 484 and 538 host
  transforms with an independent coefficient oracle. Require damage
  detection and the full two-square 484 test with both multipliers,
  parity, wrap, corrupted transfers and restart. Check generated
  virtual instructions, flow and memory for both configurations.
  Device pricing requires native builds and independent paired
  elapsed trials before any campaign credit. Retain the existing
  **95,750.485438 modeled T4-years** at 50.008899% conditional
  delivery for this offline test.
* Use one low-priority host thread, existing test fixtures and
  the public field list. Keep reserved outcomes sealed.

## Exact paired split

Take \(R=2^{32}, L=R/2, K=R/4\). Let \(\ell\) be the signed
low 32 bits and \(H(z)=\lfloor z/R\rfloor\). The signed root
is w. After any local exchange x is plain and y weighted.
Here \(2^{19}\mid q-1\) implies \(q(q-2)\equiv-1\bmod R\).
Use the forward root's second slot for \(B=\ell((q-2)w)\).
Form
\[
 a=\ell((q-2)x),\quad p_+=\ell(By+a),\quad p_-=\ell(p_+-2a),
 \qquad W=yw+L,\quad r_\pm=H(qp_\pm+W).
\]
Each \(N_\pm=qp_\pm+yw\pm x\) is divisible by R.
Since \(|x|<L\), the remaining \(L\mp x\) is in \([0,R)\).
Both extractions are therefore exact, \(r_\pm=N_\pm/R\).
The shared addend and both signed accumulations fit because
\(qL+L\lfloor q/2\rfloor+L<2^{63}\).
The strict bound on x matters. At \(x=-L,y=0\) the plus
extraction is one too high.

In ordinary order output \((r_+,r_-)\), giving relative signs
\((+,-)\) and factor \(1/R\) against K modulo q. On an explicitly
reversed pair use \((r_-,r_+)\), with relative signs \((-,-)\)
against \((x-yw,-x-yw)\). The first two local levels have
already exchanged any necessary inputs. Each child has one
sign across its whole subproblem. The [common-sign argument](gfn_discovery_signed_branch.md#corrected-forward-pair)
applies at each later split, including D. Each terminal square
removes its own sign.

With m paired layers, emit \(\sigma'=\sigma R^m\bmod q\) for
every field. The gain identity is
\[
 (N/8)(\sigma')^2R^{-2m}\,\mathrm{denominator}
   \equiv R\,\mathrm{target}\pmod q.
\]
Regenerate the initial values, witness, both multiplier rows,
paired cross terms and compact restart scales. The host replay
uses the original inverse normalization and integer coefficients.
The [carry bound](gfn_discovery_parity_check.py) needs only the
absolute centered coefficient bound \(q/2\). Its emission mass
is at most \(4,128,442,915<R\), giving output magnitude below q.
The replay uses the new compact encoding throughout. Direct
interchange with earlier compact checkpoints would require
conversion.

## Which layers can skip correction?

Let U bound both inputs in absolute value, initially q, and
\(e=|Rw-qt|\), \(t=[Rw/q]\) nearest. At each node evaluate
the following bound and copy it to its two children.
\[
\begin{aligned}
 S(U)&=U+\lfloor(qL+Ue)/R\rfloor,\\
 D(U)&=q+\max(q-K,2(K-q))+\lceil Ue/R\rceil,\\
 M(U)&=\lfloor(qL+U(|w|+1))/R\rfloor.
\end{aligned}
\]
S is the rounded product plus the plain input. D uses the
[biased floor bound](gfn_skip_layers.md#signed-range-certificate).
The identity above bounds M. Use the [actual forward orientation](gfn_discovery_centered_pair.md#bound-from-the-physical-roots)
for w and e, reflecting the root index when bit 1 is set.
The last wrapping split accepts any signed input here since
\(3q<R\).

At the largest required q, let \(h=\lfloor q/2\rfloor\). Then
\(4h>L\). S adds at least h, D gives at least q and M gives
at least h in this recurrence. There is room for at most one
initial S, one S after each D and two after each M. With k
corrections including m paired ones, \(17\le1+2k+m\). Thus
\(k\ge6\), with \(m\ge4\) at six and \(m\ge2\) at seven.
These minima apply to uniform layer choices under the stated
interval certificate.

| Corrections | Paired | Gap patterns | Pass all 64 fields |
| ---: | ---: | ---: | ---: |
| 6 | 4 | 15 | 0 |
| 6 | 5 | 42 | 0 |
| 6 | 6 | 27 | 1 |
| 7 | 2 | 21 | 3 |

The first implementation assumed that all six-M patterns would
fail at the largest q. A passing pattern there invalidated that
assumption. The complete [enumeration](gfn_discovery_mont_pair.py)
found the following survivors. The last row is the original
seven-M comparison alone.

| Depths 0–16 | Peak bound | Last bound |
| --- | ---: | ---: |
| SMSSMSSMSMSSMSMSS | 2,127,812,748 | 2,087,169,449 |
| SMSSMSSDSDSDSDSDS | 2,127,812,748 | 2,123,811,428 |
| SMSSDSMSSDSDSDSDS | 2,144,414,834 | 2,123,824,096 |
| SDSMSSMSSDSDSDSDS | 2,141,178,502 | 2,123,822,394 |
| SMSMSSMSSMSMSMSMS | 2,137,968,194 | 1,366,257,849 |

An independent odd-power enumeration confirmed the six-M peak
at q = 1,083,703,297, depth 6, group 20 and the built hybrid's
depth-8 peak at q = 1,095,761,921. The particular six-M placement
1, 3, 6, 9, 11, 14 misses the signed cap at 86 nodes at depth 16
for the largest field. Its peak is 2,186,021,731. This is a
failure to certify the range.

## An unscaled offset fails

For \(q=1,092,616,193\), take the first child through the initial
S, K correction and S. The [literal inputs](gfn_discovery_mont_pair.py)
give \(x=1,966,157,501,\ y=1,966,154,672\) and negating the
leaves gives exactly \((-x,-y)\). At the next first-group root,
\(yt=mR+r\) with \(m=-396,580,913,\ r=4,294,488,880\).
The ordinary sum \(x+yw-q(m+1)=2,192,690,253>L\).
A quotient \(\lfloor(yt+F(x))/R\rfloor\) would have to be at
least \(m+2\), forcing \(F(x)\ge2R-r\). The opposite inputs
force \(F(-x)<r-R\). These values cannot both fit one word
plus a common fixed offset. This rules out that single-addend
sum strategy for the signed input contract.

## Host and compiler checks

Build M only at 3 and 6 and D at 1, 9, 11, 13 and 15. Store
68 new low products per field in existing forward-only slots.
The depth-3 physical mirror accounts for the other four root
uses. The root bank stays at 2,831,232 bytes per field.

* The integer oracle verified 69,120 extractions, with 1,536
  signed low endpoints. Removing L broke 30,720. The independent
  [C++ check](gfn_discovery_mont_pair.cpp) regenerated all 4,608
  physical settings from odd powers and checked 414,720 emitted
  pairs, including 23,040 reversals. Swapping the results was
  detected 276,480 times and negating the first result 373,248
  times. An initial compile looked up a static header beside the
  checker. The checker now includes the generated header via the
  temporary include directory.
* Both d = 484 and 538 passed the perturbed geometric convolution
  formula at all 46,137,344 positions combined. Using the gain
  for an omitted input rescaling disagreed everywhere. A changed
  terminal root changed 40,370,176 outputs. The 484 two-square
  host chain checked 46,137,344 internal words at 142 epochs,
  both multipliers and both wrap draws. It caught all five
  corrupted transfers. Each restart verified 25,165,824 ordinary
  words and rejected all three parity faults. All C++ checks used
  undefined-behavior instrumentation.

The nominal operation model assigns four to S, seven to K's
correction and six each to D and M with fused shifts and products.
The paths cost 92 for K, 84 for all signed corrections on K's
schedule, 82 for the built hybrid and 80 for the six-M schedule.
M adds two high or wide products per replacement. At a premium
of 0.5 per such product the hybrid loses its two-operation edge
over the signed version, before forming \(q-2\) or any setup.
At six M the extra eight high or wide products versus the
hybrid erase two operations at a premium of 0.25. That placement
also touches shared inverse root planes at depths 4 and 12.

Clang 22's sm_75 virtual code gave the following cooperative
warp instruction counts with the original dispatch. Peak sums
the busiest block in each epoch. Both multipliers agree.

| d | Layout | Forward path | Middle kernel sites | Cooperative total | Peak |
| ---: | --- | ---: | ---: | ---: | ---: |
| 484 | K | 733 | 1,901 | 102,659,527 | 2,839,965 |
| 484 | Signed | 799 | 1,985 | 105,633,223 | 2,876,349 |
| 484 | Two M | 800 | 1,985 | 105,743,815 | 2,880,445 |
| 538 | K | 733 | 1,901 | 102,790,599 | 2,844,061 |
| 538 | Signed | 799 | 1,985 | 105,764,295 | 2,880,445 |
| 538 | Two M | 800 | 1,985 | 105,874,887 | 2,884,541 |

The initial comparison assumed equal carry lengths. Regenerated
constants added one virtual instruction per carry warp at each
radix. The forward path also added one versus signed, totaling
110,592 extra visits. Relative to K the two-M cooperative sum
grew 3.0044% and 3.0006%. The middle kernel replaced six vector
loads with 24 scalar loads at equal nominal bytes. All seven
kernel control-flow signatures matched. The signed comparison
also grows in PTX despite its [earlier native savings](gfn_discovery_signed_branch.md#compiler-results).
Native fusion, register use and timing remain open. Credit zero
speedup. The next decisive check is whether native code fuses
both high extractions with the shared wide addend and improves
issue spacing over both controls.

## Reproduction

In the [offline environment](gfn_discovery_full_trits.md#reproduction)
run each command separately on one low-priority thread.

~~~sh
python -B gfn_discovery_mont_pair.py bounds
python -B gfn_discovery_mont_pair.py edges
python -B gfn_discovery_mont_pair.py physical
python -B gfn_discovery_mont_pair.py chain
python -B gfn_discovery_mont_pair.py ptx
~~~

The five passing runs used 1.15, 1.89, 7.40, 13.00 and 6.32
M4 CPU seconds respectively, 350,797,824 bytes maximum RSS.
The preliminary checks, failed assertions, compile correction
and repeat runs consumed about 14 additional CPU seconds.
The cost replay used 1.02 seconds. No GPU or Colab allocation.
