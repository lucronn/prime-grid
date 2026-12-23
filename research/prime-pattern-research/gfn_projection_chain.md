# Connected short-ring tests of both carry paths

## Protocol before the generated replay · December 21, 2026

The [exit test](gfn_scale_projection_exit.md) found
guarded coefficients that exceed the signed export
range. Return through the existing two-word carry on
each final square. Test the [private one-word plan](gfn_scale_projection_ring.py)
on intermediate squares against the original plan on
every square. The primary gate is identical decoded
mathematical residues after every actual modular
square, export and restart. Require a case of valid
distinct digits and reject range, linkage, scale or
verification failures. Test each physical input at
both multipliers in an offline single-thread build.
Preserve the eleven field primes and production
inverse scale \(2^{21}/8\) at shortened lengths.

* Generate the two production carry namespaces,
  export, verifier and refresh together. Run the
  compiled lane routines on host under undefined
  behavior checks. Use direct negacyclic convolution
  on the stored field words in place of the device
  transform and independently calculate each integer
  result modulo \(C^n+1\), \(C=(2^sD)^4\).
  Reconstruct centered signed digits, check all eleven
  fields and signed bounds, and compare the six-field
  export with an independent two-limb split. Check
  ternary differences when both arms use identical
  draws. Test corruption of the signed input, wide
  output and last witness at both sides of the wrap.
* At n=32 use monomials with
  \(d_0=\lfloor tC/256\rfloor\), other positions
  zero, for t=1 through 16. Choose draw one as
  \(-at^2\bmod65536\) and all others zero for
  first multiplier a=1 and 3. A prime-researcher's
  pilot predicts a forced difference at t=6 for
  shift four and t=2 for shift one, across all
  signed inverse representations. Use three first
  slice steps (a,3,1), then redraw and continue
  through a singleton and a four-step slice.
* Use n=256 to cross the 254-position carry and
  248-position export boundaries. Cover all half
  digits, the negative unit and a seeded random
  state, 33 mixed steps, then a fresh table and
  32 plain steps. Include a genuine restart from
  independently serialized intermediate words,
  and check continuation against the same exact
  integer recurrence. Use Random(20261221638)
  for all nonspecial draws and seed digits.
  Count differences and rerun the two forced
  monomials with alternate valid representatives
  of the modular inverse output.
* Keep the previous end-to-end cost and odds
  pending measured phase rates. This checks the
  scaled arithmetic on the production bases,
  separately from the full-size transform,
  scheduling and device behavior.

## Adversarial addition before compiling

An independent [witness search](gfn_projection_witness.md)
also proposes four two-coefficient or monomial
inputs with compact output above the verified limit
and one shift-one triple with a redraw floor of two.
Run all five through both compiled implementations
at n=32 and both representative choices, with
zero initial draws. At the first internal output
probe the old export and inspect its top-draw
refresh value in isolation. Require rejection of
each compact image by the old verifier, acceptance
of the reference image, wrap of the predicted
floor two, recovery through a normal final step
and exact continuation. Keep these deliberately
selected positives separate from frequency estimates.

## Follow-up before the second replay

The first compiled replay passed. It recorded 34
distinct-digit paired exits. Its broader difference
counter included slice entries. Count entries, steps
and exits separately and check the six
[independently predicted](gfn_projection_witness.py)
disjoint ordinary exits after two squares at both
choices of signed inverse representatives. On the
five range inputs and the four forced tie inputs,
take each second multiplier in turn and require
success of both legacy exports. Report any additional
unequal endpoints on this selected set. Keep those
two-step tests separate from the first panels.

## Connected results

The [compiled lane test](gfn_projection_chain.cpp) and
[integer replay](gfn_projection_chain.py) passed on both
radices. Counts of steps, exports and redraws sum the
two arms. Unequal steps count corresponding pairs once,
with unequal exits a subset.

| Shift and panel | Paired inputs | Steps | Compact steps | Exports | Redraws | Unequal steps | Unequal exits |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Four, main | 41 | 974 | 371 | 464 | 164 | 64 | 18 |
| One, main | 43 | 994 | 377 | 480 | 172 | 62 | 16 |
| Four, two steps | 16 | 64 | 16 | 64 | 32 | 21 | 5 |
| One, two steps | 20 | 80 | 20 | 80 | 40 | 33 | 13 |
| Total | 120 | 2,112 | 784 | 1,088 | 408 | 180 | 52 |

All integer residues agreed at every step. For each
reported export the verifier detected a changed signed
word, a changed wide word and a changed final carry
witness. Both positions incident to the damaged carry
failed verification. The serialized state fed the next
process independently on each arm. After the first
ordinary exit in the main panels, all 84 paired inputs
passed a redraw and continuation. No paired entry had
different digits in this sample. Only four unequal
steps occurred on the length-256 panels.

All 12 predicted two-step differences occurred over
the two signed representative choices. Six more pairs
had unequal exits on these inputs. The
[independent enclosure](gfn_projection_witness.md#independent-coverage)
allows these outcomes. Overlap of the two sets still
permits a particular execution to give unequal digits.
The legacy verifier rejected all ten selected
intermediate compact images and accepted their ordinary
counterparts. Both probes of the extreme digit mapped
the mathematical refresh carry two to −2. These probes
used a separate copy of the result. Every real exit
used the original carry and passed.

Use the [matched schedule](gfn_projection_slices.md)
and require a decoded comparison across arms. Require
exact agreement on restoring and replaying each arm's
own output. A cross-arm digit comparison would reject
52 valid exits here. The fixtures deliberately include
ties and out-of-range intermediate results, so the
fraction is specific to this test.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_projection_chain.py
~~~

The first M4 run used 6.57 CPU / 8.26 wall seconds.
The expanded replay above used 5.17 CPU / 5.87 wall
seconds. Combined 11.74 CPU / 14.13 wall seconds,
peak RSS 140,705,792 bytes including compilation.
No device, cloud allocation or target prime test.
This checks host arithmetic with direct convolution.
The native transform, grid synchronization, resource
limits and device timing require separate evidence.
Credit 0% time saving. Retain the [matched estimates](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds)
of 112,353.623 T4-years for the historical reference
and 113,261.547 for the cooperative path at modeled
discovery and proof probability .500088250031.
