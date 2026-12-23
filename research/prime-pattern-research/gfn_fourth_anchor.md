# Two independent four-term scans in the prime-search square

## Protocol before the linked builds · December 23, 2026

The [previous linked comparison](gfn_fourth_link.md) found 91
additional instruction visits on the five corrected fields
relative to the six ordinary ones. The correction takes a
prefix in each signed octet. Splitting the whole transform
by field caused spills. Try instead to share the dot products,
then apply one backward four-term scan and one forward four-term
scan in parallel to each of the two individual children. Restore
the unhalved correction roots. Test both wide and narrow joins
on the ordinary fields. Compare against the previous public build
and the measured B control, using the same launch and root layout.
Do this before drawing any inference from elapsed device times.

* Check independent signed bounds, endpoint vectors, physical
  correction identities, both signs and damage to the anchor.
  A small pilot checked both public terminal implementations.
  Run dense transforms at both endpoint radices for the two
  candidates, under UBSan. Check that only the intended roots
  and terminal change.
* Build the linked public radix and both variants on the same
  pinned compiler. Reject any spills or occupancy-budget failure.
  Check two disassemblers, ELF contents, unchanged resident and
  exterior bodies, dispatch table, branch polarity and resources.
  Price all four scalar-count corners and public matched intervals
  as in the previous run. Keep only variants improving **both**
  total visits and encoded spacing relative to the current fourth
  build. Review wait sites and memory as additional costs.
* No timing credit from static results. Use one low-priority CPU
  thread, one disposable single-core 1 GiB guest for the offline
  compiler and public test cases only. No GPU allocation.

## Result

The wide version removes 30 instructions from the path for
each corrected warp but adds 25 to each ordinary warp. There
are 20,480 of the first and 24,576 of the second per launch.
Both products equal 614,400. **The saving cancels exactly.**
Narrow has the fewest dependency-wait sites but adds visits
and spacing. Keep the public implementation.

The [two scans](gfn_fourth_anchor.py) replace the signed input
\(u_i\) with \(P_4-P_i\) modulo the field prime, for exclusive
prefixes \(P_i\). The two half totals return \(P_8\). Each dot
starts from zero. This restores the full correction ratios in
place of the half ratios used to recover individual child
sums from their sum and difference.

The [integer check](gfn_fourth_anchor_bound.py) bounds the
corrected scan input by 1,711,677,875 in absolute value, the
anchor input by 1,928,193,028 and the final join by 1,730,150,394.
It checked 3,840 scan vectors, 960 rotated and 1,536 ordinary
pairs. In 757 ordinary pairs the representatives differed and
the residues agreed. Six controls showed overflow without
folding. All five fields rejected each of the damaged anchor
and halved-ratio controls. The dense host oracle under UBSan
checked 23,068,672 signed coefficients for each of two endpoint
radices and each join, 92,274,688 coefficient comparisons.

## Linked images

The [audit](gfn_fourth_anchor_link.py) rebuilt the public
control alongside the variants, checked the changed header,
compared two disassemblies against the linked images and found
the same dispatch and six identical instruction digests outside
the middle. All three middles use 80 registers and pass the
resource checks with zero stack, local memory and spills.
Load counts and requested bytes per warp are 49 and 16,512
for S, 48 and 16,256 for T. Each triplet below gives visits,
encoded spacing and dependency-wait sites.

| Kernel | S per warp | T per warp |
| --- | ---: | ---: |
| Public | 1,385 / 3,001 / 48 | 1,294 / 2,764 / 47 |
| Wide | 1,355 / 2,995 / 53 | 1,319 / 2,850 / 52 |
| Narrow | 1,377 / 3,027 / 47 | 1,329 / 2,899 / 46 |

The four scalar-count corners and four public intervals give
identical totals within each row under the [one-poll convention](gfn_fourth_link.md#the-whole-interval).

| 1,584 steps | Warp visits | Encoded spacing | Wait sites |
| --- | ---: | ---: | ---: |
| Public | 230,686,116,240 | 498,989,671,330 | 12,951,768,394 |
| Wide | 230,686,116,240 | 502,142,870,434 | 13,308,611,914 |
| Narrow | 231,789,087,120 | 505,088,451,490 | 12,880,399,690 |

Relative to public, wide adds 0.631917% spacing and 2.755172%
wait sites. Narrow adds 0.478126% visits and 1.222226% spacing,
reducing wait sites 0.551034%. Both miss the dual criterion.
Even combining the two cheaper paths at zero branch cost would
save only 973,209,600 visits per interval (0.422%) and
194,641,920 units of spacing (0.039%). This is a sensitivity
calculation. Device execution time remains unmeasured.

## Replay

Use the [pinned environment and transfer steps](gfn_fourth_link.md#reproduction)
with an empty staging directory. Run the build line in the guest
and return the completed directory for audit.

~~~sh
python -B gfn_fourth_anchor_bound.py
python -B gfn_fourth_anchor_link.py dense
python -B gfn_fourth_anchor_link.py stage inputs
nice -n 19 python3 -B gfn_fourth_link.py build inputs --toolkit /var/tmp/gfn-cuda
python -B gfn_fourth_anchor_link.py audit inputs
~~~

| One thread | CPU seconds | Wall seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| M4 bounds | 0.83 | 0.86 | 76,955,648 |
| M4 dense | 16.37 | 17.47 | 175,489,024 |
| M4 staging | 1.06 | 1.19 | 82,657,280 |
| Debian 13 compiler and disassembly | 12.44 | 12.75 | 344,174,592 |
| M4 audit | 1.29 | 1.50 | 96,993,280 |

Setup, pilot and transfers extra. The 1 GiB compiler guest
was stopped and removed. No GPU, Colab or reserved outcomes.
