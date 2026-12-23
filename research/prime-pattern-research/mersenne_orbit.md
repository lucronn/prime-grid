# A single workgroup for two reflected frequencies

## Device test protocol

Compare the M61 portion of middle-in, square and middle-out
with a single Metal kernel at width 2,048, middle 5 and
height 512. This has the same number of complex values
as the previous 10M trial. Reuse the pinned PRPLL kernels as
the control. Time the unmodified native boundary layout
and a second layout with 32 consecutive height entries
per line. Charge no outside packing cost to this exploratory
second option. Building its carry interface would cost extra.

Compare every output limb against the control on a sparse
boundary input and one seeded dense input. After measurement
repeat on an unseen dense input. Reject either implementation
on any discrepancy. For each round warm each method once
before timing six consecutive evaluations on the dense input,
with one queue completion. Use all six permutations of the
three methods, including every reading. Require a saving in
both halves and in the total to continue work on that layout.
The target is reduced time for this stage. A full square still
needs both channels, width transforms and the carry.

## Full-chain decision rule

At exponent 389,151,821, compare the original 1,024-column
table plan to 2,048 columns with the five-row M31 transform.
For 2,048 columns measure the native three-stage M61 route
and two integrated layouts packing four or 32 successive
heights. Both include the cost of the two width exchanges.
Start every timed run at the same unequal product as in
the [paired follow-up](mersenne_table_metal.md). Check all
14-square results against the independent GMP reference.
Take the original plan three times before and three times
after the new plan to limit memory use. Run the three
2,048-column alternatives once in every permutation. Include
all readings. Require lower mean time on the 12 interior
squares and the full chain, including both halves against
the corresponding original samples. Confirm any positive
result in a separately ordered run on a new input before
extrapolating.

## Why the five rows can share a workgroup

With 2,048 columns the odd radix five is the entire middle.
For each width frequency x, the five layers at a fixed height
interact in the middle transform. The M61 tail couples x
with −x modulo 2,048 within each transformed row. Group zero
processes the two self-paired frequencies 0 and 1,024.
The [kernel](mersenne_orbit.cl) uses 1,024 workgroups.
Each group holds 2 × 5 × 512 complex values, 80 KiB of
payload before temporaries. Five groups of 64 lanes each
hold the two eight-entry vectors for one height transform
pair. Each of the two middle transposes stages five sets of
64 height indices first and three more in a second epoch,
so the largest transpose needs 5 × 5 × 64 × 16 = 25,600
bytes of shared memory. Reuse that memory for the five
native height shuffles. All barriers are uniform.

At 1,024 columns the binary radix two is also in the
middle and a generic pair needs 160 KiB of M61 values.
The wider shape halves the resident data per pair at the
cost of a bigger width transform. With one read and write
of each 80 MiB array, the fused M61 stage moves 160 MiB
of main data in place of 480 MiB. This accounting excludes
tables, cache effects, synchronization and spills.

For physical row r and binary height y, assign the two
successive heights of a width group to the same slot
`j = (r + 3*(y & ~1)) % 5`. This equals the physical
width group number modulo five since 3 × 512 ≡ 1 modulo
five. The inverse of 512 modulo five is three. An odd
height reads slot j+2 and writes j+3 modulo five. For
tile length D use address
`(512*j + y - y%D)*2048 + D*x + y%D`.
An independent enumeration checked all 5,242,880 entries
at D=32 and all 4,096 repeated width addresses at the wrap.
The [carry kernel](mersenne_orbit_carry.cl) interleaves the
two height lanes in 32 KiB exchanges before and after the
width transform. Entry and exit switch layouts inside
the paired-frequency kernel, without a separate global
copy. The M31 channel retains its three native stages,
with the existing five-row quadratic decomposition.

## Measurements

The [isolated comparison](mersenne_orbit_stage.txt) used
the M61-only plan with an arbitrary configuration exponent
150,000,001. Its inputs are direct field elements. Each
layout matched 5,242,880 complex results bit for bit on
each of the three inputs. The compact layout won all six
timing rounds. Excluding the first round as a sensitivity
reduces the compact advantage to 15.832%.

| Stage layout | Mean ms | Saving | First half | Second half |
|---|---:|---:|---:|---:|
| Three native stages | 10.909423 | baseline | — | — |
| Single, native boundaries | 10.516346 | 3.603% | 6.946% | −0.060% |
| Single, prepacked heights | 8.824070 | 19.115% | 22.597% | 15.300% |

The [integrated comparison](mersenne_orbit_chain.txt)
used the full target exponent 389,151,821. All three
upload checks, width controls, unequal products, two
additional packed warmups and 24 full 14-square chains
matched the expected results. The two 2,048-column
packed alternatives each lost every interior comparison
against the same width with three separate stages.

| Columns and M61 layout | Interior ms per square | Change vs 1,024 | Full chain change |
|---|---:|---:|---:|
| 1,024 original table | 25.761804 | baseline | baseline |
| 2,048 native | 28.463684 | +10.488% | +10.192% |
| 2,048 packed four | 30.822983 | +19.646% | +18.796% |
| 2,048 packed 32 | 31.989289 | +24.173% | +22.725% |

Even the unfused 2,048-column control cost 2.702 ms more
per square than the 1,024-column baseline. The isolated
stage saved 2.085 ms on the earlier run. The paired
layout and wider arithmetic together erased that saving.
These timings do not resolve individual stall costs.
Retire both integrated layouts on this device. A different
layout needs a new end-to-end comparison.

The final stage build took 4.86 seconds elapsed and 4.52
CPU seconds. The stage run took 7.55 seconds elapsed, .80
CPU seconds and 389,464,064 bytes peak RSS. The full
chain build took 21.17 seconds elapsed and 19.44 CPU
seconds. Its run took 36.45 seconds elapsed, 5.94 CPU
seconds and 1,019,707,392 bytes peak RSS. Both used the
Apple M4 on AC with the memory-pressure monitor.

Reproduce the statistics with
`python3 -B mersenne_orbit.py --log mersenne_orbit_stage.txt`
and
`python3 -B mersenne_orbit_chain.py --log mersenne_orbit_chain.txt`.
The raw file SHA-256 values in that order are
`1cad82573c6d173daf69bb2cacc0fedc598618bdc5ee4132b6144fb2f91f511f`
and
`93e2ba669ede3ef7b0c4b7c9d4829226dff0ce3d14be234c7f4147d6c16e4deb`.
Use `--time` in place of the log option for a fresh local
measurement with the pinned PRPLL source and GMP.
