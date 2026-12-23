# Native cost of weighting at depth nine

## Result · December 21, 2026

Moving the degree weights into the [middle kernel](gfn_skip_late_weight.md)
saved 81,920 warp instruction visits across one ordinary transform
relative to the [first-split implementation](gfn_skip_divide8_sass.md),
or 0.065913%. The middle alone gained **856,064 extra visits**
or 1.279775%. This cost recurs in every square. The saving in the
ordinary forward column occurs once at the start of a whole
interval. The regular cooperative columns and carry need their
own compiled comparison.

The [replay](gfn_skip_late_sass.py) checked both timing radices.
It compared the generated headers and source units, reconciled
both disassemblies and located the instruction bytes in each
cubin. All three ordinary kernels had matching path metrics
at both radices. The front variant uses the first-split weights
in its ordinary transform. Its distinct weighting in the
cooperative carry lies outside these totals.

| Ordinary transform | Wings | First split | Depth nine |
| --- | ---: | ---: | ---: |
| Forward visits per warp S / T | 614 / 614 | 648 / 619 | 614 / 614 |
| Middle visits per warp S / T | 1,452 / 1,452 | 1,501 / 1,465 | 1,520 / 1,484 |
| Inverse visits per warp | 635 | 639 | 639 |
| Whole middle | 65,421,312 | 66,891,776 | 67,747,840 |
| All three kernels | 121,696,256 | 124,284,928 | 124,203,008 |
| Encoded issue distance sum | 248,303,616 | 255,283,200 | 254,050,304 |
| Sites with wait masks | 6,623,232 | 5,705,728 | 5,701,632 |
| Global load visits | 5,767,168 | 5,816,320 | 5,881,856 |
| Logical read bytes | 1,787,822,080 | 1,794,637,824 | 1,811,415,040 |

## Executed paths

Call `trace(code, phase, first)` on the late kernel. Here
`phase` is `forward`, `middle` or `inverse`, and
`first` selects the six S fields when true or the five T
fields when false. The returned list includes EXIT. Each
field has 4,096 warp traversals per ordinary kernel.

Use 16-byte instruction indices from each function's start.
The middle loads q at PC 31 and compares it to 0x41080000
at 860. PC 888 branches to 916 on S. T continues to 915
and jumps to the common join at 979. The correction load
at 918 executes only for S. EXIT is at 1546. Both ordinary
columns are straight through EXIT. All back edges appear
in unreachable padding.

Relative to first-split weighting the new middle adds 19
instructions, eight encoded distance units and one global
load per warp, with two fewer wait sites. The whole middle
distance sum is 136,679,424 versus 136,318,976, and wait
sites fall to 2,818,048 from 2,908,160. The extra middle
read volume is 16.5 MiB. PC 52 loads a 16-byte pair in
place of the old 8-byte root. At 348 the compiler also
loads a 4-byte scalar at offset 0x8000c immediately before
a 16-byte load at 0x80000 from the same base register.
In the forward column the extra S arm load disappears
but the restored [wings duplicate scalar](gfn_skip_divide8_sass.md#root-loads-and-residency)
returns, for a net decrease of 0.5 MiB. The instruction
streams therefore read 16 MiB more logical bytes per
ordinary transform. The paired table accesses eight distinct
16-byte records in each warp, or four 32-byte sectors at
the aligned table start. Cache reuse, dynamic waiting and
elapsed time need hardware measurements.

The late middle uses 80 registers per thread at 256 threads
and 17,408 shared bytes per block. The ordinary columns use
64 at 512 threads and 32,768 shared bytes. Both match the
preceding scaled variant with 24 and 32 theoretical resident
warps respectively. The late builds have zero local, stack
and spill bytes. The packed control comparison includes
separate cooperative entries with spills. Only its three
spill-free ordinary kernels supply the Wings column here.

## Reproduction

Use the compiled subdirectories control, front and late,
each with the suffix _one or _four, from the
[relocation generator](gfn_skip_front.py).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_skip_late_sass.py /tmp/gfn-front.h3g7pqfm/built
~~~

The final one-thread M4 replay took 1.28 CPU and 1.46 elapsed
seconds with peak RSS 88,375,296 bytes. An earlier replay
took 1.15 CPU and 1.20 elapsed seconds. The first control
check stopped at its cooperative spill log after 0.93 CPU
seconds. Exploratory inspection is additional. No VM or GPU
was requested.
