# Compiling the one-word predecessor

## Protocol before compilation · December 21, 2026

Test the [single projection](gfn_scale_projection.md)
on the two physical inputs from the
[signed carry probe](gfn_pair_envelope.md#signed-implementation).
Generate temporary kernels from the same source and
retain the independent GMP quotient and emitted-word
checks. Require all 4,096 signed coefficients per
input and multiplier in both dense and paired forms,
both guard edges, wrap, scale damage and poisoned
parity. Use the established scaled error bounds of
two or four draw spacings for the applicable input.
Include unsigned K and unsigned paired products with
signed interpretation of the bounded final sum.
Require a clean undefined-behavior sanitizer run.

Count the virtual sm_75 instructions for the same
Clang frontend and two barriers, with no virtual
calls or local storage. Require fewer instructions
and removal of one 64-bit shared load and store in
each of four comparisons. Do not transfer a virtual
instruction percentage to the whole campaign.
Only consider the connected cooperative path if all
checks pass.

## Generated carry and checks

The [generator](gfn_scale_projection_kernel.py) uses
the old [signed specialization](gfn_pair_kernel.py)
in a temporary directory. Keep the normalization,
input weights, two fractional rows, quotient matrix,
signed Montgomery output and two-halo block.
Replace the lift and slope constants together, with
one exception to the generic row encoder's range
check for the unpaired eleventh weight. Its ordinary
signed product is charged separately. Multiply
the signed high word of V by an unsigned K widened
to signed 64 bits. The low word multiply is unsigned.
The signed floor uses arithmetic right shifts. The
high-word product of the lift and \(B/2^{32}\)
fits signed 32 bits. Scaling it back up uses
multiplication to avoid a left shift of a negative
signed integer.

The [host oracle](gfn_dither_device_test.cpp) builds
independent coefficients with GMP. It reconstructs
the chosen quotient by comparing its residue with
the true floor, tests the [new error window](gfn_scale_projection.md#a-one-sided-rounding-bound)
and checks every quotient and emitted digit in all
eleven fields. Dense and paired paths agreed on all
16,384 signed positions. Both signs of the guard,
a final partial block, scale and wrap mutations,
unused parity and undefined-behavior checks passed.

## Virtual instructions

| Physical D | Multiplier | Old | New | Old / new 64-bit loads | Old / new 64-bit stores |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 3,256,033,660 | 1 | 770 | 725 | 2 / 1 | 2 / 1 |
| 3,256,033,660 | 3 | 770 | 725 | 2 / 1 | 2 / 1 |
| 3,536,515,844 | 1 | 770 | 725 | 2 / 1 | 2 / 1 |
| 3,536,515,844 | 3 | 770 | 725 | 2 / 1 | 2 / 1 |

All four isolated carry comparisons saved **5.844156%**
of Clang 22 sm_75 virtual instructions, a count ratio
of 1.062069×. Each kernel kept two block barriers
and eleven 32-bit shared stores and loads. The
[compiler harness](gfn_dither_columns_ptx.py) found
no virtual local accesses or calls. A first check
looked for a u64 opcode spelling. Clang emitted b64.
Inspecting the emitted instructions identified the
counting error. The corrected check asserts both
widths and all control counts.

Next check the [connected cooperative schedule](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds),
where the predecessor also crosses tile boundaries.
The separate 64-bit array could be removed there
while retaining the old endpoint mapping. Native
register pressure, occupancy, sustained timing and
the complete search price remain open. Retain
112,353.623 / 125,907.976 T4-years at .500088250031
modeled discovery and proof probability. Keeping
the scalar family and screen preserves its candidate
supply, proof and independent replay obligations.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_scale_projection_kernel.py
~~~

The first count check, opcode inspection and final
replay took 6.54 M4 CPU / 8.21 wall seconds, peak
RSS 155,648,000 bytes, including the host compilers.
No GPU, remote resource or target-size prime test.
