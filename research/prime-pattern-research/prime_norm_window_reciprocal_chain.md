# Two-field test of complete reciprocal squaring

## Protocol · December 20, 2026

Use the [full-row local reduction](prime_norm_window_reciprocal_metal.md)
and the two widths of the earlier experiment. Include recoding,
the padded 18M linear square, both residues and parity lift,
all carries and next shift. Use a \(9\times1024\times1024\)
transform of pairs in each field. Require no coefficient wrap,
a zero padded tail and exact agreement with the [GMP
oracle](prime_norm_window_reciprocal_verify.hpp). Exercise
nonzero shifts, both signs, factors one, three, six and
repeated feed-forward powers on smaller kernels first.

For each production run check a two-square reference chain
at each width independently with GMP. Use the same starting
row at both widths, factor one on both steps. The second
square must use the first result and the newly selected
shift. Measure eight paired two-step chains from the same
initial state, with alternating lead, including both queue
round trips and excluding start-row restoration and host
verification. Match every endpoint digit against the
corresponding GMP-checked reference. Keep all measurements.
Require savings for each half and the complete run, both
for wall and GPU time. Repeat any positive result with new
digits and multipliers, reversing the order. Price the
primary time against the two different panel schedules with
the measured stride premium. Preserve an independent replay
allowance, report unmeasured costs and retain failed tests.
Only run the physical experiment on AC with the local
memory and power monitor. No cloud resource allocation.

## Implemented checks

The [host](prime_norm_window_reciprocal_chain.mm) computes
the two transforms with the existing binary width and tail
kernels. At radix nine, \(5^{(p-1)/9}\bmod p\) has order
nine in each base field. For pair \(i\), use row \(i\bmod 9\)
and binary index \(i\bmod 2^{20}\). The map is bijective
by coprimality. The binary index uses the existing transpose.
The odd-times-odd offset advances both coordinates by one.
The zero-padded pair transform is cyclic on 18,874,368 real
positions. With 18,455,157 active coefficients there is no
wrap. The device flags any nonzero residue in the padding.

The [conversion kernels](prime_norm_window_reciprocal_chain.metal)
apply a selected local shift and map both packed digits to
the two fields. For a narrow residue \(a\) and wide residue
\(b\), compute
\[
 v=(b-a)(2^{31}+1)\bmod(2^{61}-1),\qquad
 w=a+(2^{31}-1)v .
\]
Subtract \(2^{61}-1\) from \(v\) if the parity of \(w\)
disagrees with the square. To split the signed result write
\(t=2^{31}(v\bmod 2)+a-v\). Store \(t\bmod 2^{32}\) and
\(\lfloor v/2\rfloor+\lfloor t/2^{32}\rfloor\). The
second part fits in signed 64 bits. Multiplying the latter
by \(2^{32}\) and adding the low part gives \(w\) exactly.
Feed this to the [shared reduction](prime_norm_window_reciprocal_device.hpp).
For the next square, check the selected histogram bound
against the field product before issuing the commands.

The [table and chain replay](prime_norm_window_reciprocal_nine.py)
checked 16 cyclic squares at radices nine and eleven, both
fields, and four binary lengths. At \(m=121,137\) it then
compared the two-field reconstruction with direct linear
convolution on 18,612 coefficients across 36 steps.
All six initial shifts, the three multipliers, both tap
counts and all subsequent automatic shifts used in the
chains matched direct modular arithmetic. This last replay
took 1.10 wall and 1.05 CPU seconds on one M4 thread, peak
RSS 39,321,600 bytes.

The independent GMP endpoint verifier matched 230 reduced
Python chains at lengths up to 257, and rejected 690 broken
inputs and outputs. Its harness used .90 wall and .76 CPU
seconds including compilation. The M4 runtime compiler built
the new packing, reconstruction, local reduction and both
field pipelines at production dimensions. The wide scalar
tail uses the entire 32 KiB threadgroup allowance. Runtime
compilation and pipeline creation took 1.33 wall and .75
CPU seconds, peak RSS 187,465,728 bytes. No device dispatch
was made in that check.

Full-chain Metal execution and timing are pending AC power.
The [earlier reduction times](prime_norm_window_reciprocal_metal.md)
cover only the last portion of this path.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_reciprocal_nine.py --chains
rtk proxy /usr/bin/time -l nice -n 19 /opt/homebrew/bin/python3.13 -B prime_norm_window_reciprocal_chain.py --check
rtk proxy /usr/bin/time -l nice -n 19 /opt/homebrew/bin/python3.13 -B prime_norm_window_reciprocal_chain.py --save prime_norm_window_reciprocal_chain.txt
rtk proxy /usr/bin/time -l nice -n 19 /opt/homebrew/bin/python3.13 -B prime_norm_window_reciprocal_chain.py --replicate --save prime_norm_window_reciprocal_chain_repeat.txt
~~~
