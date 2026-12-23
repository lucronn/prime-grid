# Full transform for the two-way conversion

## Result · December 21, 2026

The [source generator](gfn_skip_divide8_native.py) passed a signed,
full-length geometric square on both timing radices. The replay
checked all 46,137,344 output residues and the three-quarter
modulus bound at each position. Applying a wrong scale to one
half and a wrong sign to the other produced 23,068,672 errors of
each kind, all detected. The test ran on the CPU with Clang
undefined-behavior checks. The separate device-only compile
produced virtual PTX. GPU timing and final machine code are open.

## Interface

Use `sources(point)` for `one` or `four`. This returns the
[wings source dictionary](gfn_skip_wings.py) with only
`gfn_pair_transform.cuh` changed. Integrate the
[two-way carry](gfn_skip_scale_split.md) before using the whole
square. The transform alone has the following contract.

* `host(True, row=True)` returns the C++ replay. Compile with
  `-DDITHER_COMBINED` to export `void pair_replay_square(uint32_t* data)`.
  Pass eleven contiguous arrays of \(n=2^{21}\) signed words,
  field-major in their unsigned bit representation. The function
  overwrites those arrays, building one root bank at a time.
* Write \(R=2^{32}\), \(S=\prod_{j<6}q_j\), \(T=\prod_{j\ge6}q_j\).
  With input digits represented at \(R^{-2}\), let c be their
  unscaled square modulo \(X^n+1\). The first six arrays deliver
  \(u_j=c/((C-X)(S/q_j))\) in their fields. The remaining five
  deliver \(t_j=Rc/(S(T/q_j))\). Every output satisfies
  \(4|x|\le3q_j\). Both timing radices have nonzero residues in
  the first six fields.

## Physical factors

The first and last column butterflies pair degrees separated by
\(n/2\). The first external address of a lane has the lane's
three low bits in the ordinary, held and pitched paths. Their
column origins are multiples of 16 and both row pitches are
multiples of eight. The exchange swaps lane bits 4 and 8 and
shifts by whole rows, preserving these low bits. The host uses
logical lane bit 8 for the corresponding half-warp flag h.
Index the two external tables by
\(8h+(\mathrm{lane}\bmod8)\), with low degree i and
\(s=(-1)^h w_0\) for the original fourth root \(w_0\).

For the first six fields apply \(C^i\) and \(sC^i\) to the input
pair at the first split. All eight register pairs share the same
two roots. A uniform field check precedes all eight products
on the plain arm. The last root pair is \(A C^{-i-1}(1,s)\)
with \(A=R^5/((n/8)(S/q_j))\). For the last five fields use the
original split and last pair \(B(1,s)\) where
\(B=R^6/((n/8)S(T/q_j))\). The two unnormalized transforms and
the original signed square finish contribute \((n/8)R^{-5}\)
with these input scales. The final multipliers cancel this
factor with the required extra R on the second group.

In the first group the [terminal quotient](gfn_skip_divide8.md)
uses the natural split and inverse roots and replaces only the
wrapped square root by \(v=w/C^8\). Store the quotients for

\[
 \frac{v(1+v)}{1-v^2},\qquad
 \frac{v(v-1)}{1-v^2}.
\]

These equal the two correction factors for \(w,-w\).
A forward product of all \(1-v^2\), one inverse and a reverse
scan construct the pairs in place. The denominator proof in the
terminal note covers every physical node. A zero product raises
an error. Decode the two signed root values using rounded high
products and use the wide fold in the prefix and sibling sums.
The ordinary negative half fold suffices for the second group.
Both paths rejoin before the eight floor butterflies.

The added first product fits the [forward envelope](gfn_skip_layers.md#signed-range-certificate).
A rounded product on inputs of magnitude at most q has magnitude
at most \(q/2+q\lfloor q/2\rfloor/R<q\). The division inputs and
joins satisfy the [signed bounds](gfn_skip_divide8.md#signed-bounds).
At the last join the input cap L is below \(R/2\). Every
rounded root output is bounded by
\(q/2+L\lfloor q/2\rfloor/R<3q/4\), including the changed scales.

## Full-size control and source cost

For each q the data were \(17^i\) with additions 3, 11 and 29
at positions 0, 17 and \(n-1\), reduced modulo q and encoded at
\(R^{-2}\) with seeded random signed representatives. The
independent coefficient formula sums the two geometric diagonals,
their signed wrap and all perturbation terms. For the first six
fields multiply the output back by \(S/q_j\) and \(C-X\),
including the negative predecessor at zero. For the other five
multiply back by \(S(T/q_j)\) and compare with \(R c\).
Both positive and negative outputs occurred in every field.
The damaged replay multiplied all eight low-degree sum scales
by four and negated the eight difference scales on each
half-warp. Each damaged residue equaled the predicted value.

The expanded outer tables reuse spare root slots. The compressed
correction table adds one MiB per field in the uniform bank
layout, including unused space on the last five fields.
The complete allocation is 42,677,888 bytes, up from 31,143,552.
A full square uses six MiB of extra logical correction reads.
The first split can read one more 8-byte root per lane on the
first six fields. Its scale and the final scaled pair now vary
by the low degree as well as the half-warp, changing the number
of distinct addresses read per warp.

| Ordinary kernel | Wings virtual instructions | Split virtual instructions |
| --- | ---: | ---: |
| Forward | 883 | 951 |
| Middle | 1,987 | 2,136 |
| Inverse | 932 | 937 |

Both points gave the same counts. The figures include both
arms of a field branch in the middle and forward kernels.
An initial per-pair check emitted eight forward branches and
970 instructions. Moving the check before the eight pairs
reduced this to one conditional branch. Sharing the final join
reduced the static middle body from 2,210 instructions. The
compiler check rejects virtual local memory and calls and
compares barrier, shuffle, shared load and store counts against
wings. Native register use, spills, scheduling and integrated
carry costs require separate measurements.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_skip_divide8_native.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_skip_divide8_native.py --compiler
~~~

The final single-thread M4 geometric replay used 12.48 CPU and
13.84 elapsed seconds with peak RSS 187,727,872 bytes. The
combined host syntax and Clang virtual PTX check took 4.04 CPU
and 4.78 elapsed seconds with peak RSS 162,906,112 bytes. An
earlier geometric build used 10.93 CPU and 12.67 elapsed seconds.
Additional source inspection and trial compiles are separate.
No GPU or VM was requested.

Transform-only source dictionary fingerprints, before carry
integration, using [the project manifest](gfn_skip_slope_native.py)

~~~text
one  6d9701cd8b5bb8cce57106c8666e05bd9a3312e3c22220a265ad87bf628dcfeb
four 21ae8b440d1e991dee87610790bc7d12fe48e44d27603877011b953e0424deb9
~~~
