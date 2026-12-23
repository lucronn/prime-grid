# Preserving the signed export and refresh range

## Protocol before testing exits · December 21, 2026

The new [single projection](gfn_scale_projection.md)
allows two or four draw spacings of error. The
[old export](gfn_pair_boundary.py) instead checks
\(C+\lfloor C/2^{19}\rfloor+64002\), and refresh
represents the outgoing quotient in two signed bits.
Test whether the wider tolerance actually exceeds
this interface on guarded coefficient vectors.
Use both physical radices and both multipliers.
Construct a legal predecessor by concentrating each
octet CRT weight against its slope error, selecting
the most negative allowed contribution in 256
uniform trials per field with Random(20261221637).
If the combined normalized sum is outside the guard
scale back or use a zero coefficient. Put the earlier
coefficient at zero, and tune the current coefficient
to an exact slope sum just above an integer with
draw zero. Test both the compact and previous
quotients on the same vector. Check every congruence
and the old export threshold. Distinguish guarded
coefficients from actual square trajectories.

Keep the compact carry inside a slice. Prove that
using the original two-word octet carry on its
already required ordinary final step restores both
boundary bounds. Test the real generated dispatch
paths and every ternary carry vector on rings of
length 1, 2 and 4, including both wrap signs and same-draw
ambiguity. Compare differences in all eleven fields
to the local carry witness and exact integer
evaluation. Require detection of sign, linkage,
field and word-range mutations. Demonstrate that
equivalence alone can admit a digit too wide for
continuation. No hardware timing.

## A guarded counterexample

Write \(D_0=C+\lfloor C/2^{19}\rfloor+64002\)
for the old signed limit. Let x be the previous
unmultiplied coefficient. Each legal lazy octet
field word gives a weight \(t_j\). With
\(s_j=\operatorname{round}(B/q_j)\) as in the
[one-word projection](gfn_scale_projection.md#choosing-the-common-denominator),
choose the most negative sampled value of
\(t_j(s_jq_j-B)\) in each field. Center
\(x=\sum t_jM_j\bmod Q\). If needed set the
largest weight in magnitude to zero and repeat
until \(|x|<.495Q\). Zero is a legal word.

With \(\widehat s\) the resulting compact estimate
of \(ax/C^2\), take the current unmultiplied
coefficient nearest to
\(C(1-2^{-20}-\widehat s)/a\). Use zero draws and
put the preceding coefficient before x at zero.
The old and compact paths agree on the quotient
at x. At the current position the compact
projection falls just below one. The true argument
exceeds one. For the same inputs the compact output
is exactly C larger than the old output. The
[checker](gfn_scale_projection_exit.py) verified
all eleven field congruences. Both digits satisfy
the wider compact bound in each case.

| Grid shift | Multiplier | Compact excess \(65536(d/C-1)\) | Old / compact refresh floors at draw 65,535 |
| ---: | ---: | ---: | ---: |
| 4 | 1 | .631768 | 0 / 1 |
| 4 | 3 | 1.561406 | 1 / 2 |
| 1 | 1 | .514253 | 0 / 1 |
| 1 | 3 | 1.914645 | 1 / 2 |

All four exceed \(D_0\). In the two triple cases
the [old refresh](gfn_dither_refresh.cuh) would
represent a floor of two by −2. The table uses
the actual six-field fixed projection before
narrowing. These are guarded inputs to the carry.
They need not be coefficients of a reachable
square. They rule out deducing the old interface
solely from the compact carry's stated input guard.

## Returning through the original carry

The [slice schedule](gfn_ring_segment.cuh) already
performs its final inverse and carry outside the
cooperative loop. In the [updated generator](gfn_scale_projection_ring.py)
give the one-word plan a private namespace and use
it only for the first count−1 boundaries. Dispatch
the final multiplier to the original two-word
octet carry with its own plan. A one-step slice
uses only the original path. There is no additional
transform or exponent step. A future implementation
has to retain both sets of kernel constants and
charge their actual execution and code footprint.

For a clean final square, let \(y=(CI-S)^{-1}x\)
with x the multiplied coefficient vector. The
[original projection](gfn_pair_envelope.md#signed-implementation)
and the geometric tail together have coordinate
error at most \(8093105671/2^{54}+3Q/(C^2(C-1))
<2^{-19}\). With any draw and the selected floor z,
each coordinate of \(w=y-z\) has magnitude below
\(1+2^{-19}\). Thus
\[
 d=(CI-S)w,\qquad
 |d_i|<(C+1)(1+2^{-19})<D_0 .
\]
This argument uses only the incoming clean guard,
so a valid one-word step may precede the final
two-word step. The [one-sided bound](gfn_scale_projection.md#a-one-sided-rounding-bound)
already allows the smaller last-step error, and
the [original signed boundary](gfn_pair_boundary.py)
can use its previous range and refresh arguments.
The regenerated shift-one and shift-four payloads
passed all eight static tests again, with identical
[virtual counts](gfn_scale_projection_ring.md#static-boundary-results).
This does not establish native execution speed.

## Comparing different correct images

Assume the same table, mathematical input and
multiplier schedule for two clean implementations.
At an endpoint representing the same residue the
exact inverse coordinates differ by an integer
vector because the evaluation kernel is
\((CI-S)\mathbb Z^n\). After removing that translation,
the two perturbed floor arguments differ by less
than \(8/65536<1\) on every coordinate. Consequently
\[
 d'_i-d_i=Ck_i-(Sk)_i,\qquad k_i\in\{-1,0,1\}.
\]
Here \((Sk)_0=-k_{n-1}\) and \((Sk)_i=k_{i-1}\)
elsewhere. This generalizes the [earlier transition
check](gfn_dither_equivalent.cpp) to two signed
images with scale \(2^{-64}\) in each field.

For a trusted small reference d, subtract its
encoding from the second word vector modulo each
field. The nine possible pairs of carries have
distinct vectors of residues because C exceeds
two and \(2C+2<Q\). Recover each pair by lookup,
check all eleven fields, the signed word ranges,
the links and the negative wrap. An accepted witness
makes the predicted second digit have magnitude
below \(D_0+C+1<Q/2\). Thus it is the unique
centered CRT interpretation. Evaluation telescopes,
which proves endpoint equivalence. The independent
prime-researcher checked this argument and also
identified the continuation issue.

For example, the two vectors \((C-1,0)\) and
\((2C-1,-1)\) represent the same residue with
\(k=(1,0)\). The second is far outside the signed
export range. Use the full range check before
accepting a restart, and verify compatibility with
the recorded draws or use a fresh verified encoding.
A check of residue equality alone cannot certify
a clean trajectory. The small oracle accepted all
186 ternary vectors over the two physical radices
and lengths 1, 2 and 4, and rejected all 682 sign,
link, field and word-range mutations. The overwide
equivalent passed the residue-only check as intended.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_scale_projection_exit.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_scale_projection_ring.py
~~~

The adversarial and equivalence controls used .93 M4
CPU / 1.09 wall seconds, peak RSS 71,237,632 bytes.
The regenerated static compilation used 9.30 CPU /
11.39 wall seconds, peak 200,425,472 bytes. No GPU,
cloud job or target primality test. The next check
is an independent connected arithmetic replay that
validates decoded residues across alternative floors
and the original export and redraw on the actual
private and ordinary namespaces. Retain the
[matched estimates](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds)
pending timings.
