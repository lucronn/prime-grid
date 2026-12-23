# Full checkpoint export into twelve ordinary fields

## Protocol before running · December 21, 2026

Export the actual signed multiplier-three output from
the [two-square chain](gfn_aligned_octet_second.md#physical-result)
at (2660,1809), keeping its input signs and midpoint stream.
Reuse its buffer after copying all eleven words for one
coordinate. Require the [six-term conversion](gfn_aligned_octet_boundary.md#direct-ordinary-export)
to pass the full digit range, signed input ranges, all
eleven input and twelve output congruences, a reverse
reconstruction from six disjoint ordinary fields, and
direct comparison with the integer split digits. Exercise
faults on every plane at zero, the old block edge 253 and
the final word. Require wrong scaling to fail on every plane.

Send the staged image through the existing canonical
[dither square](gfn_dither_ntt.h) on each of the twelve
planes. Compare every resulting word with the independent
second-square integer oracle and recover each coefficient
by CRT. Run a deterministic local carry at radix B with
two incoming terms and compare to an independently formed
quotient identity. Exercise negative wrap and require
the next ordinary image to stay in the replay range.
Use small exact modular powers as a separate check on
the carry, including both multipliers. Reject a single
mismatch or silent planted fault. One M4 thread, Clang
UBSan and one twelve-plane buffer, with no timing credit.

## The two representations

The [host driver](gfn_aligned_octet_export.py) regenerates
the eleven-field transform, the physical forward carry and
the first draws from mt19937(2026122195). It stages the
first carry's actual signed words directly, with \(n=2^{21}\),
\(S=1136119556520794264209259743558914178603810817\)
and \(B=512S\). After copying the eleven signed words at
index i into a local array, overwrite just that column
of the twelve-plane buffer. The next index has no
dependency on the previous one. This in-place layout
uses 96 MiB plus scratch. A durable checkpoint still
needs its original state preserved until validation.

The new C++ implementation uses the [boundary weights](gfn_aligned_octet_boundary.py)
for five centered terms and a correction k. For the
reverse check, form new mixed-radix prefixes in GMP.
For a partial representative x modulo a prefix P and
new residue y modulo p, add
\(P[(y-x)P^{-1}]_p\) to x, taking the bracket in
\([0,p)\). Compute each inverse from the ordinary field
prime, independently of the forward conversion. The
first six ordinary fields are disjoint from the eleven
input fields for this candidate, and their product
exceeds \(2(B+2^{24})\). Center the lifted integer and
compare its residues to the twelve stored words and
the eleven unscaled inputs. Independently compare it
with \(D H_i+L_i\) from the [split oracle](gfn_aligned_octet_second.md#one-auxiliary-convolution-suffices)
and reduce that integer directly in every output field.
Other candidates with overlapping fields require the
disjoint subset selected by the boundary plan.

The [existing canonical host transform](gfn_dither_ntt.h)
accepts one unscaled plane at a time, with its ordinary
modulus and log length 21. It returns canonical
negacyclic coefficients in natural order. The previous
[twelve-field projection](gfn_rns_exact.py) uses another
prime list, a radix derived from a fourth power and
a scaled inverse. For this test the carry after the
canonical transform uses exact integer division.

## Deterministic ordinary carry

For input digits bounded by \(K=B+2^{24}\), each signed
coefficient c of a negacyclic square or product satisfies
\(|c|\le nK^2\). The product of the twelve replay primes
exceeds \(2nK^2\), so their centered lift gives c exactly.
For \(a\in\{1,3\}\), multiply by a **after** reconstructing.
Compute two balanced divisions
\[
 ac_i=Bq_i+r_i,\qquad q_i=Bh_i+s_i,\qquad
 -B/2\le r_i,s_i<B/2 .
\]
With J the signed unit shift, return
\[
 d=r+Js+J^2h,\qquad Z=q+Jh,\qquad d=ac-BZ+JZ.
\]
Evaluation at B cancels the last two terms modulo
\(B^n+1\). In particular at zero the incoming middle
and high terms are both negated, and the high term
is still negated at index one. The implementation
separately tracks the previous Z, checking the exact
identity at every coordinate.

The two divisions give
\[
 |h_i|\le an(K/B)^2 + 1/(2B)+1/2.
\]
Since \(3nK^2<(3n+1)B^2\) here and \(h_i\) is integral,
\(|h_i|\le an+1\). Thus
\(|d_i|\le B+3n+1<K\). The same inequality holds on
the whole supplied grid by \(B>2^{158}\). This is a
deterministic carry bound for the twelve ordinary
fields, independent of the eleven-field random guard.
A full-width run used a=1 for the second step. Short
rings of lengths 4, 16 and 32 used the same large
radix, simultaneous endpoint digits, a sign-changing
pattern and random digits from Random(20261222037).
Each ran multipliers 1, 3, 1, 3 against direct modular
integer powering.

## Physical result

All 2,097,152 digits passed the conversion and
independent reconstruction, including 11,536,887
negative words among 23,068,672 signed inputs.
Observed k ranged from −512 to +513, so a bound of
512 on this centered correction would reject a valid
digit. Direct integer reduction agreed with all
25,165,824 stored words. Retaining the old
\(2^{-64}\) scaling changed every output. At each
of three positions, incrementing one signed input
was rejected against the clean output and after
restaging. Out-of-range inputs, single increments
of output residues and an output equal to its own
modulus were also rejected. All 171 fault checks
passed.

The twelve canonical squares matched all 25,165,824
independently predicted residues. All 2,097,152
twelve-field coefficient lifts agreed with the dense
oracle, including the six additional direct dots.
The deterministic carry had maximum \(|h_i|=1877\)
and maximum digit magnitude about .999438 B.
The next stored image passed six-field reconstruction
of every digit, both incorrect wrap signs were
detected and all 36 small modular steps passed.

The [fixed quota](gfn_aligned_octet_quota.md#proof-and-survivor-checks)
charges 2,895,175.813121 seconds per independent
power. An extra millisecond on each of 332,756,650
replay squares adds 60,029,299.66 seconds across
164 powers including the 10% premium. An extra
millisecond on each of 26,160,953 products adds
4,719,435.9212 seconds. These are separate from the
[primary checkpoint charges](gfn_aligned_octet_boundary.md#boundary-cost-at-matched-odds).
Retain the former estimates until native conversion,
independent validation, recovery, carry and general
product rates are known. One end-to-end exponent
replay additionally needs the mixed windows,
terminal proof checks and storage checks. The next
host test should consume a compact power-of-three
row in an ordinary product and check all twelve
planes after the carry.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_aligned_octet_export.py
~~~

The single M4 run used 10.13 CPU / 10.83 wall seconds,
peak RSS 202,326,016 bytes including compilation,
fixture generation, physical checks and all controls.
No GPU or cloud use.
