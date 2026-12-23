# Can the six intermediate words stay uncentered?

## Protocol · December 21, 2026

In the [two-way scaled carry](gfn_discovery_direct_gain.md#two-small-matrix-products)
the six intermediate Montgomery results v are individually
reduced to centered representatives before two projections.
Try keeping their raw signed values throughout. This saves
six corrections per coordinate but the generic absolute
bound on the final dot can exceed the signed output range.
Use the complete 115 possible output primes from the variable
axes and both multipliers. Bound each weighted dot directly.
Require every output to have magnitude below its prime,
all intermediate words and paired inputs to fit their stated
widths, the recovered lift to be exact with absolute value
through four, and total projection error below \(4/65536\).
Retain failures of the original sign or lift controls.

* Use the two endpoints and high-overlap case in the
  [scale conversion](gfn_discovery_scale_bridge.md#validation-and-fault-controls).
  Replay identical inputs and midpoint draws on raw and
  centered versions at lengths 8 and 32 with Random(20261221359).
  Include random guard coefficients, extrema, repeated
  squares, the negative unit and nonzero wrap. Check both
  methods against direct modular powers. Record differences
  in digits independently of differences in integer values.
  Try a synthetic extreme six-word vector requiring lift
  magnitude four in the word box. Do not assume this
  vector occurs in a real trajectory.
* Count avoided corrections and sensitivity to their
  implementation. Keep the same product bill, matched
  campaign and all verification fees. Require an independent
  review of the range calculation before using this
  simplification. No full power, prime labels, accelerator
  or cloud work. Use one priority-19 M4 thread.

### Additional stress check after the row pilot

All 230 variable-output rows passed the weighted bound.
Stress the distinction between equivalent residues and
identical representatives. For each grid point and both
multipliers take the d nearest to
\(B(65536-U)/(65536a)\) at the first 128 valid draws U.
For each centered lift try changing one representative
by its modulus while respecting the raw interval. Search
for a change of one in the integer floor, verify the
guard and preserve a witness. This tests the word box
only. Check whether the low-dot quotient could need more
than 32 signed bits under the uniform absolute bound.

## Uniform bounds without six reductions

Retain the [two exchanges, scales and signed arithmetic](gfn_discovery_direct_gain.md#two-small-matrix-products).
Write \(V=781012638,\ L=2^{24},\ R=2^{32}\). Each raw
v has magnitude at most V. With the six fixed primes q
and \(y=\sum v_j/q_j\), this gives
\[
 |y|\le\sum V/q_j<3.847970,\qquad |d/T|<.495002 .
\]
Since \(\lambda=d/T-y\) is integral, \(|\lambda|\le4\).
The lift index must use this larger interval in the raw
version. The projection now uses \(D=6V\) and
\(P=1+D/(2L)+D/(2L^2)\). Replace 3 by 4 in the bounds
on \(|y|\) and \(|\lambda|\) of the [projection proof](gfn_discovery_direct_gain.md#a-two-word-projection),
retaining the actual multiplier a. The resulting errors
are below .000025226 in y and .000008444 in the final
floor argument. The latter is below \(4/65536\). The
bound on \(|h|\) stays at \(H=10034809\).

The raw v plus any centered field coefficient fits a
signed 32-bit word. The paired products may wrap in the
unsigned 64-bit implementation, with signed final dots
inside the interval. The high and low projection dots,
draw, correction and reciprocal products fit the signed
64-bit bounds in the [shared checker](gfn_discovery_direct_gain.py).
The uniform upper bound on the magnitude after shifting
the low dot with the draw by 24 is \(3V+L=2359815130\).
Keep this term wide until combined with the high dot.
The cheaper signed 32-bit narrowing lacks this certificate.

For any fixed-field output the bound \(V+2H<R\) suffices
for its three-term dot. On variable fields the old
mass expression \(6V+4+2H=4706145450\) exceeds R.
Instead, for each such prime q and a in 1,3 put
\[
 w_j=[a(T/q_j)/R]_q,\quad w_*=[aT/R]_q,\quad
 w'=[1/R]_q ,
\]
where brackets denote centered modular residues.
Every S-output numerator has absolute value at most
\[
 V\sum |w_j|+4|w_*|+H|w'| .
\]
The variables other than q have disappeared from this
bound. Check all 115 possible q and both multipliers
directly. The maximum fractions of \(Rq/2\) are
**.920236108** at 718,274,561 for a one and **.849527830**
at 792,199,169 for a three, rounded up. Signed Montgomery
reduction subtracts a multiple of q with coefficient
of magnitude at most \(R/2\) and divides by R. The strict
inequality therefore gives output magnitude below q.
These arguments are for the 5,300-key grid under its
original coefficient guard.

## Representative changes and controls

The [raw driver](gfn_discovery_direct_raw.py) compared
3,648 actual arithmetic coordinates at the three physical
radices, using the same inverse representatives and
midpoint draws for both arms. Of 21,888 intermediate
words, 146 lay outside the centered interval. All 144
connected updates agreed with modular squaring, and
there were zero digit discrepancies in this panel.
Both wraps and the low-part mutation were active.

For synthetic raw entries choose
\(v_j=\pm\operatorname{round}(3q_j/5)\) with a common
sign. The corresponding d has \(|d/T|<.495\) and the
lift is \(\mp4\). All twelve trials reached the larger
limit. At synthetic near-threshold d, 576 of 1,349
single-word changes altered the floor by one. For example
at the smallest survivor with \(a=1,\ U=4\), replace
zero-based word three, 520,825,617, by −693,425,392.
The floor changes from zero to one. Each is within
the digit guard even allowing the full previous h.
The two outputs differ by a valid integral carry.
The synthetic input box includes representatives that
a specific Montgomery sequence might never produce.
Tests of persisted checkpoints must respect modular
equivalence and all required arithmetic checks.

The raw method also ran the [restart and corruption
panel](gfn_discovery_scale_bridge.md#validation-and-fault-controls).
All 3,072 extreme imports, 84 round trips and 72 restarted
squares passed. All 168 planted errors were rejected.
A further 62 intermediate words crossed the old centered
range. A separate calculation rebuilt the variable fields
by trial division and confirmed all 230 bounds. With
Random(202612211962), 32 length-16 rings per endpoint and
multiplier, the independent implementation recovered
2,048 exact d values and valid h intervals including the
two extreme midpoint draws. It found 129 out-of-center
words among 12,288.

## Cost and reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_direct_raw.py
~~~

A final low-priority M4 run used 1.49 CPU / 1.77 elapsed
seconds, peak 78,512,128 bytes. Including a bound pilot
and the standalone comparison used 3.46 CPU / 4.00
elapsed at the same peak. The separate reviewer used
.23 CPU / .27 elapsed, peak 18,202,624 bytes. No GPU,
cloud, training or target primality work.

At \(n=2^{21}\) the change removes **12,582,912** scalar
centering operations per square. Their actual instruction
cost depends on predication, allocation and issue overlap.
The [71-wide-product proxy](gfn_discovery_direct_gain.md#work-and-validation)
already omitted these operations. It receives no additional
percentage reduction. Credit 0% elapsed savings, 1×.
Retain the [matched price limits](gfn_discovery_scale_bridge.md#prices-at-matched-discovery-odds)
and the current 112,524.879600 / 113,642.206628 T4-years
at approximately half discovery and proof odds, with
screening, setup, retries, recovery, proof, independent
verification and audit. Measured grid supply is 4,301,440
through 32 bits. Deeper supply, hazard and rates remain
conditional. Next compare compiled versions with the
same signed-wide low-dot handling and boundary transfers.
