# A verified 16-bit threshold for fresh midpoint rounding

## Protocol before the first test · December 21, 2026

The [one-sided checker](gfn_discovery_direct_budget.md)
receives a 16-bit carry c per digit. Try replacing that
word by a threshold \(\tau\) with a parity bit. Derive c
from it, keep the same twelve-plane export and require
an additional check against the verifier's own estimate
of x. For \(e/S=k+\sum t_i/q_i,\ B=512S\) try
\[
 \tau=16k+\left\lfloor
  \frac{\sum t_i[2^{36}/q_i]+2^{31}}{2^{32}}
 \right\rfloor,\quad c=\lfloor(\tau+8)/16\rfloor.
\]
Here brackets denote nearest integer. Keep every stored
word frozen through independent verification. With a
fresh j in 0 through 8,191 test
\(h=\lfloor(j+\tau)/8192\rfloor\). The hypothesis is
that a certified \(|\tau-8192e/B|<1\) suffices for the
existing midpoint guard, even when the selected representation
differs from the exact midpoint floor. Retain the
[exact redraw](gfn_aligned_octet_boundary.md#exact-midpoint-refresh)
as control and use it on cold imports. Preserve the full
fault, proof and audit budget.

* Prove the signed interval, guard, verifier completeness
  and timing of the draw. Require the same independent and
  byte-swapped pair bounds. Exercise the two endpoints and
  the maximum-overlap fixture of the 5,300-key grid.
  For every positive and negative midpoint cut test the
  integer on either side. Count differences from the exact
  floor and require both signs. Compare using integers.
* Use seed 20261221511. Check compact emission, ordinary
  lifting with the disjoint second half of the ordinary
  image as a control, fresh threshold adjustment, negative
  wrap and connected subsequent squares for both multipliers.
  Include both choices of representatives, the largest
  five widened words, zero, \(\pm B\), small and random
  coordinates. Test every bit of every valid threshold
  code, damaged words on both sides and an out-of-envelope
  threshold with recomputed parity. Keep a coherent
  out-of-range e passing the relaxed check if the endpoint
  gate is dropped. Require a failure from rounding or
  negating the wrong side of a seam.
* Compare the [joint price bounds](gfn_discovery_direct_budget.md#tight-count-and-price-test)
  including memory, fresh draw generation and independent
  reverse verification. Require physical code and timing
  before assigning any elapsed saving. No training, search
  labels, GPU or cloud. One priority-19 M4 thread offline.

## Stronger test after the first replay

All 98,304 midpoint neighbors and six 64-position rings
passed the first arm. The random rings produced identical
floors despite both disagreement signs in the threshold
panel. Keep that arm. Add two targeted disagreements to
each ring and require continuation under each choice and
an exact modular match with the original arithmetic. Check
the stricter \(7/8\) certificate on all accepted thresholds.
Test whether it lets an implementation for clean internal
outputs reject ambiguous endpoint signs unconditionally.
Preserve the exact endpoint check for arbitrary external
digits up to and including \(\pm B\). A failure of the
strict arm on any product of the new refresh or on an
admissible internal output retires that simplification.

## Reusing the export word

At the [first lift](gfn_aligned_octet_boundary.md#direct-ordinary-export)
use the five centered terms \(t_i\) and integer k for the
signed digit e, including the [per-field scales](gfn_discovery_direct_short.md#boundary-and-tests).
Calculate the threshold above. For \(R=2^{32},\ 7q_i<2R\),
\[
  \left|\tau-16e/S\right|
  \le\frac12+\sum_{i<5}\frac{\lfloor q_i/2\rfloor}{2R}
  <\frac67 .
\]
The reciprocal sum including rounding has magnitude below
\(2^{38}\). With \(|e|\le B\), integrality gives
\(-8192\le\tau\le8192\). Encode \(\tau+8192\) in 15 bits.
Choose bit 15 to give even parity. Reject any unused code.
The original carry plane and this encoding each cost 4 MiB.

Derive \(c=(\tau+8)\mathbin{\gg}4,\ r=\tau-16c\)
using a signed arithmetic shift. Then \(|c|\le512\),
\(-8\le r\le7\) and \(|c-k|\le3\), the last because
\(|\sum t_i/q_i|<5/2\) and \(|c-e/S|<9/16\).
Use \(c-k\) as the export slope, so
\(x=512e-Bc+v,\ v=Jc,\ |x|<9B/16+512\).
The original reduction rows apply. Compute the predecessor
c before negating it across the wrap, since \(c(8)=1\)
and \(c(-8)=0\).

Continue using the [independent one-sided checks](gfn_discovery_direct_budget.md#a-reverse-check-from-one-digit)
at all 23 words. Let P be the product of the first six
ordinary primes, \(Q=2^{64},\ L=\lfloor BQ/P\rfloor\).
After the original z range check,
\(|z-Qx/P|\le E=1419771904\) and \(512Q/P<1\).
Use the additional requirement
\[
 8(|rL-16z|+T)<7L,\qquad T=8+16(E+1)=22716350488.
\]
Only form this expression after bounding z. It fits signed
64 bits. The difference between \(rL-16z\) and
\((BQ/P)(\tau-16e/S)\) is at most T. This proves the
\(7/8\) certificate. Conversely the honest bound \(6/7\)
passes since \((7/8-6/7)L>6/7+2T\), with factor 4.8879
or more at the minimum L. The weaker initial check used
one in place of \(7/8\).

## The guarded rounding rule

Freeze the verified image and thresholds before drawing.
Use \(D=8192,\ y=e/B,\ \delta=\tau-Dy\). For an integer j
in \([0,D)\), signed floor division gives
\[
 h=\left\lfloor\frac{j+\tau}{D}\right\rfloor
  =\left\lfloor y+\frac{j+1/2}{D}+\frac{\delta}{2D}\right\rfloor .
\]
The second numerator in units of \(1/D\) is \(j+\tau+
(1-\delta)/2\) with the last addition strictly between zero
and one. The perturbation is strictly below \(1/(2D)\).
Thus the [midpoint envelope](gfn_midpoint_guard.md#independent-pairs)
already contains the returned value. The refresh uses the
frozen e/B as its center. The actual normalized refreshed
digit is \(y-h+(Jh)/B\) with \(|h|\le1\). The same incoming
allowance \(n(2/B+1/B^2)\) applies. Alternatively, replacing
e/B by \((BI-J)^{-1}e\) moves the center by at most
\(1/(B-1)\), inside the extra \(1/(16D)\) slack of the
stronger certificate.

The true subsequent powers are fixed by the represented
integer before drawing. After each correct lift the
[canonical trajectory bound](gfn_pair_envelope.md#bound-each-pair-before-adding)
permits errors depending on the entire table. Use the
counterfactual clean trajectory up to first failure,
without conditioning again on intermediate digits.
The original independent and [paired seed envelopes](gfn_midpoint_guard.md#one-seed-shared-by-two-coordinates)
still apply under their respective sampling hypotheses.
At the minimum ratio 10,953 the corresponding upper risks
are \(7.615\cdot10^{-12}\) and \(1.962\cdot10^{-11}\)
per attempt. Fresh group seeds are required at every new
frozen start. Preserve the earlier incident allowance.

Emit \(e'=e-Bh+Jh\) with the existing scaled offsets.
Even from a widened word the sum before correction has
magnitude below \(25q/16<2^{31}\). One signed reduction
puts it inside \((-q,q)\). The signed shift preserves
the represented value. At zero negate the previous h
after its own draw. For the strict certificate
\[
 |e'|\le(1-1/65536)B+1 .
\]
Indeed \(j+\tau-Dh\) and j are both in \([0,D-1]\).
Thus \(|D(y-h)|\le D-1+|\delta|<D-1/8\).

### Endpoint validation

Once the extra inequality holds, \(|\tau|\le8191\)
implies \(|e|<B\). At either remaining endpoint, require
the [old exact sign check](gfn_discovery_direct_budget.md#bound-and-edge-sign-with-small-products)
for arbitrary external input. With \(v=0,\ e=B+1,\ x=512\)
one can supply \(\tau=8192,\ c=512\) and correct parity.
The proximity and modular tests pass. Its sign fails.
Both signs of this fault must be rejected.

For a restricted source known to be a clean internal
emission, reject the uncertain sign zone \(|z|\le E+1\)
outright at either endpoint. The refreshed bound above
gives \(|x-v|=512(B-|e'|)\ge B/128-512\) there.
Thus \(|z|\ge L/128-E-2>E+1\). The actual internal
square has even more clearance since the
[projection error](gfn_discovery_direct_short.md#signed-ranges)
is below .000009252, the draw edge is \(4/65536\)
and the incoming h has magnitude at most 10,034,966.
For the frozen signed seed, ordinary import and any
other source retain the general check until its own
clearance is established.

## Tests, counterexamples and cost

The [integer replay](gfn_discovery_direct_threshold.py)
used the low and high 32-bit endpoints and the four-field
overlap fixture. The 8,192 thresholds repeat up to translation
by S every 16 draws. The two neighboring integers provide
32 different residues modulo S. The driver tested all
three radices, both integer crossings for every draw and
both neighbors. The direction below is threshold h minus
the exact midpoint h on the same signed input.

| Radix | −1 | Equal | +1 |
| --- | ---: | ---: | ---: |
| Low | 9,216 | 14,336 | 9,216 |
| High | 12,288 | 8,192 | 12,288 |
| Maximum overlap | 8,192 | 16,384 | 8,192 |

These are deliberately adjacent to discontinuities and
give no frequency estimate for ordinary inputs. At the high
endpoint take \(q=1158676481,\ e=36208641S/q\).
The producer returns zero for the threshold. At j=8191
the exact floor is one and the new h is zero. Negating e
and taking j=0 reverses the discrepancy. In each example
the other 8,191 draws give equality. The stricter validator
certifies a valid rounding choice, allowing two distinct
codes at \(e=(S-1)/32\). It checks the complete frozen
tuple before use. Parity detects every single flipped bit,
including a change between otherwise admissible thresholds.

With seed 20261221511 the six ordinary rings had identical
floors. The six added rings use seed 20261221512 and replace
two coordinates by the first witnessed discrepancies of
opposite signs with their prescribed draws. Both outcomes
continued to the same modular square at both multipliers.
Across the twelve cases, 768 redraw positions, 8,448
subsequent emitted words, all 4,608 restricted-source checks
and all twelve signed wraps passed. The general check
took 66 exact sign fallbacks. Each of the 276 residue
corruptions and 262,160 one-bit changes was rejected.
The guard proof requires strict error below one. At e=0,
\(\tau=1\) and j=8191, h would be one. An incoming
minus one would then produce \(-B-1\). The extra residual
test rejects this case.

The independent sign and endpoint audit checked 99,326
honest rows, 262,160 one-bit changes and 36 out-of-range
examples with the endpoint test disabled. A second reviewer
checked four complete draw cycles and independently derived
the frozen-coordinate perturbation, including the paired
case. These are arithmetic and conditional-probability
checks. The source uses integer arithmetic to test the
contracts. It recomputes the verifier's z for clarity.

Relative to the [carry-based reverse check](gfn_discovery_direct_budget.md#when-a-conversion-is-needed)
charge five small extra products for the producer's sum,
parity on write and read, the verifier residual and comparisons.
The 4 MiB witness buffer is already present. A separate
redraw reads an extra 4 MiB of thresholds above the 180 MiB
signed-image and draw minimum, before halos or status. It
removes the new lift, five reciprocals and exceptional exact
comparison from a resident redraw. Cold import still needs
its own checked conversion and a fresh draw. An actual
timing comparison must include the changed export and
independent validation, as well as any scheduling or
consistency checks. The existing [price limit](gfn_discovery_direct_budget.md#tight-count-and-price-test)
allows a common excess of 9.63895 / 10.03236 ms per export
and redraw under both timing stresses. The retained
[bounded-retry budgets](gfn_wave_grant_limit.md#result)
are 112,535.807783 / 113,653.136004 T4-years, including
screening, proof and verification. Credit 0% elapsed
reduction and 1×. Next compile the full producer, reverse
check and fresh signed update.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_direct_threshold.py
~~~

The first and extended runs used .94 / 1.13 and
1.35 / 1.48 CPU / elapsed seconds on the M4, with peak
75,694,080 bytes. The independent audits used .46 / .48
and .03 / .05, peak 18,448,384 bytes. No accelerator or
cloud work.
