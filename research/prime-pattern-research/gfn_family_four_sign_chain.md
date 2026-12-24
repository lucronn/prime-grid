# Connected weighted squares at the target length

## Protocol · December 23, 2026

The [deferred scale](gfn_family_four_sign_fold.md) saved
about 4% of a weighted inverse alone. Test the effect
on a complete step. Use one projected sign and all eleven
fields, degree-eight terminals, weighted parity, centered
CRT recovery, a base-three bit and the two-term carry.
Use the same inverse and reciprocal code as the preceding
[host comparison](gfn_family_four_sign_host.md).

* Use a dense representative of the known fraction
  $(1+S)^k/d$ for odd $d=1000003$, $S=\pm W$ and
  $W=J^{n/4}-J^{3n/4}$. Check invertibility of d in
  the quotient and exact equality at every position.
  A bit b takes the numerator p to $3^b p^2$ and
  denominator D to $D^2$, with the scale fixed. Verify
  the polynomial identity for every output, using
  independent arbitrary-precision arithmetic. Check
  corruptions, short raw squares by direct convolution
  and an instrumented build. Use fixed midpoint tables.
* Use the eight previously fixed [labels](gfn_family_four_sign_host.py)
  for both signs on short tests. Compare immediate and
  deferred weighting with the unweighted calculation at
  the same physical coordinates. At reduced lengths use
  the unweighted arm as a timing control even for labels
  that need a weight at full length. Validate each arm
  against the same true fraction. Check exact equality
  between weighted outputs.
* Time two connected steps, with multiplier bits 1 and
  0. Warm each arm, then run all six orders over both
  orientations at k = 1 and k = 2 and both signs.
  Take n = 4,096 and 32,768. Report CPU and elapsed
  times separately, with plan construction and validation
  outside the timed interval. Require improvement on
  both clocks and both sizes on replay before counting
  even a host step saving. Compare the measured premium
  with the 1.17645% headroom in the old price sensitivity.
* Independently of the timing outcome, test two consecutive
  steps at $n=2^{21}$ on the first surviving 38-bit sign
  in the fixed k = 2 list. Use the deferred implementation
  only, with full coefficient verification, to bound
  memory and CPU use. Record resource use and recovery
  margins. Avoid whole powers or GPU charges. Keep the
  cost comparison separate from the older campaign's
  specialized carry, proof and screening bill.

## Dense inputs with an exact reference

Work in $\mathcal R=\mathbf Z[J]/(J^n+1)$, with $S$ the
chosen sign of W. Set $\Delta=(x+yS)^8=A+BS$,
$G=\Delta-J$, $\eta=1+S$ and $\lambda=S-1$. A step
squares its input, multiplies by $\lambda^k$, applies
the bit multiplier 1 or 3 and subtracts G times the
integer carry. A sparse start would exercise few products
on the early steps. Instead start with a dense polynomial
representing $\eta^k/d$ modulo G.

The geometric series gives

$$
G\sum_{i=0}^{n-1}\Delta^{n-1-i}J^i=\Delta^n+1.
$$

Check the norm of the right side is a unit modulo d.
Multiply the series by $\eta^k/(\Delta^n+1)$ modulo d and
center each coefficient to get z. Then
$Y=(\eta^k-Gz)/d$ is integral. This also proves d a
unit modulo G, since $\eta$ is a unit. Every input had
more than nine tenths of its coordinates at least
$2^{140}$ in absolute value.

For true fraction $p/D$ the stored class is $\eta^k p/D$.
After a square and bit b the new pair is $3^b p^2,D^2$
since $\lambda\eta=1$. For each proposed Y construct
a witness w by rounding each coordinate of
$(A-BS)(DY-p\eta^k)/H^8$ to the nearest integer.
Accept only if every coordinate in

$$
DY-p\eta^k=(\Delta-J)w
$$

agrees exactly. Rounding only proposes the witness.
The [checker](gfn_family_four_sign_chain.cpp) uses
independent signed rotations for this identity. It also
requires the digit bound $A+2B+2$ and rejects an altered
output at each step. The certificate verifies the
represented fraction. It supplies a way to exercise
dense target-size arithmetic at known answers without
forming the enormous integer modulus.

## Implementation

The [shared inverse](gfn_family_four_sign_inverse.h)
and [radix constants](gfn_family_four_sign_radix.h)
also serve the original two replays. Use the forward
transform in $J^8$ on eight adjacent coefficients at
each terminal. Form the degree-fourteen ordinary square,
then reduce by the signed terminal value of $J^8$.
There are at most eight products below $1104000000^2$
in any sum. All fit unsigned 64 bits. Invert in each
of the eleven fields. Determine parity from the diagonal
of the input square over the two-element field, applying
the same unit. Only k = 1 needs two additional shifts.

After CRT recovery use the two-term [reciprocal](gfn_family_four_sign_host.md)
and the fixed midpoint table. Process together the four
positions that share the same index modulo $j=n/4$.
Multiplication by W sends $(a,b,c,d)$ to
$(b-d,a+c,b+d,c-a)$. Two saved columns suffice for
the previous carry and the delayed reciprocal term.
Recompute the last two input columns first to handle
the signed wrap. This lets the result overwrite the
input as soon as all fields and parity have been saved.

At n of 64, 128 and 256 check each recovered coefficient
against ordinary signed convolution before multiplication
by the bit. For each build the original and
[packed conversion](gfn_family_four_sign_packed.md)
together exercise 288 short two-step walks on eight
fixed geometries and both signs. The k = 0 geometries
also receive a synthetic k = 1 comparison here.
Run with undefined-behavior instrumentation and again
with optimization. At larger lengths compare the
outputs against the exact fraction and every timed
output against the corresponding warm-up.

## What the connected tests show

At target length the minus projection of $(922270,92227)$
has passed the direct test at all 628 progression primes
below $2^{38}$. It uses $S=W$ and k = 2. Both complete
steps at 2,097,152 words passed the polynomial check at

$$
3/1000006000009,\qquad 9/1000012000054000108000081.
$$

The maximum recovered absolute coefficient was .2190446520 Q.
This is an observed peak in two connected states. Short
direct checks cover raw coefficients. At full length the
certificate checks the resulting residue at each step.
An alias lying in the same ideal could pass this test.

Let D stand for deferred weighting, I for immediate and
P for the unweighted timing control. All three include
the same projection, transforms and digit carry for their
respective representation. The first timing used the GMP
conversion only. The next ran the original conversion
interleaved with the new one. Each ratio pools 48 trials
of two steps on eight signed inputs. Input generation,
basis preparation and checks are outside the clock.

| Conversion | n | CPU D/I | CPU D/P | Wall D/I | Wall D/P |
| --- | ---: | ---: | ---: | ---: | ---: |
| First GMP run | 4,096 | 1.002467 | 1.042607 | 1.039955 | 1.078349 |
| First GMP run | 32,768 | .994343 | 1.026977 | .994384 | 1.027140 |
| Interleaved GMP | 4,096 | .995961 | 1.040805 | .996344 | 1.042984 |
| Interleaved GMP | 32,768 | .991028 | 1.029241 | .990988 | 1.030456 |
| Packed | 4,096 | .994291 | 1.065306 | .995337 | 1.066388 |
| Packed | 32,768 | 1.003981 | 1.046238 | 1.007926 | 1.048344 |

Deferral alone missed the reproducibility criterion. The
larger test in the first run gained .566% CPU while still
costing 2.70% above plain. For the interleaved packed
comparison it cost .398% more than immediate at that size.
The [inverse result](gfn_family_four_sign_fold.md) covers
a smaller part of the calculation.

The plain control computes the same true fraction on
the same coordinates with k = 0. That control is valid
for these reduced trials. Its full-length range would
need a different guard for the weighted geometries.
Even the lowest of these individual D/P premiums exceeds
the [1.17645% per-job margin](gfn_family_four_sign_units.md).
The proposed job mix would have 62.3% weighted entries
under the [depth assumption](gfn_family_four_sign_rotate.md),
and the prior campaign uses different arithmetic. These
ratios cannot settle the campaign price.

## Reproduction

Use the [one-thread host environment](gfn_family_four_sign_host.md#reproduction)
with 64-bit GMP limbs. The [driver](gfn_family_four_sign_chain.py)
includes both conversion paths and all checks.

~~~sh
probe gfn_family_four_sign_chain.py
~~~

The initial GMP-only run used 15.78 CPU / 16.38 wall
seconds with 451,919,872 bytes peak RSS. The full
comparison used 36.06 CPU / 36.71 wall seconds with
511,000,576 bytes peak RSS. See the [conversion report](gfn_family_four_sign_packed.md)
for the target-length timings and confirmation runs.
