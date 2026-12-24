# A connected quadratic square with one reciprocal projection

## Protocol · December 23, 2026

Compare the [packed reference](gfn_family_four_sign_packed.md)
to a [rotated carry](gfn_family_four_sign_rotate.md) that
keeps the eleven field images and the low bit between
steps. Use the common transforms, deferred weight,
fixed midpoint draws and dense fractions. Test a larger
power-of-two lift, $M=2^{18}$, using centered signed
residues and 52 fractional bits on both reciprocal rows.
Prove the error, product widths and range assumptions.

* Include the filter at each degree-eight terminal, the
  full five-to-six transfer, parity, rounding, shift and
  emission to all eleven fields. No GMP reconstruction
  inside the new step. Check each short raw square by
  direct convolution. Recompute K, d, the exact projected
  quantity and emitted digits. Verify every step as a
  polynomial identity after undoing the representation.
  Check altered outputs. Require short runs with both
  undefined-behavior instrumentation and optimization.
* Use all eight prior geometries and both sign projections
  on short rings. At 4,096 and 32,768 words use the four
  paired k = 1 and k = 2 inputs in both signs. Warm both
  methods then run six balanced trials at each point.
  Compare core time and the full two-step time with entry
  and exit, excluding setup and external checks. Check
  deterministic repeats. Separately time setup.
* Take the same two [38-bit survivors](gfn_family_four_sign_chain.py)
  at length 2,097,152. Use packed then rotated for
  $(922270,92227)$ and the reverse for $(916592,57287)$.
  Use two connected steps with bits 1 and 0. Verify
  each represented state exactly, reversing the initial
  scaling. Charge one input projection and one final
  decode. Keep intermediate certification outside both
  clocks. Repeat in opposite order. Require lower total
  core CPU and elapsed time at both reduced lengths and
  each target point on both runs to claim a host gain.
  Report entry and exit costs and how many connected
  steps would amortize them.
* On this low-priority M4 thread use no GPU, cloud time,
  new screening windows or complete target powers.
  The previous specialized GPU tariff requires a separate
  assessment. Keep prime yield, proof and recovery costs
  visible when interpreting a step gain.

## What changed

After each square the [packed implementation](gfn_family_four_sign_packed.md)
recovers an integer per coefficient. The next step splits
each one back into eleven field images. The
[new implementation](gfn_family_four_sign_stream.h)
keeps the images and parity across the two squares. It
recovers a small carry directly in those fields. This
saved just over half the CPU time for the two steps on
both initial full-length inputs, charging one projection
and one decode.

### From the terminal square to the carry

Use $J^n=-1$, $j=n/4$, $W=J^j-J^{3j}$, $S=\pm W$,
$\lambda=S-1$, $\eta=1+S$, $\Delta=(x+yS)^8=A+BS$
and $G=\Delta-J$. Then $S^2=2$ and $\lambda\eta=1$.
Let U and V be the products of the first five and last
six primes and let $Q=UV$. Store $Z=UJ^{-1}\eta^k z$
for the true state z modulo G. Compute

$$
C=\lambda^k Z^2,\quad (J-\Delta)K=JC\bmod U,\quad
d=(\Delta K+J(C-K))/U.
$$

The [inverse criterion](gfn_family_four_sign_rotate.md#rotation-and-inverse)
applies to each tested sign. On $J^8=t$, let $\delta$
be the scalar value of $\Delta$. The polynomial
$K-C$ there is $\delta K/J$. Coefficient comparison
and substitution give

$$
K_7=C_7+\delta C(\delta)/(t-\delta^8),\qquad
K_i=C_i+\delta K_{i+1}\quad(i=6,\ldots,0).
$$

Batch-invert the denominators in each quarter where
$\delta$ is constant. In each of the five fields p,
include division by $2U_p=2U/p$ in inverse normalization.
Center its output $u_p$. The implicit sum
$K=\sum 2U_p u_p$ is even, has the required residues
and satisfies $\|K\|_\infty<5U$.

For the other fields q put $V_q=V/q$ and include
$-M/(U V_q)$ in inverse normalization and in each
transfer coefficient of K. Applying the same shift J
to the scaled difference $C-K$ gives centered residues
$v_q=-Md/V_q\bmod q$ after adding the scaled $\Delta K$.
Since $\beta=d\bmod 2=JC\bmod 2$, only the weighted
diagonal of the input square is needed for this bit.
With all $q=1\bmod 2M$,

$$
Md=\ell V-\sum v_qV_q,\qquad
\ell=\operatorname{center}_{2M}(M\beta+\sum v_q).
$$

Indeed the proposed numerator for $\ell$ is divisible
by every q. The bound below places the quotient strictly
inside the centered interval. At multiplier $a=1,3$
use the reciprocal of $\Delta$ on d and round down
after adding the prescribed midpoint. Emit
$ad-\Delta h+Jh$ in each field and take the low bit of
$\beta+Jh$. Modulo G this result is $aJC/U$, exactly
the representation of $az^2$. The computation needs
one projection of d, with a local dot product and a
second row shifted by W.

### Precision and checks

For $R=2\cdot1087000^8$ and $L=R/833544587590^8$ the
[operator bounds](gfn_family_four_sign_rotate.md#small-lift-and-one-reciprocal)
give, conditional on $\|C\|_\infty<.995Q$,

$$
\|d\|_\infty/V<.995+5(R+1)/V<.995011159,\qquad
|\ell|<260839.206<M.
$$

Here the six centered residues contribute less than 3
to the level. Rounding each coefficient at 52 fractional
bits contributes at most $3(2M+\sum q)/2^{54}$
over the local and two shifted components, below
$1.097\cdot10^{-6}$. The reciprocal tail is bounded by
$3VL^2/(1-L)<1.467\cdot10^{-39}$. The sum is below
$2^{-19}$. A rounded carry has $|h|<87,654,811$.
Bounds for the head and residue multipliers are
1,505,898,150,977,230,638 and 1,380,236,799 respectively.
The six-term signed dot fits 64 bits. The combined
projection uses signed 128-bit arithmetic. Field dot
products use a positive offset divisible by the field
prime. The [driver](gfn_family_four_sign_resident.py)
checks these inequalities with rational or integer arithmetic.

Each short build checked 96 steps at lengths 64, 128
and 256. Direct integer convolution, the identities for
K and d, the reciprocal error, GMP floor division with
the midpoint, all eleven residues and parity agreed.
For the long test the input represents $1/1000003$.
Multiplication by J restores the orientation. The
[exact polynomial certificate](gfn_family_four_sign_engine.h)
uses U times the numerator on that path. The input and
both resulting fractions passed and changing one digit
failed. The common digits of the two methods need not
agree because the representations differ.

### First M4 measurements

Each reduced row pools 48 paired two-step trials. All
48 favored the field implementation on each clock in
each row, with and without entry and exit.

| Words | Core CPU ratio | CPU incl. entry and exit | Core wall ratio | Wall incl. entry and exit |
| ---: | ---: | ---: | ---: | ---: |
| 4,096 | .287664 | .397578 | .282262 | .394725 |
| 32,768 | .402025 | .506080 | .402684 | .507401 |

At 2,097,152 words the [driver in C++](gfn_family_four_sign_resident.cpp)
timed one connected pair per method per input. The signs
are $S/W$ in the order below, positive then negative.
Times are CPU seconds except for the final column.

| (x,y), k | Packed | Entry | Core | Exit | Total | CPU saving | Wall saving |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| (922270,92227), 2 | 1.804497 | .039444 | .701370 | .126716 | .867530 | 51.924% | 51.932% |
| (916592,57287), 1 | 1.765864 | .039432 | .699809 | .119971 | .859212 | 51.343% | 51.344% |

Packed and new setup took .014555 / .023207 seconds on
the first and .008327 / .016598 on the second. At the
average core saving per step, one step covers the two
boundaries in either case. The tested unit was two steps.

Entry starts with already rotated integer coefficients
and exit ends in the same representation. External input
generation, undoing the scale, setup and independent
checks are outside the totals. The two-bit pattern,
fixed midpoint table and mathematical checks exercise
arithmetic. Longer runs need separate range protection,
redraw and recovery measurements. These timings give no
direct estimate of GPU throughput, prime yield or proof
time. The [matched control](gfn_family_four_sign_match.md)
applies the same optimization to the older family.

Use the [one-thread host environment](gfn_family_four_sign_host.md#reproduction).

~~~sh
probe gfn_family_four_sign_resident.py
probe gfn_family_four_sign_resident.py --reverse
~~~

The first run including compilation and checks used
22.65 CPU / 23.22 wall seconds and 469,319,680 bytes
peak RSS. Each run produces 196 timing records.

## Reversed comparison

The reverse run repeated both sets of 96 short checks.
All 48 paired trials per reduced length favored keeping
the field images. CPU / elapsed ratios including both
boundaries were .405036 / .410336 at 4,096 and
.511384 / .509917 at 32,768.

| (x,y) | Packed CPU s | Setup s, new | Entry s | Core s | Exit s | Total CPU s | CPU saving | Wall saving |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| (922270,92227) | 1.922292 | .023620 | .042347 | .782831 | .131761 | .956939 | 50.219% | 50.222% |
| (916592,57287) | 1.909198 | .017865 | .056086 | .891504 | .134940 | 1.082530 | 43.299% | 42.009% |

Packed setup took .015064 and .010465 CPU seconds.
Both comparisons cover their boundaries within one
step under the same average-cost assumption. Pooling
both orders and both full-length inputs gives 7.401851
versus 3.766211 CPU seconds for eight steps per method,
**49.118% saved** or **1.965×**. Elapsed totals were
7.433988 and 3.809028 seconds, **48.762% saved**. The
two-step host comparison met the criterion in both runs.

The reversed run used 24.11 CPU / 25.25 wall seconds
and 470,581,248 bytes peak RSS. A separate replay of
the [earlier driver](gfn_family_four_sign_chain.cpp)
after extracting the shared engine repeated all 288
short walks per build and the 4,083 parity aliases.
Four steps used 5.606232 CPU seconds with general
conversion and 3.852312 with packed conversion. That
run used 40.46 CPU / 41.46 wall seconds including builds.

~~~sh
probe gfn_family_four_sign_chain.py --reverse
~~~
