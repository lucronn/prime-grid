# Compressing the quarter-lift predictor into one wrapped dot

## Protocol · December 23, 2026

The [ordinary packed rule](gfn_discovery_lift_quarters.md)
uses seven extra integer products to represent its high
weights. The [even-cofactor variant](gfn_discovery_lift_lazy.md)
requires the same parity for prediction and final projection.
Try using a signed 32-bit weight for every product and one
shared shift after a 64-bit accumulator. Preserve the
original 31-bit signed result and both quartic maps.

* Choose the largest common fractional precision compatible
  with the actual cofactors on both public arithmetic plans
  and the eligible range. Bound wrapping, signed weights and
  coefficient and predictor error with integer inequalities.
  Compare with omitting lower bits permanently, using separate
  high products, or changing the parity. Include an error
  bound on the precision loss at the projected decision.
* Reproduce the predictor alongside the existing signed
  transfer at d = 484 and 538, both q choices, multipliers,
  inverse conventions and lengths 8, 32, 64. Challenge both
  signed edges, carries, wrong wrap, incorrect bit, and
  near-threshold inputs. Compare the emitted digits against
  integer powering, account for every term including moving
  the parity bit and the window extraction, and check the
  next-step ordinary observations. Use seed 20261223053.
* Keep the existing FFT hypothesis explicit, compare the
  resulting tariff to the 113.70-operation threshold and give
  no credit for a device improvement without timing. One
  low-priority host thread, small inputs, no new labels.

### Additional control after inspecting the carry weights

Try a second predictor using the high projection dot on
the five fixed words other than q. Extract its signed upper
window and multiply by a rounded reciprocal. Include the
provisional q word separately, then finish the original
projection with the corrected q word. Reconcile the cost
with both the paired and ordinary projection, count the
three parity operations separately and test both variants
on the same inputs. Require the high projection, level
parity, emitted observations and normalized feedback to
agree with the existing even-cofactor replay.

The first bound on reusing the original high row failed.
On the 484 plan with the first q and multiplier one, the
sum of the absolute low-row contributions at the signed
limits alone permits 258.91 predictor units. Shift five
fractional bits into the high row for multiplier one or
four for multiplier three. Keep the combined integer
weights exactly and pay for restoring the scale at output.
Use .85 and 1.15 times the ideal scalar decision threshold
for the two signed perturbations.

## Result

One wrapped dot replaces the twelve high products and
seven low products of the old estimate. The direct
implementation takes **31 modeled lane operations** for
the correction, including both quartic products and all
three parity operations. Sharing the first five terms of
the carry projection brings this to **30**, with a smaller
margin for errors in the incoming real square. Both rules
reconstructed the same 11,648 signed representatives as
the old estimate on the reduced rings.

## Direct dot

Use $H=2^{31}$, $R=2H$, $\lambda=T/(dC)$, and the
[even q cofactor](gfn_discovery_lift_lazy.md) $V_q=2T/q$.
Let $y$ approximate $c/C^2$. With $J$ the predecessor
shift including its negative crossing, take

$$
x=(J\operatorname{round}(2^{17}y),u_1,\ldots,u_5,v_1,\ldots,v_6),
\qquad
w=\left(\frac{H}{2^{17}\lambda},
         \frac{HdP_i}{T},-\frac{HV_j}{T}\right).
$$

Write $\beta$ for the incoming bit XOR the low bits of
the five fixed words other than q. For $L=2^m$ take
$A_i=\operatorname{round}(Lw_i)$. Compute

$$
s=\operatorname{center}_R\left(
 \left\lfloor\frac{(H\beta L+L/2+\sum_i A_i x_i)\bmod 2^{64}}{L}\right\rfloor
\right).
$$

With $m\le31$, $RL$ divides $2^{64}$, so every partial
sum can wrap. Seed the low accumulator word with $L/2$
and the high word with the parity shifted by $m-1$.
Higher bits of the parity expression disappear on taking
the window. One 32-bit funnel shift extracts the result.

The maximum absolute weights for the three input classes
are bounded by $H/(2^{17}5450)$, $13H/(5450\min p_i)$
and $H\max(2,k_t)/t$ for each fixed t with least
nonsquare $k_t$. This permits $m=27$ across the eligible
range. The 484 plan uses $5H/1099431937>8$, so 28 would
overflow. The 538 plan admits 28 bits.

For signed input bounds $B_i$, the error in units of s
apart from the real square is bounded by

$$
E=\frac12+\frac{H}{2^{18}\lambda}+\frac{65H}{T}
   +\sum_i B_i|w_i-A_i/L|.
$$

These terms cover final rounding, quantization of y,
the omitted $Jr$ term in the transfer and weight rounding.
Under the original $|x_i|\le2^{30}$ guard, $E<51$ even
with worst-case weight rounding. The replay uses each
actual inverse bound and the exact rational weights. The
[original decoder](gfn_discovery_lift_quarters.md#a-signed-word-for-the-missing-data)
still recovers the integer correction when

$$
\|GJ(y-c/C^2)/\lambda\|_\infty+\|G\|_1 E/H<1.
$$

## Sharing with the projection

Take multiplier $a=1,3$ and respectively $e=5,4$.
For $B=H/2^e$ and $\mu=aT/C$ split the existing integer
weights exactly as

$$
W_i=\operatorname{round}(aV_iH^2/C)=B h_i+l_i,
\qquad h_i=\operatorname{round}(W_i/B).
$$

Compute $t_0=\sum_{i\ne q}h_i v_i$ once. The shared dot
keeps the first six predictor inputs, then takes the
provisional $v_q$ and $\lfloor t_0/2^b\rfloor$ with
weights $-HV_q/T$ and $-2^b/(2^e\mu)$. Choose the
smallest b with $\sum_{i\ne q} B_i |h_i|<H2^b$.
Use the direct E formula on these eight inputs and add

$$
\frac{2^b-1}{2^e\mu}
 +\sum_{i\ne q} B_i\left|\frac{h_i}{2^e\mu}-\frac{HV_i}{T}\right|.
$$

The summands account for truncation of the signed window
and the residuals of the high projection weights. The
replay found $29\le b\le31$ and $27\le m\le28$.

After applying $F\operatorname{round}(Gs/R)$ to the q
word, finish the high dot as $t=t_0+h_q v'_q$ and the
low dot as $l=\sum_i l_i v'_i+\mathrm{draw}\,2^{46}$.
Restoring the previous scale gives the exact identity

$$
\left\lfloor\frac{t+\lfloor l/B\rfloor}{2^e}\right\rfloor
=\left\lfloor\frac{\sum_i W_i v'_i+\mathrm{draw}\,2^{46}}{H}\right\rfloor.
$$

The level estimate now uses $t$ shifted by $31+e$ bits.
Its error before division by $\mu$ is bounded by
$1+\sum_i|v'_i|/(2H2^e)+\sum_i|v'_i|/(2H^2)$. The
replay checks that the error after division and reciprocal
rounding, plus .9951, is below one. Thus $\beta$ selects
the same level. The checker verifies every paired operand,
the corrected signed sum, the low dot with the largest
draw, and the scaled reciprocal product against their
integer ranges at both fixtures.

## Margins and cost

A and B denote q = 1,102,053,377 and 1,092,616,193.
The table uses the worse multiplier at each fixture.
The first two columns bound $\|G\|_1 E/H$ upward and
the last two give sufficient scalar bounds on
$\|y-c/C^2\|_\infty$ rounded downward.

| Plan | Direct | Shared | Direct raw | Shared raw |
| --- | ---: | ---: | ---: | ---: |
| 484 A | .071533 | .129404 | .00078957 | .00074035 |
| 484 B | .082019 | .136783 | .00073370 | .00068993 |
| 538 A | .034014 | .088747 | .00068902 | .00064998 |
| 538 B | .038439 | .089249 | .00064462 | .00061056 |

The [earlier coherent input](gfn_discovery_lift_quarters.md#physical-panels)
exceeds these limits. Meeting the real-square bound or
recovering errors is a separate requirement.

| Modeled operations per word | Direct | Shared |
| --- | ---: | ---: |
| Wide multiply-adds in predictor | 12 | 8 |
| Seed parity shift and final extraction | 2 | 2 |
| Projection window and two shifts restoring the output scale | 0 | 3 |
| Ternary XORs | 3 | 3 |
| Two quartic products and six exchanges | 14 | 14 |
| Total | 31 | 30 |

With a plain carry high row, sharing computes five terms
early and appends the sixth. With the paired row, complete
the two unaffected pairs first and multiply the remaining
two words individually. Their shared cross-product for the
other rows is formed after correction. This replaces two
32-bit adds and one wide multiply-add in the high row with
two wide multiply-adds. The table holds this row's cost
fixed. If the carry already pays for and exposes $\beta$,
the incremental totals become 28 and 27.

With the [73-result transform estimate](gfn_discovery_real_lift.md#checks-and-cost),
the standalone totals are 104 and 103. With the 83-result
network they are 114 and 113. The latter shared option
leaves only .70 to the [modeled threshold](gfn_discovery_lift_blocks.md#when-the-arithmetic-could-win).
These counts grant one result per wide multiply-add and
exclude conversion, additional storage traffic, instruction
scheduling and failures. The direct version has a wider
margin for only one extra modeled operation. Neither
implementation has device timing or a measured search gain.

## Replay

The [check](gfn_discovery_lift_recode.py) exercised 64 signed
endpoint and parity combinations, then 48 initial transfers
and 288 connected squares. All 23,296 comparisons with
the previous representatives matched, including 31,210
alternate input words. Every next inverse image agreed
with direct integer convolution. Level, carry, normalized
feedback, emitted images and modular powering agreed.
In each of 96 directed sets the .85 displacement passed
and the 1.15 displacement failed. Reversing the predecessor
sign, flipping the parity bit, or dropping all fractional
weight bits broke every directed case.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_lift_recode.py
~~~

The final host run used 4.22 CPU / 4.76 wall seconds and
114,737,152 peak resident bytes on one low-priority M4
thread. Pilots were additional. No accelerator or new labels.
