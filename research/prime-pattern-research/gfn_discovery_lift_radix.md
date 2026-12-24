# A shifted radix-four square for the prime-search carry

## Protocol · December 23, 2026

The [shared endpoint check](gfn_discovery_lift_blocks.md)
leaves a modeled limit of 113.70 operations per coefficient
including a 36-operation correction. Test the earlier
73-operation radix-four estimate with an actual arithmetic
schedule. Use $n=2^{21}$ real coefficients packed at
$m=n/2$ with $X^m=i$. Cover both the standard four-operation
complex rotation and three fused shears. Include two integer
conversions per coefficient. Charge data motion separately.

* Interpret each forward radix-four digit j as j minus
  one and each inverse digit j as j minus two. Check
  whether the shifts cancel after squaring and keep the
  first and third powers of the twiddle conjugate. Center
  the root index. Try an extra shift at the innermost
  node to absorb the carry's signed predecessor. Include
  a wrong-shift control. Bound the range of all intermediate
  values on signed 31-bit inputs. Use the ordinary rotation
  on the last scaled inverse node as an alternative.
* Compare against direct integer convolution at small powers
  of four, isolated terms with signed wrap, extremes and
  the certified binary64 reference at physical size. Check
  the full quarter decisions on both earlier prime-search
  prefixes, both signed representations and the new
  padded 484 witness. Include independent signs, triangular
  noise and the known coherent wave. Use both quarter fields,
  measure error clustering, and preserve a failure if a
  legal input defeats the method. Do not use pilot success
  as a production miss rate.
* Feed the shifted integer result into the actual 31-bit
  prediction and even-cofactor carry on short rings. Compare
  successive outputs and emitted residues to exact arithmetic.
  Use both inverse conventions, both multipliers and synthetic
  seed 20261223051. Compare the best schedule against both
  109 and 113.70, including normalization, correction, loads,
  exchanges and control requirements. One low-priority M4
  thread, no GPU or new candidate labels.

### Additional arm before the first run

Also replace the innermost forward butterfly, four
complex squares and innermost inverse butterfly by
a direct degree-three square in $X^4=t$. Try the
51-result formula with three doubled inputs and
one shared product $td$. Omit a factor of four in
the final normalization to account for this change.
The initial plan placed the unit shift in the outer
inverse. Its stride is actually $m/4$. Before measurement
move the shift to the innermost square with unit stride
and charge 52 results for the extra shared product $tc$.

### Combined check after the first physical run

The scaled J variant fit both non-wave controls and all
six prefix panels under the original predictor bound.
Test the two [wrapped predictors](gfn_discovery_lift_recode.md)
on these same short connected chains and require matching
representatives, emitted digits and carries. At physical
size compare the peak measured projections with the uniform
1/7 error allowance for the new weights. Retain the wave
failure. Price this change using the paired schedule and
recompute the remaining conditional room.

## Measured result

The shifted single-precision code passed the six physical
prefix panels. On the regular wave it missed at least
56,881 individual decisions in the second field even with
a conservative allowance for the new predictors. Local
rounding consequently needs a separate check. The code
exercises host arithmetic. The GPU instruction and traffic
counts here are projections.

## Indexing and precision

The [native implementation](gfn_discovery_lift_radix.cpp)
packs the two halves of the signed array as real and
imaginary parts. This identifies $X^m$ with $i$, giving
$X^{2m}=-1$. With $b$ nodes and centered root index r the
parent has

$$
 X^{m/b}=\exp(2\pi i (r+1/4)/b),\qquad
 w=\exp(\pi i(4r+1)/(8b)).
$$

Use the four children $w i^j$ as values of $X^{m/(4b)}$.
Their indices at the next level are $r+bj$ centered
modulo $4b$. The [replay](gfn_discovery_lift_radix.py)
derives the two rotation tables for $w,w^2$ from the
[binary64 reference](gfn_discovery_real_lift.py). For
negative r, multiplying the stored w by $-i$ and negating
its square remove the extra quarter turn. A shear stores
$\sin\theta/(1+\cos\theta)$ and $\sin\theta$ for each
angle. A rotation then needs three dependent FMAs.
For the direct terminal use $t=(w^2)^2$ from binary64.
Only the final tables are converted to binary32.

Shifting the forward digits by −1 and the inverse digits
by −2 cancels in the square. On the direct path the
forward monomial shift has degree $-(m-4)/3$ and the
inverse contributes $2(m-4)/3$. The
[direct terminal](gfn_discovery_lift_radix_cost.md#direct-terminal)
can therefore apply the signed predecessor J directly by
multiplying by X modulo $X^4-t$. A sign error would turn
the wrapped coefficient of $(1-X^{31}/2)^2 X$ at length
32 from +1 to −1. The control also requires a mismatch
if the entire shift is omitted.

Use signed integers in units of $2^{-31}$, clipping
the positive endpoint. Convert directly to floating
point. The unnormalized inverse multiplies the answer by
$m$ or $m/4$ with the direct terminal. To round the result
in units of $2^{-17}$ multiply by $2^{-45}$ divided by
that inverse gain. The final scaled inverse builds this
factor into three ordinary rotations, leaving two real
multiplies on the remaining pair. It costs 30 results in
place of 25 plus eight separate scales. One nearest-integer
conversion per output is assumed on device. A magnitude
at or above $2^{30}$ before conversion triggers fallback
in the model. An all-ones array of length 32,768 triggers
this guard in the replay.

### Range

An initial complex value has norm at most
$\sqrt2\,2^{31}$. Allow a factor 1.001 over a four-way
sum of input norms per stage. To see the slack, put
$u=2^{-24}$. At these unit rotations $|\tan(\theta/2)|$
and $|\sin\theta|$ are at most one. Bounding each rounded
constant error by $2u$, and rounding each of the three
shears at $u$ times the magnitude, gives at most
$5u,12u,24u$ times the input norm in the three successive
updated coordinates by the triangle inequality. Ordinary
rotation uses two products per component with a final
sum, costing less than $12u$ times the input norm in
error. The two layers of sums still fit 1.001. Absolute
subnormal terms can be covered by adding $2^{-100}$
at each stage. The final scale only decreases the range.

The full forward maximum is below $2^{52}$ and the
square below $2^{104}$ using the unrounded bound
$\sqrt2\,2^{51}(1.001)^{10}$ before squaring. With a
direct terminal the input bound is four times smaller
and four products contribute to each answer. Even
charging a factor two for all product and accumulation
rounding there leaves the result below $2^{104}$.
The inverse contributes at most $2^{20}(1.001)^{10}$.
An intermediate shear coordinate has magnitude at most
four times its input norm, so even the loose $2^{127}$
bound fits binary32. These are range bounds. Decision
accuracy is assessed separately.

## Arithmetic replay

The five schedules covered 95,480 real output comparisons
at lengths 8, 32, 128, 512 and 2,048. Direct integer
convolution on dyadic inputs gave a maximum absolute
difference of .0008544921875. Signed unit impulses and
alternating endpoint vectors matched after rounding to
integers. The scaled J schedule then passed 32 seeds
and 192 connected squares, 17,920 words at lengths 32
and 128. It reused the emitted feedback and retained
images, with both multipliers and both representative
conventions at each plan and field. Both wrapped rules
matched the old representatives in 35,840 comparisons.
The runs checked the carry, emitted digits, full fields,
retained branch and exact modular powering.

At length $2^{21}$ compare the shifted quantized estimate
with the [certified binary64 square](gfn_discovery_real_lift.md#error-of-the-real-square)
of the original normalized digits. Use the
[quarter inequalities](gfn_discovery_lift_quarters.md#physical-panels)
at A = 1,102,053,377 and B = 1,092,616,193. Allow
$1.59\cdot10^{-8}$ for the reference and ten signed
word units for the earlier decoder. For the two wrapped
predictors replace the fixed-point contribution to the
projected bound by 1/7 on both plans. This overcharges
output quantization already in the measurement.

The original exponents are 183,513,684 and 214,760,847.
The [new 484 control](gfn_discovery_lift_blocks.py) gives
156,871,831 from its first 28 significant bits. All three
prefix conversions check the streamed value modulo
$2^{61}-1$. Each panel starts from an exact prefix and a
fresh signed expansion. These trials measure one square
per expansion. The short connected checks exercise the
approximate feedback path separately.

| Scaled J input | Peak raw error | Peak A | Peak B |
| --- | ---: | ---: | ---: |
| Independent half signs | .000732422 | .814822 | .826727 |
| Difference of uniforms | .000453926 | .525309 | .538958 |
| 484 redraw | .000397544 | .375000 | .387828 |
| 484 balanced | .000209936 | .196206 | .193298 |
| 538 redraw | .000500908 | .516327 | .516221 |
| 538 balanced | .000237563 | .246690 | .263312 |
| Padded 484 redraw | .000346086 | .329081 | .320900 |
| Padded 484 balanced | .000170473 | .152985 | .166573 |
| Coherent .073 at 538 | .002498254 | 2.360285 | 2.199767 |

All five variants cleared both random controls and all
six witness panels with the earlier bound. Both wrapped
predictors passed the scaled J prefix inequalities.
At 538 the .073 wave had energy .0026645 per word and a
peak raw square of 5,587.861504 within the guard. Every
variant had forced mistakes. On scaled J, the original
decoder has at least 144,934 and 103,455 incorrect
decisions on A and B respectively. With the wider 1/7
allowance the lower counts are 82,900 and 56,881. The
largest guaranteed error masses per folded group are then
470 and 635 at widths 1,024 and 2,048. At least 322 and
64 incorrect quartets respectively still fit within the
.75 residual cutoff on every coordinate. Other groups
can flag the input. This stress case refutes relying on
a local threshold alone. It gives no frequency for such
events during an actual search.

## Cost and decision

Use the [paired tile](gfn_discovery_lift_radix_cost.md)
with scalar external feedback. Charge 4 external,
1 internal global, 3 shared and 52/64 root transfers
plus 9/64 barriers per real word. For the scaled J
transform the arithmetic count is $(17\cdot25+30+52)/8=63.375$. Add both conversions. Compare to 113.702224
using the [298-span check](gfn_discovery_lift_blocks.md#when-the-arithmetic-could-win)
and identical recovery assumptions. Interpolate between
zero and one extra address operation to price the
[reused XORs](gfn_discovery_lift_radix_cost.md#address-charges)
at 7/16 per real. This layout reduces shared scratch to
32 KiB per block. The address count assumes directly
encodable offsets.

| Correction | Before address | With reused XORs | Room in modeled T4-years with XORs | Room with four extra ops total | Room with ten |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original 36 | 110.328125 | 110.765625 | 115.51 | −24.62 | −260.63 |
| Direct 31 | 105.328125 | 105.765625 | 312.19 | 172.06 | −63.96 |
| Shared 30 | 104.328125 | 104.765625 | 351.53 | 211.39 | −24.62 |

The last two columns replace the XOR allowance with
the stated total surcharge per real. The direct version
keeps the larger numerical margin at a cost of one
extra operation. The combined implementation still needs to
pay for base addresses, possible instruction expansion,
spills, guards and incident recovery. A separate
[split-radix experiment](gfn_discovery_lift_squeeze.md)
counts 62.166667 arithmetic results including signs.
Its memory layout and physical accuracy need their own
measurements.

The direct scenario has 7.9366 more operations before
break-even, about 0.334% of the delivery budget. Each
added operation per real costs 39.34 conditional T4-years
in this model. At 320 GB/s even the optimistic 0.286 ms
budget per step funds only about 87.3 MiB of traffic,
less than the 90 MiB uncached request estimate.
Next quantify physical traffic and guard overhead on
the complete connected path, including recovery on
clustered failures. Keep the independent proof and the
93,490.705158 conditional T4-year estimate.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_lift_radix.py
~~~

On one low-priority M4 thread the combined run used
58.81 CPU / 59.70 wall seconds and 895,811,584 peak
resident bytes. The first control used an unsupported
length for the overflow test. Repeating with twice a
power of four exercised the guard. Pilots, including
the original full replay and separate checks of the
wrapped predictors, are extra. No accelerator or new
candidate labels.
