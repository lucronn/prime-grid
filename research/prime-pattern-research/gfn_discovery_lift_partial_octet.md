# Can the real predictor skip a quarter of its square?

## Protocol · December 23, 2026

Use the [signed predecessor](gfn_discovery_lift_radix.md) at
length $2^{21}$ with the original 484 and 538 controls. Keep half
of one modular field and three of four packed complex children.
Omit the child $Y=e^{i\pi/8}$ for $Y=X^{n/8}$. In the octet basis
use the unit $(19,18,-31,-11,0,11,31,-18)$ chosen from the
coefficient guard before the physical replay. Use $A>B>0$,
$A^2+B^2=q$, and keep the two roots annihilated by $A+B Y^4$
for both published q choices. Compare with a complete real square
using the same half-field correction and the original scaled
butterflies. All controls use already released inputs.

* Check direct short squares against a separate cosine projection,
  connected transfers on 32 and 128 words under both representative
  choices, both multipliers, extreme seeds and a deliberate wrong
  correction. Check the exact modular state after each step.
* At full length use the [prior seed](gfn_discovery_lift_radix.py)
  for half signs and triangular inputs at ratio 5450. Use the
  .073 cosine rounded to the same binary grid at frequencies
  1, 3, 5 and 7 at the 538 ratio. Check the two signed expansions
  of each of the three original power prefixes. Use the existing
  independent binary64 reference, its uncertainty, ten fixed-point
  units and allowance for arithmetic in the margin calculation.
  Report forced and possible wrong roundings and whether entire
  bad octets escape a .75 residual test. Check extrema with exact
  rationals. Require the signed output guard and strictly positive
  decoding margin on every input for an unconditional trial pass.
* Compare with the gross half-field instruction budget. Charge the
  real arithmetic, conversions, predictor and both integer products.
  Reject this schedule as a saving if it loses even before traffic
  or if it needs unpriced recovery. Separate physical arithmetic
  results from candidate yield and hardware timing. One low-priority
  CPU thread. Leave later screening cuts and terminal labels sealed.

## Result

The pruned transform passed the six prefix panels. A wave in
the first retained frequency pair forced at least **25 wrong
roundings** for each field. Even with a cheaper outer butterfly
and free modular rescaling, the proposed arithmetic costs 84.5
modeled operations per word against 78.6875 saved. Retire
this schedule.

## Exact reconstruction conditional on the rounding test

Use $C=dS$, $\lambda=ST/C^2$, $H=2^{31}$ and $R=2H$.
In the ring $Y^8=-1$ put

$$
 F=A+B Y^4,\qquad G=A-B Y^4,\qquad K=VG,\qquad L=V^{-1}F .
$$

Here V is the proposed unit and its inverse coefficients are
$(34603,31969,24468,13242,0,-13242,-24468,-31969)$.
Direct integer multiplication gives $VV^{-1}=1$ and $KL=q$.
The retained modular evaluations are the two roots of
$A+B\rho^2=0$ among the four roots of $\rho^4=-1$, where
$\rho=Y^2$. These account for four of the eight Y roots.
Spread the two retained evaluations by the inverse four-point
map with the other two evaluations zeroed.

Keep the [twelve weights and parity](gfn_discovery_lift_quarters.md#a-signed-word-for-the-missing-data).
Let $c$ be the raw square and J the signed predecessor shift.
With $r=\sum u_i P_i$, $D=dr+J(c-r)/S$, $W=\sum v_i V_i$,
$P=(D-W)/T$ and $\beta=(D-W)\bmod 2$, the difference
$D-W$ vanishes on all retained observations. G vanishes on
the other two q branches, so $KP$ is integral. Odd T gives
$K(P-\beta)$ even. If y estimates $Jc/C^2$ including the
shift, the sufficient condition is

$$
 \|K(y-Jc/C^2)/\lambda\|_\infty + 10\|K\|_1/H < 1 .
$$

Then the centered predictor s, which includes the error in y,
gives $b=\operatorname{round}(Ks/R)=K(P-\beta+2h)/2$
for its integer translation h. Thus $\Delta=Lb=q(P-\beta+2h)/2$.
Add $2\Delta/k_q$ modulo q to the provisional q word with
$V_q=k_q T/q$ and center the result before ordinary emission.

On a correct decision the accepted input and output guards give

$$
 |\Delta_i|\le(q/2)(1+.995+8192/5450+10/H)<2^{31}.
$$

Accumulate L times b with low 32-bit products and extract
the signed result **before** doubling. Because $G\Delta=0$
modulo q, $\Delta_{i+4}=B\Delta_i/A$ modulo q for $0\le i<4$.
One low dot supplies two change values by two constant
Montgomery multiplications. Outside the rounding condition
the bound $(q+\|L\|_1)/2$ exceeds the signed limit. A failed
rounding can therefore require a separate check and replay.
The predictor also needs a conversion guard. The projection
alone has maximum row sum about 1.756835, so the raw guard
does not guarantee the 8,192 limit.

| Field | A | B | Sum of absolute K weights | Sum of absolute L weights | Correct signed cap |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1,102,053,377 | 33,196 | 281 | 4,619,583 | 5,784,532,799 | 1,927,557,077 |
| 1,092,616,193 | 32,767 | 4,352 | 4,637,301 | 5,850,772,343 | 1,911,050,880 |

## Where the errors concentrate

Let $E_{ij}=\cos((i-j)\pi/8)/4$. Omitting the conjugate
pair applies $I-E$ to the ideal shifted square. For the
unconstrained raw box the worst omitted contribution after
correction is $.995\|KE\|_\infty$, with K acting by
negacyclic multiplication. It equals .30043051 and .30387078
respectively. An independent disk of radius e in each
retained unnormalized complex evaluation adds at most

$$
 {e\over4\lambda}\sum_{j=3,5,7}|K(e^{ij\pi/8})|.
$$

Including the ten fixed-point units, the conservative
ceilings for e at ratio 5450 are .00253913 and .00253683.
These are evaluation errors. A raw coefficient error is a
different measurement. The first field's magnitudes at
frequencies 1, 3, 5 and 7 are about .240, 3,218,221,
954,043 and 1,649,278. The small omitted response comes
with uneven amplification across the retained modes.

The [native replay](gfn_discovery_lift_radix.cpp) skips all
inner stages and terminal work on the first packed child
and zeros that child for the final inverse. The first and
last stages still use the original full butterflies. The
[Python checks](gfn_discovery_lift_partial_octet.py) compare
with direct integer squares projected by the separate cosine
matrix on 19,040 short words. Worst error was .00007053.
Across 192 connected short squares and their seeds, 17,920
output words passed direct modular checks. The independent
integer oracle detected 2,240 perturbed decisions passed
through the same low products. It has access to the true
answer and is unavailable as a cheap production check.

At full length, the table gives the largest projected error
including uncertainty. Values below one certify every rounding
on that panel under the predictor bounds. The complete real
control keeps the same two q roots and uses G directly.
The wave inputs use the 538 ratio, approximately 5655.26.

| Input | Partial field 1 | Partial field 2 | Full real, worst of both |
| --- | ---: | ---: | ---: |
| Half signs | .258241 | .259211 | .004675 |
| Triangle | .199558 | .194950 | .002991 |
| Wave 1 | .258510 | .257576 | .015010 |
| Wave 3 | 1.248009 | 1.227492 | .013805 |
| Wave 5 | .434467 | .425657 | .011536 |
| Wave 7 | .724403 | .752091 | .014548 |
| 484 redraw | .137860 | .138604 | .002175 |
| 484 balanced | .079109 | .078755 | .001194 |
| 538 redraw | .178001 | .181645 | .003225 |
| 538 balanced | .105812 | .104050 | .001547 |
| Padded redraw | .121849 | .119353 | .001878 |
| Padded balanced | .070470 | .069950 | .001015 |

The [binary64 reference](gfn_discovery_real_lift.md#error-of-the-real-square)
has an error allowance of $1.59\cdot10^{-8}$. Add
$\|K\|_1(1.59\cdot10^{-8}/\lambda+10/H)+10^{-7}$ to the
measured peak. The last term covers the comparison dot. Even
using $8192+7000$ for the difference and 20 binary64 rounding
units on its weighted absolute sum gives less than $10^{-7}$
after division by 5450. The script checks each selected
extremum by exact rational arithmetic on the represented
values. A lower bound above one forces an incorrect rounding.
For wave 3 the counts were 25 forced and at most 65 possible
for field 1, 25 and 54 for field 2. No forced bad octet lay
entirely inside the .75 local threshold after uncertainty.
This gives no universal alarm guarantee. The full-length
trials are standalone predictions on 2,097,152 words each.
The signed pairs share three power prefixes, with exponents
183,513,684, 214,760,847 and 156,871,831.

## Cost and replay

On the [earlier operation scale](gfn_discovery_lift_radix_cost.md),
half a field gives $4096(641+591+1286)32/(2n)=78.6875$
visits per word. The three retained inner trees cost
$.75(16\cdot25+52)/8=42.375$. The full outer pair adds
$(25+30)/8$, giving 49.25 versus 63.375 for the complete
real transform. An optimistic outer pair saves two forward
and four inverse additions for a subtotal of 48.5. Add two
conversions, 12 high and seven ordinary products, three
parity operations, eight wide K products and four low L
products. This gives 84.5 under the favorable unit prices,
7.39% above the deleted part. Modular rescaling, centering,
communication, checks and recovery still cost extra.
These are schedule counts on the older controls. There is
no measured T4 improvement to transfer to the fourth-power
candidate pool.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project \
  --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 \
  --python 3.12 python -B gfn_discovery_lift_partial_octet.py
~~~

Use the optional flag `--short` to skip the physical panels.
On one low-priority M4 thread the combined replay used
52.26 CPU and 52.50 elapsed seconds, peak resident size
911,622,144 bytes. The original short radix and quarter
regressions used another 12.00 CPU and 12.10 elapsed
seconds. Pilots and replays are extra. No GPU was used.
