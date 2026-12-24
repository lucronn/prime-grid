# How much of one field can a single-precision square replace?

## Protocol · December 23, 2026

The [binary64 predictor](gfn_discovery_real_lift.md) was too
expensive on T4. Test the binary32 network on the original
eleven-field plan with three quarters of one field removed.
Keep the low parity bit and one quartic branch in q, giving
an integer correction via the adjoint of the retained factor.
Try $q=1102053377$ for its small adjoint row sum and
$q=1092616193$ for its k equal to one at both public
fixtures. Freeze the first eighth root returned by the
existing inventory. Compare a whole deleted field, three
quarters, and two quarters. The earlier half-sign panel
had maximum scalar error .000855. Use fresh panels here.

* Test every coefficient at $n=2^{21}$ on independent
  half signs and the difference of two uniform fractions.
  Include a deliberately coherent, small-amplitude wave
  within the same energy and raw guards. Measure projected
  errors, incorrect integer decisions, distance to the
  nearest parity-compatible integer, ambiguity under a
  residual cutoff and the maximum number of bad decisions
  per folded block. Use the guard ratio 5450. Include the
  full guard when translating to the carry. Reject blind
  rounding if any legal example fails. Reject a proposed
  residual-only fallback if a wrong decision escapes.
* As a separate check, build two dense, exact witness
  prefixes after 27 steps at d = 484 and 538, before the
  first large modular division. Use fresh seeded interior
  redraws and compare with nearest signed digits of the
  same true value. Price these under the actual field
  products. Compare all real transforms to the previous
  binary64 certificate, with independent integer checks
  of the signed-square convention. Distinguish exact
  digits and projected decisions from oracle information.
  Keep prime labels sealed. No GPU work.
* For reduced rings feed all the way through the existing
  binary projection using only predicted real squares,
  retained residues and parity. Try a single signed 32-bit
  estimate of the lift modulo two, followed by two short
  integer dot products. Prove a sufficient error margin
  including fixed-point rounding, wrap, feedback and
  conversion. Inject near-threshold and incorrect estimates.
  Verify the emitted residues against direct modular
  powering, including the predecessor sign. Charge the
  operations against the gross deletion. Require matched
  device and campaign evidence to change the estimate.

### Additional controls after the first pass

The 484 prefix fits before reduction. At 538 the 28-bit
exponent prefix already needs a modular division. The first
replay stopped at that size assertion. Use the exact
quotient there and retain the same step count. The first
wave gave incorrect decisions but none beyond the .75
residual cutoff by the conservative test. Try frequencies
1, 3, 17, 513 and 65,537 at amplitude .073 and phases
zero and .43, stopping at the first certified escape for
both fields at the actual 538 ratio. Report the worst
example as an adversarial test only.

### Stronger decoder controls

The coherent amplitude .073 broke local rounding on both
fields. Check the entire four-word fallback unit at the
same .75 cutoff and try the sharper 181-wide decoder.
For the latter certify wrong answers by a displacement
of twice one signed rotation of the minimizing vector,
allowing for the entire reference and projection error.
These are sufficient counts. Keep global triggering and
earlier random controls separate.

## What passed

One retained quarter sufficed at all 2,097,152 positions on
each of four **standalone** witness panels. Each uses the
exact residue after 27 mixed updates, represented in two ways.
The test starts the prediction with a fresh conversion of
the signed digits. A legal coherent input defeats that same
rule and its local residual check. A single whole-field
omission fails even on the witness panels. The separate
[input collision](gfn_discovery_lift_inputs.md) proves that
even perfect processing of binary32 inputs can lose information
when an entire field is dropped.

## A signed word for the missing data

Write $C=dS$, $T$ the original six fixed primes multiplied
together, $Q=ST$, $\lambda=Q/C^2$. In the [usual carry](gfn_discovery_parity_grid.md#arithmetic-and-restart-checks)
keep all five S fields, five intact T fields and one branch
at $\rho$ of q in T. Spread the q square with the inverse
four-point map setting the other three evaluations to zero.
The original two Montgomery transfers then give

$$
 r=\sum u_i P_i,\quad D=dr+J(c-r)/S,\quad W=\sum v_i V_i,
 \qquad P=(D-W)/T,
$$

where c is the raw square, J the signed shift and $P_i,V_i$
the original odd cofactors. The six v words use the
provisional q value. The difference $D-W$ vanishes at
every retained observation. This includes $\rho$ since J
commutes with reduction at $Y=X^{n/4}=\rho$.

Take $F(\rho)=0$, $FG=q$ as in the [quartic analysis](gfn_discovery_lift_geometry.md).
Then G vanishes at the other three q roots, so $GP$ is
integral. Write $\beta=(D-W)\bmod2$ word by word. This
uses the incoming bit and XOR of the six provisional v bits.
Since T is odd, $G(P-\beta)$ is an **even** integer vector.
Parity can enter the prediction directly in its high bit.

Let $H=2^{31}$, $R=2H$, and $y$ be the predicted $c/C^2$.
Use twelve signed words, the first being $J$ applied to
$\operatorname{round}(2^{17}y)$, followed by the five u
and six v entries. Their weights are

$$
 H/(2^{17}\lambda),\qquad H dP_i/T,\qquad -H V_i/T.
$$

For each weight w precompute $a=\operatorname{round}(w)$
and $b=\operatorname{round}(R(w-a))$. Form

$$
 s=\left[6+H\beta+\sum_i
   \left(a_i x_i+\lfloor b_i x_i/R\rfloor\right)\right]_R
$$

with centered signed low-word wrap. Here $x_i$ are the
twelve inputs to the dot. All have magnitude below $2^{30}$
on the tested panels. Require this range or fall back.
The five u top weights vanish. Apart from the error in y,
this represents $H(P-\beta)$ modulo R within ten units.
Indeed the twelve floors with the bias cost at most six,
weight rounding costs $12/8$, input quantization costs
$H/(2^{18}\cdot5450)$, and the omitted $Jr/(ST)$ costs
at most $65H/T$. The sum is below 9.004.

Choose an integer translation h so s estimates
$H(P-\beta+2h)$. If

$$
 \left\|GJ(y-c/C^2)/\lambda\right\|_\infty
     +10\|G\|_1/H < 1 ,
$$

then $B=2\operatorname{round}(Gs/R)=G(P-\beta+2h)$
exactly. The first dot fits signed 64 bits. For the next
dot, only low 32 bits are needed since
$FB=q(P-\beta+2h)$ and $|s_i|\le H$ give a final
magnitude below $1.001q$ under the tested scalar errors.
In fact even for incorrect decisions the discrepancy from
$q s/H$ is at most $\|F\|_1$. Add $FB/k_q$ modulo q to
the provisional q word and center, where $V_q=k_q T/q$.
At $k_q=3$ use $q=-1\bmod3$ and add a centered multiple
of q before division. This restores the D residues.
The original parity rule chooses the integer level.

At ratio 5450 a sufficient scalar error bound is .0006620211
for q = 1,102,053,377 and .0006206826 for q = 1,092,616,193.
The projected criterion can succeed outside these numbers.
The wider [box decoder](gfn_discovery_lift_geometry.md)
uses a different rule and observation calculation.

## Feeding the next prediction

The earlier 24-bit split allowed too much uncertainty for
a real prediction. Use a 31-bit split of
$\operatorname{round}(H^2 aV_i/C)$ for $a=1,3$. Let t
and b denote the two signed dots, $\mu=aT/C$, L the
integer level, $m=\operatorname{round}(\mu)$ and
$f=\operatorname{round}(H(\mu-m))$. The checked code uses

$$
 z=t+\left\lfloor (b+\mathrm{draw}\,2^{46})/H\right\rfloor+Lf,
 \qquad h=Lm+\lfloor z/H\rfloor.
$$

The normalized output is $((z\bmod H)-2^{15}\mathrm{draw})/H$.
The exact emitted digit is $aD-Ch+Jh$. The discrepancy
before binary32 conversion is at most

$$
 4140000000/(2H^2)+13/(2H)+1/H+10800829/C < 4\cdot10^{-9}.
$$

The [replay](gfn_discovery_lift_quarters.py) derives the
690 million v bound from the signed transfer using the
variable inverse limits. The total absolute input mass
fits R even with both carry terms. The low dot with the
largest draw fits signed 64 bits. For the level, truncating
the high dot at H incurs at most
$1+4140000000/(2H)+4140000000/(2H^2)$ in units before
division by $\mu$. Rounding $2^{48}/\mu$ contributes
at most the truncated magnitude divided by $2^{49}$.
Together with $|D|/T<.9951$ this leaves an error below
one, so parity chooses between the adjacent levels.
The normalization error also fits the original midpoint
allowance. Its effect on the following FFT must be included
in any bound on y. A pessimistic difference-of-squares
bound at energy $.26n$ alone allows over .008 in the
raw convolution for a $4\cdot10^{-9}$ input perturbation.

At lengths 8, 32 and 64 both plans, both q values, both
inverse conventions and both binary multipliers passed 48
seeds and 288 connected squares, 11,648 words. Incoming
normalized values and scaled residues were reused. Every
answer matched integer powering. The 48 signed perturbations
at .9 of the projected threshold passed. At 1.1 all failed,
as did all reversed predecessor signs.

## Physical panels

Take the leading 28 exponent bits E. Write
$3^E=j(C^n+1)+dZ+r$, $0\le r<d$. The signed digits of
$Z-rS X^{n-1}$ represent the witness scaled by $1/d$.
Here $E=183513684$, $r=81$, $j=0$ for 484 and
$E=214760847$, $r=485$, $j>0$ for 538. Independent modular
powering modulo $2^{61}-1$ verified each streamed residue.
Subtract $(C-J)h$ with h from fresh seeded midpoint floors
or nearest rounding. These are legal representations at
one step. Their draws and later trajectory need separate
validation.

The physical reference uses the [binary64 bound](gfn_discovery_real_lift.md#error-of-the-real-square)
at energy below .26n, rounded up to $1.59\cdot10^{-8}$.
Signed half inputs also received four independent direct
convolution checks. For each test the binary32 predictor
starts with the rounded normalized digits. Dyadic controls
use nearest integer digits at the chosen C, a discrepancy
at most $1/(2C)$ and invisible at binary64 for these inputs.
The 5450 rows are sensitivities at the lowest allowed ratio.
The two witness ratios and the .073 wave use actual plans.

The table gives peak raw absolute error and peak projected
absolute error before uncertainty. Columns A and B use
$q=1102053377$ and $1092616193$, respectively. The last
column gives intervals for the count of wrong adjoint
decisions, allowing the reference and fixed-point errors.

| Input | Raw | A | B | Wrong A / B |
| --- | ---: | ---: | ---: | --- |
| Random half signs | .00079346 | .935854 | .900996 | 0 / 0 |
| Difference of uniforms | .00059231 | .651105 | .712259 | 0 / 0 |
| 484 midpoint | .00049968 | .454406 | .458819 | 0 / 0 |
| 484 balanced | .00024465 | .228671 | .222586 | 0 / 0 |
| 538 midpoint | .00065225 | .723586 | .679534 | 0 / 0 |
| 538 balanced | .00030090 | .319324 | .331593 | 0 / 0 |
| Wave .0625 at 5450 | .00118897 | 1.157588 | 1.097279 | 10–34 / 2–17 |
| Wave .0625 at 538 | .00118897 | 1.115572 | 1.057452 | 3–21 / 2–6 |
| Wave .073 at 538 | .00235236 | 2.177944 | 2.076262 | 15,743–24,262 / 9,974–17,009 |

For measured projected magnitude t use
$e=\|G\|_1(1.59\cdot10^{-8}/\lambda+10/H)+10^{-9}$.
The integer error weight lies between
$\max(0,\lfloor(t+1-e)/2\rfloor)$ and
$\lfloor(t+1+e)/2\rfloor$. The slack covers the
binary64 arithmetic of this comparison. At the .073 wave
the largest guaranteed group weights are at least 155
and 151 in the two [two-error check](gfn_discovery_lift_syndrome.md)
layouts. Even with widths 128 and 64 the corresponding
figures are 48 and 31. A .75 residual cutoff misses at
least 431 and 85 incorrect four-word blocks when every
coordinate in the block has to pass. Other parts of this
same panel trigger, permitting a global fallback.

For A, the 181-wide rule gives a second explicit test.
Whenever the four prediction errors in lift units are
within 181 of twice a signed rotation of F, that alternative
fits the box and the correct point cannot also fit. Subtract
the full uncertainty before counting. The .073 wave forces
at least 27,870 incorrect boxes, including 3,153 within
three quarters of the permitted radius. This is a stress
example chosen after seeing the first wave.

With no retained q branch, parity rounding of the ideal
lift with the same single-precision prediction misses at
least 1,990,820 positions on the 484 redraw and 2,020,435
on the 538 redraw for the two q choices. These counts
grant exact projection after the FFT. Keeping two branches
instead lets the product of the other two factors replace G.
Its error bound stayed below .021 on all panels in the
table, but the deletion funds only 78.6875 operations
per coefficient.

## Price and decision

The proportional budget for deleting three quarters is
118.03125 lane instructions per coefficient. Grant just
one operation per signed high multiply-add and per wide
accumulation. The displayed implementation costs 12 high
terms, seven ordinary terms, three ternary XORs, four
terms each for G and F, and six lane exchanges for the
two four-way products. This is 36 on a direct shuffle
layout. Adding the 83-operation packed real network gives
119 before centering, correction, conversion, memory,
verification or retries. An estimated 73-operation radix
four would leave 9.03125 operations, below either direct
projection price of 12.14 or 12.28 for a sparse check.
Those are static sensitivities. Alternative sharing,
overlap or layouts change the comparison.

Retire this direct serial schedule. The [frequency test](gfn_discovery_lift_modes.md)
checks whether a cheap early decision can protect other
schedules. No matched device or campaign gain follows.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_lift_quarters.py
~~~

The main M4 pass used 35.86 CPU / 36.13 wall seconds,
912,130,048 peak resident bytes on one low-priority thread.
This timing precedes the extra box and grouped residual
counts. The additional stress check took 1.97 CPU / 2.23
wall seconds. Pilots and the publication replay were extra.
