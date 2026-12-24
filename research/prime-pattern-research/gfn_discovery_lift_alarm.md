# Whole-step alarms on a connected quarter prediction

## Protocol · December 23, 2026

The [scaled J replay](gfn_discovery_lift_radix.md) used
separate input panels at physical size. Test real feedback,
a complete integer reference and two different alarms at
$n=2^{21}$. Use the 31-operation direct predictor with
the even cofactor. Use the actual signed Montgomery
transfer on centered inverse words. Require agreement
of every emitted residue, signed wrap, parity and the
31-bit normalization with exact arithmetic in small rings.
Check full transforms against integer convolution there.
Require the [folded identity](gfn_discovery_lift_folded.md)
at every connected step, including after restoration.
Use the corrected full q plane, since the provisional
plane can change the check at the next step.

* At 538 use the .073 coherent control, the earlier
  period 262,144 test with amplitude .625, and half signs.
  Embed each frozen dyadic numerator m as the integer
  digit $m\lfloor C/2^{25}\rfloor$. Use both q fields
  on the wave. For B follow it through two more squares
  using the actual outgoing fields and signed approximation.
  Also run two consecutive updates from the padded 484
  prefix at B. Use seed 20261223061. No new prime labels.
* At each step compare the error from a direct q image
  with the discrepancy from a folded square of the input.
  Test both the two-unit and three-unit widths. Use a
  nonzero syndrome only as a global alarm. Test global
  cutoffs 5/8, 3/4, 7/8, 15/16 and 31/32 on the residual
  already present in the integer product. Count missed
  whole steps, quiet bad quartets and triggered clean
  inputs. Include a deliberate weight-five alias. Keep
  the arbitrary-error endpoint check.
* Rerun from the same input and draws on any folded
  discrepancy. Measure full and restored output equality.
  Reject the implementation on an incorrect accepted or
  recovered pilot. Keep all negative examples. Price
  the scalar guard and the restore frequency including
  a full-step replay. Contrast the compact denominator
  with that of the timed B transform and check measured
  versus budgeted bandwidth. Use one low-priority CPU
  thread, with no hardware allocation.

### Additional control after the first connected replay

Both fields detected the coherent input. At B the
padded 484 prefix and next step had residual peaks
below .44. On the first step deliberately perturb the
quantized real estimates by the image of a weight-five
error replicated in all 1,024 projection groups. Use
the [new ninth-power root](gfn_discovery_lift_strips.md)
as the target. Check whether the true 31-bit prediction
realizes the requested error, which other roots detect it,
whether all five whole-step thresholds miss it and whether
it changes the next represented integer. This is an injected
fault. Keep the original clean path for the following step.

## Results

On eight physical updates the [CPU replay](gfn_discovery_lift_alarm.py)
flagged both coherent waves, recovered both, and produced the
same 184,549,376 field words as the full-q path. Six other
updates were clean. An injected error passed both the selected
fold and all five scalar thresholds and changed the represented
integer. A passing fold alone cannot certify a step.

| Input | Field | Multiplier | Wrong decisions | Nonzero groups at wide fold | Peak residual / H |
| --- | --- | ---: | ---: | ---: | ---: |
| 538 wave | A | 1 | 171,492 | 1,955 / 2,048 | .9999999 |
| 538 wave | B | 1 | 126,047 | 991 / 1,024 | .9999983 |
| B recovered first successor | B | 3 | 0 | 0 | .5519550 |
| B recovered second successor | B | 1 | 0 | 0 | .5486829 |
| 538 many frequencies | B | 1 | 0 | 0 | .9193883 |
| 538 half signs | B | 1 | 0 | 0 | .8934131 |
| 484 padded first | B | 3 | 0 | 0 | .3148628 |
| 484 padded second | B | 3 | 0 | 0 | .4311928 |

A uses q = 1,102,053,377 with widths 1,024 and 128.
B uses q = 1,092,616,193 with widths 2,048 and 64.
The largest wide group masses on the two waves were 550 and
901. The two padded steps start from the signed representation
at exponent 156,871,831. Successors take all eleven planes,
the parity and the approximate 31-bit normalization from the
previous accepted state. The two alternate representations
agreed on carries and parity and differed by at most $2^{-31}$
in the normalized feedback.

### Reference and restoration

The [integer transform](gfn_discovery_lift_alarm.cpp) uses
the [existing root convention](gfn_dither_ntt.h), stops at
eight coefficients, and finishes with unsigned integer
convolution. It accepts a full input or one subtree. At
length 128 the driver compared all raw field squares with
integer convolution on both plans and both q choices. It
reconstructed the integer digits and checked modular powering
at multipliers 1 and 3, eight updates in total. At physical
length the comparison isolates the omitted q branches.
Both sides share the other ten fields and the transfer and
emission code. The run covers short segments of the power.

Use the [even q weight](gfn_discovery_lift_lazy.md) $2U=2T/q$,
the [direct dot](gfn_discovery_lift_recode.md) s, $H=2^{31}$,
$R=2H$, $P=(D-W)/T$ and the signed translation $2h$ from the
[quarter representation](gfn_discovery_lift_quarters.md).
The full transfer minus the provisional one gives the class

$$
\delta\equiv q(P-\beta+2h)/2\pmod q.
$$

Indeed $D-W$ and $T\beta$ have the same parity, and changing
the q word by one changes W by $2U$. Select the representative
closest to $qs/R$. In these runs the raw real-square error
allowance was below .1, including $1.59\cdot10^{-8}+n(8.1\cdot10^{-9})$
for the reference and incoming feedback. Dividing by
$\lambda=T/(dC)\ge5450$ and adding the dot error below $51/H$
gives less than .01 in units of H. The replay also checks
$|R\delta-qs|<Hq/100$ directly. Thus this choice is unambiguous.
With $FG=q$, the code checks $b^*=G\delta/q$ is integral,
sets $b=\operatorname{round}(Gs/R)$ and verifies $Fb-\delta=F(b-b^*)$.

Each measured group discrepancy equals the projection of
$e=b-b^*$ by the [folded identity](gfn_discovery_lift_folded.md).
On a nonzero result recompute q from the original input,
preserve the same rounding draws and finish the full correction
before emitting any output. A multiple of q between exact
representatives shifts the signed level by twice the opposite
multiple. Check this equality before comparing the carries.
The next check needs the corrected q input even on branches
which the primary square omits.

### Which errors escape

Let $u=(Gs+H)\bmod R$, and take $g=H(1-\tau)$. Then
$(u+g)\bmod R\le2g$ tests distance at least $\tau H$ from
the nearest multiple of R. Every scalar setting triggered
on both waves. At 3/4 there were still 5,364 and 4,391 bad
quartets with no local warning. At 5/8, 3/4 and 7/8 the
many-frequency and half-sign controls each triggered a
whole-step replay. At 15/16 and 31/32 all six clean updates
passed. These are chosen inputs and give no frequency estimate
for a campaign.

For a deliberate failure use the ninth-power B root at
width 2,048. Repeat one signed weight-five pattern in all
1,024 groups. Perturb the real estimate by $2\lambda Fe/q$
rounded on the $2^{-17}$ grid, at most 299 steps. The direct
integer calculation still selected the original exact correction.
The actual predictor produced precisely the requested 5,120
wrong decisions. The peak stayed .3148628. The selected fold
gave zero, the original B root detected all 1,024 groups,
and both width-64 roots detected 5,120 groups.

The damaged output changed 192,409 field words. Its D
difference is $2U(Fe+q\Delta L/2)$ with the signed level
change $\Delta L$ even. The vector in parentheses had 20,480
nonzero entries with magnitude below $C/2$. Its base-C
evaluation is nonzero by its lowest nonzero digit and has
magnitude below $C^N+1$ by the geometric sum. The factor
$2Uad$ is a unit modulo $C^N+1$ since $d\mid C$, N is even,
$a\in\{1,3\}$ and each prime of U was checked directly.
The carries telescope. Thus a genuine change survives reduction.
The injection was constructed after selecting the root. Keep
the [independent endpoint check](gfn_discovery_lift_blocks.md).

### Budget and replay

The [traffic count](gfn_discovery_lift_traffic.md) and
[recovery price](gfn_discovery_lift_alarm_price.md) leave
11.596 microseconds per eligible step in the pooled B model.
Using it entirely for full replays permits a .33560% trigger
rate. Actual device traffic, occupancy, recovery and sustained
throughput still need measurement. Keep the conditional campaign
estimate.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_lift_alarm.py
~~~

One low-priority M4 thread used 26.30 CPU / 26.94 wall seconds
with 1,362,051,072 peak resident bytes. Earlier physical runs
used 24.82 / 25.07 and 25.48 / 26.17 seconds. No GPU or new
candidate outcomes.
