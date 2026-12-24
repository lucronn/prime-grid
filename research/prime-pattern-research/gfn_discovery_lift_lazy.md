# Can one carry replace the second quartic product?

## Protocol · December 23, 2026

Keep the [quarter lift](gfn_discovery_lift_quarters.md) on
the 484 and 538 plans with its two published q fields and
first retained roots. Write the correction in the basis
$U=T/q$ rather than $k_q U$. Try absorbing the correction
in the existing projection and emitting the next q input
directly from its provisional value. Test whether S emission
can use just the carry and retained observations. Check
whether a byte dot can replace the second quartic product,
including packing and reconstruction. Count changes under
the published lane model. Reject changes requiring wider
intermediates unless the extra operations are charged.

Use the previous signed guard and both inverse conventions,
both binary multipliers and reduced rings of lengths 8, 32
and 64. Seed 20261223481. Compare retained projections and
complete required field images with exact integer arithmetic.
Feed emitted values into subsequent squares. Check the
feedback error, carry, projected level, modular powering,
both wraps and signed input limits. Challenge any proposed
elimination with opposite lifts at the sharp box boundary
and with a deliberately omitted correction. Distinguish
raw lift ambiguity from actual connected squares. Keep
the previous predictor hypothesis explicit. One low-priority
host thread, no new labels or campaign repricing.

## What the even cofactor removes

Set $U=T/q$. Change the q cofactor from $kU$ to $2U$.
The q input scale for the next square stays the same.
For the current inverse multiply the four existing spread
constants $(4\rho^i)^{-1}$ and the five constants of the
q transfer row by $k/2\bmod q$. This produces the required
inverse words for the new denominator $2SU$, including when
$k=3$. The parity tag still goes through the first fixed
field. Omit the q word from the XORs for prediction and
level recovery. No changed root or additional multiplication
is needed when the spread already has four free weights.

Use $W=\sum V_i v_i$ with these new provisional words and
weights, $P=(D-W)/T$ and $\beta=(D-W)\bmod2$. As in the
[quarter derivation](gfn_discovery_lift_quarters.md#a-signed-word-for-the-missing-data),
$D-W$ vanishes at all five other T primes and at the one
retained q root. Thus $GP$ is integral and $G(P-\beta)$
is even. For signed estimate s, $H=2^{31}$, $R=2H$ and
the original sufficient error condition, we have

$$
b=\operatorname{round}(Gs/R)=G(P-\beta+2z)/2,\qquad
D=W+2U F b+T(\beta-2z).
$$

Here z is the integer translation of the prediction. Take
$v'_q=v_q+Fb$ directly as a signed word. Start the four
low multiply-adds with $v_q$ in the accumulator. This
eliminates the doubling of b, conversion by $k^{-1}$,
and modular centering of the correction and final word.
The level uses the original parity bit because $2U$ is
even. The term $2U F b$ disappears at $\rho$ and at every
other T prime. Thus the next retained q input can use
the provisional q word, even if all three other q
projections then differ from the true digit image.

### Signed bounds

Even when rounding fails, $|s_i|\le H$ and $FG=q$ give
$2\|Fb\|_\infty\le q+\|F\|_1$. Here $\|F\|_1$ is 237 or
251. The intermediate low multiply-adds may wrap, and
their final sum with $v_q$ fits a signed word. To sharpen
the provisional bound use $|\operatorname{center}(C,t)|$
in the second Montgomery product for each t in T. The
[replay](gfn_discovery_lift_lazy.py) evaluates the original
signed transfer limits with these constants and adds
$\lfloor(q+\|F\|_1)/2\rfloor$ to the q slot.

| d | q | Absolute corrected q word | Total absolute word bound |
| ---: | ---: | ---: | ---: |
| 484 | 1,102,053,377 | 1,144,833,410 | 4,122,828,730 |
| 484 | 1,092,616,193 | 1,217,112,034 | 4,118,110,145 |
| 538 | 1,102,053,377 | 1,131,103,510 | 4,113,471,400 |
| 538 | 1,092,616,193 | 1,158,542,008 | 4,108,752,815 |

The mass is below 4,140,000,000 and the absolute weighted
sum is below $10T$. The replay checks both paired high and
low weight additions individually and all centered emission
weights by their maximum. This restores the hypotheses of
the [31-bit feedback bound](gfn_discovery_lift_quarters.md#feeding-the-next-prediction)
including normalized error below $4\cdot10^{-9}$ conditional
on correct lift decisions. A wrong lift can pass the word
range check.

## When the carry distinguishes the correction

Fix the ten complete residue fields, one q evaluation,
parity, representative conventions and draws. Two different
possible D vectors then differ by $2Uw$ on at least one
quartet, where $w(\rho)=0\bmod q$. The signed predecessor
shift preserves the vanishing condition. The [sharp box
analysis](gfn_discovery_lift_geometry.md#why-the-threshold-is-sharp)
gives $\|w\|_\infty\ge m$, with $m=181$ or 168. If both
outputs use the same carries h, their common draw confines
the two approximate values of $aD/C$ at each position to
the same unit interval. Consequently

$$
2amU/C\le\|a(D-D')/C\|_\infty<1+8\cdot10^{-9}.
$$

At 484 for either multiplier and at 538 for $a=3$, the left
side exceeds 1.0035. Exact observations and known carries
therefore determine D uniquely on those cases. Computing
the carry itself and recovering D remain necessary.

At 538 with $a=1$ the following guarded eight-word raw
inputs share even the signed level. Choose the two signs
for the entire vector and use draw 32764 at every position.

$$
c_{2i}=S(1\pm Uw_i),\qquad c_{2i+1}=0,\quad 0\le i<4.
$$

| q | w | $mU/C$ | Common levels at odd positions |
| ---: | --- | ---: | --- |
| 1,102,053,377 | $(-181,-46,-5,-5)$ | .499701922918 | $(-2,-1,0,-2)$ |
| 1,092,616,193 | $(-168,-9,-49,-144)$ | .467817780963 | $(-1,-2,-4,-3)$ |

Here $r=0$ and $D_{2i+1}=1\pm Uw_i$. The scalar offset
keeps the two translations on the same level. All eight
carries are zero. The provisional inverse rows, input and
output parity, and all six emitted T arrays using the
provisional q word agree. Each of the five S arrays differs,
since $2U$ is a unit in those fields and the nonzero
coefficients are small. These are raw integer examples
with separate accurate predictors. They exclude an interface
that discards all predictor information after determining
the level and carry. They make no claim that both raw vectors
are squares attained on a particular trajectory.

## Cost of replacing the second product

One byte per b component suffices in combination with s.
Set $t_i=\lfloor-qs_i/R\rfloor$. Then

$$
-1-\|F\|_1/2 < (Fb)_i+t_i \le \|F\|_1/2.
$$

This lies within a signed byte. Pack the four low bytes of
b, use a signed byte dot with the corresponding row of F
reduced modulo 256 and accumulator $t_i$, sign extend the
low byte, then add $v_{q,i}-t_i$. In a distributed four-lane
layout two XOR exchanges and two byte permutes gather the
packed b. One signed high multiply, one byte dot, one sign
extension and one three-term addition give eight operations
against four direct low multiply-adds and three exchanges.
This comparison grants the byte dot its row constants and
the direct routine an initial accumulator. The byte route
loses one operation on this layout.

The direct core remains 36 lane operations. Its previous
tariff omitted the centering and correction extras now
removed. The 83-operation predictor therefore still gives
119 against 118.03125 deleted. No matched device saving
or change to the campaign estimate follows.

## Replay

The [integer check](gfn_discovery_lift_lazy.py) independently
verifies the inverse observations against ten full image
squares and one folded square with $X^{n/4}=\rho$. It
synthesizes the corresponding representatives with the
original inverse, then compares the result with integer
powering and the corrected q image. The next step uses
the provisional image and the emitted normalized digits.
All 48 seeds and 288 connected squares passed, covering
11,648 words. Omitting the correction only in S changed
all five arrays in each of the 336 updates. The byte dot
also passed 2,048 extra quartets including signed endpoints.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_lift_lazy.py
~~~

One M4 thread used 2.66 CPU / 2.71 wall seconds and
115,130,368 peak resident bytes. Pilots used another
5.37 CPU seconds. No accelerator work or new labels.
