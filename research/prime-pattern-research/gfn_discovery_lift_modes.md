# Can a spectral check identify dangerous predictions?

## Protocol · December 23, 2026

The [residual test](gfn_discovery_lift_quarters.md) misses
individual mistakes on a wave. Trigger full recomputation
when any component of a forward binary32 frequency exceeds
16,384 in magnitude. Use the existing unscaled packed
transform at $n=2^{21}$. Prove a conservative trigger rate
over a full span of independent midpoint redraws, including
the input normalization error. Count the test and explain
which failures the probability bound covers.

Check the amplitude .073 control and try many smaller
frequencies. Use $x_j=a\cos(\pi j/n+\theta_{j\bmod L})$
with independent uniform phases on an eight-point grid,
rounded to multiples of $2^{-25}$. Test $(L,a)$ equal
to $(65536,.45),(32768,.375),(16384,.3125),(8192,.25)$,
seeds 20261223022 through 20261223025 respectively. Check
the digit, energy, raw and frequency guards independently.
Test both quarter choices at d = 538, reporting every
eligible panel. Require the arithmetic error to survive
the full uncertainty interval. Retire this trigger alone
if even one accepted panel forces a wrong adjoint decision
or wrong box answer. Synthetic controls only.

Also price a 6,000 trigger using the same comparison. Check
whether it still fits the span allowance if its rate is
counted as a failure, and include the 8,192 midpoint.

### Stress at the smaller threshold

All four many-frequency tests passed 16,384 with errors,
and all four exceeded 6,000. Reuse each phase pattern
and choose amplitudes $100/256,84/256,62/256,45/256$
in the same order to bring its largest component below
6,000. These follow-up amplitudes use the first results.

The smaller waves forced box failures. The coordinate rule
was inconclusive in one of those panels. To increase energy
within the 6,000 cap, test two longer periods, 131,072
and 262,144, with amplitudes .5 and .625 and seeds
20261223026 and 20261223027. Keep both results.

## Result

The check triggers very rarely under independent redraws.
It can also miss an incorrect answer. At period 262,144
every forward component was below 4,496. The input forced
at least 29 wrong projected coordinates at q = 1,102,053,377
and five at 1,092,616,193. Even the sharper decoder at
the first prime produced at least 297 wrong blocks.

## Trigger probability

Let C be the radix, $n=2^{21}$, and freeze the state before
fresh independent midpoint draws. In the [midpoint representation](gfn_midpoint_guard.md)
the normalized digits have the form $w-Jw/C$, where J is
the signed shift. For an exact fractional part r each w
is r or $r-1$. At zero rounding error its conditional mean
has magnitude at most $1/(2\cdot8192)$. At most one of the
8,192 draws admits two choices because the error is
strictly below half a bin. For each signed coefficient
take the larger allowed weighted outcome. This independent
envelope has range of length at most the magnitude of its
weight and mean at most $3/(2\cdot8192)$ times that magnitude.

A packed complex evaluation at $z^{n/2}=i$ is an ordinary
evaluation of all n real digits at z. The cosine or sine
weights have squared sum $n/2$ since $z^2$ sums to zero
over n powers. For either sign the envelope mean sum is
at most 384. The shifted term changes the total by at most
$n/C<1$. This uses a fixed incoming state and fresh draws
for every component. Previous states may depend on past draws.

The [forward network](gfn_discovery_real_lift.cpp) uses
20 unscaled layers. Let $u=2^{-24}$ and
$\beta=(1+u)^3(1+u+2^{-51})$. The last factor includes
the extra twiddle rounding. As in the [real lift proof](gfn_discovery_real_lift.md#error-of-the-real-square),
each path accumulates error at most $\beta^{20}-1$ per
unit of input magnitude. The sum of packed input magnitudes
is at most n. An initial error of $4\cdot10^{-9}$ per real
digit followed by binary32 conversion gives total forward
error below

$$
 n[(1+4\cdot10^{-9})(1+u)\beta^{20}-1]+10^{-20}<16.
$$

The small absolute allowance covers gradual underflow over
the forward layers. For a trigger level b apply Hoeffding
to each component and sign, then union bound over the
$2^{20}+683$ states. The resulting bound is

$$
 2n(2^{20}+683)\exp[-4(b-16-384-1)^2/n].
$$

| b | Upper bound over a span |
| ---: | ---: |
| 6,000 | $1.054\cdot10^{-13}$ |
| 8,192 | $5.069\cdot10^{-38}$ |
| 16,384 | $1.460\cdot10^{-199}$ |

The [replay](gfn_discovery_lift_modes.py) rounds the exponent
down and bounds Euler's number below by 2.718. The smallest
threshold would still fit the existing arithmetic allowance
even if charged as failure together with the prior raw guard.
This prices the probability of **requesting a fallback**.
The probability of a missed error is a different event.

## Counterexamples

The test measures the actual binary32 forward components
before squaring. Each row passed the d = 538 digit, energy
and raw guards. For the listed rounded inputs it uses the
[standalone error enclosures](gfn_discovery_lift_quarters.md#physical-panels)
for all 2,097,152 coefficients. A and B are the respective
q values 1,102,053,377 and 1,092,616,193. The last three
columns are lower bounds. A zero means this comparison
forced no error.

| Period | Amplitude | Component peak | A coordinates | B coordinates | A boxes |
| ---: | ---: | ---: | ---: | ---: | ---: |
| Single wave | .073 | 76,546.05 | 15,743 | 9,974 | 27,870 |
| 65,536 | .45 | 6,772.70 | 68 | 18 | 524 |
| 32,768 | .375 | 6,565.32 | 58 | 28 | 340 |
| 16,384 | .3125 | 7,453.18 | 24 | 7 | 227 |
| 8,192 | .25 | 8,193.93 | 3 | 1 | 34 |
| 65,536 | 100/256 | 5,879.08 | 0 | 0 | 6 |
| 32,768 | 84/256 | 5,744.66 | 0 | 0 | 3 |
| 16,384 | 62/256 | 5,776.21 | 0 | 0 | 0 |
| 8,192 | 45/256 | 5,761.36 | 0 | 0 | 0 |
| 131,072 | .5 | 4,701.39 | 11 | 3 | 75 |
| 262,144 | .625 | 4,495.60 | 29 | 5 | 297 |

The last two panels still produced many high residuals.
A global residual check could reject both. A spectral
threshold alone fails, including at the most conservative
setting tested. A direct implementation adds one absolute
comparison per real word and a reduction for the shared
decision. Even granting both free, the trigger cannot
supply the missing correctness guarantee. The incidence
of such inputs on real trajectories remains open.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_lift_modes.py
~~~

The final single-thread M4 replay took 3.74 CPU / 3.85
wall seconds and 333,742,080 peak resident bytes.
The first panels and amplitude adjustment were additional.
