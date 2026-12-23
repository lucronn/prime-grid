# Can three digit changes remove a whole output correction?

## Protocol · December 20, 2026

For the [two-parity panel](prime_norm_window_wheel_quarticeven.md)
the signed recoding gives a body \(Y\) and an outgoing
coefficient \(h\) of \(X^4\), with \(|h|\le2\).
Before projection subtract \(h,\ hv,\ ht\) from
the digits at \(0,2n,3n\). The hypothesis is equality
of every pre-carry coefficient to the ordinary corrected
result, permitting the entire output correction to be
omitted and the signed parity computed on the modified
digits. Prove the identity at the fractional radices,
check whether the fixed-table lift guarantee still
covers every endpoint of the 317-row panel and allow
the independent wider proof its own conventional path.
An unaccounted range loss or any mismatch rejects the
replacement as a drop-in option.

Compare three approaches on one low-priority Apple M4
thread using the native two-field lift. Charge the
three changes and any parity preparation in full.

* Conventional output correction and raw digit parity.
* Three input changes with the raw parity reads.
* The same input changes and eight diagonal bits in
  one byte per even site. Include creation of the
  bytes in the clock. Verify even and odd multipliers
  and exponents against direct convolution. Challenge
  stale parity and missing correction on the same data.

Test all signs on small entire squares, all five
outgoing top values, scales 1, 3 and 6, a zero-top
control and nonzero fractional exponents. Independently
verify the measured loop on reduced-size systems.
For timings use \(n=3\cdot2^{15}\), 52–53 bit limbs,
two signs and both multiplier parities, ordered
balanced cycles with reversed halves. Use synthetic
signed coefficients at the actual bit width with
the correct parity and exactly paired corrections.
Their generation and the common transform are outside
the timed comparison. Require both halves and both
multiplier parities to improve for credit. Report
the zero-top cost separately. A gain here is local to
this stage. Do not transfer CPU speedups to a T4.

Use the frozen [nine releases](prime_norm_window_wheel_quarticmargin.md)
to reprice the independent 16-step T4 confirmation
on the earlier row, including reproving with base
six. Calculate an upper bound for removing all carry
time at each actual benchmark price, and distinguish
it from this implementation's saving. No GPU, cloud
or target powers. Target eight M4 CPU seconds for
the arithmetic and timing replay.

### Full-width confirmation

The initial replay used 126 magnitude bits and seed
20261220393. It saved 19.587% for direct reads and
17.828% with packing. The parity lift can also produce
magnitudes above \(2^{127}\). Rerun the identical
ordered comparison with seed 20261221393 on unsigned
128-bit magnitudes drawn below \(pq-2^{66}\), enforcing
the correct low bit and applying the correction in
each field. Use this second comparison for reporting.
Check both partial trace sums and the combined sum
when allowed by the existing 53-bit implementation.
Independently test mini transforms at the physical
limb widths, both uniform twist signs, signed extreme
multipliers and all top values. Include the available
third archived stress clock on the same schedule.

## Result

Three digit changes remove the entire dense correction
in exact arithmetic. They saved **20.97%** in the isolated
M4 carry comparison with the full range of magnitudes.
The tested top distribution is deliberately balanced.
The fraction of nonzero tops in an actual Euler run is
unknown. No time saving is assigned to a GPU square.

### Why the result holds at every site

Use \(T\) for the block variable,
\(F=1+vT^2+tT^3+T^4\), and \(Y\) for the four input
blocks after recoding. For each inner position retain
its own weight \(2^{e_j}\), \(e_j=\lceil ja/n\rceil\).
Since \(e_{j+kn}=e_j+ka\), multiplication by an input
at inner position zero creates no fractional shift
and no inner wrap. In particular the actual computed
body with the three changes is
\[
 Y'=Y-h(1+vT^2+tT^3)=Y+hT^4-hF.
\]
Here \(T\) is a unit modulo \(F\). In each inner output,
reducing the block polynomials after multiplying by
\(T^{-2}\) gives
\[
 T^{-2}(Y')^2 \equiv T^{-2}Y^2+2hT^2Y+h^2T^6\pmod F .
\]
All changed cross terms have an inner factor at zero,
and the last term occurs only at zero. Thus even the
four **integer coefficients before carry** agree after
canonical degree-three reduction. Using the new body for
the low-bit diagonal calculation is essential. At odd
\(h\) the middle term is even but the last term need
not be. Supplying zero as the top after reduction gives
the same output digits and outgoing trit, including after
a scale of three or six. The argument iterates with the
original recoding thresholds.

Each [original recoded digit](prime_norm_window_wheel_quarticmix.md)
has magnitude at most its own radix. An outgoing carry
requires a nonzero original digit, leaving at least one
unit of room for an incoming carry. The maximum radix
across the full panel is \(2^{54}\). The four columns
for \(T^2,\ldots,T^5\) have maximum absolute **row** sum
479, and reduction of \(T^6\) costs at most
\(239^2+239+1\) per coordinate. Thus the magnitude of
the added term is bounded by
\[
 H=4\cdot479\cdot2^{54}+4(239^2+239+1)
   =34\,515\,587\,544\,167\,710\,788 < 2^{65}.
\]
Apply the existing six-bit tail bound to the original
body using capacity \(Q-H\), where \(Q\) is the product
of the two fields. The deterministic allowance covers
all dependence of \(h\) on the recoding. Neither a
fresh random table nor independent modified digits
are needed. The equal outputs preserve the two-code
argument for reusing the table and the \(2^{78}e^{-80}\)
search allowance under its previous hypotheses.

The [exact range replay](prime_norm_window_wheel_quarticprefold.py)
checked all 317 rows at the upper endpoint, including
both signs. A common lower field product from the
[40,000-step catalog](prime_norm_window_wheel_quarticnegfields.md)
sufficed for 308 rows. Reconstructing the actual
pairs for nine tighter rows gave maximum adjusted
load .999999996400 across the panel. The 53-bin
schedule itself only uses radices up to \(2^{53}\).
After changing the three digits the largest possible
magnitude there is \(2^{53}+478\). The [trace code](prime_norm_window_wheel_quartictrace.cuh)
uses partial norms at most 484 and 718 and a combined
signed sum only through norm 1023, where even
\(1023(2^{53}+478)<2^{63}\). This signed trace check
is limited to that 53-bit schedule.

### Checks and paired measurements

The [native implementation](prime_norm_window_wheel_quarticcarry.hpp)
and [paired driver](prime_norm_window_wheel_quarticprefold.cpp)
matched 71,844 coefficients in 3,170 small squares.
All final scaled results matched direct integer
arithmetic. Stale parity gave 4,436 wrong low bits.
Omitting both corrections failed in all 2,536
nonzero-top squares. A separate 120 two-field
reconstructions at 52–54 bit limb widths passed
weighted transforms, four-root interpolation and
parity lift for both twist signs. These use six
inner sites with near-extreme digits.

Each timed arm has 120 paired visits on 20 fixtures,
including 24 zero-top visits. Each fixture uses all
six execution orders. Checking every digit against
the conventional result and preparing the corresponding
field inputs are outside the timed loop. The clocks
include all three digit changes and byte packing when
used. With even \(n\) byte \(j\) stores the low bits at
\(j+kn/2\) for \(0\le k<8\). For output \(2j\), keep
even-indexed bits when \(e_{2j}\) is even and odd-indexed
bits when \(e_{2j}\equiv a\bmod2\). The four row parities
are binary linear forms in the remaining bits.

| Full-width M4 fixture | Conventional µs | Direct µs | Packed µs | Direct saving | Packed saving |
|---|---:|---:|---:|---:|---:|
| All | 3085.66 | 2438.62 | 2362.55 | 20.97% | 23.43% |
| Zero | 2506.46 | 2546.17 | 2377.38 | −1.58% | 5.15% |
| Nonzero | 3230.46 | 2411.73 | 2358.84 | 25.34% | 26.98% |
| Even multiplier | 3668.88 | 2882.97 | 2681.80 | 21.42% | 26.90% |
| Odd multiplier | 2502.43 | 1994.27 | 2043.30 | 20.31% | 18.35% |

Both variants won 104/120 visits against conventional
carry. Direct savings were 19.50% and 22.35% in the
two order halves, packed 23.88% and 23.02%. Pooled
speedups were 1.2653× and 1.3061×. The median paired
savings were 23.42% and 21.97% respectively. The
direction of the extra packing effect changed across
runs and multiplier groups. Retain direct reads as the
simpler candidate. Timings on the synthetic magnitudes
and unequal scales by top do not determine the benefit
on a real chain. In particular a zero-top direct path
already avoids all dense correction work.

### Discovery cost

The same 2,204,178 slots, 733,270,740,295,798 primary
squares and modeled .500081889 score from the
[nine releases](prime_norm_window_wheel_quarticmargin.md)
apply throughout. Replaying three archived GPU timings
and the independent forward calendar gives the following
elapsed years on one M4 and one T4 at 1.6 ns per scan
phase. In the last two columns remove the **entire**
separately instrumented final carry stage from each
primary square. This is an optimistic sensitivity
using diagnostic times, conditional on unchanged
overlap and clocks elsewhere.

| Archived run | Primary ms | Carry ms | Years | If carry free | Saving |
|---|---:|---:|---:|---:|---:|
| Pilot | 13.236806 | 1.238360 | 307,638.79 | 302,297.99 | 1.74% |
| Confirmation | 13.627308 | 1.245242 | 316,712.47 | 302,879.67 | 4.37% |
| Stress | 13.288148 | 1.255112 | 308,831.81 | 302,350.48 | 2.10% |

With a faster .8 ns scan the same hypothetical saving
rises to 9.14–9.44%. The main calculation charges
218,911,112 raw positions, 634 builds, setup, transfers,
all releases and handoffs, 75 reserve days and an independent
wider base-six proof of 108.12–108.90 days. Compiling
once per slot adds about 1.4 years. Three minimal
direct TF17 attempts would fit in one year on any of
these clocks, requiring .20736 conditional success
each after the execution allowance. No improved odds,
new labels or qualifying prime. A useful device test
would read the last immutable input digit and threshold
at the three boundary positions, recompute the outgoing
top locally, and compare paired whole squares with
the same table and scales, including separate zero-top
and nonzero-top measurements.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticprefold.py
~~~

The two low-priority single-threaded M4 runs used
6.56 CPU and 7.03 wall seconds combined, peak RSS
121,749,504 bytes. They reused the previously
verified even widths. The command regenerates them
and runs the full-width version. For the first
timing only, use the initial seed and cap the upper
word of each magnitude at 62 bits. No additional
GPU, cloud or target powers.
