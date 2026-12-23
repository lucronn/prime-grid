# A new prime band for the two exponent classes

## Protocol · December 20, 2026

Keep the entire [TF17 survivor list](prime_norm_window_wheel_unitsieve.md).
Compute every new strike for primes \(2^{17}<p\le2^{18}\).
A large difference in the initial survivor counts might
persist in this next conditional hazard. The conventional
control is \(h=1-\prod(1-1/p)\) over the exact band.
Compare each class's fraction removed to this value.
Report a discrepancy if the relative error exceeds
5% for the even or combined odd class. This is an
exhaustive finite census. Do not infer primality
probabilities from agreement or treat positions
sharing a divisor as independent measurements.

1. Check the earlier TF17 totals, the three residues
   separately and uniformity over 16 consecutive
   multiplier groups. Track new nonprimitive strikes
   through \(V_k=\pm2\bmod p\), separating positions
   with both types of strike. Compare with the hazard
   excluding known content on both sides in the new
   band. Record the exact number of primes in each
   congruence class modulo eight. Require the predicted
   absence of ordinary split strikes at \(p=7\bmod8\),
   even strikes at \(p=3\bmod8\) and odd strikes at
   \(p=5\bmod8\). Test this without prefiltering the
   forbidden classes. Compare a sample to direct
   modular powers, including positive witnesses from
   every observed strike type and the two exponent ends.
2. The new pass will use the full period \(p-1\) and
   the recurrence \(2^i\bmod p\), independently of
   the previous symmetric doubling and halving method.
   Find the two target residues from Lucas and Fibonacci
   recurrences and a square root of five when it exists.
   Verify the predicted fourth-power constraint at
   \(p=1\bmod8\) for every strike. Count skipped primes
   and period steps if this additional condition were
   used. Give the matched calendar on identical bins
   under a sensitivity assigning \(18e^\gamma/(2r+1)\)
   to TF18 survivors only, using all earlier prices
   and debits. Keep exact discovery and timing claims
   separate. One low-priority M4 thread, target under
   six CPU seconds. No cloud, GPU or production powers.

## Result

The equal local removal model missed the prespecified
tolerance for the even class. It predicted 5.544518%
of survivors removed in this band. The exact fractions
were **5.018421% even** and **5.287575% odd**.
The relative shortfalls are 9.489% and 4.634%.
A shortfall in small-factor strikes measures the
efficiency of this sieve stage. Prime enrichment
among the remaining candidates is unresolved.

| Residue | TF17 | Ordinary hit | Content hit | Both | TF18 |
|---|---:|---:|---:|---:|---:|
| 1 mod 4 | 6,064,383 | 321,277 | 3 | 1 | 5,743,104 |
| 2 mod 4 | 13,205,368 | 662,694 | 8 | 1 | 12,542,667 |
| 3 mod 4 | 6,064,598 | 320,047 | 3 | 0 | 5,744,548 |
| All | 25,334,349 | 1,304,018 | 14 | 2 | 24,030,319 |

For each row let \(n,a,b,c\) denote the four count
columns before TF18. Excluding content detected in the
new band gives \((a-c)/(n-b)\), or 5.018364% even and
5.287528% odd. Across 16 consecutive groups by ordered
multiplier index, even hazards range from 4.943857%
to 5.148640% and odd from 5.241830% to 5.366367%.
Thus the difference persists across this entire
partition. The groups reuse prime periods and exponents.

## Arithmetic controls

The [new pass](prime_norm_window_wheel_unitband.c)
rebuilds the earlier TF17 frame. For each of the
10,749 new primes, generate \(F_k,V_k\) by the two-step
recurrences. In a split field require
\[
 2^r=(-V_k\pm F_k\sqrt5)/2\bmod p .
\]
For inert primes only \(F_k=0\) is possible. Mark
ordinary and content hits in separate masks by walking
a full period of \(2^r\). The [audit](prime_norm_window_wheel_unitband.py)
verified all 132 sampled masks and six first-hit
witnesses by ordinary modular powering. Both sampled
content witnesses had \(p=148873,\ k=2222\), at
\(r=166172167,166178370\). The random probes included
24 TF18 survivors and no first strikes in the band.
The targeted witnesses exercise those positive cases.

There were 2,692, 2,672, 2,686 and 2,699 primes
respectively in classes \(1,3,5,7\bmod8\).
For a split prime put \(t=(1+\sqrt5)/2\).
The [quadratic conditions](prime_norm_window_wheel_unitsieve.md)
allow only odd exponents at \(3\bmod8\), only even
at \(5\bmod8\) with \((t/p)=1\), and neither class
at \(7\bmod8\). At \(1\bmod8\) raise
\(2^r=-t^{\pm2m}\) to \((p-1)/4\). Since \(m\)
is odd and the conjugate has the same character,
the necessary condition is
\[
 (2^{(p-1)/4})^r=(t/p)\bmod p .
\]
Of 1,337 split primes in this last class, 326 allow
both parities, 341 only even, 345 only odd and
325 neither. The unrestricted walk found no ordinary
strike violating any condition. In all, 2,351 of
5,374 split primes can skip an ordinary walk, removing
459,305,686 of 1,052,454,110 period steps (43.64%).
The fourth-power test at \(1\bmod8\) accounts for
63,989,608 steps. Keep separate content handling.
The count of avoidable steps omits the price of
computing the conditions and preparing the buckets.

## Price sensitivity

The full TF18 frame carries 17,132,397,819 binary
corrections. Under the conditional TF18 model, the
whole-panel score is .899445. Through bin 20 ending
at \(166182419\) it rises from .493391 to .510363.
The same bins contain 7,847,867 TF17 primaries or
7,443,746 TF18 primaries. The new depth uses
5,306,850,982 primary corrections and charges
2,473,430,050,284,047 squares including independent
base-six replay. Keep the [existing setup, reserve,
execution and transfer prices](prime_norm_window_wheel_unitsieve.md)
with the depth-specific phase allowance, one T4 and
one M4 thread. At 6M the matched projections are
512,753 and 486,349 years, saving 5.1494% or 1.05429
times. At 6.3125M they are 539,459 and 511,680 years.
These counts cover the same potential primes in both
arms, including any dependence between candidates.
The probability attached to those bins remains
hypothetical. The [leading projection](prime_norm_window_queueprice.md)
is still about 138,000 years.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 cc -O3 -Wall -Wextra -Werror -std=c11 prime_norm_window_wheel_unitband.c -o /tmp/prime_norm_window_wheel_unitband
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u prime_norm_window_wheel_unitband.py
~~~

Compilation and the full census used 5.28 CPU and
5.77 wall seconds on one M4 thread, peak RSS
74,547,200 bytes. No production powers, GPU or cloud.
Next check whether a model using the exact local
periods and the coprimality restriction explains the
unequal hazards before extrapolating to a new band.
