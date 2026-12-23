# How much can a wider denominator save on an ordinary inventory?

## Protocol · 2026-12-20

Retain the [ordinary inventory](prime_norm_window_wheel_anchor.md)
and the independent [streaming comparison](prime_norm_window_wheel_ordered.md).
Try the latter's interval widths at lower binary exponents
61, 63, 64, 70 and 80. Use the same single denominator,
original uniform rejection bits, no further strikes and
all original proof and position costs. Price both the
ordinary inventory and the arbitrary priority suffix.
Compare first on the 22 × 244,475 population, then on
a grid of 12 through 36 equal panels targeting expected
occupancy 2,170 through 2,290 by two, refining the two
best nearby expectation levels. Include the input
bytes, .50 proof margin, one less call, precision
overhead crossover and physical assumptions. Charge the
ordinary deterministic score even when a wider word
changes the ordering. Treat unresolved reader acquisition
as a separate dependency.

Test the claim that a closed-form quadratic penalty
optimum using just the first integer-count constraint
is also the optimum over the three constraints at the
winning grid points. Check the active constraint,
derivative sign on either side and curvature boundary
before extrapolating the optimum. Recompute all final
bounds by decimal arithmetic with the expanded values,
including the earlier 61-bit schedule as a control.
If a different constraint binds retain the certified
price as feasible only. Recheck the previous suffix
obstruction directly at the selected one-word schedule
if its population and sampler permit. Use one tiny
single-thread M4 replay, symbolic physical exponents.
No training, holdouts, production samples, GPU or cloud.

## Result

The best ordinary inventory on a one-word denominator
grid uses **4,539** calls, with 20 equal prefixes of
268,536 ranks. The best wider version needs 4,532.
Those seven calls are the entire margin to pay for
wider arithmetic. Under the unrestricted-order
priority interface the comparable counts are 4,466
and 4,459. All require an efficient certified reader.
The [modular gap test](prime_norm_window_wheel_suffix.md)
at primes through ten million bits has an upper
probability below **.002146** of completing even
the one-word inventory, allowing a further 4,539
individually exempt ranks.

### Optimizing a single active constraint

Use the [three integer-count lines](prime_norm_window_wheel_anchor.md)
with \(g\) equal panels. Let \(x=lp_-, F(t)=1-(1-t)^g\),
\(y=F(x), z=F'(x), c=g(g-1)/2\).
The constraint at \(U=M\), where the conditional
nonempty probability is at least \(M/2\), uses
\[
 h=y-F(x/2)-Lx,\quad L=z-F'(x/2)/2,
 \quad A=\alpha-c/4,\quad
 \beta_1=L+2Ax-2\sqrt{A(Ax^2-h)} .
\]
Here \(h>0,\ Ax^2>h\) on the retained grid points.
With \(s_p=ld_p,\ u_2=l(l-1)e_p\), minimize
\(\alpha s_p^2+\beta_1 u_2\) subject to
\(\alpha\ge c\). The second derivative of \(\beta_1\)
is \(h^2/(2[A(Ax^2-h)]^{3/2})>0\).
The first derivative gives the solution
\[
 w=x+s_p^2/(2u_2),\qquad
 \alpha=\max\left(c,\frac c4+
      \frac{h}{2x^2}\left(1+\frac w{\sqrt{(w-x)(w+x)}}\right)\right).
\]
In evaluating the square root use the known positive
increment \(s_p^2/(2u_2)\). Test the other two
constraints at this solution. If neither exceeds
\(\beta_1\), the maximum of all three penalties has
the same minimum. This happened at every displayed
winner. The check concerns the quadratic comparison,
leaving the panel grid a finite search.

### Prices

Let \(2^b<q<2^{b+1}\), with the
[recomputed rounding moments and seed costs](prime_norm_window_wheel_ordered.md).
As in the earlier comparison, use 4,096 odd draws,
the 13-base deterministic test, 166 bits per small
uniform and \(3(g+1)\) small uniforms. The largest
\(q<2^{81}\) still lies below the test cutoff.
Use a single independent 96-bit starting word for the
ordinary inventory, 128 bits per position in the
priority comparison. All reported probabilities
include the appropriate rounding or collision debit.
The 61-bit lower exponent retains the earlier outward
rounding of the two Fourier constants.

| \(b\) | Calls at 22 × 244,475 | Ordinary panels × length | Calls | Net floor | One fewer call | Priority calls |
|---:|---:|---:|---:|---:|---:|---:|
| 61 | 4,548 | 22 × 244,475 | 4,548 | .50007011 | .49999251 | 4,474 |
| 63 | 4,539 | 20 × 268,536 | **4,539** | .50004431 | .49996607 | 4,466 |
| 64 | 4,538 | 20 × 268,406 | 4,537 | .50006233 | .49998423 | 4,464 |
| 70 | 4,534 | 19 × 282,331 | **4,532** | .50000675 | .49992776 | 4,460 |
| 80 | 4,534 | 19 × 282,298 | **4,532** | .50004921 | .49997076 | 4,459 |

The priority column uses its own prefix at each width.
The one-word priority winner at 20 × 267,175 requires
106,291,132 bytes, with floor .50009105. The widest
winner at 19 × 280,870 requires 106,188,254 bytes,
with floor .50008724. Their access order is arbitrary.

For the one-word ordinary winner, the pre-overflow
net floor is .50932769 with \(\alpha\approx448.78719\)
and \(\beta\approx6.160052\). At most 4,519 occupied
indices require 13,557 bytes at three bytes each.
The seed bound is 20,795,144 bytes. The 70-bit lower
endpoint uses 20,798,666 bytes and the 80-bit one
20,803,786 bytes. The 20-panel ordinary winner needs
21 rounded long divisions. The 19-panel alternatives
need 20, now with multiword divisors. At the same
22-panel lengths, changing 61 to 63 saves .198% of
calls, or 1.00198×. At equal prices for the different
ordinary grids, changing 63 to 70 saves another
.154% of calls, or 1.00154×. If an ordinary call
costs \(t\) seconds, all extra costs must be less
than \(7t\) for the latter improvement.

Under Dirichlet GRH the original fixed class still
supplies over \(2^{166096620}\) possible prime lifts
per position. Keep the same wheel through \(2^{25}\)
and no prior exclusions. The guard, input, false mark,
digit, execution and retry charges of the
[original schedule](prime_norm_window_wheel_caps.md)
apply because \(gl<2^{23},\ l\le 2^{19}\).
Reserve 75 days and charge 9,400 seconds of setup,
.0010003 seconds per original position, one CPU
second and 4,981,829.14 projected T4 seconds for
proof and independent replay. The 20,077,978.73
remaining seconds allow **4,423.44 seconds per
ordinary call** at 4,539 or 4,430.27 at 4,532,
including all index setup, transfers and records.
At one second per call the seven-call change saves
.000061% of total time, prior to extra overhead.

### Matched modular obstruction

On the 20-panel one-word inventory, all 5,370,720
positions must be resolved before any nomination.
Use the [grouped inert-prime sieve](prime_norm_window_wheel_suffix.md).
Its pair and offset error constants at \(b=61\)
dominate those at 63. For equal integer levels a
specified difference of ranks fixes one ordinary
offset exactly given the other offset and slope.
Each atom costs at most \(2/(q+1)\) by numerator
spacing, so a union costs at most
\(\binom{20}2(2l-1)2^{-62}\). This direct argument
does not require disjoint rounding errors modulo
\(2^{64}\). The rare shared large divisor and seed
debits persist.

Even after 4,539 free exceptions the ten-million-bit
single-depth completion ceiling is .00214521.
For moduli of arbitrary size the integrated GiB
lower-bound statistic has mean at least 23.51270
after exceptions and standard deviation below .223905.
The ceiling crosses .50 at 23.28879882 GiB in the
literal representation. This restricts the method
that uses unrestricted local congruences to certify
each gap. It leaves simultaneous clipped equations
and nonlocal integer arguments open.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_wheel_precision.py
~~~

The [replay](prime_norm_window_wheel_precision.py)
reproduced the earlier 4,548 calls, checked active
penalties and derivative signs, and compared two
expressions for the decimal net probabilities to
within \(10^{-40}\). It verified the preceding
price step at each winner. Screening uses binary
floats and final pricing uses 65-digit arithmetic.
The low-priority M4 run took .16 CPU and .18 wall
seconds, peak RSS 20,463,616 bytes. No production
samples, GPU or cloud.

The next experiment should keep the signed bounds
during the modular calculation. A reduction in call
count alone has little value until those calls can
be implemented within the stated allowance.
