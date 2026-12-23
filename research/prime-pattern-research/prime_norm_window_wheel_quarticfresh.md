# Can fresh rounding shorten a two-field square?

## Protocol · December 20, 2026

Test a fresh independent threshold table for each
candidate on the [fixed mixed queue](prime_norm_window_wheel_quarticramp.md).
Freeze the hypothetical list and selection policy before
the draws. Keep the 96-unit native geometry and the
same TF17 inputs. For a candidate use one table over
its entire primary. Reserve 80 extra independent
108-unit full deterministic replays for possible false
passes. Require a full independent proof on every
reported hit. Stop if the replay budget is exceeded
and debit that event. Keep the .002002 charge. Test
\(h=48\) with four, five or six bits using the existing
Bernstein condition on every previously eligible row.
Include table creation, transfer, per-square reads,
all handoffs and any extra slots required at .50.
Check independent tables and the risk guarantee under
32-wise table independence. Do not use any unproved
exclusion or assign predictive gain to field coverage.

The prime-researcher agent proposes a half-radix input
on one block as a counterexample to arbitrary-input
concentration at every strictly cheaper direct-radix
geometry with two 64-bit fields. Check the cost frontier
by exact enumeration. Derive a uniform bound for
\(n\ge4\), with joint admissibility of balanced inputs,
incoming carries, possible diagonal terms and the parity
available to the decoder. Test small instances using the
actual recoder. Limit the conclusion to independent
thresholds with ordinary local interval lifting. No
inference about how often a bad input is reached on
the true Euler trajectory.

Compare both the achievable fixed-list change and
the impossible ideal of deleting the whole six-bit
read. If the current transformer cannot save 1% this
way, move to deterministic squares with more fields
and charge the new reconstruction cost. No new prime
labels or target exponentiations.

Also compare the cheap control of reusing a single
five-bit table at \(h=68\) with the actual union
count, and apply the same obstruction to strictly
cheaper three-field lengths than \(3\cdot64\cdot20\).
These controls use the same frozen list throughout.

### Follow-up after the pilot

The pilot gave .00004152 for the union of 81-fold
intersections and below \(10^{-12}\) for the 32nd
factorial moment on the same replay-overrun event.
It charged the larger one and hence 348 extra slots.
Full independence also satisfies the 32nd moment.
Use the common sharper bound for both, with a
separate Chernoff calculation as a control. The
shared five-bit table at 68 missed its sufficient
range by .325%. Test 67 and 66 before retiring it.

## Result

One shared five-bit table at \(h=67\) fits every
original row. Adding one TF58 slot gives 130,114.11
projected years at .500000109. Fresh five-bit tables
at \(h=48\) cost 130,124.08 years including 78 extra
slots and 80 additional proof reservations. Even
deleting all threshold work for free saves just
.06153% on this queue. The [calendar comparison](prime_norm_window_wheel_quarticswitch.md)
explains the CPU limit. Neither table strategy passes
the 1% gate for further optimization on its own.

### Accounting for false passes

Condition on the list and true outcomes, and assume
the exact test and replay work as specified, subject
to the separate execution debit. Two balanced
representatives per true residue, \(4n\) coordinates,
\(T=4(83{,}048{,}202+2^{20}-1)-1\) squares and
the two tails give per-candidate error probability
at most \(\delta=4(4n)T e^{-h}\) by the
[first-error argument](prime_norm_window_wheel_randomcarry.md).
The first actual prime on this list is fixed under
the conditioning. Losing it to rounding costs at
most \(\delta\). A composite producing a false
pass requires an error. Continue after any rejected
proof. Reserve one proof for a true hit and 80 for
false passes. Overrun requires at least 81 errors
on the hypothetical full list. This covers early
stopping by counting potential failures through
the whole fixed list. A randomized miss supplies
no guaranteed exclusion.

At 48, \(\delta\le .000012065\). With at most
\(M=2{,}266{,}210\) reserved attempts including all
unused final quota, the 32nd binomial moment gives
\[
 \Pr(X\ge81)\le
 \binom M{32}\delta^{32}/\binom{81}{32}
 <9.975\cdot10^{-13}.
\]
It requires independence across any 32 candidate
tables and independent entries within each one.
For fully independent tables the exponential
moment gives \(\exp(81-M\delta-81\log(81/(M\delta)))\),
below \(1.255\cdot10^{-15}\). The common 32nd
moment bound suffices. The pilot's larger union
bound was valid but needlessly expensive.

Each fresh table pays one second for generation,
upload at the 320 GB/s model rate and a read every
square. Charge the old full 108-unit base-six replay
price with corrections for every extra reservation.
Use the same .002002 execution debit and replace
only the old range allowance. On the shared-table
control charge \(M\delta\) and the original single
proof reservation. The [replay](prime_norm_window_wheel_quarticfresh.py)
retains all TF17 labels, prefix supply assumptions,
conditional rates and price terms. It searches for
extra slots within the last quota, then recomputes
the maximum of publication plus downstream costs.

| Budget and bits | Worst load | Uncovered rows | Extra slots | Years |
|---|---:|---:|---:|---:|
| Shared 80, 6 | .999999998 | 0 | 0 | 130,134.30 |
| Shared 68, 5 | 1.003249 | 94 | — | — |
| Shared 67, 5 | .996452 | 0 | 1 | 130,114.11 |
| Shared 66, 5 | .989607 | 0 | 3 | 130,114.23 |
| Fresh 48, 4 | 1.181287 | 104 | — | — |
| Fresh 48, 5 | .856693 | 0 | 78 | 130,124.08 |
| Fresh 48, 6 | .775542 | 0 | 78 | 130,144.32 |

### Why arbitrarily sharp concentration cannot rescue the short lengths

For \(w=n/2^{14}\) let \(A=\sum\nu_p(n)(p-1)\).
Enumerating products by their last prime factor at
each cost through 26 gives maximum \(w=81\) for
\(wA<2016\) and maximum \(w=54\) for \(wA<1280\).
At cost 27 or higher the inequalities themselves
force smaller widths. These are the strict direct
butterfly competitors to two 96-unit fields and
three 64-unit fields respectively.

The agent proposed the following obstruction. Let
\(s=\lfloor a/n\rfloor\). For two fields take
\(2^{20}\le n\le81\cdot2^{14}\), so \(s\ge62\).
For three take \(2^{19}\le n\le54\cdot2^{14}\),
so \(s\ge93\). In the first block put the negative
half radix at both members of each disjoint pair
\((i,n-1-i)\), for \(1\le i<\lfloor n/2\rfloor-1\).
All other digits and the top trit are zero. This
balanced integer is much smaller than the modulus.
The last digit emits no carry and the center gap
prevents any diagonal contribution at site \(n-1\).
Only the unwrapped block-zero coefficient contributes
there, always with even parity.

Before adding incoming carries, the recoded halves
are independent random signs times their half radices.
The coefficient is a sum of \(J=\lfloor n/2\rfloor-2\)
independent fair signs with positive weights at least
\(\alpha=2^{2s-1}\), including the factor two for each
pair. The rounding multiplication weights are one or
two. Incoming carries perturb the sum by at most
\(P=2n(2^{s+1}+1)<2^{-36}\alpha\).
For any integral invertible row system take the first
row seeing that column. Its nonzero integer multiplier
cannot shrink the interval needed for the original
sum. Earlier local rows and the parity are fixed.

For a local lift of half-width \(Q<2^b\), expand the
interval by \(P\) on each side. Along a maximal chain
of positive-sign subsets each step increases the sum
by at least \(2\alpha\), so at most
\(1+\lfloor(2^b+P)/\alpha\rfloor\) members can fit.
These limits are 33 and 129 for \(b=128,192\).
A random maximal chain visits any particular set of
size \(j\) with probability \(1/\binom Jj\).
Thus interval probability is at most the chain limit
times \(\binom J{\lfloor J/2\rfloor}2^{-J}\).
The latter fraction is at most
\(1/\sqrt{3\lfloor J/2\rfloor+1}\) by the central
binomial recurrence. Uniform upper bounds on lift
success are .03722 and .20572 respectively.

At shorter lengths down to four, use only input
positions zero and one, and read site one. No wrap
meets that site. The two opposite signs of the
product differ by more than the expanded interval,
so at most half succeed. The small replay checked
680 actual recodings with nonintegral radix logs,
including all product signs, parity and incoming
perturbations. This is a worst-input obstruction
to a uniform independent-rounding proof with
ordinary local interval lifting. It does not address
reachable Euler trajectories, nonlocal decoding
or deliberately correlated rounding.

### Reproduction

Use the six-panel histogram generated by the
[earlier census](prime_norm_window_wheel_quarticdense.md).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticfresh.py
~~~

The pilot and final run used 1.20 CPU and 1.27 wall
seconds on one M4 thread, peak RSS 35,815,424 bytes.
No GPU, cloud or qualifying prime. Next test whether
three fields at \(n=2^{20}\) permit fully deterministic
arithmetic at lower total cost.
