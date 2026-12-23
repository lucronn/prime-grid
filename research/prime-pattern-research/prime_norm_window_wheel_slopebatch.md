# Sharing one signed-norm reduction across panels

## Protocol · December 20, 2026

Use [one band](prime_norm_window_wheel_sameband.md), the
[weighted row](prime_norm_window_wheel_emptybox.md) and the
same full TF25 wheel. Choose one \(D\bmod J\) for every
panel, keeping independent \(c,r_0,A\). A common slope
should allow a single six-coordinate reduction per low
word for the entire batch. It also correlates panel hits.
Reprice this dependence before claiming any savings.

* For the [39-bit register](prime_norm_window_wheel_rowword.md),
  charge every panel with four or more true marks as a
  possible premature stop. Use the common conditional mean
  to lower-bound the probability of reaching a safe panel
  and average the within-panel pair penalty over the slope.
  Compare to crediting independent slopes.
* Since the solver reports every actual site, also try
  one parity bit per rank. For this branch charge clearing,
  scanning, transfer, memory and per-site toggles. Use
  size-biased multiplicities within a panel and concavity
  across panels sharing \(D\). Seek a supporting line through
  the two integers bracketing one plus the pair ratio.
  Try 1, 2, 4 and 8 independent slopes split into equal
  groups and the fully independent control. Seek fewer
  than 24 panels for one slope with positive service room
  and all debits paid. Use \(g\le96,\ H\le524287\)
  and \(gH<2^{23}\). For the bitset also try \(H\le2^{22}\)
  subject to the same total. Find the first passing panel
  count and minimum passing rank there. Compare the smallest
  total number of positions and the best service room per
  position in the grid. Keep the original conservative
  prime cap, work risk \(2^{-22}\), previous thin counts,
  tape prices, proof and independent replay. Charge an
  additional microsecond per position for clearing and
  scanning the array and a full return of the bitset.
  Give break-even per-word timings for the differing
  number of shared reductions and target checks.
* Exhaust arbitrary binary masks on periods 5 and 7 at
  every rank length from two to the period, allowing zero
  slope. Compare the exact size-biased bound, the coarser
  success bound and actual panel success for one through
  four panels. Include a counterexample to an unjustified
  independence calculation. Check a mixture of masks
  conditional on the same slope and a nonunit gap control.
  Test XOR cancellation, including repeated sites and
  four or more active positions. Require a strict
  improvement somewhere and no unsafe bound.
* Derive numeric thresholds by exact interval exclusion
  or directed one-sided bounds with a precision margin.
  Keep the first failing neighbor and every charge.
  One low-priority M4 thread, offline, target under two
  CPU seconds, no GPU, cloud, fitting or large prime tests.
  Benchmarks against direct coset traversal are separate.

## Result

One common slope and **17 panels of 471,080 ranks** give
a conditional .500000255261 floor. The total 8,008,360
positions exceed the 16-independent-panel control by
2.41%. The 256,951,184-byte seed tape is 28.62% smaller.
The cost now includes 17 target checks for one weighted
reduction instead of 16 separate reductions and checks.
The common-slope 39-bit control takes 23 panels at its
first crossing. All statements about discovery use
Dirichlet GRH, the stated proof and execution prices,
and timely completion of the entire signed-norm reader.

### A conditional count that works for the common slope

Keep the definitions of \(U,R,V,P,J,F_c,N_i\) and the
random prefix in the [original single band](prime_norm_window_wheel_sameband.md).
Use \(t\) uniform slopes, each in a group of \(s=g/t\)
panels. The intercepts, panel digits and wheel units
remain independent. All nonzero gaps below \(2^{22}\)
are units modulo \(J\). The wheel extends through \(2^{25}\)
with no further strikes. Every rank retains the original
100-million-digit marginal supply exceeding
\(2^{221461835-27}\) prime lifts under GRH. This is common
supply. Debit \(t/J+\binom g2/2^{1907}<2^{-110}\)
for slope zero or repeated panel digits, and another
\(2^{-110}\) for finite seeds. Calculate the probabilities
before these debits.

Fix the common low prefix. Write \(p\) for the per-rank
prime probability and \(Z\) for the number of true primes
in one panel. Conditional on its slope \(D\), the uniform
intercept gives \(E[Z\mid D]=Hp=\mu\) for every \(D\).
The positions are pairwise independent given the panel
digit and unit **after averaging the slope**. With the
previous conservative fixed-unit cap
\(Q=1.42880865857534\cdot10^{-6}\) to displayed precision,
\[
 E[Z(Z-1)]\le(H-1)Q\mu=\rho\mu.
\]
This follows from \(q^2\le Qq\) for each conditional
probability \(q\). Only the panels within one slope
group are being considered here.

For the 39-bit control take one group and
\(a_D=\Pr(1\le Z\le2\mid D)\). Treat every \(Z\ge4\)
as fatal and continue on zero or three. Since stop
probability is at most \(\mu<1\) at the old rank limit,
success is at least
\(a_D\sum_{i=0}^{g-1}(1-\mu)^i\). The inequality
\(1_{1\le j\le2}\ge j-\binom j2\) gives, after averaging,
\[
 (1-\rho/2)\big(1-(1-\mu)^g\big).
\]
The zero mean case gives zero directly.

### Exact parity per rank

The solver emits the actual rank of each site. Toggle
that bit, even on repeated hits, and process every site
before choosing any set bit. Couple away false marks
using the [original debit](prime_norm_window_wheel_highfilter.md).
This makes the success event for one group exactly
the presence of at least one prime in that group under
the ideal coupling. The array handles four and more
marks and costs memory, clearing, site toggles and scanning.

At fixed \(D\) use the size-biased weights
\(w_{j,D}=j\Pr(Z=j\mid D)/\mu,\ j\ge1\), summing to one.
With \(p_*\) the [prefix lower rate](prime_norm_window_wheel_highfilter.md),
set \(m_*=\min(\mu,Hp_*)\). Let \(F_s(x)=1-(1-x)^s\).
The success probability in the group satisfies
\[
 F_s\big(\Pr(Z\ge1\mid D)\big)
 \ge F_s\left(\sum_j w_{j,D}m_*/j\right)
 \ge \sum_j w_{j,D}F_s(m_*/j)
\]
by monotonicity and concavity. On \(j\ge1\) the second
derivative of \(F_s(m_*/j)\) has the sign of
\(2j-(s+1)m_*\), nonnegative on the registered grid.
The secant through two consecutive integers is a
minorant on the positive integers. Use
\(k=1+\lfloor\rho\rfloor,\ f=\rho-\lfloor\rho\rfloor\).
As \(E_D\sum_j j w_{j,D}\le1+\rho\), the decreasing
secant gives group success at least
\[
 B_s=(1-f)F_s(m_*/k)+f F_s(m_*/(k+1)).
\]
The zero mean case again follows directly. Conditional
on the prefix, distinct groups are independent. Thus use
\(1-(1-B_s)^t\), then average the prefix. The map has
Lipschitz constant at most \(g\) in \(m_*\). Replacing it
by \(Hp_*\) costs at most \(2^{-800}\) by the earlier
prefix deficit. The numerical crossings also subtract
\(.002002+2^{-22}+2^{-32}+2\cdot2^{-110}+gH d_*\)
where \(d_*=4.00372177115982\cdot10^{-15}\) to displayed
precision includes the full false-mark and guard charges.
The one-slope chord and exact parity suggestion were
independently derived by the prime-researcher reviewer.

### First passing panel counts

| Readout | Slopes | Panels | Ranks each | Predecessor | Net floor | Free s/position |
|---|---:|---:|---:|---:|---:|---:|
| 39-bit | 1 | 23 | 351233 | .499999986220 | .500000306809 | 2.429743 |
| Bitset | 1 | 17 | 471080 | .499999890660 | .500000255261 | 2.465082 |
| Bitset | 2 | 16 | 509976 | .499999719866 | .500000019948 | 2.421673 |
| Bitset | 4 | 16 | 497684 | .499999961801 | .500000281048 | 2.481510 |
| Bitset | 8 | 16 | 491678 | .499999926547 | .500000257101 | 2.511834 |
| Bitset | Independent | 16 | 488726 | .499999760510 | .500000097092 | 2.527012 |

At each panel count the search discards rank intervals
only when the score at the **largest** mean, **smallest**
pair penalty and **smallest** linear debit still fails.
The interpolated value is decreasing in the pair penalty
and increasing in the mean. The calculation uses 48-digit
decimal arithmetic on inherited constants and a
\(10^{-18}\) comparison margin. Every retained integer
crossing checks the previous integer. The larger independent
rank limit gave the same optima under \(gH<2^{23}\).
For each panel count, service per position decreases
with rank count, so its first crossing maximizes the room.

| Slopes, bitset | Minimum positions in grid | Panels × ranks at best s/position | s/position |
|---|---:|---:|---:|
| 1 | 5,443,584 | 70 × 79,225 | 3.380383 |
| 2 | 5,419,776 | 66 × 83,830 | 3.401909 |
| 4 | 5,409,024 | 64 × 86,364 | 3.412092 |
| 8 | 5,403,840 | 64 × 86,235 | 3.417198 |
| Independent | 5,399,232 | 64 × 86,126 | 3.421524 |

All position minima occur at the tested boundary of 96
panels. The 39-bit minimum was 5,508,480 there, with
best service 3.325893 seconds at 79 × 70,705. These
are design comparisons on the specified finite grid.

### What can actually be shared

Because \(U^2\mid M\), changing \(c\) preserves the
centered basis and origin. In the energy it changes only
the constant by \(-Mc/U^2\) relative to digit zero.
The rank coefficient is common to all panels sharing
\(D\). Thus each low word uses one weighted matrix per
group and changes only the right-hand side. The
[weighted rejection guarantee](prime_norm_window_wheel_emptybox.md)
still applies marginally at the 17-panel crossing because
the rank span is smaller. Do not multiply rejection
probabilities between panels.

At this crossing the bitsets take 1,001,045 bytes total.
Keep one T4 with a concurrent M4 thread, the 75 reserve
days, 4,999,095.757407 projected seconds for a guarded
deterministic proof and an independent replay, one CPU
second, 9,400 seconds for the wheel and per unit, 9,411
per panel, .0010043 per position, generation at 1 GB/s
and transfer at 320 GB/s as before. Add one microsecond
per position plus a return of the whole array. That
leaves **19,741,265.180328 seconds** for the reader.
Charge bit updates in the per-site cost.

In the [same-band overrun bound](prime_norm_window_wheel_sameband.md)
replace 16 by 17 and retain \(Z_{\rm out}\le U/16\)
since the total rank count remains below \(2^{23}\).
The worst-case service expression is now
\[
 U\left(C_s+C_r+17C_p+17.75C_f+C_z/16+
   3\cdot1024^2\cdot195\cdot8008360 R^{-3}C_e\right).
\]
Here \(C_r\) builds and verifies the weighted rows,
\(C_p\) includes each offset and row test, \(C_f\) is
a fallback witness search and \(C_z,C_e\) include the
corresponding output or thin-line work. Against 16
independent reductions for the older tagged reader,
under equal per-operation prices and the same output
cap, the 17-panel version saves time if
\[
 15C_r > C_p+C_f+
  3\cdot1024^2\cdot195\cdot188744 R^{-3} C_e
   +19008.460613/U .
\]
Charge any extra per-site toggle cost separately if it
differs. This compares sufficient worst-case budgets.
The extra 19,008 seconds of fixed costs alone exceed
the local pilot timings. Both designs still require
\(U=2^{99657846}\) words.

### Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_wheel_slopebatch.py
~~~

The [exact small-mask checks](prime_norm_window_wheel_slopebatch.py)
passed 3,544 comparisons, including 1,168 mixtures.
Unconditional independent-panel arithmetic overstated
success 2,628 times. The chord strictly improved the
coarse score in 97 cases even before clipping the mean.
The nonunit gap reached only 18 pairs out of 36. Repeated
events canceled and six distinct odd ranks remained.
The single M4 run took .32 CPU and .34 wall seconds,
peak RSS 22,118,400 bytes. No GPU, cloud or training.
