# Two genuine-prime slots and a single lag-21 hypothesis

## Protocol · 2026-12-19

On the unrestricted \(W=55000000\) law from
[ordinary parity without preliminary strikes](quadratic_line_radius_strip_singular_grid_cmspinoddmaskprice.md),
apply the bivariate upper sieve to two distinct positions.
Test the local densities both when the two lines of
a given sign coincide and when they differ. Sum the
finite frozen wheel over all ordered pairs in each
of lags 20, 21, 22. Compare the upper factorial moment
against the 5% model and the tolerance of the actual
TF36 continuation floor. Try to replace all moment
assumptions by a single statement on the distribution
of the true prime count at lag 21.

Check every shift at 7, 17, 23 then 31, 41, 47 in
complete small boxes. Check the frozen factor for each
shift and its sum over finite windows with the selector
at five. Test dropping the coincidence case. Check the
recursion at the old model against the existing code
and bracket the changes giving a half floor by rational
arithmetic. No target prime counts are estimated from
the toy data.

## Simultaneous survival of two slots

Use \(Z\) for the number of genuine primes in one group
and \(n\) for its five-selected size. Neither the optional
seven strike nor the terminal sieve removes a prime.
Let \(B=2^{20}\) and \(C\) be the odd primorial through
\(B\). The centers and slots are
\[
 y=2^{d/2}(2^{R+1}-Cu),\quad
 x_i=1+2^{d-1}(27+90v+i2^{W-a}),\quad N_i=2y^2-x_i^2
\]
with \(d=111490646,\ R=110745323,\ U=108648096,\ M=54999925\)
and independent uniform \(u,v\) of lengths \(U,M\).
Call an odd prime active if \(p=1,7\bmod8\).
For distinct \(i,j\), write \(h=i-j\) and
\(T=2^{K-a-1}\), so \(x_i-x_j=Th\).

At active \(p\le B\), \(y\) is nonzero and fixed modulo
\(p\). For \(\rho^2=2\bmod p\) put
\(\lambda_p=2\rho y/T\bmod p\). The fraction avoiding
both labels is
\[
 F_p(h)=1-\frac4p+\frac2p[h=0\bmod p]
    +\frac1p[h=\lambda_p\bmod p]+\frac1p[h=-\lambda_p\bmod p].
\]
The first correction counts both same-sign collisions.
Each remaining correction counts one opposite-sign
collision. All coefficients are nonnegative. Write
\[
 F_B(h)=\prod_{p\le B,\ {\rm active}}F_p(h),\qquad
 P_B=\prod_{p\le B,\ {\rm active}}(1-2/p).
\]
In the product expansion any chosen system of congruences
gives one class modulo some \(b\mid C\). For fixed \(i\)
there are at most \(n/b+3\) admissible \(j\) in that class,
by counting separately in each of the three selected
classes modulo five. The sum of the coefficients in the
expansion is one and their complete mean is \(P_B^2\).
It follows, even including the diagonal in this upper sum,
that
\[
          \sum_{i\ne j} F_B(i-j)\le n^2 P_B^2+3n.               \tag{1}
\]
The [active mass bound](quadratic_line_radius_strip_singular_grid_cmdeep.md)
gives \(-\log P_B\le(7/5)\sum 2/p< (7/5)2.77<\log 50\).
In particular \(3/P_B^2<7500\).

Now condition on both coordinates modulo \(C\). For an
active \(p>B\), the two split coordinates \(x_i\pm\rho y\)
vary independently in the complete box. To avoid the two
norms, both split coordinates must avoid the values \(0,Th\).
At \(p\nmid h\) the forbidden fraction \(g_p\) therefore has
\[
  1-g_p=(1-2/p)^2,\qquad
  \frac{g_p}{1-g_p}=(1-2/p)^{-2}-1
                       \ge (1-1/p)^{-4}-1 .
\]
At \(p\mid h\) replace the right-hand weight by
\((1-1/p)^{-2}-1\), now an equality. Since
\(0<|h|\le47453132<B^2\), at most one prime above \(B\)
requires this adjustment.

### Finite error for the pair

Apply the [bivariate lattice estimate](quadratic_line_radius_strip_singular_grid_cmspinoddmaskprice.md)
with \(J=74000000,\ X=2^{2J}\). At each prime the
union of two sets of parallel lines is a sum of at most
four lines minus at most four intersections. The coincident
case needs fewer terms. Every homogeneous difference still
obeys the same norm divisibility, including for intersections.
Thus the maximal multiplicity at a squarefree modulus \(m\)
is \(24^{\omega(m)}\), combining at most eight coset terms
with at most three allocations into the Selberg divisor
pair at each prime. In the mixed-displacement bound the
second moment is now majorized by
\(\sum_{m\le X}\tau_{576}(m)\le X(1+\log X)^{575}\).
The scaled error exponents for the constant, axis and
mixed cases are at most \(-11452321,-50804197,-181425.5\).
This uses the previous area lower \(2^{159452947}\)
even though the conditioning modulus here is smaller.
The total error per residue pair is below \(2^{-180000}\).
Averaging and summing even \(n^2\) pairs costs below
\(2^{-256}\). The frozen-box relative inflation is below
\(1+2^{-256}\).

### A twofold ideal sum

Let \(a_m\) be the nonnegative odd ideal coefficients of
the [harmonic estimate](quadratic_line_radius_strip_singular_grid_cmfinite.md).
Set \(\gamma=.6232\cdot.6931/2\). For real \(t\ge0\)
the same inner-sum estimate and the odd harmonic sum give
\(I(t)=\sum_{m\le2^t}a_m/m\ge\gamma(t-20)_+\).
For the convolution this gives
\[
 \sum_{mn\le2^J}\frac{a_ma_n}{mn}
  =\sum_{m\le2^J}\frac{a_m}m I(J-\log_2 m)
  \ge\gamma\int_0^{J-20}I(t)\,dt
  \ge\frac{\gamma^2(J-40)^2}2 .
\]
Remove the inert and frozen Euler factors of both copies,
then one copy of the active factor above \(B\) dividing
\(h\), if present. The latter costs at most
\((1-1/B)^{-2}\). Collapsing positive powers to one copy
decreases the product index and is dominated by the
squarefree weights calculated above. The removed inert
and frozen product **per copy** multiplied by \(P_B\)
is less than 1.154 by the earlier Euler estimate.

Consequently, with \(e=2^{-256}\), the single-slot and
pair upper squares give the unconditional bounds
\[
 \begin{split}
 \mathbb E Z &\le (1+e)\frac{1.154\,n}{\gamma(J-20)}+e,\\
 \mathbb E[Z(Z-1)] &\le
 (1+e)\frac{2(1.154)^2(n^2+7500n)}
               {(1-1/B)^2\gamma^2(J-40)^2}+e .
 \end{split}                                                   \tag{2}
\]
The pair bound uses (1). No statistical assumption on
prime occurrence enters (2).

| Lag | Selected \(n\) | Mean upper | Pair upper | Nominal pair term | Upper / nominal |
|---:|---:|---:|---:|---:|---:|
| 20 | 7,117,969 | .513970 | .528887 | .01308567 | 40.42 |
| 21 | 14,235,939 | 1.027939 | 2.114433 | .05234020 | 40.40 |
| 22 | 28,471,879 | 2.055877 | 8.455503 | .20935584 | 40.39 |

These upper bounds improve \(n(n-1)\) by more than
\(9.5\cdot10^{13}\) at every lag. They exceed even
the nominal first moments. For example a distribution
putting probability \(\mu/2\) at two primes and the rest
at zero has the nominal mean \(\mu\) and pair moment
\(\mu\), satisfying (2) but giving no singletons.
The upper sieve leaves a substantial gap to a positive
singleton guarantee.

## How much of the prime occurrence model is needed?

Use the [TF36 schedules](quadratic_line_radius_strip_singular_grid_cmspinoddmaskprice.md)
at \(\delta=13400\), with the same adverse mean and
second-factorial-moment scales as that calculation.
The two columns below independently vary the common
percentage error for both moments, or the inflation of
only the second while fixing the mean discount at 5%.

| Preliminary strike | Answers | Floor at 5% | Joint tolerance | Pair tolerance at 5% mean discount |
|---|---:|---:|---:|---:|
| None | 28 | .51721024 | 6.534% | 13.581% |
| Seven | 25 | .54596901 | 9.093% | 20.498% |

At each tolerance displayed the lower recursion still
clears half, and raising the tolerance by .001 percentage
point loses that certificate. The tolerances are conditional
model sensitivities.

### One population and one bounded statistic

Alternatively use **lag 21 only**, with eight fresh groups
for no preliminary strike or five with the strike at seven.
The last two groups have five terminal questions each and
the others have six. Take the last root by default. This
requires at most 28 or 25 answers respectively. The shared
population has the same genuine-prime count law because a
prime at this height cannot be a multiple of seven.

Let \(V\) be the continuation floor and \(f\) the terminal
reference success on a singleton, equal to 1 or \(40/49\).
Before false marks and terminal omission the expected
contribution is exactly
\[
 V+(f-V)\Pr(Z=1)-V\Pr(Z\ge3,\ Z\text{ odd}).
\]
For the recursions below \(V/(f-V)<.86\) at every step.
It suffices to assume the single inequality
\[
 \boxed{\Pr(Z=1)-.86\Pr(Z\ge3,\ Z\text{ odd})\ge .16125.}       \tag{3}
\]
Indeed replace the contribution by \(V+(f-V)\cdot.16125\)
and subtract the same false-mark and terminal-omission
charges. The maxima of \(V/(f-V)\) in these two calculations
are below .84733 and .72518, verifying the induction.
The distributional statement (3) follows from the original
5% lag-21 moments alone: its statistic pointwise dominates
\(Z(2-Z)\), whose assumed mean is at least .16184035.
Unlike that quadratic statistic, (3) assigns zero to all
even counts and a fixed penalty to every higher odd count.

| Preliminary strike | Starts | Old lag-21 moments | From (3) alone | T4-days per answer |
|---|---:|---:|---:|---:|
| None | 8 | .50704933 | .50463850 | 6.31727–7.23562 |
| Seven | 5 | .50164382 | .50009630 | 7.07535–8.10389 |

The common scalar lower input that just clears the arithmetic
recursion lies between .160121 and .160122 without strikes
and between .161213 and .161214 with the seven strike.
The two schedules retain .002 for total acquisition error,
one setup hour, 1.29201 M4-days for the terminal sieve,
86.06894–111.78257 T4-days for deterministic proof and
independent replay and 75 reserve days. Equation (3) remains
an unverified statement about genuine primes. It does not
supply the parity evaluator or an affordable discovery rate.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddpairprice.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddpairprice.py)
checked 166 complete local shifts and 424 frozen-window
sums. Ignoring the coincident case failed six controls.
All original 5% recursions matched the previous code.
Timed **.08 M4 CPU seconds**, .10 wall and 20,299,776
bytes peak RSS. No production powers, fitted models,
accelerator or cloud use.
