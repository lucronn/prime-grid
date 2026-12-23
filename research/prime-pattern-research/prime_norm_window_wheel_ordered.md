# A stopped ordinary scan on independent panel offsets

## Protocol · 2026-12-20

Keep the [unwrapped draw](prime_norm_window_wheel_twobands.md)
with a common denominator, intercept and slope. Use the
[short-interval occupancy moments](prime_norm_window_wheel_caps.md)
under Dirichlet GRH. Search by ordinary suffix and local
two-site or exhaustion calls. At a fixed cap \(C\) charge
all \(2C+g\) calls including each panel end, even on failure.
Compare with 5,306 ordinary and 4,502 arbitrary priority
calls at .50 net, with the same generation, proof, execution,
guards, seed, false marks, retries and independent replay.
Aim to recover at least three quarters of the 804-call gap,
meaning at most 4,703 ordinary calls. Also test the stronger
4,502-call target. Reject a schedule if it needs a different
reader or unpriced random access, omits an empty search or
fails its probability certificate.

Condition on the shared random variables. For a prime in
one panel, test a renewal bound on how many hypothetical
iid preceding panels would exhaust the budget before
reaching it. Compare their total excess by Wald's identity.
Use the mixed prime and occupancy pair bound for the cost
through the terminal prime. Allow a different number of
shorter panels using the same draw law and account for every
extra seed bit. First scan 16 to 96 panels and total
occupancy targets from 2,150 through 2,450 by two, using
equal prefix length rounded down. Retain the prior grid of
16-panel candidates as a control. Reoptimize the earlier
quadratic lower bound analytically or by integer search.
Test a direct endpoint bound as a control. Any further
refinement will be recorded before it is priced.

Check the loss formula against exact small shared mixtures
with strong dependence of success and occupied count. Test
the ordered suffix implementation against a direct list.
Seek counterexamples to independent terminal cost and to
dropping the terminal prefix. Check all chosen integer caps
against one less, count empty calls and test collisions or
duplicates. Use tiny arithmetic on one low-priority local
thread. No production draws, training, predictive holdouts,
GPU or cloud. Price any gain only as an allowance until
the certified reader exists.

### Refinement after the first grid

The first grid reached 4,562 calls at 84 panels and
4,818 at 16. Compare the new
[three-line prime bound](prime_norm_window_wheel_anchor.md)
by keeping the conditional renewal loss exactly the same.
Screen \(g=16,20,\ldots,120\) with total occupancy targets
2,170 through 2,320 by five. For each length use the
curvature at its Taylor minimum and 1.05 through 3 times
that minimum in increments of .05. Refine by one panel
and one unit of expected occupancy within 4 and 6 of the
best coarse values. Recheck the integer cap and its
predecessor in decimal, using the exact three-line
constraints. Test the earlier 16-panel lengths and
the 84-panel winner with the new bound. Include the
original one-sided endpoint control on each winning draw.

Also try absorbing conditional drift by Cauchy using
the implied number of missed opportunities rather than
charging all \(g\) panels. With \(D_\omega\) the
conditional expected number missed, \(0\le D_\omega
\le g M_\omega\) for conditional prime-count mean
\(M_\omega\). Use
\(\|D_\omega\|_2^2\le g x E D_\omega+
g s_p\|D_\omega\|_2\), with \(x=lp_-\) and
\(s_p=l d_p\), and test at the available probability
slack. Check the drift calculation on small mixtures.
Here a missed opportunity is a terminal panel with a
prime whose prefix would overrun the cap, counting
every panel separately.

### Width comparison before varying the denominator

At \(b=61\) the second grid gave 4,550 streaming calls
at 82 panels, two above the reported 4,548-call inventory.
Vary the shared prime interval to \([2^b,2^{b+1})\)
at \(b=62,63,64,66,70,75,80\). Repeat the second
grid, redoing the squared-multiplier constants, acceptance
probability, cost of seed storage and mask widths. Keep
166 bits per numerator and 4,096 odd draws. Compare
the one-word and wider divisors separately. Charge the
extra arithmetic against the available remainder and
give the overhead crossover under an explicit unit
price. Require .50 at each printed cap and failure at
one lower cap for the chosen certificate. Check the
wide conditional acceptance bound at its worst tested
panel count. Keep the ordinary reader and the .50
baseline fixed.

## Result

At the original 61-bit lower endpoint, **4,550 ordinary
calls** suffice under Dirichlet GRH and the existing
execution assumptions. With a 64-bit prime denominator
the bound is **4,543 calls** at a .50000059559 floor.
That recovers 94.90% of the gap between the 5,306-call
ordinary and 4,502-call priority schedules. The smallest
tested wider-divisor allowance is 4,538 calls. The
4,502-call target is still open for this stopping proof.

Read each panel in its original order and move on after
an empty suffix. Each occupied rank consumes a suffix
call for its first signed site and a local call to get
a second site or certify exhaustion. Stop on a singleton
or after \(C\) occupied ranks. There are at most \(g\)
empty calls, including unsuccessful searches. The reader
can discard each rank immediately. It needs neither a
stored list of indices nor a random permutation. The
algorithm for obtaining certified replies at the prices
below remains open.

### Population, moments and costs through a prime

Use \(g\) equal prefixes of length \(l\le 2^{19}\),
\(gl\le2^{23}\). Retain the fixed wheel through \(2^{25}\),
the full intercept \(v\), one common odd slope \(w\)
and the squared rounding law on one common denominator
\(q\). Each additional panel needs just a fresh independent
offset conditional on \(\omega=(q,v,w)\). The
[two-band sampler](prime_norm_window_wheel_twobands.md)
gives more than \(2^{166096620}\) prime lifts per slot
under GRH. Duplicates can occur and count with multiplicity.
All slots have the same sieve information.

Write \(P,K\) for the prime and occupied counts in one
panel. Each prime is occupied. Write \(M=E[P\mid\omega]\)
and \(\nu=E[K\mid\omega]\). The
[short-interval bounds](prime_norm_window_wheel_caps.md)
give prime rates \([p_-,p_+]\), occupancy rates
\([o_-,o_+]\), per-slot conditional deviations \(d_p,d_o\)
and within-panel pair bounds \(e_p,e_o\). In particular
\[
 \begin{aligned}
 x=lp_-&\le EM\le u=lp_+,&\quad \|M-x\|_2&\le s_p=ld_p,\\
 a=lo_-&\le E\nu\le lo_+,& \|\nu-a\|_2&\le s_o=ld_o.
 \end{aligned}
\]
For \(S_g\) the total occupancy of \(g\) panels, let
\(m=glo_+\), \(n=gl\), \(T=n(l-1)\) and
\[
 v_K=m+T(e_o-o_-^2)+n(n-l)(o_+^2+d_o^2-o_-^2).
\]
Then \(E S_g\le m\), \(\operatorname{Var}S_g\le v_K\).
This retains the covariance from the common draw.

Define \(Y=1_{\{P>0\}}\) and let \(Z\) count occupied
ranks up to and including the first prime, zero on
an empty prime list. No prime list is needed by the
algorithm. These variables describe its cost off the
debited false-singleton and guard events.
For an earlier occupied position and a later prime
the joint probability is at most
\[
    e_{op}=(1+2^{-91})(o_+p_++
                          \delta_1\sqrt{o_+p_+}).
\]
Indeed enlarge the first-index range to
\([0,V+2^{20}R)\) as in the earlier within-panel proof.
Average the later prime over the reference slope at
step twice the gap. The reference costs \(p_+\) per
occupied index. Fourier inversion of the error uses
the product of the padded indicator norms, giving
the square root term with the first absolute multiplier
bound \(\delta_1\). Therefore
\[
  E[YZ]\le H=u+\tbinom l2 e_{op}.
\]
This uses every possible later prime as an upper bound.
Dropping the terminal prefix or assuming independence
between success and its cost can undercharge a scan.

### Summing the lost opportunities

Conditional on \(\omega\), take a fresh terminal panel
with variables \(Y,Z\), independent of \(g\) preceding
panels with occupied prefix sums \(S_i\), \(S_0=0\).
This extra panel is a device for computing the probability
bound. At terminal location \(i+1\) the law of the actual
prefix and panel is exactly the law of \(S_i,Y,Z\).
If the search misses every prime despite having one,
some such location has \(Y=1,\ S_i+Z>C\). Define
\[
 T_C=\min(\{0\le i<g:S_i+Z>C\}\cup\{g\}),\qquad
 D_\omega=E[Y(g-T_C)\mid\omega].
\]
The union bound on missed success is \(D=E D_\omega\).
This counts even opportunities following an earlier
prime. For the conditional stopping identity, each
increment after \(T_C\) has conditional expectation
\(\nu\) given the terminal panel and previous increments.
Hence
\[
 \nu D_\omega=E[Y(S_g-S_{T_C})\mid\omega]
       \le E[Y(S_g+Z-C)_+\mid\omega].
\]
When \(T_C=g\) the left random quantity is zero.
Taking expectations and using the triangle inequality
for the positive part gives
\[
    aD \le E[M(S_g-C)_+] + H + s_o\|D_\omega\|_2 .
\]
Here \(E[Y\mid\omega]\le M\), and the bound requires
no division by a possibly zero conditional drift.

Put \(d=m-C,\ b=\sqrt{u^2+s_p^2}\) and
\(x_d=u\) for \(d\ge0\), \(x_d=x\) otherwise. Shift
\(S_g\) upward by \(m-E S_g\). Expand the positive
part into half the signed value plus half its absolute
value. The signed covariance equals
\(g\operatorname{Cov}(M,\nu)\), bounded by \(g s_p s_o\).
For the absolute part use Cauchy with \(\|M\|_2\le b\).
It follows that
\[
    E[M(S_g-C)_+]\le W=
       \frac{x_d d+g s_p s_o+b\sqrt{v_K+d^2}}2 .
\]
The first grid used \(D_\omega\le gM\), hence a loss
at most \((W+H+g s_o b)/a\). The refinement uses
\[
  \|D_\omega\|_2^2\le g E[M D_\omega]
      \le gxD+g s_p\|D_\omega\|_2 .
\]
With \(A=W+H,\ h=gx/a,\ j=g s_p+h s_o\), substituting
the bound on \(aD\) into this quadratic gives
\[
    D\le\frac{A+s_o(j+\sqrt{j^2+4h A})/2}{a}.
\]
The formula counts every possible overrun through the
actual success position. A one-sided bound on the total
occupancy alone also charges overruns after a success.

### Prime probability before truncation

For the first grid use the earlier quadratic on the
conditional chance of a prime in \(g\) panels. Writing
\(y=1-(1-x)^g,\ z=g(1-x)^{g-1},\ k=y-zx\),
\(u_2=l(l-1)e_p,\ w_0=x+s_p^2/u_2\), its optimum
curvature on the tested domain is
\[
 \alpha=\max\left\{\tbinom g2,\ \frac{k}{2x^2}
                \left(1+\frac{w_0}{\sqrt{w_0^2-x^2}}\right)\right\}.
\]
Differentiate \(\alpha s_p^2+\beta u_2\) with
\(\beta=z/2+\alpha x-\sqrt{\alpha(\alpha x^2-k)}\).
The replay increases the coefficient by \(10^{-35}\)
in decimal and checks the negative quadratic past one.

For the refinement use the
[three-line lower bound](prime_norm_window_wheel_anchor.md).
For any positive integer count \(n'\), the slack in
\(2kn'-n'(n'-1)\le k(k+1)\) is
\((n'-k)(n'-k-1)\ge0\). The resulting lines for
\(k=1,2,3\) in the conditional factorial moment \(U\)
meet at \(U=kM\), nonempty rate \(M/(k+1)\).
Taylor lower bounds at these knots, and zero at
\(U=3M\), suffice by concavity between the knots.
The [coefficient checks](prime_norm_window_wheel_anchor.py)
enforce the corresponding discriminants. Each certificate
uses \(y-\alpha s_p^2-\beta u_2\) before debits.

Subtract \(.002002+2^{23}(13404080092/10^{17})2^{-23}
+2^{-59}+2^{-259}\) for execution and retries, false
marks, sampling, guards and digit limits. Debit the full
original number of positions for every shorter schedule.
Subtract the renewal loss \(D\) last. Optimization uses
analytic inequalities on the sampler without candidate
labels, fitted parameters or predictive holdouts.

### Grid and width checks

The first grid found 4,562 calls on \(84\times64377\)
at \(C=2239\), net .50000676630. With just 16 panels
the first grid needed 4,818 at length 361,582 or 4,822
on the old grid of 4,096-step lengths. The new prime
bound and drift give 4,552 at the original 84-panel
winner and 4,782 at \(16\times361582\).

For \(q\in[2^b,2^{b+1})\), use
\[
 C_b=\frac{2^{b+1}}{\log(2^{b+1})}
      -\frac{1.25506\,2^b}{\log(2^b)},\qquad
 W_b=\frac{1.00001\lfloor(166096532+b+1)/b\rfloor}{C_b}.
\]
The [squared rounding estimate](prime_norm_window_wheel_twobands.md)
uses \(\delta_1=2W_b+5/2^b,\ \delta_2=2\sqrt{W_b}+5/2^b\).
At \(b=61\) retain the older outward rounding. Recompute
each rate pair with
\(f^*=f_+(1+2^{-91}),\ d_f=f_+-f_-+\delta_2\sqrt{f^*},
\ e_f=f^*(f_++\delta_1)\).
The short-coordinate bands need at most \(b+23\) and
\(b+21\) bits by bounding the two positive linear forms
over ranks below \(2^{19}\). The ceiling on the 13-base
denominator test exceeds \(2^{81}\).

The tape contains
\(\lceil(166096644+4096(b-1)+3(g+1)166)/8\rceil\)
bytes. Even with 120 panels the rejection and guard
debit fits \(2^{-59}\), by adding
\((1-2C_b/2^b)^{4096}+363\,2^{b+1-166}\) to
\(2^{23-86}\). Each schedule pays for the common
wheel, all denominator tests and \(g+1\) rounded
long quotients and their shifts. For \(b\ge64\)
the divisor can exceed one unsigned 64-bit word.

| \(b\) | Panels × ranks | \(C\) | Calls | Net floor | One fewer occupied | Tape bytes |
|---:|---:|---:|---:|---:|---:|---:|
| 61 | 82 × 65,829 | 2,234 | 4,550 | .50000200210 | .49985134655 | 20,797,968 |
| 62 | 77 × 70,072 | 2,234 | 4,545 | .50000216055 | .49985506889 | 20,798,168 |
| 63 | 81 × 66,552 | 2,231 | 4,543 | .50000059559 | .49985018634 | 20,798,929 |
| 64 | 79 × 68,268 | 2,231 | 4,541 | .50000028471 | .49984646984 | 20,799,317 |
| 66 | 77 × 70,041 | 2,231 | 4,539 | .50000015597 | .49984644837 | 20,800,216 |
| 70 | 74 × 72,880 | 2,232 | 4,538 | .50000303698 | .49985286086 | 20,802,078 |
| 75 | 74 × 72,848 | 2,232 | 4,538 | .50000273699 | .49985590620 | 20,804,638 |
| 80 | 74 × 72,848 | 2,232 | 4,538 | .50000332855 | .49985650074 | 20,807,198 |

The prior column tests the same sufficient inequality
at \(C-1\). It gives no lower bound on the calls any
other algorithm requires. Grid screening used binary
floats, followed by 65-digit decimal checks with
\(10^{-32}\) probability padding. At \(b=63\),
\(n=5390712,\ m=2226.98037610296,\ v_K<2229.256251\),
\(\alpha=4536,\ \beta\approx25.28296387850\),
\(H<.131550332\). The pre-truncation floor exceeds
.51186782921. The direct Cantelli control needs 5,395
calls on this identical draw.

### Calendar and validation

Retain 75 days, 9,400 assumed setup seconds, .0010003
per original position, one CPU second and a projected
4,981,829.14 T4 seconds for the deterministic guarded
base-3 proof and independent base-6 replay. From
11,479,621.26092 fixed seconds, a Julian year leaves
20,077,978.73908 seconds for all acquisition, remaining
generation, certification, records and transfers.
The 4,543-call allowance is **4,419.54 seconds per
call** with common setup, or **4,254.01** charging
9,400 seconds separately at each panel. The 4,538-call
case allows 4,424.41 seconds including multiword costs.
Relative to 4,543 calls, at common price \(t\) it saves
time only if the total additional overhead is below
\(5t\). Actual quotient, mask and reader prices are open.

On the matched \(b=63\) draw, the count cap falls
15.79% from 5,395 to 4,543. At an assumed 1,000 seconds
per call including overhead, total time at .50 falls
from .53472 to .50773 years, 5.05% or 1.05317-fold.
At one second per call it falls from .363938 to
.363911 years, .00742%. These are price sensitivities.
The explicit coordinate walk still requires at least
\(2^{166096400}\) visits. The next test is a certified
ordinary suffix and local exhaustion reader, timing
every empty query and its preprocessing. There is no
measured end-to-end saving or proposed prime.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_window_wheel_ordered.py
~~~

The [replay](prime_norm_window_wheel_ordered.py) checked
5,103 ordered scans against direct lists, including 1,575
with repeated panels, 42 exact stopping laws and 1,764
shared-mixture drift inequalities. Omitting the terminal
prefix failed four controls. A positive cost correlation
violated the independent terminal estimate, and 126
mixture comparisons lost shared dependence. An intermediate
report tried to print a missing 16-panel solution on the
narrower occupancy grid. The corrected replay uses the
prespecified earlier lengths for that control.
Four low-priority M4 runs including that run used .85 CPU
and .93 summed wall seconds, peak RSS 22,249,472 bytes.
The renewal bound awaits independent review. No production
draws, training, GPU or cloud.
