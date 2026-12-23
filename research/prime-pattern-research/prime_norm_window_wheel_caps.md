# Stopping at the second site on the unwrapped panel draw

## Protocol · 2026-12-20

Use the actual [two-band sampler](prime_norm_window_wheel_twobands.md),
one fixed passing wheel class, one uniform long intercept,
one shared random denominator, sixteen offsets and one
odd slope. Keep every sampled panel and charge all
positions and existing proof and execution debits. A
reader may stop at the first prime off the false-mark
event. Require a certificate for each empty suffix and
for absence of a second distinct site at a singleton.

First try to recover the [conditional occupancy
estimate](prime_norm_window_wheel_conditional.md) on
ordinary intervals of only \(R/2\) lifts, including
step \(2g\) for \(1\le g<2^{19}\). The earlier vertical
error is too large. Move to \(\sigma=1/2+2^{-30}\),
remove the isolated principal estimate before taking
means, and average the nonprincipal second moment over
each dyadic range of heights. Check the far-period
tail by monotone phase increments and the short-period
part by direct integration. Target absolute vertical
error below \(2^{-60}\) and occupancy within
\((.00041311427,.00041311433)\).

Use the actual squared rounding multiplier for the
mean-square deviation and pair probability of occupied
ranks. Compare a full-list Markov cap, first and
second moment caps with two returns, and a shorter
panel prefix when stopping on a singleton. For an
at-least-one-prime bound use the conditional panel
mean and second factorial moment. Try both a tangent
bound and the existing two-arm guarantee. Compare
prefix counts 1 through 16, all setup and slot costs,
at .50 net. Test a randomized order only if the input
and all empty searches can be charged explicitly.
Report any dependence on unimplemented primitives.

Use tiny signed lists with an independent divisor
count, direct enumeration of the stopping rule, and
all small panel laws for the lower probability and
variance formulas. Check dyadic kernel and character
identities separately, including a dropped term, a
lost sign or a missed second-site control. Require
the preceding integer cap to fail its stated bound.
Use one low-priority M4 thread. No production labels,
training, predictive holdouts, GPU or cloud.

### Refinement before pricing

After each integer number \(g\) of complete panels
also allow a prefix of the next in increments of
8,192 positions. Use a lower tangent at the prime
mean for the conditional chance of at least one
prime, optimizing the quadratic coefficient over
integers from \(g(g-1)/2\) through 512. Price a
partial panel by using the no-prime probability of
the full panels times its first moment and subtracting
half its second factorial moment. Control the cross
term by Cauchy. Compare a contiguous deterministic
suffix with the [priority excess bound](prime_norm_window_wheel_wrap.md),
paying 128-bit keys and a global heap. Check examples
where conditioning on a successful search changes
the number of returned sites.

### Balanced prefixes before the second price comparison

A provisional split into ten whole panels and part of
an eleventh suggested 2,259 occupied ranks with priorities
or 2,667 deterministically. Compare equal shorter
prefixes of all 16 panels in steps of 4,096 ranks,
holding the generation and position charges fixed.
Test the full 16-panel lower bound against discarding
the later panels. Also test the direct proof of the
occupancy formula against the singular and ordinary
terms in the earlier contour.

## Result

On all sixteen panels, keeping the earlier .51069252
success certificate, a one-sided variance bound allows
**4,032 occupied positions, 8,064 signed sites and 8,080
reader calls** at a .50001378 net floor. The original
[full-list Markov cap](prime_norm_window_wheel_cells.md)
was 784,518,493 signed sites. A new bound for finding
any prime permits shorter prefixes and **5,306 ordinary
calls** or **4,502 calls in random priority order**.

These are conditional limits on work returned by a
reader. Constructing an efficient reader that certifies
empty suffixes and exhausts singleton positions remains
open. All probability claims assume Dirichlet GRH and
the [two-band execution assumptions](prime_norm_window_wheel_twobands.md).
The final primary proof and independent replay are
deterministic.

### Stopping rule

For the label \(N=72t+17\) count signed integer pairs
with \(2x^2+x+9z^2-2z=t\). By the
[norm correspondence](prime_norm_window_thinning.md)
the count is \((1*\chi_{-8})(N)/2\). A prime has one
site. Two distinct sites rule out a prime, and distinct
sites have different vertical coordinates since
\(2x^2+x\) is injective on integers. Every composite
singleton lies in the old false-mark event. Thus a
reader can skip a position as soon as it finds a second
site, and can propose a singleton only after establishing
exhaustion. On an empty suffix it must certify emptiness.
Every proposal incurs a guarded proof attempt and
independent replay in the budget.

### Short intervals of occupied labels

Use \(r=166096404,\ X=2^{2r},\ D=2^{110730965}\),
\(Y=2^{25},\ P=\prod_{5\le p\le Y}p,\ B=P/\varphi(P)\),
\(R=2^{r+128},\ V=2^{r+240},\ L=2^{19}\).
Fix any passing class \(c\bmod P\) in
\[
 N(y)=X+1+D(3+18(c+Py)).
\]
On an interval of \(m\ge R/2\) lifts, consecutive or
of step \(2g\) with \(1\le g<L\), within the padded
label range \([X,1.57X]\), the occupied fraction satisfies
\[
     o_- = .00041311427 < p_{\rm occ}
         < .00041311433 = o_+ .
\]
This also applies after any fixed translation of the
lift interval within that envelope.

Write \(Q=18DP\) times the step. All factors of \(2g\)
already divide \(18DP\). The progression remains reduced
and \(\varphi(Q)=Q/(3B)>2^{159000000}\).
Take a half-open interval in units of \(X\) of length
\(\ell=Qm/X>2^{-7000000}\), using the
[wheel size](quadratic_heath.md). Smooth inner and
outer indicators by moving each endpoint inward or
outward by \(\epsilon=\ell 2^{-70}\) and convolving
twice with a centered uniform density of width
\(\epsilon\). As in the
[fixed-class contour](prime_norm_window_wheel_conditional.md)
these bracket the count. Take
\(\sigma=1/2+2^{-30}\), so \(X^\sigma/m\le2^{-126}\).

For \(\chi=\chi_{-8}\) let \(f_{\rm occ}(n)\) indicate
that all inert valuations are even. For a character
\(\xi\bmod Q\) its twisted series has square
\[
 F_\xi(s)^2=L_Q(s,\xi)L_Q(s,\xi\chi)
 \prod_{p>Y,\ \chi(p)=-1}(1-\xi(p)^2p^{-2s})^{-1}.
\]
This is the fixed-class Euler product, since the modulus
removes every small prime. The square root of the last
product has modulus at most \(\sqrt{\zeta(2\sigma)}<2^{15}\).
Twisting permutes the characters, so by AM–GM the average
of \(\sqrt{|L_Q(s,\xi)L_Q(s,\xi\chi)|}\) is at most the
average of \(|L_Q(s,\xi)|\). Isolate the one principal
\(L_Q\) in that average. Its contribution on the new line
is at most \(5(1+|t|)2^{2063689}/\varphi(Q)\) by the
fractional-part formula for zeta. The other characters
need a bound averaged in height.

### A dyadic height estimate

For \(U\le t\le2U,\ U=2^j,\ j\ge0\), take \(K=8U\).
Subtract constants on complete periods. For nonprincipal
\(\xi\), with \(s=\sigma+it,\ u=a/Q\),
\[
 L_Q(s,\xi)=\sum_{a=1}^Q\xi(a)
 \left[a^{-s}+Q^{-s}\left\{\sum_{k=1}^{K}(k+u)^{-s}
 +\sum_{k>K}((k+u)^{-s}-k^{-s})\right\}\right].
\]
The tail in braces is
\(-s\int_0^u\sum_{k>K}(k+y)^{-s-1}\,dy\).
For \(Z<k\le2Z,\ Z\ge K\), the phase increments
\(\theta_k=t\log(1+1/(k+y))\) decrease between
\(U/(4Z)\) and \(2U/Z\le1/4\).
For \(z_k=\exp(-it\log(k+y))\), sum
\(z_k=(z_k-z_{k+1})/(1-\exp(-i\theta_k))\).
The reciprocal has constant real part and monotone
imaginary part, with modulus bounded by \(8Z/U\).
Each partial sum thus costs at most \(32Z/U\).
Partial summation with the decreasing weight
\((k+y)^{-1-\sigma}\), followed by \(|s|\le3U\)
and a geometric sum over \(Z=K,2K,\ldots\), bounds the
tail in braces by \(1024K^{-\sigma}\).

For the finite sum in braces integrate its squared
modulus over this band and divide by \(U\). The
diagonal is at most \(1+\log K\). The cross terms
in absolute value total at most
\[
 \frac4U\sum_{k<l\le K}
 \frac1{\sqrt{kl}\log((l+u)/(k+u))}
 \le\frac4U\sum_{l\le K}(8+3(1+\log l)).
\]
Use \(\log((l+u)/(k+u))\ge(l-k)/(l+1)\), splitting
the sum at \(k=l/2\). The entire mean square is
below \(1024(1+\log K)\). By character Parseval
on the displayed vector, Cauchy and the triangle
inequality in mean square, the nonprincipal contribution
to the average absolute \(L_Q\), also averaged over
the band, is at most
\[
     2^{15}+32\sqrt{1+\log(8U)}+1024 .
\]
Here \(Q^{1/2-\sigma}\le1\). At \(|t|\le1\) subtract
all complete-period constants and bound the differences
absolutely by \(3|s|\) inside the braces. Negative
heights have the same estimates by conjugation.

The displayed bound is below \(2^{18}\) through
\(j=7100000\), and below \(2^{18}(1+j-7100000)\)
afterwards. The smoothed Mellin transform on the
new line is bounded by the minimum of
\(4\ell,\ 4/|t|,\ 64/(\epsilon^2|t|^3)\) from its
support, total variation and third derivative measure.
The middle bound cancels each band length, so the
first \(<2^{23}\) bands on both signs cost below
\(2^{44}\) together. The cubic tail is summable with
the indicated linear loss. The principal contribution
is negligible since the integral of
\((1+|t|)|\widehat w(s)|\) is below \(2^{7100010}\).
Allow \(2^{45}\) including the low heights. Normalizing
by \(m\) leaves vertical error below
\(2^{-126}2^{15}2^{45}<2^{-60}\).
For the contour move, absolute period differences
give linear growth on the horizontal sides, sufficient
with cubic Mellin decay.

### The two cuts

Under Dirichlet GRH the only cuts in the shifted
half-plane come from the principal character and the
lift of \(\chi\). Their series coincide and their
weights at the reduced residue are both one. Put
\[
 m_0=\frac{\pi}{\sqrt{18}}\prod_{p\mid P}(1-\chi(p)/p).
\]
As in the [original cut estimate](prime_norm_window_wheel_density.md),
the regularized principal function
\(A(s)=\sqrt{s-1}F_1(s)\) satisfies
\(A(1)^2=m_0J(1)/(3B)\) with \(1\le J(1)\le e^{1/Y}\).
For \(0\le u\le.01\), the lower and upper factors
for \(A(1-u)\widehat w(1-u)\) relative to
\(A(1)(\ell\mp2\epsilon)\) are \(e^{-34u}\) and 1.
The extra powers in \(Q\) have no effect on the Euler
factors. On the rest of the cut use
\(A(1-u)<2^{17}\), from the regularized zeta bound,
partial sums of \(\chi\) and the inert tail.
The Mellin factor is at most \(4\ell\) and
\(X^{-.01}\) makes this cost negligible.
Integrating the two jumps, using \(Q/\varphi(Q)=3B\)
and \(2\epsilon/\ell=2^{-69}\), gives
\[
 2\sqrt{\frac{3Bm_0}{\pi(\log X+34)}}-2^{-59}
 \le p_{\rm occ}\le
 2\sqrt{\frac{3Bm_0e^{1/Y}}{\pi\log X}}+2^{-59}.
\]
The earlier wheel census encloses these endpoints
by .00041311427816 and .00041311432215.

### Joint moments on the actual draw

Use \(v<V\) uniform and the common prime denominator
in \([2^{61},2^{62})\), squared rounding, independent
offsets \(a_j\) conditional on that denominator, and a
shared odd slope \(w\) from the
[two-band draw](prime_norm_window_wheel_twobands.md).
Positions are \(v+a_j+iw\). For either the occupancy
or prime flag let \([a,b]\) be its rate bracket,
using \([o_-,o_+]\) or the earlier \([p_-,p_+]\).
Put
\[
 b^*=b(1+2^{-91}),\qquad
 d=b-a+.000016741\sqrt{b^*},\qquad
 e=b^*(b+1.402\cdot10^{-10}).
\]
Condition on the denominator, \(v,w\). Let \(M_l,U_l\)
denote the mean and second factorial moment of the
flag count for a panel prefix of length \(l\). Then
\[
 la\le E M_l\le lb,\quad
 \|M_l-la\|_2\le ld,\quad E U_l\le l(l-1)e .
\]
Indeed the padded flag on \([0,V+2^{21}R)\), extended
by zero, has squared norm at most \(Vb^*\).
The reference offset law averages an interval of
\(R/2\) lifts after fixing its other summand. The
RMS multiplier error is at most .000016741. For a
pair at gap \(g\), enlarge the first-index interval
to \([0,V+2^{20}R)\) by positivity before replacing
the slope. The second flag now uses step \(2g\)
on an interval of \(R/2\) samples. Fourier inversion
against the first flag costs at most \(Vb^*\) times
the mean absolute multiplier error \(1.402\cdot10^{-10}\).
This is the same argument for either flag and for
any fixed translation of the padded range in the
stated envelope.

For the total occupied count \(K\), lengths \(l_j\),
\(n=\sum l_j\), \(T=\sum l_j(l_j-1)\), use the
occupancy constants to get
\[
 E K\le\mu=nb,\qquad
 \operatorname{Var}K\le v_K=\mu+T(e-a^2)
    +(n(n-1)-T)(b^2+d^2-a^2).
\]
Conditional independence across panels gives products
of conditional means. Cauchy bounds their covariance
by \(l_jl_k d^2\), retaining the shared randomness.
For the first eight full panels this gives
\(\mu=1732.72708677632,\ v_K<1735.509407723975\)
and \(E K^2<3004078.666656077\). Different translations
can be dependent.

### Probability of at least one prime

Use the prime constants for \(g\) equal panels of
length \(l\). Put \(M=M_l,\ U=U_l,\ x=lp_-\),
\(y=1-(1-x)^g,\ z=g(1-x)^{g-1}\).
Bonferroni and conditional independence give
\[
  \Pr(\text{any prime}\mid q,v,w)
  \ge 1-(1-\min(1,(M-U/2)_+))^g
  \ge y+z(M-x)-\alpha(M-x)^2-\beta U .
\]
For the second inequality at \(U=0,\ 0\le M\le1\)
use Taylor with \(\alpha\ge\binom g2\). Above one the
quadratic is negative and decreasing for each retained
choice. At \(U=2M\) the quadratic is negative because
\[
 (z+2\alpha x-2\beta)^2
       <4\alpha(\alpha x^2-y+zx).
\]
Use concavity between the endpoints and monotonicity
of the quadratic in \(U\) afterwards. The resulting
gross floor is \(y-\alpha(ld)^2-\beta l(l-1)e\).
The replay chooses \(\alpha\) from
\(\max(2,\binom g2)\) through 512, using the smaller
root for \(\beta\) plus \(10^{-35}\). For all 16 full
panels the pair is \(164,\ 5.165046358315\) to the
shown precision. For the two winning shorter schedules
it is \(174,\ 5.974226232425\) and \(174,\ 6.060149222986\).

For \(g\) full panels and an extra prefix \(h\), add
\[
 (1-x)^g h p_- -
 z\{h p_-L(p_+-p_-)+Lh d^2\} - h(h-1)e/2 .
\]
Indeed the probability that all full panels are empty
is at least \((1-M)_+^g\) conditionally. Multiply its
convex lower tangent by the extra conditional mean,
use Cauchy on the two deviations, and subtract the
extra factorial moment divided by two. This calculation
charges dependence even when the count of outputs
changes on successful draws.

All schedules debit
\(.002002+2^{23}(13404080092/10^{17})2^{-23}
+2^{-59}+2^{-259}\)
for execution, false marks, sampling, guards and proof
digits, using the full original slot count throughout.
Priority order additionally pays \(\binom n2 2^{-128}\)
for any collision among the independent 128-bit keys.
The grid optimizes analytic inequalities on one fixed
law, with no label-dependent selection.

### Stopping costs and comparison

In ordinary order, debit Cantelli's bound
\(v_K/(v_K+(C+1-\mu)^2)\) for \(K>C\), with
\(C+1>\mu\). In priority order, at any realization
with a prime the uniform order loses that prime with
probability at most \((1-C/K)_+\). Apply the
[priority majorant](prime_norm_window_wheel_wrap.md)
with \(a'=\mu-v_K/t,\ b'=\mu+t,\ t>0\),
\(C_*=2b'^2/(3b'-a')\). For \(C\ge C_*\) the
loss is bounded by
\((1-C_*/b')((K-a')_+/(b'-a'))^2\), with expectation
at most \(v_K/(3t^2+2\mu t+v_K)\). Shift the random
variable upward to mean \(\mu\) before bounding the
positive-part square. The calculation verifies the
preceding integer cap fails the chosen bound.

Each processed position needs one suffix search and
one local call, with up to one extra suffix search per
panel. In priority order merge the first occupied
indices from all panels by a heap. An index-only head
allows both signed sites to be returned in the local
call. If heads include a first site, reserve up to
one extra prefetched site per panel. The key order
requires arbitrary permuted suffixes.

| Schedule | Before truncation | Occupied cap | Calls | Net floor | Seconds per call |
|---|---:|---:|---:|---:|---:|
| Earlier certificate, full draw, ordinary | .51069252 | 4,032 | 8,080 | .50001378 | 2,484.89 |
| Any prime, full draw, ordinary | .65912013 | 3,601 | 7,218 | .50195076 | 2,781.65 |
| Any prime, full draw, priority | .65912013 | 2,916 | 5,848 | .50024622 | 3,433.30 |
| 16 × 352,256, ordinary | .52263527 | 2,645 | 5,306 | .50003131 | 3,784.01 |
| 16 × 335,872, priority | .50643943 | 2,243 | 4,502 | .50000965 | 4,459.79 |

With only the first moment, the two-return cap on
the earlier certificate is 648,097 sites by
\(\min(C_i,2)\le2\,1_{\{C_i>0\}}-1_{\{\text{prime}\}}\)
for site count \(C_i\). The ordinary prefix winner
uses \(n=5636096,\ \mu=2328.35202285568,\ v_K<2333.491\).
It permits 5,290 signed sites. The priority winner
uses \(n=5373952,\ \mu=2220.05657993216,\ v_K<2224.729\).
It permits 4,486 signed sites with index-only heads
or 4,502 including prefetch. Its input grows from
20,793,859 to 106,777,091 bytes.

Charge 75 days, 9,400 seconds of setup, .0010003
seconds for each of the original \(2^{23}\) slots,
one CPU second and 4,981,829.14 projected T4 seconds
for the base-3 proof and independent base-6 replay.
The total is 11,479,621.26092 seconds, leaving
20,077,978.73908 seconds in a Julian year. The table
allocates all this remainder to acquisition, certificates,
key generation and sorting, indexing, heap operations
and transfers. For the ordinary winner a direct rank
reader plus second-site calls would have 5,638,741
calls at 3.56 seconds each. A
[binary occupancy tree](prime_norm_window_wheel_occupied.md)
costs at most \(g+C+2\sum_{j<19}\min(C,g2^j)=69011\)
calls at 290.94 seconds each.

As a sensitivity only, one second per full-list site
versus one second per ordinary call including overhead
on the same full draw and earlier certificate gives
25.22366 versus .36402 years at .50, a modeled
69.29-fold improvement or 98.56% saving. The shorter
priority schedule would take .36391 years at the same
unit price. The actual
[coordinate sweep](prime_norm_window_wheel_twobands.md)
still requires at least \(2^{166096400}\) horizontal
visits. No end-to-end saving has been measured. The
decisive test is a certified first-occupied search
and second-site or exhaustion query with a total cost
below the relevant allowance, counting all empty work.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_window_wheel_caps.py
~~~

The [replay](prime_norm_window_wheel_caps.py) checked
48 dyadic height examples and 12,000 signed counts
against an independent divisor sum. Restricting signs
changed 4,729 counts. Returning at most two sites
saved 766 sites, while stopping at the first site
would misclassify 2,460 positions. All 384 ordinary
suffix scans agreed with the direct singleton list.
It checked 1,314 panel laws, 16 shared mixtures and
1,134 priority inequalities. Six mixtures lost
dependence under marginal multiplication, and six
changed the mean cost on the designated success event.
Two low-priority local M4 runs used 1.31 CPU and 1.43
summed wall seconds, peak RSS 21,905,408 bytes. The
analytic bound awaits independent review. No training,
production draws, predictive holdouts, GPU or cloud.
