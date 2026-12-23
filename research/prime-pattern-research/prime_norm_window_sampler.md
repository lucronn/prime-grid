# Drawing a prime candidate from a squared Ramanujan sum

## Protocol · 2026-12-20

Use the linear Selberg score arising from the
[combined angles](prime_norm_window_resonances.md).
Optimize for a **draw** and a verifiable candidate. Give
no speed credit for a distribution without a practical
way to generate it. Test two different populations,
each with no prior exclusions, and use Dirichlet GRH
for the same fixed-progression prime counts and the
seventh-root deterministic proof and independent replay.

1. On a light wheel of modulus \(56\cdot3^{69863450}\)
   use \(2^{221461850}\) consecutive starts and level
   \(2^{110730880}\). Give an analytical bound for two
   independent draws from the square of the score. Compare
   frequency packets of radius \(2^{18}\) with the exact
   coherent inverse Fourier transform. Measure total
   variation and the squared mass at primes. Check
   dephasing, incoherent mixtures, endpoint and conjugate
   errors. Price explicit construction and the size of
   a coherent frequency register.
2. Seek a classical realization with two random integers
   per panel rather than a coherent register. On the
   original base wheel through \(2^{25}\), use cyclic
   indices with \(2^{172000000}\) starts and level
   \(2^{85999000}\). Require a rigorous one-bit threshold
   criterion even for approximate scores. Account for
   duplicates and all correlations, with three or four
   primary proofs, one replay, a failed-run allowance and
   all input and slot costs. Compare a fifth attempt.
3. Use exact small divisibility sums, independent
   primitive-frequency synthesis, exhaustive cyclic panels,
   trial primality and both proof ladders. Test scaling
   on distinct miniature populations without transfer
   assumptions. On one low-priority offline M4 thread
   record probes, timings, memory and repeats. Keep
   production labels and predictive holdouts untouched.

## Conditional probabilities and the remaining cost

At the target size, sampling the square on the light wheel
would give two independent draws a conditional probability
above .55238 after the allowances below. A second construction
would need only a pass or fail decision at each site. Four
panels of 3,145,728 sites, with score errors at most .01
in units of the prime score, give a conditional floor above
.50444. This requires about a quarter of a second per site,
including a share of all outstanding work. Both constructions
lack a method of generating the draws at these prices.

The estimates assume Dirichlet GRH for the counts of primes
in arithmetic progressions. Each candidate still requires a
deterministic proof. The discovery probabilities exclude
competition for priority and the publication process.

## Supply and second moment

Use \(H=332192840,\ X=2^H,\ D=3^{69863450}\) and
\(Y=8\cdot3^{209590327}\). For both wheels let \(o\)
be the first integer at least \(Y\) congruent to five
modulo eight, two modulo seven and one modulo \(m/56\).
The three moduli are pairwise coprime. Use the \(L\)
labels \(o+mj,\ 0\le j<L\), with zero prior exclusions.

* For \(m=56D,\ L=2^{221461850}\), the base-two logarithms
  of \(m,Y,Y+mL,D^3\) are approximately 110730954.22836,
  332192811.80888, 332192811.81640 and 332192845.26302.
* For \(m=8D\prod_{5\le p\le2^{25}}p,\ L=K=2^{172000000}\),
  the [wheel bounds](quadratic_line_radius_strip_grh.md)
  give \(mK<2^{-450000}Y\). Here and below \(p\) in a
  product denotes a prime.

Thus \(10^{99999999}<Y\le o+mj<2Y<X<D^3\).
Write \(V=\varphi(m)/m\), equal to \(2/7\) or between
.03225094861 and .03247138845 respectively. The
[conditional endpoint estimate](quadratic_line_radius_strip_grh.md)
on \((o-m,o+(L-1)m]\) costs less than \(2^{H/2+30}\)
in the count. Integrating the logarithmic density implies
\[
 \frac1{VH\log 2}-2^{-180}\le\rho\le
 \frac1{V(H-34)\log 2}+2^{-180}.
\]
There are over \(L/2^{27}\) prime indices in either case.
All logs without a subscript are natural.

For the level \(z\) of the selected wheel, use the
[Selberg expansion](cf_sieve.md)
\[
 f(n)=\sum_{\substack{q\le z\\ (q,m)=1}}
    \frac{\mu(q)c_q(n)}{\varphi(q)},\qquad
 G=\sum_{\substack{q\le z\\ (q,m)=1}}
    \frac{\mu(q)^2}{\varphi(q)}\ge V\log z .
\]
Here \(c_q(n)\) is the sum of \(e(an/q)=\exp(2\pi i an/q)\)
over primitive numerators. Primes exceed \(z\) and give
\(f=G\). For the bound group the reciprocals of integers
coprime to \(m\) through \(z\) by radical, then extend each
group to all exponents. Restoring every part supported on
the primes of \(m\) costs at most \(1/V\) in the harmonic
sum. [Details](probe.md)

For any progression of \(J\) terms of step \(m\) times a
power of two, the reduced frequencies remain distinct and
separated on the circle by \(1/z^2\). The normalized inner
product of two tones of difference \(v\ne0\bmod1\) has
magnitude at most \(1/(2J\|v\|)\). Summing outwards in
each direction over at most \(z^2\) tones bounds the absolute
off-diagonal row sums by
\[
 \epsilon_J=z^2(1+2\log z)/J .
\]
Consequently mean squared scores are between
\((1-\epsilon_J)G\) and \((1+\epsilon_J)G\), since \(G\)
is the squared norm of the coefficient vector. This bound
also applies with the corresponding norm for other coefficients.

## Two coherent draws

Take \(z=2^{110730880}\) on the light wheel. Then
\(G>21929370.6494,\ \epsilon_L<2^{-62}\). Selecting \(j\)
with probability proportional to \(f(o+mj)^2\) places at
least \(\rho G/(1+\epsilon_L)>.33333313264\) of the mass
on primes. Two independent draws with replacement exceed
.55555528 before execution loss.

For each \(\gamma=am/q\bmod1\) use the packet
\[
 u_\gamma(k)=L^{-1}\sum_{j=0}^{L-1}e((\gamma-k/L)j)
\]
with coefficient \(\mu(q)e(ao/q)/\varphi(q)\). Keep only
bins of cyclic distance at most \(b=2^{18}\) from \(L\gamma\).
Let \(v_\gamma\) denote the kept part, \(t_\gamma=u_\gamma-v_\gamma\).
Packet centers have separation at least \(\Delta=L/z^2=2^{90}\).
For center distances \(d\) from one fixed packet,
\(\sum 1/d\le2\epsilon_L\). The kept supports are disjoint.

At distance \(r>0\) a coefficient of the unit packet is bounded
by \(1/(L\sin(\pi r/L))\le1/(2r)\). On each side of the
center integrate the decreasing squared cosecant bound from
\(b-1\) to \(L/2\). Using \(\cot x\le1/x\) gives
\[
 \|t_\gamma\|^2\le 2/(\pi^2(b-1)),\qquad
 \|v_\gamma\|_1\le 3+\log b<16 .
\]
For different packets expand the inner product of tails.
The full inner product costs at most \(1/(2d)\), the
two mixed products together at most \(16/(d-b)\), and
the kept pair gives zero. The sum is below \(17/d\).
Thus the relative norm error of the combined vector is at most
\[
 \eta=\sqrt{\frac{2/(\pi^2(b-1))+34\epsilon_L}{1-\epsilon_L}}
       <.000879217 .
\]
This bounds total variation of the normalized squared outputs.
Indeed Cauchy on the sum of absolute differences of squares
gives an upper bound of the sine of the angle between the
normalized complex vectors after phase alignment. That sine
is the distance of the ideal unit vector to the span of the
approximation. The inverse unitary Fourier transform preserves
the angle. Two independent clipped draws therefore give
\[
  1-(1-\rho G/(1+\epsilon_L)+\eta)^2-.002002-2^{-60}
      >.55238 .
\]
This allows exact preparation of the clipped vector. A practical
sampler must also bound every further source of error.

### Size and two shortcuts that fail

Even before widening the packets there are more than
\(z^2/64=2^{221461754}\) nonzero primitive tones. Start with
\(\sum_{q\le z,(q,42)=1}q\ge z^2/7-42z\). For each
\(p\ge5,\ p\ne7\), remove denominators divisible by
\(p^2\) and pairs with both entries divisible by \(p\).
Summing the two triangular counts for that prime costs at most
\(z^2/p^2+z[p\le\sqrt z]+z/p\). The sum of \(1/p^2\)
over these primes is at most \(1/25+1/10-1/49<.120\)
by comparison with the odd integers and an integral.
The remaining error is bounded by \(z^{3/2}+z(1+\log z)\).
A full coherent transform needs 221,461,850 logical address
qubits alone. This count applies to that circuit, while the
tone count applies to explicit preparation.

1. Consider mixtures of normalized squared sums of at most
   \(2^{67}\) whole \(c_q(n)\) each with one complex coefficient
   per denominator. Fix each component and its mixing probability
   before the index draw. Cauchy at primes and the Gram bound
   give an upper probability of \(\rho\sum_q\mu(q)^2/\varphi(q)\)
   divided by \(1-\epsilon_L\) on that subset. For \(q\le Q=2^{110}\)
   the sum is at most
   \((1+\log Q)\prod_p(1+1/(p(p-1)))<2(1+\log Q)\).
   This follows from \(q/\varphi(q)=\sum_{d\mid q}\mu(d)^2/\varphi(d)\)
   and \(\zeta(2)\zeta(3)/\zeta(6)<2\). For \(q>Q\) use
   \(q/\varphi(q)\le\zeta(2)\sum_{d\mid q}1/d<2(1+\log q)\)
   and monotonicity of \((1+\log q)/q\). All such components
   and their mixtures give less than .000002349 per draw.
2. Uniform rejection using \(f^2\) needs an envelope at least
   \(G^2\) because there are primes. It takes over 21.9 million
   evaluations in expectation per accepted draw, even allowing
   the smallest possible envelope.

## Classical selection from a cyclic panel

Use the larger wheel with \(z=2^{85999000}\) and
\(N\le2^{23}\) labeled positions. Independently for each panel
draw \(x,y\) uniformly modulo \(K\). The \(i\)-th label is
\[
 n_i=o+m((x+iy)\bmod K),\qquad 0\le i<N .
\]
Suppose a bit marks all primes and every marked site satisfies
\(f(n_i)\ge(1-2\delta)G\), with \(0\le\delta<1/2\).
For instance, use \(\tilde f/G\ge1-\delta\) if the normalized
score error is at most \(\delta\). Keep equality. Select one
uniformly random marked position, counting repetitions by position.
An empty panel loses its attempt.

Freeze the index at slot \(i\). The slope remains uniform,
so a different slot \(j\) ranges over one complete coset
with stride \(2^{\nu_2(j-i)}\) in index space. Its progression
has length at least \(K/2^{22}\), giving
\(\epsilon_J<2^{-1950}=\epsilon\). Each of the other slots
is marked with conditional probability at most
\((1+\epsilon)/(G(1-2\delta)^2)\) by the second moment.
No joint independence of marks is required. Conditional on
a prime site, the mean total occupancy \(M\) is at most
\(1+u\), where
\[
 C=\frac{(N-1)(1+\epsilon)}{(1-2\delta)^2\log z},\qquad
 u=C/V .
\]
Summing the contribution of every prime position gives
\(p\ge N\rho/(1+u)\) by Jensen. The same bound at \(\delta=0\)
applies to selecting proportional to \(f^2\), now using the
total squared mass divided by \(G^2\) in place of occupancy.

For the bit selector, let \(k=1+\lfloor u\rfloor\).
For any positive integer \(M\),
\[
 \frac1M-\frac{2k+1-M}{k(k+1)}
  =\frac{(M-k)(M-k-1)}{Mk(k+1)}\ge0.
\]
Hence
\[
 p\ge N\left(\frac1{VH\log2}-2^{-180}\right)
                 \frac{2k-u}{k(k+1)} .
\]
The right side is continuous as \(k\) changes and increasing
in \(w=1/V\). On each piece its derivative has the sign of
\(2(k-Cw)/(H\log2)+2^{-180}C>0\). Use the common upper
endpoint .03247138845 for \(V\). Taking unrelated worst
endpoints for \(G\) and \(\rho\) and using ordinary Jensen
would give .48963645 net for four panels of \(3\cdot2^{20}\)
at .01 error. The integer bound lifts this to .50444609.

### Fixed short lists cannot implement this bit

Fix up to \(2^{67}\) denominators \(q\le z\) before a panel.
Let the same Boolean function at every site use only the
values \(c_q(n)\) or the divisibility indicators of divisors
of those denominators. Select uniformly among marks. All primes
look identical. If that pattern is rejected the chance is zero.
If accepted the rule must also accept every site free of
primes in \((2^{25},2^{150}]\) and of all larger primes
appearing in the denominators. Call this subset clean.

For the first condition the Euler product \(P\) is at least
\(1/[.03247138845\cdot1.782(t+1/(2t))]>.1662\)
for \(t=150\log2\) by the [product bound](quadratic_line_radius_strip_square_budget.md).
In particular the sum of reciprocals is below two. On every
conditional coset and on the full population, Bonferroni through
degrees 31 and 32 differs from the product by at most
\(2^{32}/32!<2^{-80}\) plus endpoint errors at most
\(33\cdot2^{4800+22}/K\). Each product of distinct primes
here is coprime to the step. There are fewer than \(2^{94}\)
additional primes, costing at most \(2^{94}(2^{-150}+2^{22}/K)
<2^{-55}\). Thus each clean probability is within \(2^{-54}\)
of \(P\). This also rules out the required uniform accuracy,
since the allowed fraction of marks from the second moment
is below \(10^{-6}\) at every scheduled physical tolerance.

Even permitting many false marks, the fraction of clean sites
has variance at most \(1/(4N)+2^{-53}\), by the conditional
coset estimate for every pair. For \(3\cdot2^{20}\le N\le2^{23}\)
Chebyshev bounds the chance of a clean fraction below .1.
Otherwise the success probability is at most ten times the
realized prime fraction. Averaging gives a per-panel ceiling
\[
 (1/(4N)+2^{-53})/.06^2+10\rho < .00002343 .
\]
Four attempts have success probability below .000094 even before
debiting failures. This argument concerns fixed lists,
the same site rule and uniform selection among marks. It leaves
open bulk evaluation using other information.

## One-year budget

Use the [centered cubic trace test and independent replay](prime_norm_window_turns.md)
for each selected label. Its hypotheses follow from the CRT
and \(n<D^3\) above. Check \(V_{(n-1)/3}=-1\bmod n\) for
\(V_0=2,\ V_1=-13/7,\ V_{i+1}=V_1V_i-V_{i-1}\).
For \((n-1)/(4D)=Dc+t,\ |t|<D/2\) require \(c=0\) or
\(t^2-c\) negative or nonsquare. Replay the first success
using the separate difference ladder and check the gap afresh.
The two conditions prove primality unconditionally.

Charge 652,514,127 square equivalents per primary and
664,385,680 for one replay at .0066899224 seconds each on
a modeled T4. From 365 days subtract 75 reserve days,
three setup hours, 120 seconds for input and .001 second per
slot. For \(d\) independent panels use \(1-(1-p)^d\) less
\(.002002+2^{-60}\) execution and sampling allowance and
\(d2^{-105}\) for reducing independent 128-bit choices modulo
the number of marks. Record probability floors rounded down.

| Draws | Slots each | Error limit | Net floor | Packed bytes | Seconds left | Seconds per slot left |
|---:|---:|---:|---:|---:|---:|---:|
| 2 clipped | 1 output | TV .000879217 | .55238¹ | 55,365,463 | 11,869,853 | 5,934,926 |
| 3 | 8,388,608 | 0 | .50851 | 129,000,048 | 7,479,418 | .297205 |
| 3 | 8,388,608 | .004 | .50361 | 129,000,048 | 7,479,418 | .297205 |
| 4 | 8,388,608 | .075 | .50089 | 172,000,064 | 3,105,761 | .092558 |
| 4 | 4,194,304 | .01 | .53477 | 172,000,064 | 3,122,538 | .186117 |
| 4 | 3,145,728 | .01 | .50444 | 172,000,064 | 3,126,732 | .248490 |
| 5 | 8,388,608 | 0 | .69398 | 215,000,080 | −1,267,897 | infeasible |

¹ Uses the calculated \(\eta<.000879217\). The two packed
indices are outputs, 55,365,464 bytes if aligned separately.
The classical byte counts cover random input including choices.
The 3,145,728-site variant was selected after the original
panel calculation, then checked independently. The five-draw
proof schedule alone exceeds the available time after reserves.
The remaining seconds must cover preparation, arithmetic, score
evaluation or sampling, all extra communication, integer checks,
unfused operations and retries. These are allowable costs.

## Reproduction and observations

On one low-priority offline M4 thread run each program with
the same environment.

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_fft.py
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_panels.py
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler.py
~~~

The [coherent control](prime_norm_window_sampler_fft.py) recovered
118,784 integer numerators by rounding Fourier synthesis,
with peak absolute score error \(4.0\cdot10^{-15}\).
All 40 primary and replay probes agreed with the exhaustive
progression sieve.

| Depth | Length | Level | Radius | Uniform prime mass | Ideal | Clipped | TV |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 | 4,096 | 13 | 4 | .185547 | .266112 | .263861 | .031529 |
| 7 | 16,384 | 23 | 8 | .156006 | .249056 | .247992 | .022760 |
| 8 | 32,768 | 31 | 12 | .148193 | .246881 | .246448 | .017138 |
| 8 | 65,536 | 55 | 8 | .145096 | .262381 | .261413 | .025688 |

Two clipped draws gave .4322 to .4581 in these examples.
Dephasing gave TV .508–.583, dropping the origin .311–.421,
missing conjugates .118–.173 and adding probabilities for each
packet separately .293–.400. The last-site omission control
initially missed the bin phase, then changed only the last site.

The [classical control](prime_norm_window_sampler_panels.py)
checked 352 distinct labels, divisibility sums against interval
Fourier synthesis and 37,888 panels under five rules. Of
189,440 cases, 6,720 included duplicates and 1,672 were empty.
All 91,520 conditional pair checks passed, with 29,824 deviations
from an independence calculation. The integer bound improved
17 miniature estimates. Strict comparison would miss 284 prime
ties over the rules. At error \(1/3\) the test added 21 marks.
The 345 selectable labels gave 71 passes and 274 rejections
under both proof ladders and trial primality.

| Depth | Extra wheel | Sites | Level | Panel | Uniform | Squared | Exact bit | Bit at error 1/3 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 1 | 32 | 5 | 4 | .187500 | .234701 | .234701 | .234701 |
| 5 | 1 | 128 | 13 | 8 | .210938 | .295487 | .311020 | .311020 |
| 5 | 5 | 64 | 29 | 8 | .234375 | .325871 | .338039 | .338039 |
| 6 | 1 | 128 | 65 | 8 | .179688 | .311266 | .371069 | .278039 |

The FFT control used .98 CPU seconds, 1.03 summed wall seconds
and 88,113,152 bytes peak RSS including the correction. The
panel runs used 3.15 CPU seconds, 3.21 summed wall seconds and
72,138,752 bytes peak RSS including separating overlapping test
populations and checking the integer improvement. Two runs of
the [calendar and bounds](prime_norm_window_sampler.py) used
.84 CPU seconds, 1.03 summed wall seconds and 70,975,488 bytes
peak RSS. Independent algebra checks reproduced the packet error,
mixture limit, occupancy interpolation and calendar. Zero GPU,
Colab, physical candidates or predictive holdouts.

Retire the explicit packet table and the short fixed-list
screen for this task. A remaining question is whether a bulk
operator can evaluate the threshold bit on a panel without first
constructing the full scores. Compare any proposed bit to the
exact miniature marks, including near misses and ties, and
charge all preprocessing against the schedule. The
[direct-search estimate](prime_norm_window_reciprocal.md)
remains about 138,222 calendar years for 50% on one T4 with
one concurrent M4 thread.
