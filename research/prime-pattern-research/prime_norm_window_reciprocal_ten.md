# Ten base-\(2^{36}\) digits for the reciprocal multiplier

## Result · December 20, 2026

Choose a random arithmetic progression with a stride free of small
prime factors. With probability above **99.993%** the progression has
at least 2,200,000 survivors at the [published sieve cutoff](prime_norm_window_queueprice.md).
This finite supply result holds for the actual strike residues.
It reduces the upper bound on multiplier width from 58 digits to
10 in both short convolutions of the [local fold](prime_norm_window_reciprocal_local.md).
Estimating the prime count among survivors still requires a
prime-density assumption on this new population.

At the [18M square price](prime_norm_window_reciprocal_phase.md)
and a 300 ns stride premium, the original interval bounds
project 278,558 years at 50%. [Keeping the common terms](#joint-sensitivity)
in the frequency sum and sieve reduces the bound to **274,934
years** on the same labels. The required improvement in primary
square time to match the 58-digit model falls from 1.8624% to
0.5273%. Actual square times still need measurement.

## Draw and arithmetic

Keep \(r=166096404,\ L=2^r,\ N=L^2+uL+1\). Define
\[
 S=2^{27},\quad P=2^{357},\quad M=2^{325},\quad H=2^{318},
 \qquad W=P-SM-2H.
\]
Choose \(a\) uniformly among integers \(1\le a\le M\) with no
prime divisor through \(S\). Independently choose \(o\) uniformly
in \([H,P-SM-H)\). Use the distinct labels
\[
 x_i=o+ai,\qquad u_i=3+6x_i,\qquad 0\le i<S .
\]
All \(x_i\) lie in \([H,P-H)\), so \(0<u_i<2^{360}\).
The [Euler proof](prime_norm_window_reciprocal.md#sparse-deterministic-certificates)
applies since \(u_i=3\bmod6\) and \(u_i^2<L\). Every label has
100 million digits. Each power takes 332,192,807 squares and at
most 360 small products. The savings from these fewer products
are small compared with the potential reduction in work per square.

For a sieve prime \(p\ge5\), put \(b=-(L+L^{-1}+3)/6\bmod p\).
The forbidden class is \(x=b\bmod p\). If \(p\nmid a\), strike
\(i=(b-o)/a\bmod p\). If \(p\mid a\), either every rank strikes
or none does. An all-rank strike empties all subsequent live
lists. This case is included in the shortage bound. Division
by the new stride and testing for zero require their own timing.

### Sampling the stride

Write \(V(z)=\prod_{p\le z}(1-1/p)\).
Use [Rosser–Schoenfeld, Theorems 1 and 8](https://doi.org/10.1215/ijm/1255631807)
and the [rational enclosure](quadratic_line_radius_strip_square_budget.md)
\(1.781<e^\gamma<1.782\). For \(z\ge2^{16},\ t=\log z\),
\[
 e^\gamma(t-1/(2t))<1/V(z)<e^\gamma(t+1/(2t)).
\]
Thus \(V(S)>.02994,\ \sum_{p\le S}1/p\le-\log V(S)<3.51\)
and \(\pi(S)<2^{24}\). Odd Bonferroni through order 13
gives an accepted fraction at least
\[
 V(S)-3.51^{14}/14!-\sum_{j=0}^{13}2^{24j}/M > .02932 > 1/35.
\]
The factorial bounds the first omitted symmetric sum in a full
period. Counting multiples in \([1,M]\) costs at most one unit
of rounding per retained intersection. With 4,096 attempts for
the stride and 256 uniform draws on \([0,P)\) for the origin,
the combined exhaustion probability is below \(2^{-128}\).
Conditioning on acceptance preserves the specified independent laws.

## Uniform interval survival

For a published cutoff \(2^{43}\le z\le 2^{67.5}\), the full-period
survivor fraction is \(3V(z)\). For **every** interval of \(H\)
consecutive labels the fraction lies between
\[
 3V(z)(1-.01156)-2^{-18}
 \quad\hbox{and}\quad
 3V(z)(1+.01177)+2^{-18}.
\]
In particular the lower bound exceeds \(\ell=.03553\).
The same bounds apply to intervals whose lengths are multiples of
\(H\), including the entire origin range of length \(W\).
Already at \(i=0\) more than \(2^{352}\) distinct survivors
are available across starts. Different starts can overlap.

### Derivation

Let \(E_p\) be the strike indicator and \(F(z)\) the indicator
that all primes from five to \(z\) miss. Expand the exact identity
\[
 F(z)=1-\sum_{5\le p\le z}E_p F(p^-)
\]
by descending primes. A prefix \(p_1>\cdots>p_k\) has sign
\((-1)^k\), product \(d\), last width \(j=\lceil\log_2p_k\rceil\)
and accumulated width \(w=\sum_i\lceil\log_2p_i\rceil\).
For a lower bound cut a whole nonempty subtree to zero at
even depth whenever \(w+2j>300\). For an upper bound cut at
odd depth instead. Each removed term includes the remaining
nonnegative survivor indicator and has the stated sign.

Every retained prefix has \(w\le300\). The first two widths
sum to at most 136. After a retained test of the chosen parity,
the next two widths sum to at most twice its last width.
Unique factorization gives distinct products \(d\le2^{300}\)
and the CRT gives exactly one strike class per product. Thus
the discrepancy of the retained polynomial on an interval of
length \(H\) from its full-period expectation is at most
\(2^{300}/H=2^{-18}\).

In a full period a dropped prefix has absolute expectation
\(3V(p_k^-)/d\). Divide by \(3V(z)\). For
\(x=2^{j-1},\ y=\min(2^j,2^{67.5})\), bound the remaining ratio
by \(V(x)/V(2^{67.5})\). Enlarging the set of allowed primes
to the full upper endpoint only adds possible dropped prefixes.
Within each bucket, \(t\) descending primes contribute at most
\(\lambda_j^t/t!\), where \(\lambda_j=\sum_{x<p\le y}1/p\).
The [integer replay](prime_norm_window_reciprocal_ten.py)
starts at \((w,k\bmod2)=(0,0)\), visits buckets 68 down to 3
and aggregates these upper weights until the first cut. It
multiplies each cut by the remaining ratio bound exactly once.

Through \(2^{16}\) the replay sums prime reciprocals and bounds
the ratios by the finite products followed by the upper bound
at \(2^{16}\). Above it put
\[
 1+v=\frac{\log y+1/(2\log y)}{\log x-1/(2\log x)} .
\]
Then \(\lambda_j\le\log(V(x)/V(y))\le v-v^2/2+v^3/3\).
Replacing \(y\) by \(2^{67.5}\) in the fraction bounds the
remaining ratio. The code uses rational log enclosures and rounds
every positive mass and product upward to units of \(2^{-80}\).
The relative error bounds before interval rounding are .01155094
and .01176442 rounded up.

## From intervals to a progression

Let \(f_j\) be the actual survivor indicator at stage \(j\)
on the circle of \(P\) labels, and let
\(g_j(x)=H^{-2}\sum_{0\le u,v<H} f_j(x+u-v)\).
There is no wrap at the selected labels. Each inner average
over \(u\) obeys the interval bounds. The following uniformly
upper bounds the smoothed density and the mean of \(f_j\)
over the circle, with \(t_j=\log z_j\),
\[
 U_j=1.012\frac{3}{1.781(t_j-1/(2t_j))}+2^{-18}.
\]
Define \(A_j=S^{-1}\sum_i(f_j-g_j)(o+ai)\).
For fixed \(a,i\), shifting the origin interval by \(u-v\)
changes the sum of a binary indicator by at most \(H\).
Consequently \(|EA_j|\le H/W<2^{-38}\).

Write \(D_n(\alpha)=n^{-1}\sum_{h<n}\exp(2\pi i h\alpha)\),
with indices starting at zero. Extending the squared norm
from the allowed origins to the entire circle costs at most
\(P/W<1.034\). Parseval and \(f_j^2=f_j\) give
\[
 E A_j^2\le \frac P W\,U_j\,
 \sup_{\alpha}
 (1-|D_H(\alpha)|^2)^2\, E_a|D_S(a\alpha)|^2.
\]
The supremum is below \(1.055\cdot10^{-5}\), as follows.
Write \(\|x\|\) for distance to the nearest integer.

* Call \(1\le h<S\) exceptional if \(\|h\alpha\|<1/(2S)\).
  The fractions given by the nearest integers divided by
  their \(h\)'s all coincide. The absolute determinant of
  any two is an integer strictly below one. Write the
  common reduced fraction as \(b/q\). Then \(q\) itself is
  exceptional, and exceptional \(h=kq\) satisfy
  \(\|h\alpha\|=k\|q\alpha\|\).
* If there are no exceptions or \(\|q\alpha\|\ge1/(2M)\),
  bound the nonnegative squared average by 35 times its
  average over **all** strides. Expanding the square gives
  \(1/S\) on the diagonal. Each off-diagonal gap contributes
  at most \(2|D_M(h\alpha)|/S\). The kernel is at most
  \(1/(2M\|h\alpha\|)\), hence at most \(S/M\) at ordinary
  gaps and \(1/k\) at exceptional ones. The total is bounded
  by \(35[(3+2\log S)/S+2S/M]\).
* For \(\|q\alpha\|<1/(2M)\) and \(q=1\), averaging the
  cosine of \(2\pi(u-v)\alpha\) shows that the squared
  smoothing factor is at most \(\pi^4(H/M)^4/4<25(H/M)^4\).
* In the remaining case \(q>1\), roughness excludes
  \(ab=0\bmod q\). Let \(r\) be the distance of \(ab\) to
  \(q\mathbb Z\). Then \(\|a\alpha\|\ge(2r-1)/(2q)\).
  For each \(r\ge1\) there are at most \(2(M/q+1)\)
  possible strides. Summing \(q^2/[S^2(2r-1)^2]\) with
  \(\sum_{r\ge1}(2r-1)^{-2}=\pi^2/8\) bounds the average
  by \(35\pi^2(1+S/M)/(4S)\). An unrestricted even stride
  would give unit response at frequency \(1/2\).

Thus \(\|A_j\|_2\le\sigma=.00080\) for every stage and
\(\|A_D\|_2\le\sigma_D=.00064\) for the final stage
\(z_D=1448\cdot2^{57}\). Its actual survivor count \(X_D\)
satisfies \(X_D/S\ge\ell+A_D\), giving
\[
 \Pr(X_D<2200000)
 \le\frac{\sigma_D^2}{(\ell-2200000/S)^2}<.00112.
\]

## Nested proof attempts and pricing

Keep the [uniform nested policy](prime_near_nested.md) with
\(m_j\) attempts at earlier depths, \(e=\sum_{j<D}m_j\)
and \(b\) at final depth. Let \(T=e+b\le2200000\).
Assume independent prime flags on the final list with
\(p=e^\gamma\log_2(z_D)/332192809\), about one in 2,763,159.
Apply this assumption anew on the shorter progressions.
Fix guaranteed publication times and scheduled counts \(m_j,b\)
before drawing \((a,o)\), independently of both the progression
and the prime flags. The lists themselves are determined by the
draw. The calendar uses a common deterministic schedule even on
short draws, with an explicit charge for missing attempts.
If scheduling uses observed survivor counts or draw-dependent
timings, the moment bounds would need to hold conditionally
on the resulting schedule.

For \(j<D\) use the surrogate
\[
 r_j=\frac{\max(0,\ell+A_D)}{U_j+A_j}\le X_D/X_j,
 \qquad \rho_j=\ell/U_j,
\]
assigning zero at any zero denominator. This follows from
\(\ell+A_D\le X_D/S\le X_j/S\le U_j+A_j\).
In particular \(0\le r_j\le1\) and
\[
 U_j(r_j-\rho_j)=\max(-\ell,A_D)-r_j A_j .
\]
The identity holds also at a zero denominator. Therefore
\(\|r_j-\rho_j\|_2\le d=(\sigma_D+\sigma)/\ell\).
Writing \(r_jA_j=\rho_j A_j+(r_j-\rho_j)A_j\) and using
Cauchy–Schwarz gives \(E(r_j-\rho_j)\ge-c\), with
\(c=(2\cdot2^{-38}+d\sigma)/\ell\).

The conditional product and Taylor bound in the nested
calculation now give the following failure allowance,
\[
 (1-p)^b\left[
 \prod_{j<D}(1-p\rho_j)^{m_j}\left(1+\frac{pec}{1-p}\right)
 +\frac{(ped)^2}{2}\right]
 +\frac{pS\sigma_D^2}{4(\ell-T/S)}
 +.002002+(T+1)2^{-128}.
\]
For the shortage term, use the first \(\min(T,X_D)\)
slots and bound the loss by \(p(T-X_D)_+\).
With \(h=\ell-T/S>0\), \((-h-A_D)_+\le A_D^2/(4h)\).
The remaining debits cover execution, uniform rank draws and
initial sampling. This accounts for shortage once.

The score used in the time search increases as the schedule
gains slots or advances slots to deeper lists. Advancing an
early slot raises its ratio bound. Advancing it to the final
list also reduces the two error terms. At \(C=2,200,000\)
the gross gain for one additional slot is at least
\(p(1-p)^C\ell/.058>.26p\). The maximum increase in the
error charges is bounded by
\[
p\left[\frac{c}{1-p}+pCd^2+
 \frac{\sigma_D^2}{4(\ell-C/S)^2}\right]+2^{-128}<.003p.
\]
This also covers a new launch at the earliest cutoff. The
replay checks these inequalities at the priced endpoint.

Use the [8 MiB, 8 ns calendar](prime_norm_window_queueprice.md)
on a T4 and an M4 thread with all 2,219 publications. Add a day
for generating and testing the progression, and charge a
stride premium per emitted prime using the cumulative upper
bound \(z(1+1.5/\log z)/\log z\). The CPU budget assumes
that this covers inversion, zero-slope handling and pacing.
Charge each base-3 primary at 13.3798448 ms per square and
one independent base-6 replay at 14.8664943 ms. Allow
720 and 1,080 modular additions respectively at zero or
1 ms each, one second per handoff and 75 days of reserve.
These are conditional projections. The ten-digit arithmetic,
the random-stride scanner and the prime law lack a production
measurement on the new line.

| Extra ns per prime | Primaries | Days at 0 / 1 ms per addition | Years |
|---:|---:|---:|---:|
| 0 | 1,962,770 | 100,971,287 / 100,971,303 | 276,444.32–276,444.36 |
| 250 | 1,975,268 | 101,614,196 / 101,614,213 | 278,204.51–278,204.55 |
| 300 | 1,977,779 | 101,743,370 / 101,743,387 | 278,558.17–278,558.21 |

At zero linear cost these models take 1.0752% and 1.7188%
longer than the 58-digit model, with speed ratios .98936
and .98310. The candidate distributions differ. This comparison
uses equal modeled odds and the same computation resources.

The score crosses .50 on adjacent days from
.499999999597 to .500000000490 for the
first price. For the second it moves from .499999934387 to
.500000047064. Keeping the replay fixed, the 58-digit
18M deadline of 99,897,176 days requires a primary square
at most 13.2349001 or 13.1481013 ms respectively in this
model. Adding .1 ns fails the score at each cutoff.
The historical 9M proxy allowed 50,348,054 days. At zero
premium even the 2,200,000-second launch floor gives only
.49601879 by this bound. At 250 ns the final publication
plus reserve already exceeds that deadline.

### Measured strike pilot

The [strike pilot](prime_norm_window_reciprocal_stride.md)
supports a budget of 150 ns extra below \(2^{64}\) and
300 ns above. The third row conservatively charges 300 ns
on every sieving prime. At zero linear cost the conditional
score goes from .499999965738 to .500000078371 on successive
days. The 18M reference then requires a primary price at most
13.1306590 ms, a **1.8624%** decrease from 13.3798448 ms.
The [measured reduction](prime_norm_window_reciprocal_metal.md)
is one component on different hardware. Its raw time cannot
be substituted for the complete T4 square. Repricing the
full M4 path requires matched complete squares on that GPU.

## Joint sensitivity

Use the same progression law, sieve, scheduled launch rule,
arithmetic and heuristic prime law. The following two changes
tighten the certificate for a probability at a given date.
The previous calculation remains the comparison.

### Signed average over strides

Retain the tiny and rational cases in the [frequency bound](#from-intervals-to-a-progression).
For an exceptional denominator with
\(\beta=\|q\alpha\|\ge1/(2M)\) include **all** multiples \(kq<S\)
in one sum, even those gaps which individually failed the
exceptional test. We still have \(0<k\beta<1/2\) because
\(\beta<1/(2S)\). Working first with all \(M\) strides,
put \(x=\pi k\beta,\ \theta=(2M+1)\pi\beta\). Then
\[
 \frac1M\sum_{a=1}^M\cos(2\pi a kq\alpha)
 =\frac{\sin(k\theta)}{2M\sin x}-\frac1{2M}
 \le \frac{\sin(k\theta)}{2Mx}.
\]
Indeed \(0\le1/\sin x-1/x\le\pi x/12<1\) by
\(x-\sin x\le x^3/6,\ \sin x\ge2x/\pi\).
The negative constant absorbs the error for either sign.

For \(R=S/q\) and \(w_k=(1-k/R)_+\),
\[
 \sum_{k\ge1} w_k\sin(k\theta)/k\ \le\ \pi/2.
\]
For integral \(R\), convolve the periodic function
\((\pi-y)/2,\ 0<y<2\pi\), with the nonnegative kernel
\(\left|\sum_{j<R} e^{ijy}\right|^2/R\) using normalized
circle measure. The kernel has integral one. Integration
by parts gives sine coefficients \(1/k\) for the function,
and counting pairs in the kernel gives multipliers \(w_k\).
For \(n<R<n+1\), interpolate the two integer kernels
linearly in \(1/R\) between \(1/n\) and \(1/(n+1)\).
Every coefficient has precisely that interpolation.

The off-diagonal contribution from these multiples is at most
\((2/S)/(4M\beta)\le1/S\). Every other gap costs at most
\(2/M\), including the case when there are no exceptions.
Restoring the diagonal and the conditioning factor gives
\(35(2/S+2S/M)<5.216\cdot10^{-7}\).
The rational branch now determines the uniform bound,
\(6.45\cdot10^{-7}\). Thus we may take
\(\sigma=.00020,\ \sigma_D=.00016\). The probability of
fewer than 2,200,000 survivors is below \(6.989\cdot10^{-5}\).

### Keeping the common sieve terms

Write \(P_j=3V(z_j)\) and let \(B_j\) be the retained polynomial
for the even-depth cuts in the [interval proof](#derivation).
For \(0\le\rho\le1\) we have a pointwise lower bound
\[
 f_D-\rho f_j\ \ge\ B_D-\rho B_j .
\]
In fact each positive dropped subtree of \(f_j\) occurs in
\(f_D\) with the same remaining indicator on primes below
the last selected prime. The cut rule uses only the prefix.
All other dropped subtrees in \(f_D\) start with a prime
above \(z_j\). The shared dropped terms have weight
\(1-\rho\) after subtraction. For retained terms the absolute
coefficient of every product, including the empty one,
is at most one, so the total interval rounding remains
\(e_0=2^{-18}\).

The second recurrence in the [replay](prime_norm_window_reciprocal_ten.py)
sums the same upper masses by conditioning on the largest
bucket used. At each bucket the zero-choice term is the
entire sum from later, smaller buckets. The other terms
choose one or more primes from this bucket and either make
the first cut or continue from that state. Retain the
zero-choice term exactly and round each positive addition up.
Call the resulting upper mass through bucket \(h\) \(C_h\),
using the **same normalization by the final survival**
for every bucket. Then \(C_{68}<.01156\).
For \(h=\lfloor\log_2 z_j\rfloor\), the terms accounted for
by \(C_h\) all lie in the common part. The complementary
terms have their own upper budget \(C_{68}-C_h\) by the
additive construction. In particular the signed error is at
most \(P_D[(C_{68}-C_h)+(1-\rho)C_h]\). Subtracting two
separately rounded bounds on total errors would require
additional justification.

| Largest whole bucket | 43 | 60 | 65 | 66 | 67 | 68 |
|---|---:|---:|---:|---:|---:|---:|
| Upper mass, rounded for display | .00002061 | .00338941 | .00798702 | .00928710 | .01073660 | .01155093 |

Let \(q_j\) be the [partial-summation lower bound](prime_norm_window_reciprocal.md#finite-survivor-supply-and-prime-hypothesis)
for \(P_D/P_j\), keeping the small additional subtraction
used there. Since \(P_D>.03597370\), choose
\[
 \rho_j =
 \frac{q_j(1-.01156-e_0/.03597370)}{1-q_j C_h}.
\]
Indeed \(1-\rho_j/q_j-.01156+\rho_j C_h-e_0/.03597370=0\).
The signed interval lower bound is therefore nonnegative
at every stage. It is preserved by the two smoothing averages
and by taking the mean along the selected progression.

### Surrogate and conditional calendar

Write \(G_j=S^{-1}\sum_i g_j(o+ai)\). The signed argument
gives \(G_D\ge\rho_j G_j\). Also
\(\ell_j=\max(\ell,.972U_j)\le G_j\le U_j\). To verify the
factor .972, bound the ratio of the lower and upper product
estimates at the first cutoff, where it is smallest, and
divide both additive rounding errors by the minimum product.
The replay checks this with rational endpoints.

Use \(r_j=\max(0,\rho_jG_j+A_D)/(G_j+A_j)\) with the same
zero convention. The numerator is at most \(X_D/S\) and
the denominator equals \(X_j/S\). For \(\delta_j=r_j-\rho_j\),
\[
 G_j\delta_j=\max(-\rho_jG_j,A_D)-r_j A_j .
\]
Consequently \(\|\delta_j\|_2\le d=(\sigma_D+\sigma)/\ell\).
Set \(v_j=(U_j+\ell_j)/2\). Taking expectations after adding
\((v_j-G_j)\delta_j\) on the right yields
\[
 E\delta_j\ge
 -\frac{2\cdot2^{-38}+d[\sigma+(U_j-\ell_j)/2]}{v_j}
 \ge-\left(\frac{2\cdot2^{-38}+d\sigma}{\ell}+.015d\right).
\]
This covers correlation between the local smoothed densities and
the sampling errors. Use the expression in parentheses for \(c\)
in the [nested score](#nested-proof-attempts-and-pricing).
The replay checks monotonicity and every stage's ratio against
the original ratio. The Fejér-only row keeps the original
surrogate with the smaller standard deviation bounds.

| Additional bounds | Extra ns per prime | Primaries | Days at 0 / 1 ms per addition | Years | 18M break-even at 0 ms |
|---|---:|---:|---:|---:|---:|
| Fejér only | 300 | 1,975,161 | 101,608,692 / — | 278,189.44 | 13.1487667 ms |
| Fejér and joint sieve | 0 | 1,944,256 | 100,018,840 / 100,018,856 | 273,836.66–273,836.70 | 13.3634182 ms |
| Fejér and joint sieve | 300 | 1,952,049 | 100,419,738 / 100,419,754 | 274,934.26–274,934.30 | 13.3092917 ms |

At 300 ns and zero linear cost the two changes lower the
conditional 50% estimate by 3,623.91 years, 1.3010% or
1.01318×. The adjacent scores are .499999971063 and
.500000086196. The 18M break-even improvement is now
0.52731% at 300 ns and 0.12277% at zero premium. An
additional .1 ns per primary square misses both thresholds.
At zero premium the 9M deadline with the minimum launch
spacing gives .50266392. At 300 ns the sieve plus reserve
already runs past that deadline. The new bounds reduce
the number of scheduled tests needed to certify the modeled
odds. The measured arithmetic itself supplies no part of this
change in the score.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_reciprocal_ten.py
~~~

The [replay](prime_norm_window_reciprocal_ten.py) verified 4,096
pointwise inequalities against all strike subsets of eleven
primes and bounded the exact full-period errors independently.
All 336 strike examples matched direct arithmetic, including
68 empty strike sets and 24 all-rank strikes at zero slope.
On a 128-site circle the time and frequency mean squares
agreed within \(10^{-14}\). Of 4,096 test frequencies, 1,720
had no exceptional gaps, 2,236 had a resolvable gap, 31 were
near zero and 109 were near other rationals. Three low-priority
replays on one M4 thread used 1.63 CPU and 1.79 wall seconds
in total, peak RSS 40,108,032 bytes. The calculations used
reduced controls and analytic bounds. No production search,
GPU or cloud time.

The extended replay exercised all 4,096 frequencies against
direct complex averages, including 1,276 nonintegral Fejér
lengths in the signed branch. It checked 10,240 pairs of
strike masks and earlier cutoffs, with exact full-period
weights for both common and complementary terms. Another
126 small nested-list cases checked the surrogate and
hypergeometric draws, including empty lists and clipped
numerators. The full updated run took 1.26 CPU and 1.32
wall seconds on one low-priority M4 thread, peak RSS
42,762,240 bytes.
