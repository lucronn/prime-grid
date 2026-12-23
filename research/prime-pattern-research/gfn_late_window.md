# Which unobserved factor sizes could change a GFN ranking?

## Protocol · December 21, 2026

The [earlier test](gfn_rank_envelope.md) links an
intensity shift before and after 44 bits. Drop that
link completely. Work within the [size-conditioned
Poisson prior](gfn_size_conditioning.md#conditioning-on-total-size)
and test two different mechanisms at height
\(H=332192807\). Ranking evidence is allowed to
depend on the candidate. These are generous tests
of what such evidence could imply. No oracle that
extracts it is assumed to exist.

1. Suppose only the smaller potential factors can
   be suppressed. Allow any suppression after d bits
   up through half the target height. Find the latest
   onset compatible with .50 gross for 13, 15 and
   166,165 tests, first by a union bound, then under
   independence. Compare the measured 44-bit pool
   and a free extension to \(83+\log_2(5/4)\) bits.
   A pilot suggests a union cutoff near 1,144 bits
   at 13 jobs with the measured pool. Bound fragmented
   effects using their integrated mass. Challenge the
   bounds with an independent computation.
2. Drop the restriction to small factors. Give a
   hypothetical ranker the single bit indicating
   no *proper* increment larger than \(H/u\), preserving
   singleton outcomes. A prime-researcher pilot found
   a crossing near u=6.53 with thirteen free primary
   tests after the 44-bit census. Verify the formula
   independently and charge finite availability even
   if the expected number of favorable tags is near
   the test quota. Check exact small laws, the
   nominal inventory and .99-density sensitivity.
3. For the annual budget use only the measured
   3,271,642 rows through 44 bits. Charge the earlier
   one-winner schedule with every protected primary,
   retry allowance, all terminal copies and one
   independent windowed confirmation. Reprice on
   shift four under the earlier and slower paired
   phase rates, charging 10,800 seconds for setup
   and the shallow census. Stop on dispute, quarantine
   or exhaustion. Compute the remaining time for
   ranking and the tag purity and recall required
   for the old gross goal .504091771761. Keep this
   hypothetical budget separate from the long campaign.
4. Use directed arithmetic for physical thresholds.
   Check the log-scale series and finite supply by
   independent methods. Identify counterexamples to
   extending the small-factor limit to unrestricted
   large proper factors. No full candidate test, new
   GPU work or physical positive labels.

## Perfect suppression on the smaller side

Use [the prior](gfn_size_conditioning.md#conditioning-on-total-size)
with unit intensity and a singleton of size H. All results
below concern *logarithms of prime factors in bits*. A
proper increment is one part of a sum with at least two
parts. Conditional on the ranking evidence we allow a
modified intensity without claiming this is the actual
law for the integers. Normalize sizes by H. Write
\(a=b/H,\ v=d/H\). Keep the intensities on \([a,v)\)
and \((1/2,1]\) fixed. Deleting everything in between
maximizes the prime probability. Indeed in the series of
convolution densities the common Poisson normalizer cancels,
the singleton weight stays fixed and every composite term
is nonnegative and monotone in the retained intensity.

Let S sum the increments on \([a,v)\), with intensity
\(dt/t\), mean count \(m=\log(d/b)\), atom at zero and
positive-part density f. Splitting the series by whether
there is one large increment or none gives
\[
 p^{-1}=e^m\left(E\frac{{\bf1}_{S<1/2}}{1-S}+f(1)\right).
\]
The first term includes the singleton. Marking one jump by
its contribution to the sum gives
\(f(1)=\Pr(1-v\le S\le1-a)\). The same identity for the
moments, or differentiation of the moment generating
function, gives
\[
 M_0=1,\qquad
 M_n=\frac1n\sum_{j=1}^n {n\choose j}(v^j-a^j)M_{n-j}.
\]
Put \(P_l=\sum_{j<l}M_j\). The bracket multiplying \(e^m\)
is between
\[
 P_l-(2^{l+1}-2)M_l,\qquad
 P_l+\left(2+(1-v)^{-l}\right)M_l.
\]
The geometric remainder is at most \(2S^l\) below
one half. Beyond one half the lower polynomial is
nonpositive since \(\sum_{i=1}^l S^{-i}\le 2^{l+1}-2\).
Use Markov's inequality for the all-small term.

For k paid tests with binary success or failure feedback,
fix the pretest evidence and all selection coins. Any
success must be on the all-miss list, of length at most k.
A uniform marginal upper bound p then implies probability
at most kp. Under conditional independence use
\(1-(1-p)^k\). This allows complete information at selection
time subject to the specified conditional law. Adaptive
use of richer feedback needs its own calculation. Ignoring
supply and all fees here favors the hypothetical ranking.

### Latest onset compatible with half probability

The [calculation](gfn_late_window.py) uses an approximate
search, then encloses each side independently at 192 bits
with \(l=6\) for the short lists and 23 for the long.
Increasing d only adds composite weight. The first four
rows give interval midpoints with radius .000002 bit.
The remaining intervals are rounded outwards.
Write \(b_* = 83+\log_2(5/4)\).

| b | k | Union cutoff in bits | Independent cutoff in bits |
| --- | ---: | ---: | ---: |
| 44 | 13 | 1,143.996212 | 847.415008 |
| 44 | 15 | 1,319.994930 | 974.345428 |
| \(b_*\) | 13 | 2,166.356546 | 1,604.729539 |
| \(b_*\) | 15 | 2,499.639661 | 1,845.094012 |
| 44 | 166,165 | [13,992,610.02618, 13,992,610.02671] | [10,218,222.48072, 10,218,222.48073] |
| \(b_*\) | 166,165 | [25,472,355, 25,473,429] | [18,808,018.99, 18,808,019.52] |

With b=44, starting at 4,096 bits gives a 13-job ceiling
of .139646734095, and 65,536 gives .008726306439.
Giving away the entire deeper sieve increases those
ceilings to .264446284415 and .016524835538. The large
job count is a [price sensitivity](gfn_joint_exposure.md#repricing-at-a-slower-measured-control)
at one tenth of the later nominal campaign budget.

An independent prime-researcher calculation tightened the
last union bracket to (25,472,923.87, 25,472,923.88).
The wider reproducible interval in the table suffices for
the decision. To reconstruct the sharpened check, scale
by d, put \(u=H/d,\ a'=u/2,\ \epsilon=b/d\) and let Z
have jumps on \([\epsilon,1]\). Add independent
\(W=\epsilon D\) for a full Dickman sum D to obtain
\(U=Z+W\) of the same law as D. Write
\(I(X)=E[{\bf1}_{X<a'}/(1-X/u)]\). The desired bracket
is \(I(Z)+u f_Z(u)\), with the last term at most
\(\min_{1\le j\le40}E U^j/(u-1)^j\). For
\(K=E[{\bf1}_{Z<a'}/(1-Z/u)^2]\) use \(n=20,\ M_j=E(Z/u)^j\)
and \(B_0=\sum_{j<n}(j+1)M_j\). Then
\[
 B_0-4\cdot2^n M_n\le K\le B_0+(2n+4)M_n.
\]
The upper bound sums the derivative tail. For the lower
bound one must also dominate the polynomial at and above
one half, where \(B_0\)'s integrand is at most
\(4\cdot 2^n (Z/u)^n\). With \(z=.1\),
\[
 -8E W^2/u^2\le I(Z)-I(U)+\epsilon K/u
 \le(2+4z/u)\left[
 \epsilon\min_{1\le j\le40}\frac{E U^j}{(a'-z)(a'-z-1)^j}
 +\frac{E W^4}{z^4}\right].
\]
Use Taylor below the boundary. On a crossing with
\(W\le z\), marking a jump bounds the density of Z on
the crossing interval by the displayed minimum. For
\(W>z\) dominate \(2+4W/u\) by \((2+4z/u)(W/z)^4\).

For \(C_n(t)=\int_0^t y^n\rho(y)\,dy\), zero for
\(t\le0\), integrate the Dickman equation to obtain
\[
 (n+1)C_n(t)=t^{n+1}\rho(t)+\sum_{j=0}^n{n\choose j}C_j(t-1).
\]
Sum \(e^{-\gamma} C_n(a')/u^n\) through 46 with a
\(2^{-46}\) remainder for \(I(U)\). For
\(\rho(j-v)=\sum c_{j,n}v^n\) use the constant one on the
first interval and
\(jnc_{j,n}=c_{j-1,n-1}+(n-1)c_{j,n-1}\) thereafter.
Match neighboring endpoints. The coefficients are
nonnegative, and their sum weighted by \(1.5^n\) is below
4 through interval seven by iterating the bound
\(1+\log(j/(j-1.5))\) times the preceding bound on the
integral term, that is, \(B_j\le 1+B_{j-1}\log(j/(j-1.5))\).
Thus the tail after 130 terms is at most \(4(2/3)^{130}\).
At d=25,472,923 and 25,472,924 the independent intervals
for \(p^{-1}-332330\) were [−.012471, −.012413] and
[.001767, .001825].

## Arbitrary holes on the smaller side

Allow any remaining intensity \(g(t)dt/t\) for jumps
rescaled by \(H/2\), with \(0\le g\le1\) on \((0,1]\)
and zero below \(2b/H\). Let
\(\lambda=\int g(t)dt/t,\ M=\int g(t)dt\).
For the sum Y of these jumps write F for the CDF and f
for the density away from zero. The same decomposition
gives
\[
 e^{-\lambda}p^{-1}=J+2f(2),\quad
 J=E[{\bf1}_{Y\le1}w(Y)],\quad w(y)=(1-y/2)^{-1}.
\]

1. Scale the intensity by r from zero to one. Marking
   a jump gives \(x f_r(x)\le r F_r(x)\), hence
   \(F_r(1-t)\ge(1-t)^r F_r(1)\). Differentiating the
   Poisson series in r inserts a jump, so
   \(\partial_r F_r(1)=\int (F_r(1-t)-F_r(1))g(t)dt/t\).
   Integrate the log derivative to get
   \(F(1)\ge\exp(-\int gK)\) with
   \(K(t)=1/t+1/\log(1-t)\ge1/2\). The inequality
   follows from \(-\log(1-t)\ge2t/(2-t)\).
   Multiplying K by \(1-(1-t)^n\) and integrating gives
   \(H_n-\log(n+1)\), tending to \(\gamma\).
   Therefore \(F(1)\ge e^{-\gamma+(1-M)/2}\).
2. On \((0,1)\), the deficit
   \(\delta(x)=F(x)-x f(x)=\int_{[0,x]}(1-g(x-s))\,dF(s)\)
   lies in \([0,F(1)]\). Its integral is at most
   \((1-M)F(1)\) by reversing the order. Put
   \(W(x)=x^{-1}\int_0^x w=-2\log(1-x/2)/x\), with
   \(W(0)=1\). Then \((FW)'=fw+\delta W'\).
   Include the atom at zero and place the allowed deficit
   at the right end where \(W'\) is largest. This yields
   \(J\ge F(1)W(M)\). W is log-convex by Hölder applied
   to \(\int_0^1 w(tx)\,dt\) and
   \(W'(1)/W(1)=1/\log2-1<1/2\), so
   \(e^{(1-M)/2}W(M)\) decreases.
3. For \(y\ge1\), \(f(y)\le F(y)/y\le F(1)\) by the
   marked bound. Therefore
   \(2 f(2)=\int_1^2g(2-y)f(y)\,dy
     \ge F(2)-F(1)-(1-M)F(1)\).
   Coupling to the process with all jumps through one
   gives \(F(2)\ge D_2=e^{-\gamma}(3-2\log2)\) by
   integrating the first two Dickman intervals.

The total is at least
\(\max(F(1)W(M),D_2+[W(M)+M-2]F(1))\).
Below \(M=.647234977941\) use the decreasing bound from
steps 1 and 2. Above that split, minimize the maximum of
the two lines in \(F(1)\ge0\), giving the increasing
lower bound \(\min(D_2,D_2W(M)/(2-M))\).
Both give \(e^{-\lambda}p^{-1}>.80921007159\).
At k=13, half probability requires
\(\lambda\le\log(26/.80921007159)\). At b=44 this
requires removing at least **11.674096 of 15.143889**
units of natural log exposure, or **77.0878%**,
even with arbitrary holes. At \(b_*\) the corresponding
requirements are 11.035573 of 14.505367, or 76.0792%.
These bounds preserve all large-cofactor intensity.

## A signal about large proper factors

The [tag calculation](gfn_late_tag.py) asks for one
hypothetical observable. Mark every singleton and every
composite whose prime increments are all at most
\(B=H/u\) bits. This removes the interval
\((B,H-b]\) of exposure \(\log(u(1-b/H))\) and preserves
the singleton. A signal about large **proper** factors can
therefore behave quite differently from one restricted to
the smaller side. Computing this tag cheaply is open.

Let \(r=b/B\), and let S now sum jumps on \([r,1]\)
with density of intensity \(dt/t\). Its atom at zero
has mass r. Write G for its CDF. Dividing the accepted
composite density by the singleton weight \(1/u\) in
these units gives, by marking,
\[
 Q=\frac{G(u-r)-G(u-1)}r,\qquad p_{\rm tag}=\frac1{1+Q}.
\]
Both arguments are positive in this experiment.

### Enclosing the high tail

The full sum W on \((0,1]\) has finite mean one and
density \(f=e^{-\gamma}\rho\). Indeed
\(xf(x)=\int_{\max(0,x-1)}^x f(t)\,dt\), so it is
constant through one and \(xf'(x)=-f(x-1)\) above
one. Its Laplace transform
\(\exp(\int_0^1(e^{-st}-1)dt/t)\sim e^{-\gamma}/s\)
fixes the constant. Couple \(W=S+r W'\) where \(W'\)
is an independent copy of W. Put \(\eta=16r\).
The exponential Markov bound at 4 gives
\[
 \Pr(W'>16)\le\epsilon=
 \exp\left(\sum_{j\ge1}\frac{4^j}{j\,j!}-64\right)<10^{-19}.
\]
After term 36 use one eighth of that term for the
remaining sum. Integrating the exponential tail gives
\(E[W'{\bf1}_{W'>16}]\le16.25\epsilon\).

Write F for the CDF of W. Then
\(F(y)\le G(y)\le F(y+\eta)+\epsilon\).
For \(x=u-r,u-1\), the density of S at
\(v\in[x-\eta,x]\) is \((G(v-r)-G(v-1))/v\).
Use the CDF bounds, the marking identity and monotonicity
of f to put that density between
\[
 L_x=\frac{xf(x)-(\eta+r)f(x-\eta-r)-\eta f(x-1)-\epsilon}{x},
 \quad
 U_x=\frac{xf(x)+\eta(f(x)+f(x-1-\eta))+\epsilon}{x-\eta}.
\]
Averaging \(G(x)-G(x-rW')\) yields
\[
 rL_x(1-16.25\epsilon)\le\Delta(x)=G(x)-F(x)
 \le rU_x+\epsilon.
\]
Hence \(rQ\) equals
\(u f(u)+\Delta(u-r)-\Delta(u-1)\) minus an amount in
\([rf(u),rf(u-r)]\). This keeps the finite cutoff in
both the CDF and its argument.

The 192-bit replay uses
\(\rho((j+z)/2)=\sum_n c_{j,n}z^n,\ 0\le z\le1\).
Start with two constant rows. Continuity gives the
next constant term. For \(j\ge2,\ n\ge1\),
\[
 c_{j,n}=-\frac{c_{j-2,n-1}+(n-1)c_{j,n-1}}{jn}.
\]
Induction gives \(|c_{j,n}|\le 2^{-n}\), hence an
error at most \(2^{-112}\) after degree 112. An
independent implementation used right-to-left series
on whole unit intervals. All twelve cutoffs agreed.

## Paying for scarce tags

Use \(N=3,271,642\) observed survivors through 44 bits.
Let p be the [nominal probability](gfn_size_conditioning.md#finite-error-without-integrating-millions-of-intervals)
at 44 bits, numerically \(44e^\gamma/H\). The stressed
model keeps prime mass \(p\delta\), \(\delta=.99\),
assigning the difference to rejected composites.
The nominal model has \(\delta=1\). The probability
of a tag is \(t=p(\delta+Q)\). When a deeper sieve
is free, evaluate Q at its new b but keep p at 44
because the starting inventory is the same.

Assume independent, identically distributed rows and
no further ranking within tags. For \(T\sim{\rm Bin}(N,t)\),
the gross probability is
\[
 E\left[1-\left(1-\frac{p\delta}{t}\right)^{\min(k,T)}\right].
\]
This charges underfilled lists. At fixed prime mass,
coupling by adding extra accepted composites makes
success nonincreasing in B. Exhaustive comparison
against 2,184 ternary sequences verified the finite
formula, and 538 weighted cycle models checked marking.
The independent pilot covered 12,030 sequences and
868 cases over 7,794 partitions.

With k=13, \(H=332192807\) and nominal density, the
.50 gross crossing lies between 50,842,145 and
50,842,267 bits at b=44, or between 52,497,273 and
52,497,510 at \(b_*\). The 44-bit case costs only
about 1.88 units of raw exposure. This gives a
counterexample to extending the 11.674096 bound to
all proper factors. The information required is different.

For the annual comparison charge the inherited gross
target .504091771761, including the reference floor
.500087571661, two .0020021 allowances and \(10^{-10}\)
for the fixed witness. The second family allowance is
conservative here. These are assumed conditional loss
budgets, including when the ranker is used. The table
gives the **largest integer B** passing at b=44. Each
next integer failed even using the favorable endpoint
of the numerical enclosure.

| H | Density multiplier | k=11 | k=12 | k=13 |
| ---: | ---: | ---: | ---: | ---: |
| 332,192,807 | 1 | 50,293,216 | 50,544,446 | 50,775,598 |
| 332,192,807 | .99 | 50,229,512 | 50,482,251 | 50,714,724 |
| 333,192,839 | 1 | 50,426,032 | 50,678,453 | 50,910,681 |
| 333,192,839 | .99 | 50,360,569 | 50,614,558 | 50,848,159 |

For the first k=11 entry the lower passing score is
.504091822995 and the next upper score is .504091766466.
Expected tag count is 10.784998 and purity .0715632.
The inventory ceiling at that height is .537823780.
At the high H and .99 density it is .533173508.
Each row models a homogeneous height. No claim of
uniformity over mixtures of heights is needed.

### Imperfect recognition

At the high H, .99 density and \(u=7\), expect
3.623059 tags with .210264 purity. Retain each true
tag independently with probability s, including
primes, and pass each untagged row independently with
probability \(\beta\). Replace the prime mass by
\(sp\delta\) and t by \(st+(1-t)\beta\).
Even with unlimited jobs, \(1-(1-sp\delta)^N\)
requires **at least .920670233694 recall**. At .95
recall the conservative upper Q endpoint gives the
following highest passing points at resolution \(10^{-12}\).

| k | False positives per million untagged | Zero-error untagged examples for 95% upper bound |
| ---: | ---: | ---: |
| 11 | 1.583821 | 1,891,458 |
| 12 | 1.869968 | 1,602,022 |
| 13 | 2.158508 | 1,387,871 |

For each separate one-sided limit use
\(\lceil\log(.05)/\log(1-\beta)\rceil\). A 95% lower
limit of .95 on recall with zero errors needs 59 true
tags. These are separate binomial bounds for frozen
rules on representative independent data. Shared
errors, selection bias, height transfer and the cost
of obtaining true tags all matter. The calculation
measures the accuracy required of a hypothetical
classifier. No such target-size labels were collected.

## One independently verified winner

Use the [reduced execution policy](gfn_direct_rank.md#a-feasible-execution-order)
and the [shift-four proof tariff](gfn_shift_four.md#proof-price-and-phase-ordering).
Stop on dispute, quarantine or exhausted retries. Allow
10,800 seconds for setup and the shallow census. The
[long campaign](gfn_warp_variants.md#price-sensitivity-after-the-failed-stability-check)
carries much larger dispute, audit and recovery reserves.
These separate annual sensitivities use one independent
[windowed confirmation](gfn_window_replay.md) with its
assumed premium and trusted-state requirements.

For a direct cross-check in seconds set \(H=333192839\),
\(L=2^{23}\), terminal charge \(C=32.161051\), and let
m and t here denote mixed and plain seconds per step.
The worst initial count uses zero extra valuation since
\(m\ge t\). Its price is
\[
 (H-4L-1)m+(4L-1)t+51851.492421711598.
\]
The constant includes 318 boundaries at 21.21948519,
three terminal copies, setup, a historical premium and
interval checks. Each retry costs
\(4625+1.05(2^{20}m+58.055971+21.21948519+3C)\).
The independent power costs
\[
 8225+1.1[(H-2)\cdot.006885231+
 27071116\cdot.012741798+3C]=2911279.907665
\]
rounded to microseconds.

The protocol used the [Bernstein cap](gfn_clipped_pool.py).
A follow-up suggested by the independent cost replay
inverts the binomial tail directly. With J retries,
\(A=318k+J,\ p_0=1-e^{-.00622298}\), the padded
conditional incident bound is
\(\Pr({\rm Bin}(A,p_0)>J)=I_{p_0}(J+1,A-J)\).
Increase J until this is below .0005. Check that
\(A(\max(.00622298^3/6,.000169825^2/2)+p_0^8)\)
also fits .0005. The second computation used integers,
upper p=.006204 for the passing J and lower p=.006203
at J−1. At k=11,12,13 the passing tails are below
.000324706, .000496781, .000404264 respectively.
The preceding tails exceed .000605415, .000892550,
.000717589. These limits apply to the padded law.

| Mixed / plain ms | k | Retry cap before / after | Total seconds before / after | Spare seconds per input after |
| --- | ---: | ---: | ---: | ---: |
| 6.450033048 / 6.313053088 | 12 | 45 / 41 | 29,814,397.996 / 29,766,753.741 | .547384542 |
| 7.252794350 / 7.198244317 | 11 | 42 / 39 | 30,592,068.491 / 30,553,683.767 | .306853938 |

The two budget reductions are .159803% (1.001601×)
and .125473% (1.001256×) against the corresponding
upper bills. The next quota exceeds the revised bills'
one-year limit of 31,557,600 seconds by 441,246.950
and 1,488,273.806 seconds, respectively. At the slower
price, 1,003,916.233 seconds remain for all ranking,
additional checks and contingencies. The revised cap
does not buy another full test. No savings are applied
to the long campaign, whose prefix recovery and
terminal retry schedules are different.

## Reproduction and decision

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_late_window.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_late_tag.py
~~~

The final small-side run passed 2,814 polynomial checks
and 99 fragmented-mask controls. Its separate half-step
implementation of the sharpened integral formula gave
\(p^{-1}-332330\) in [−.00008325, −.00002619] and
[.00005913, .00011619] at the two sub-bit endpoints.
The tag run repeated the inventory checks after the
retry refinement with identical tag results.

Six parent runs including the preliminary versions
used 4.43 M4 CPU / 4.77 wall seconds, peak RSS
75,694,080 bytes. The independent small-side checks
used .96 CPU seconds including pilot and formatting
retry, the large-factor pilots .86, and the direct
cost and integer-tail calculations .77 CPU / .83 wall
seconds. The pricing check peaked at 69,042,176 bytes.
No new accelerator, cloud work or full-size labels.
Only a deterministic, independently reproduced proof
could support a [prize claim](gfn_cyclic_cap.md#reproduction).

The annual headroom is conditional on an unavailable
signal. The full campaign has **zero credited reduction**
from the experiment. Retain 112,353.623 or 125,907.976
T4-years nominally at the earlier or later paired rates.
The [follow-up comparison](gfn_mask_extremum.md) tests
whether varying which proper sizes are suppressed can
materially reduce the necessary information about them.
