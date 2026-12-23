# Screening a quarter of the 84th band on the cyclic GFN schedule

## Protocol · December 21, 2026

Freeze the [cyclic schedule](gfn_cyclic_cap.md#results-at-matched-success)
with 1,654,046 and 1,670,831 intended jobs before the
late screen. Test the first quarter of the next band.
An ideal marginal model predicts an optimum near .257
and about 48 nominal T4-years of possible savings.
A prime-researcher's independent integer PMF pilot
at .25 gives 47.081 nominal and 51.427 stressed years
before allowing for uncertain exposure. A full band
would cost about 201 more nominal years than it saves.

* Compare to the **unrounded** 83-bit cyclic scores
  and prices at the sustained rates. Use the same
  conditional lift, supply, proof and recovery laws.
  Preserve the one-day cyclic draw allowance. Add
  a second T4-day for sample preparation and replay.
  Charge the entire quarter at the 1.25 upper-band
  tariff. Test the next smaller integer cap. Require
  savings of 15 T4-years in both density scenarios,
  and report the tolerable new-band price increase.
  A separate GRH calculation may give a sensitivity
  using an additional analytic hypothesis.
* For \(K=2^{59},\ L=K/4,\ W=255255,\ J=\lfloor L/W\rfloor\)
  use \(2^{19}\) trials with Python 3.12 Random(202612210533).
  Draw a block uniformly in \([0,J)\) then an offset
  from the increasing list \(0\le r<W\) such that
  \(1+2^{24}(K+r)\) is coprime to W. For
  \(k=K+W\,{\rm block}+r\) require randrange(k) below
  K and FLINT primality of q. Validate the progression,
  prime and interval checks and record the digest.
  Omit remaining positions from benefit only.
* Use all 2,400 by 2,400 original axis pairs as the
  sampling universe, including duplicates and prior
  rejects. Every intended set of distinct D has an
  injection into this universe. Draw 24,576 flattened
  ranks with replacement with NumPy PCG64(202612210534),
  uint32, left axis major. Draw 65,536 ordered pairs of
  sampled rows with replacement by PCG64(202612210535)
  as a two-column uint32 array. Use quadratic reciprocity,
  packed bits and the previous paired sign bound with
  U=.05 and \(\lambda=\min(.9,1.95s/m)\).
  Check literal Jacobi symbols on every position for
  the first and last row and one position per other row.
  Require a separate implementation of the sampling
  statistics and independent cost validation.
* Price the clipped contributions of both bands on
  the same intended rows. Compare separate lower mass
  bounds with a simultaneous bound on the sum using
  the product of two one-sided KL tail probabilities.
  Permit 25.5 total log loss and charge even the 14
  possible earlier stream subsets and depths. Use
  \(10^{-9}\) each for the new separate mass, joint
  sign product, maximum and pair events. Debit an
  extra \(8\cdot10^{-9}\) in total. Verify small
  counts and heterogeneous signs, including a case
  where multiplying average survival rates fails.
  Use no new GPU work or physical primality labels.

## Sample and covered positions

Take \(N=(16D)^{2^{23}}+1\), \(D=xy<2^{36}\).
The [progression rule](gfn_progression.md#shared-arithmetic-and-verification)
requires \(q=1+2^{24}k\) for each prime divisor.
The new upper endpoint is \(Y=5\cdot2^{81}\).
Charge all \(2^{57}\) new k. Count benefit only for
the first \(J W\), where \(J=564593007290\) and
\(L-J W=46922\). Each complete wheel has 92,160
valid offsets. All progression primes in this range
pass the wheel. The probability of drawing and
retaining a specific prime position is
\[
 \frac{1}{J\varphi(W)}\frac Kk=\frac{1}{F_1 k},
 \qquad F_1=J\varphi(W)/K.
\]
Thus the acceptance probability is \(H_1/F_1\)
for \(H_1=\sum 1/k\) over the covered prime positions.
Conditional on the count m, retained k are independent
with probability \(1/(kH_1)\) under the ideal sampling
law. Repetition is allowed in sampling. Each actual
prime is screened once.

The [sample](gfn_quarter_sample.py) gave 45,453
distinct prime positions from 524,288 proposals,
of which 468,217 passed the random rejection step.
These are primes in the divisor progression. No new
target primality labels were obtained. For each
sampled pair of axis values the sign compatibility
criterion is \((xy/q)=(-1)^k\). XOR of the two
axis masks and k parity agreed with 115,480 direct
Jacobi evaluations. The sample has 24,533 distinct
ranks, 24,525 distinct products and two diagonal
pair draws. The independent replay translated
reduced residues by the inverse progression step,
filtered with GMP, confirmed with FLINT and used
trial division and separate Jacobi strips.
Both implementations obtained these SHA-256 digests
of the little-endian k, rank and ordered pair arrays
in draw order, respectively uint64, uint32 and uint32.

~~~text
k     b4ab0826a57b6541ca922c228e0bcfad91fad68574c45081b75539e6365d9496
ranks 066f82a764e331ff03467da35653796fb91840fea469584fcfced3f67aa14167
pairs eea95e2b36694b744561fd7ad90342a35d5206bca3f5c2eb4d019cc1b7a04657
~~~

For \(s=24576\) rows, let \(R_{ij}=1\) on a sign
mismatch and \(-1\) otherwise. The sum of the
positive parts of the row sums was 2,078,505,
their maximum was 839, and the sum of positive
parts of the 65,536 inner products was 5,690,547.
Apply the [paired product bound](gfn_sign_pairs.md#a-joint-confidence-bound-for-row-and-column-sampling)
with these statistics. Writing \(f_{ir}\) for
the harmonic fraction compatible with row r in
region i, let \(A_i\) be the population average of
\((1/2-f_{ir})_+\). The upper endpoint for the
largest sampled shortfall is .027645943185836,
below .05. The observed second moment bound is
.000806885489500 and the stake is .9. This gives
\(A_1\le .002046745514357\) on all 5,760,000
axis pairs. Using every axis pair permits proof
of a subset bound even with duplicates. A list of
distinct D selects one representative per D and
its total shortfall cannot exceed the full sum.

## Simultaneous mass bound

Region 0 consists of the earlier four bands on
the [paired support](gfn_sign_pairs.md#pooling-proof).
Use its \(A_0\le .002451941829\) on 3.6 million
rows and \(H_0\ge .09674630136322\).
The calculations use the unrounded shortfall bounds.
The old three proposal streams give \(m_0=131041\)
out of \(N_0=2621440\). Their effective normalizer
is \(F_0=N_0/\sum_j N_{0j}/F_{0j}\), approximately
1.97119353886556. If \(p_0\) is the mean acceptance
probability, then
\[
 H_0\ge F_0 p_0-\epsilon,\qquad
 \epsilon=4\cdot4223/2^{55}.
\]
The subtraction covers all omitted old end fragments.
The separate lower endpoint for \(H_1\) is above
.00760143881745. This gives .10434774018067 for
the sum. Joint inference improves it.

Set \(x_i=m_i/N_i\), \(p_1=H_1/F_1\), and define
\(Z_i=N_i\,{\rm KL}(x_i\Vert p_i)\) for \(x_i>p_i\)
and zero otherwise. Each positive upper tail is at
most \(e^{-t}\) at t. For region 0 use concavity of
the log Bernoulli moment generating function in
the probability to cover heterogeneous draws. For
region 1 the bound holds conditionally on the old
data because the new stream was drawn afresh.
The sum is thus dominated by the sum of two unit
exponentials, by conditioning first on the old data
and using the monotone tail bound. At \(B=25.5\)
the failure probability is at most \((1+B)e^{-B}\).
Including all 14 old subset and depth choices, the
separate new count, maximum, pair moment and sign
product tails costs
\[
 14(1+B)e^{-B}+4\cdot10^{-9}
 <7.126\cdot10^{-9}<8\cdot10^{-9}.
\]
Debit the last quantity in addition to the old
\(3.6\cdot10^{-8}\). No independence of the signs
and count certificates is needed.

For any \(\lambda>0\), minimize
\(\lambda F_i t+N_i{\rm KL}(x_i\Vert t)\)
on \(0<t\le x_i\), extending the divergence by zero
above \(x_i\). The stationarity equation gives
\[
 c_i=\lambda F_i/N_i,\qquad
 t_i=\frac{2x_i}{1+c_i+\sqrt{(1+c_i)^2-4c_i x_i}} .
\]
Convexity and the bound on \(Z_0+Z_1\) now give
\[
 H_0+H_1\ge\sum_i F_i t_i-\epsilon+
       \frac{\sum_i N_i{\rm KL}(x_i\Vert t_i)-B}{\lambda}.
\]
Every multiplier works on the same event, so it
may be chosen after seeing the counts. At 27005
the divergence is 25.49969949723538, yielding
**.10446180626232** rounded down with 192-bit Arb.
A separate optimization gave 27005.161028 and
.10446180626235576. The [mass driver](gfn_quarter_mass.py)
checked the tail argument at 63 positive thresholds
of small finite heterogeneous Bernoulli laws.

## Combining two regions on the same list

Use the [fixed-sign lift model](gfn_sign_prefix.md#conditional-law-and-variance)
with fresh higher lifts across q and hit probability
\(1/k\) at compatible prime positions. On a fixed row
let \(u=\min(1,2f_{0r}),\ v=\min(1,2f_{1r})\)
and \(a=e^{-H_0/2},\ b=e^{-H_1/2}\).
The two survival factors are bounded above by
\(1-(1-a)u\) and \(1-(1-b)v\) by convexity.
Multiplying row by row and using \(u\le1\)
gives a removal floor of
\((1-a)u+a(1-b)v\).
For every intended n-row sublist define
\[
 L_0=1-2\cdot3600000 A_0/n,\qquad
 L_1=\min(L_0,1-2\cdot5760000 A_1/n).
\]
These lower-bound the two clipped means. Hence the
mean removal is at least
\[
 (L_0-L_1)(1-a)+L_1(1-ab).
\]
Both coefficients are nonnegative. Substitute
the lower bounds on \(H_0\) and \(H_0+H_1\)
directly. The 625 small two-row controls all passed.
In 200 cases multiplying the average survival factors
understated survival. In particular two identical
exposure columns with one totally exposed and one
unexposed row give strictly positive covariance.

## Cost at matched probability

Fix the 79-bit ranks before any later lifts. Retain
the measured **3,271,642** survivors through 44 bits,
the conditional prefix laws, the prior 1,677,600
lower mean supply and the [cyclic selection and recovery](gfn_cyclic_cap.md#delivery-at-the-original-checkpoints).
The joint strike replacement bound already sums
over all integer \(k\ge2^{55}\), so its cost also
covers the quarter extension. Omit only verified
composites with certainty. Cyclic omissions from
an overflowing list remain unresolved.

Use \(2^{35}\) windows of \(2^{22}\) raw positions,
at \(1.25\cdot .278581776\) seconds each. This adds
379.147849387 T4-years to 1,574.525874405 screening
years. Both schedules pay one day for random selection
and the extension pays one more day for preparation
and replay. The [GPU records](gfn_progression.md#t4-receipts)
cover widths through 86 bits, with three 29-bit limbs,
64-bit event counts and 42,092,556 allocated bytes in
the revision. For output above 524,288 hits, discard
the window and split and replay within the budget or
count the campaign as failed. The premium must cover
this, confirmations and positive handling. Physical
high-band positive throughput remains unmeasured.

The [price replay](gfn_quarter_band.py) uses 6.450033048
and 6.313053088 ms per mixed and plain step, 365.25
days per year, the previous boundary fees and all
retry, terminal, proof, independent replay and audit
reserves. Require the previous unrounded cyclic score.
The adjacent checks locate a crossing. They give no
global optimum over integer caps and discrete retries.

| Density | Mass bound | Removal lower | Paid cap C | Score at C−1 | Score at C | T4-years |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 1 | Old 83 | .046717800785 | 1,576,881 | .500087897350278 | .500088116578015 | 112,430.071188 |
| 1 | Separate | .050280647375 | 1,570,999 | .500087933199090 | .500088147190768 | 112,396.873894 |
| 1 | Joint | .050334007874 | **1,570,911** | .500087954436188 | **.500088168273785** | **112,390.704754** |
| .99 | Old 83 | .046722864002 | 1,592,877 | .500088014695312 | .500088229122109 | 113,551.444298 |
| .99 | Separate | .050286228187 | 1,586,935 | .500088168988327 | .500088377843833 | 113,514.040891 |
| .99 | Joint | .050339596437 | **1,586,846** | .500088170262798 | **.500088379043066** | **113,507.801643** |

| Joint budget | Nominal | .99 density |
| --- | ---: | ---: |
| Intended ranks | 1,654,046 | 1,670,831 |
| Retry starts | 3,129,378 | 3,161,045 |
| Slow retry allowance | 1,010,475 | 1,019,328 |
| Binomial excess rows | 62.29463749 | 61.42096809 |
| Omission debit | .00003965512766614314 | .00003870634430973452 |
| Initial years | 109,146.797171 | 110,252.043363 |
| Retry years | 1,171.102758 | 1,182.953456 |
| Fixed years | 119.125625 | 119.125625 |
| Total screen years | 1,953.673724 | 1,953.673724 |
| Days in addition | 2 | 2 |
| Saved T4-years | **39.366435** | **43.642656** |
| Saved percentage | .035014% | .038434% |
| Speedup | 1.000350264× | 1.000384490× |
| Extra quarter price to break even | 10.38287% | 11.51072% |
| Extra quarter price to keep 15 years | 6.42663% | 7.55448% |

The separate comparison saves 33.197294 and
37.403407 years. All four pass the 15-year gate.
A separate implementation computed binomial masses
from modal weight \(10^{54}\), using outward integer
ratios to 3,600 positions in both directions. The
exposure, cap crossings, recovery counts and prices
agreed. The estimates depend on the stated prime
density, conditional supply, lift law, incident model
and sustained rates. The small sampling risks only
address estimation of progression statistics.

## Conditional check under GRH

The following alternative requires RH for the zeta
function and GRH for the primitive Dirichlet characters
specified here. It bounds actual compatible prime
mass uniformly. Converting mass to removal still uses
the physical higher-lift model.

Let \(A=2^{24},\ X=2^{79}\), and take either \(Y=2^{83}\)
or \(5\cdot2^{81}\). Write d for the odd squarefree
kernel of D. Mix two families equally. The first is
uniform on all characters modulo A. The second is
uniform on characters \(\eta\bmod 2A\) satisfying
\(\eta(1+A)=-1\), twisted by the Jacobi character
\((\cdot/d)\). Replace all by their primitive inducing
characters. On odd m their average is
\[
 P(m)=\frac12{\bf1}_{m\equiv1\bmod A}
  \big(1+(-1)^{(m-1)/A}(m/d)\big)
\]
with the parenthesis evaluated only on the progression.
This follows by averaging first over the kernel of
reduction as in the [character projection](gfn_sign_tail.md#projecting-the-progression).
Only the principal character changes on even arguments,
giving \(P(m)=1/A\) there. Thus \(P\ge0\) on all
integers, including multiples of odd factors of d.
On primes in the interval it is precisely the indicator
of compatibility. The pole at 1 has weight \(1/A\).

For ordinary characters the numbers at conductor
\(1,2,2^j\) are \(1,0,2^{j-2}\) for \(2\le j\le24\).
The mean log conductor is \(23\log 2\). All twists
have conductor \(2Ad<2^{61}\). Each family is balanced
between the two parities. For real \(s>1\), consider
the average over characters of the zero sum
\[
 D(s)=E_\chi\sum_{\rho=1/2+i\gamma}
     \frac{s-1/2}{(s-1/2)^2+\gamma^2}.
\]
By the completed logarithmic derivative, duplication
for the two digamma terms, \(\psi(s)\le\log s\),
and \(E_\chi\Re L'/L=-\sum_m\Lambda(m)P(m)m^{-s}\le0\),
\[
 D(s)\le B+\tfrac12\log(s/2)+
       \frac{1/s+1/(s-1)}{A},\qquad
 B=21\log 2-\tfrac12\log\pi .
\]
The last term comes from completing zeta with
\(s(s-1)\). Its trivial zeros start at −2, so
including zero in their absolute bound is safe.

Use the [smooth explicit formula](gfn_sign_tail.md#smooth-explicit-formula)
with inward ramps \(R_X-R_Z\), \(h=.00036,\ Z=Ye^{-h}\).
It applies to the principal term with the additional
pole contribution \(F(1)\). After multiplying by A
this main term is at least
\(\log(\log Y/\log X)-\tfrac h2(1/\log X+1/\log Z)\),
by integration over the two transition triangles.
The weight lies below the sharp indicator and is
nonnegative. Each compatible prime contributes at
most \(A/q<1/k\).

Use the [kernel comparison](gfn_sign_tail.md#bounding-the-zeros-with-a-finite-integral)
with \(T=14/h,\ c=\arctan 7,\ \delta=.07,\ z_0=\sqrt{1/4+\delta^2}\),
\(s_0=1/2+z_0,\ P_0=(1/s_0+1/(s_0-1))/A\).
For \(0\le u\le\delta\) the summed integrand
\(E_\chi\sum_\rho(1/4+\gamma^2+u^2)^{-1}\) is at
most \(z_0D(s_0)/(1/4+u^2)\) by comparing each
denominator at \(\delta\). The integral there costs
at most \(2z_0\arctan(2\delta)[B+\tfrac12\log(s_0/2)+P_0]\).
Above \(\delta\) put \(u=\tfrac12\sinh v\) and
\(z=\tfrac12\cosh v\), giving \(du/z=dv\).
The integrand times du is \(D(1/2+z)\,dv\).
With \(U=\operatorname{asinh}(2\delta)\) and
\(V=\operatorname{asinh}(2T)\), its integral is at most
\[
 (B-\tfrac32\log2+P_0)(V-U)+(V^2-U^2)/4+e^{-U}
\]
since \(1/2+z=\cosh^2(v/2)\) and
\(\log(1+e^{-v})\le e^{-v}\). The two bounds
summed and divided by c give \(C<133.981428\).

For each \(t=X,Z\) charge \(AC/(\sqrt t\log t)\)
for nontrivial zeros and \(A/[t\log t(1-t^{-2})]\)
for trivial zeros. Use the four square-root classes
modulo A for odd squares and the [geometric tail](gfn_sign_tail.md#recovering-sharp-endpoints-and-rational-primes)
for higher powers. These cost \(2A/X+2/\sqrt X\)
and \(3A/X^{2/3}\). Even powers of two cost at most
\(2/X\) by the geometric sum. All losses including
ramps total less than .000071788124 and .000070405982.
Thus for \(b=\log_2 Y\) compatible mass exceeds
\(\log(b/79)-.000072\). The [ball check](gfn_quarter_grh.py)
gives removal \(1-(79/b)e^{.000072}\) rounded down to
.048124238496 and .051801968446. It checked 66,528
projection inputs including 212 eligible primes.
A second calculation checked 118,944 inputs and
363 eligible primes and reproduced both floors.

Retain the full old score debits even though this
argument supersedes the late count sample. The extra
sampling debit is unnecessary here. Charge the same
one and two days respectively and match each original
cyclic score. Both conditional controls are included.

| Density | Endpoint | Paid cap | Retries | Score at C−1 | Score at C | T4-years |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 1 | 83 | 1,574,560 | 3,136,629 | .500088109717062 | .500088326056690 | 112,267.361100 |
| 1 | Quarter | 1,568,488 | 3,124,563 | .500088099758456 | .500088311123630 | 112,220.844386 |
| .99 | 83 | 1,590,540 | 3,168,386 | .500088036518495 | .500088248857847 | 113,387.612854 |
| .99 | Quarter | 1,584,407 | 3,156,198 | .500088162534551 | .500088369486625 | 113,336.819544 |

Within this sensitivity the extension saves 46.516714
and 50.793309 years, .041434% and .044796%, or
1.000414510× and 1.000448162×. The 83-bit controls
slightly exceed their original score targets, so
compare these prices at the same required threshold.
The main estimate above uses the sample bounds.

## Reproduction

Run the following commands from the project root.
The pricing driver reuses the checked sample summaries.
The first command regenerates the new observations.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_quarter_sample.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_quarter_mass.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_quarter_grh.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_quarter_band.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_cyclic_cap.py
~~~

Two samples, the mass and analytic controls, the price
calculation and the original cyclic regression used
12.10 CPU / 12.54 wall seconds combined on the M4,
peak RSS 121,192,448 bytes. Independent sampling used
5.59 CPU / 5.71 wall seconds, peak 89,063,424 bytes,
and pricing used 2.04 / 2.12, peak 75,694,080.
The analytic cross-check used 2.32 / 2.50 seconds,
peak 76,382,208. Exploratory marginal and integer
price pilots used .02 and 1.77 CPU seconds. No new
device or cloud computation. No full-size proof.

Next check whether the existing three count samples
and the 71,719-position sign data can bound the two
uncertainties jointly without further sampling.
