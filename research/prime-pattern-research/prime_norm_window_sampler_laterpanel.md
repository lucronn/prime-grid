# Selecting two addresses after every early first strike

On one [original cubic draw](prime_norm_window_sampler_meter.md)
with 768 rows of 16,384 addresses, give away the first two
occupancy bands before any attempt to predict the best two
addresses. The following bounds include free proofs and arbitrary
computation. Each row uses a separate policy class.

| Later observations through \(2^{40}\) | Chance of a prime in two picks below |
| --- | ---: |
| Top two scores on overlapping 32-column windows with full early information | .147504 |
| Top two scores, 420 adaptive addresses anywhere per score | .495894 |
| Degree 7,500 in three Boolean responses per site across the grid | .352944 |
| Degree 6,000 with eight additional binary answers | .381245 |

The early data are exactly the [forecast disclosures](prime_norm_window_sampler_forecast.md).
Give the three other coefficients, all movements and wraps,
fixed leading and trailing windows totaling 100,000 bits of
the initial intercept, its residues from above the wheel
through \(2^{24}\), then every live site's first subsequent
strike or survival through \(2^{32}\). A late inspection may
return **all** strikes at one position in \((2^{32},2^{40}]\).
Independent training and coins are free. Only the specified
observations of the remaining intercept are available. Repeated
early hits after a first strike above \(2^{24}\) are outside
this law. For binary feedback from the first proof use the
list on the all-failure branch. The bounds use no GRH assumption.

## One positive weight for the whole early record

Set \(N=12582912,\ K=2^{219000000}\). Freeze the translations,
other coefficients and coins. Intercept wraps and fixed windows
give at most \(768\cdot 2^{100000}\) cells, each a progression
of power-of-two step. For one of length \(J\) use the
[stopped prefix cost](prime_norm_window_sampler_forecast.md#cost-of-a-stopped-record)
\(C\), stopping when it first exceeds \(C_*\). Write \(d_0\)
for the margin above the compensator and \(e_0\) for extra
bits in the missed-residue square.

For a completed or stopped early record \(r\), let \(D_r\)
be the product of forced primes, \(\alpha_r\) the product of
miss probabilities and \(w_r=\alpha_r/D_r\) its reference
weight under independent uniform residues. Write \(E_r\) for
the sum of \(\log_2 p\) times the excluded fraction at each
miss. Then \(\log_2 D_r+2E_r\le C\). On the forced progression
use the [upper square for misses](prime_norm_window_sampler_blankside.md)
\(U_r\) at log level \(L_r=\lceil E_r+e_0\rceil\). It equals
one on all actual blanks and is nonnegative elsewhere. Its
squared amplitude norm is \(\alpha_r g_r\) with
\[
 1\le g_r\le A=\left[1-\exp\left(
 -\frac{e_0^2}{2(2845000000+32e_0/3)}\right)\right]^{-1}.
\]
Indeed the sharp cutoff retains the probability that the
independent sum with mean \(E_r\) lies below its cutoff.
Apply Bernstein with the [missed variance](prime_norm_window_sampler_thirdshare.md)
and summands bounded by 32. For the rows below \(A<5\).

For \(v=2224000000\) and \(a=C_*-215976084-d_0>0\) charge
the following exceptional probability once
\[
 \epsilon_0=\frac{52100^2}{52100^2+a^2}
 +A\exp\left[\frac v{32^2}(\exp(32d_0/v)-1-32d_0/v)-d_0^2/v\right]
 +1.36\cdot10^{-10}.
\]
Use the [actual compensator bound](prime_norm_window_sampler_prefixcost.md)
at \(C_*-d_0\). If it holds, a crossing requires a centered
excess of \(d_0\). Apply the [stopped exponential estimate](prime_norm_window_sampler_afterhit.md#extending-a-record)
in the reference law and transfer the stopped records using
\(U_r\). At most 48 bits of overshoot occur. The replay checks
\(C_*+48+2(e_0+1)+100000<219000000-1000\). Flat segments,
finite tape, counter discrepancies and this transfer's endpoint
error fit the last term.

For each retained record freeze \(r\) in the decision algorithm,
even on points in the forced progression where some early blanks
fail. Define scores with consistent ties, or a valid list, on
every possible later reference transcript for that fixed record.
For proposal \(i\) let \(P_i\) indicate primality, and use the
same [prime upper square](prime_norm_window_sampler_rankproxy.md#a-common-upper-square-permits-signed-calculations)
\(U_i\) throughout, supported above \(2^{40}\) at log level \(R\).
It dominates \(P_i\), and \(G U_i\) has squared amplitude norm
one with \(1/G<71.29/R\).

For any nonnegative success weight \(F_i\), dominate the actual
blank indicator times \(P_i F_i\) by \(U_r U_i F_i\) **before**
taking a signed expansion. On additional points the product is
nonnegative. This permits working with the full weighted mass
on the progression. There is no subtraction of a lower early
blank approximation for each signed term.

## Signed comparison on the later replies

Suppose each term after expansion queries at most \(n\) later
positions, possibly adaptively. Let the sum of absolute weights
per output be at most \(2^B\). Use
\[
 M=8.11n,\quad T=\frac{L\log(L/M)-L+M}{40\log 2},\quad
 D_*=219000000-100000-C_*-2(e_0+1)-3L-40-2R.
\]
Here \(\log\) is natural. Choose \(L>M,\ T>B+150,\ D_*>B+1000\).
The [independent rank simulation](prime_norm_window_sampler_rankproxy.md#adaptive-observations)
and [late reciprocal sum](prime_norm_window_sampler_afterhit.md#the-third-band)
bound the reference chance of a hit product exceeding \(2^L\)
by \(\delta=2^{-T}\). Stop inside a query at the first crossing
so its product \(D'\le2^{L+40}\). For every late record the
blank square at log level \(L\) retains fraction at least
\(1-\delta\). Both estimates use independent ranks uniform
from 1 to \(p\), with at most \(n\) distinct roots per prime.

For a late event \(F\), let \(\nu_r\) be the complete independent
late law with the frozen early record. Let \(\mu_{r,i}(F)\)
be the actual sum of \(U_r G U_i 1_F\) on the forced progression,
divided by \(K\). By disjoint prime supports, multiplying the
early, prime and late blank amplitudes multiplies their squared
norms. Their denominators remain coprime to the progression
step including \(D_rD'\). Use the [two-sided spacing bound](prime_norm_window_sampler.md)
with \(H=L_r+R+L,\ E_*=2^{2H}(1+2H\log 2)\).
Giving every crossing to the event yields
\[
 \mu_{r,i}(F)\le
 \frac{g_rw_r}{K(1-\delta)}
 \{J(\nu_r(F)+\delta)+(1+E_*)D_r2^{L+40}\}.
\]
Indeed each late path uses at most \(J/(D_rD')+1\) points,
and all reference path weights sum to one. For the total
mass use just the early and prime amplitudes to get
\[
 \mu_{r,i}(1)\ge g_rw_r\{J-(1+E_*)D_r\}/K .
\]
Apply the upper bound also to the complement. This gives an
absolute two-sided error against \(g_rw_r J\nu_r(F)/K\)
bounded by
\[
 \frac{8g_rw_r}K\{\delta J+(1+E_*)D_r2^{L+40}\}.
\]
No conditional estimate for a short actual progression is
needed. Sum over retained records and cells using
\(\sum_r w_r\le1,\ \sum J=K\) and
\(D_r 2^{2L_r}\le2^{C_*+2(e_0+1)}\).
The result is below \(40\delta+2^{50-D_*}\) per term, with
a uniform error envelope inside each cell and record. Signs
cost at most a further factor two by splitting their levels.

For a family of nonnegative weights whose sum in the joint
early and late reference law has expectation at most \(W\),
the resulting success bound is
\[
              \epsilon_0+A(71.29/R)W+2^{-90}.                 \tag{1}
\]
Include only retained records in the reference sum or extend
by nonnegative weights. The error allows \(N<2^{24}\) targets,
\(2^B\) signed weights per target, at most \(2^{10}\) extra
branches or panels, and a factor two for rank normalization.
The exceptional early probability is paid once on the original
draw. The following applications each specify how a success
is dominated by the sum of these weights over prime targets.

## Scores on overlapping windows

Allow any one ordering by logical columns fixed from the early
information, including different public permutations in each
row. A score may use the entire early record and all later
replies **on early survivors** in its own 32 consecutive columns.
This includes the [two pooled scores](prime_norm_window_sampler_poolsample.md)
because later survival is zero on an early failure. A center
that failed early cannot be prime. Removing such centers from
a ranking can only promote the remaining addresses.

Order the \(m\) early survivors by logical column and then row.
Within a window they form an interval of at most \(32\cdot768\)
positions. Use panels of \(n=52500\) survivors starting every
\(s=n-32\cdot768+1=27925\) positions, truncating the last
panels. Assign a nonempty window to the panel starting at or
immediately before its first survivor. Its last survivor is
also covered. Each panel's top two among assigned centers
contain every global top-two center assigned there. Thus each
local inclusion event fits one \(n\)-address query with \(B=0\).
There are at most \(1+m/s\) panels, always fewer than 512.
In the complete early reference law
\(\mathbb E m=N\prod_{2^{20}<p\le2^{32}}(1-1/p)<.62515N\)
since each address has one root per prime. Use
\(W=2(1+.62515N/s)\). With \((C_*,d_0,e_0)\) in thousands
equal to \((216450,165,120)\) and \((L,R)=(487686,372900)\),
(1) gives **.147504** rounded up.

## Adaptive scores and Boolean outputs

For arbitrary scoring locations, drop failed addresses and let
\(r_i\) count higher surviving scores with ties resolved.
On \(m\ge7000000\) use the [integrated Legendre kernel](prime_norm_window_sampler_rankproxy.md#rank-without-a-score-gap-assumption)
\(Q_k\) with weights
\[
 W_i=\int_0^1 Q_k((r_i+u)/m)\,du,\qquad
 w_k=(1-2k(k+1)/7000000)^2.
\]
Their sum is exactly \(m/(k+1)^2\) and either leading score
has \(W_i\ge w_k\). Normalize by \(w_k>1/2\). Each term
uses at most \(2k\) competitors and the target. If each score
reads at most \(q\) addresses, use \(n=(2k+1)q\) and
\(B=2k\log_2 6\) before normalization. Indeed \(m\) is now
known, the absolute coefficient sum of \((r_i+u)/m\) in
comparison events is at most one and the shifted degree-\(j\)
Legendre polynomial has absolute coefficient sum at most
\(6^j\). Use \(W=.62515N/((k+1)^2w_k)\), adding
[.000004337 for too few survivors](prime_norm_window_sampler_cutscan.md)
to (1). Each score must be reproducible separately from its
own observations. Arbitrary comparisons across the completed
scores are allowed to form their total order.

| \(q\) | \(k\) | \(C_*,d_0,e_0\) in thousands | \(L\) | \(R\) | Upper |
| ---: | ---: | --- | ---: | ---: | ---: |
| 64 | 256 | 216650,180,120 | 427129 | 363000 | .038158 |
| 128 | 144 | 216550,180,140 | 430388 | 388400 | .089705 |
| 256 | 92 | 216400,165,120 | 505677 | 370600 | .232354 |
| 384 | 64 | 216350,150,120 | 510175 | 389000 | .429928 |
| 420 | 60 | 216350,150,120 | 519476 | 375000 | .495894 |

For three Boolean functions per address, each reading just
that site's late replies given the early data, let every output
inclusion probability be a degree-\(d\) polynomial in these
\(3N\) bits, bounded in \([0,1]\) over the whole Boolean cube.
The total inclusion probability must be at most two on every
late reference transcript. The [Walsh calculation](prime_norm_window_sampler_rankproxy.md#bounded-degree-use-of-every-position)
gives \(n=d,\ B=(d/2)\log_2(\exp(1)3N/d)\) by Parseval and
Cauchy. Allow \(b\) arbitrary extra classical binary answers
if each fixed reply string leaves a selector with these same
properties. Cover all strings with \(W=2^{b+1}\).
In particular 3,750 ordinary coherent single-bit queries
give degree at most 7,500. The probabilities are unconditional
outputs, including failure, with no postselection.

| \(d\) | \(b\) | \(C_*,d_0,e_0\) in thousands | \(L\) | \(R\) | Upper |
| ---: | ---: | --- | ---: | ---: | ---: |
| 5000 | 0 | 216800,195,80 | 577589 | 85100 | .009587 |
| 6000 | 0 | 216600,195,60 | 684526 | 41500 | .022287 |
| 7000 | 0 | 216350,165,40 | 790164 | 24900 | .090921 |
| 7500 | 0 | 216200,135,40 | 842553 | 19800 | .352944 |
| 4000 | 10 | 216350,150,140 | 469095 | 416100 | .420419 |
| 5000 | 9 | 216350,150,120 | 577589 | 270100 | .351966 |
| 6000 | 8 | 216300,150,100 | 684526 | 151500 | .381245 |
| 7000 | 6 | 216200,120,80 | 790164 | 59900 | .484773 |

These comparisons apply to one specified draw. Arbitrary
joint processing of all late replies and access to the hidden
candidate integers require separate bounds.

## Controls

The [192-bit replay](prime_norm_window_sampler_laterpanel.py)
checked 85,085 points with one forced residue, two early blank
coordinates, two adaptive later coordinates and a disjoint
final square. Each of four leaves included inconsistent points,
and all 16 signed comparisons matched exactly. Reusing an
observed coordinate for the final square broke the comparison
on all four leaves. All 4,096 small masks gave 16,128 nonempty
windows and 8,032 correct inclusions of top-two winners, including
ties. Two preliminary price probes and two runs including a
corrected interval endpoint used 1.10 CPU seconds, 1.31 summed
wall seconds and 72,892,416 bytes peak RSS on one low-priority
M4 thread. Parameter comparisons also used scalar arithmetic.
The [prefix concentration](prime_norm_window_sampler_prefixcost.md)
and [lower blank approximation](prime_norm_window_sampler_blankside.md)
have separate replays.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_laterpanel.py
~~~
