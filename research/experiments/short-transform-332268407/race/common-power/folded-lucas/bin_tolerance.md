# How accurate must an approximate modular root be?

On the [30-bit Riesel list](paired_band.md), predicting the centered
distance within **one percent of the modulus on 60% of draws** would
suffice for the one-year model at 30.162 ms per draw. A coarser
alternative uses four fixed answers and requires 75% accuracy at
151.483 ms per draw. These are conditional budgets. The direct
approximations tested below fall far short of the required accuracies.
[Code](bin_tolerance.py) · [Checks and schedules](bin_tolerance.json)

Take uniform \(t\bmod n\), put \(z=t^2\bmod n\) and
\(D(t)=\|t/n\|=\min([t]_n,n-[t]_n)/n\). A fixed predictor receives
\(z,n\), may use fresh independent coins, and must always give one
estimate in \([0,1/2]\). Score a hit when its absolute error from
\(D(t)\) is at most \(\epsilon\). All tolerances below are fractions
of the entire modulus. Prime accuracy is the assumed minimum on each
prime. Each composite ceiling is rounded up for the walk.

| Tolerance | Allowed answers | Composite ceiling | Prime accuracy | ms per draw | Modeled success floor |
| ---: | --- | ---: | ---: | ---: | ---: |
| 1/100 | Any | 53.920001% | 60% | 30.162 | 50.352% |
| 1/100 | 25 centers | 52.000001% | 60% | 52.303 | 50.384% |
| 1/16 | Any | 71.875001% | 75% | 9.695 | 50.398% |
| 1/16 | 4 centers | 62.500001% | 75% | 151.483 | 50.386% |
| 1/16 | Any | 71.875001% | 80% | 75.178 | 50.397% |
| 1/32 | Any | 61.718751% | 75% | 169.647 | 50.379% |
| 1/100 | Any | 53.920001% | 75% | 409.151 | 50.500% |
| 1/8 | 2 centers | 75.000001% | 80% | 29.058 | 50.406% |

The four centers are \(1/16,3/16,5/16,7/16\). At the same nominal
75% accuracy their plan allows 15.62 times as much time as the
unrestricted \(1/16\) plan. The assumption here is 75% accuracy
**after** choosing one of those centers. An unrestricted estimate
can be within tolerance but round to a different cell.

## Exact composite bound

For a [coprime split](stream_signs.md) \(n=ab,\ 2^{30}<a<b\),
take \(h=1\bmod a,-1\bmod b\). The two inputs \(t,ht\) give
the same square. One estimate can hit both only when the two
distances differ by at most \(2\epsilon\). For any angles \(x,y\),
\[
 |\|x\|-\|y\||=\min(\|x-y\|,\|x+y\|).
\]
Indeed one of the two circular distances uses the same signs for
the centered representatives, and the other is at least as large.
Write \(t=ib+ja\bmod n\) for independent uniform \(i\bmod a,j\bmod b\).
The absolute difference becomes \(\min(\|2i/a\|,\|2j/b\|)\).
Both grids have odd size. For \(0\le\epsilon<1/4\), the hit rate is at most
\[
 1-\tfrac12\prod_{u\in\{a,b\}}
       \left(1-\frac{1+2\lfloor 2\epsilon u\rfloor}{u}\right).
\]
For distinct prime factors this equals the best possible accuracy.
Given a square there are at most two distances with equal weight
when distinct. Choose their midpoint when possible and one of them
otherwise. Since \(1/a+1/b<2^{-30}+2^{-256}\), the replay uses
\(p_0=1/2+4\epsilon-8\epsilon^2+10^{-9}\).

For \(K=1/(4\epsilon)\) equally spaced centers
\((2j+1)/(4K)\), the hit intervals partition \([0,1/2]\) up to
endpoints. No interior boundary is a possible root distance since
\(n\) is coprime to \(2K\) here. To hit both distances the pair
must share a cell. Round independent continuous uniform \(U,V\)
to \(i/a,j/b\). The angles \(U+V,U-V\bmod1\) are independent uniform,
as the integer linear map is onto and preserves Haar measure.
The corresponding folded distances scaled by two are independent
uniform on \([0,1]\). Rounding moves either by at most
\(\delta=1/a+1/b\). A union bound over expanded bins gives collision
probability at most \(K(1/K+2\delta)^2\). For \(K\le25\) use
\(p_0=1/2+1/(2K)+10^{-8}\).

## Stopping and time accounting

For a plan with prime rate \(p_1>p_0\), let
\[
 g=\ln(p_1/p_0),\qquad l=\ln((1-p_0)/(1-p_1)),\qquad w=g+l .
\]
Starting at zero, add \(g\) per hit and subtract \(l\) per miss.
Reject at or below \(-A\), advance at 100 and reject any unresolved
input after \(R\) draws. The [schedule data](bin_tolerance.json)
give \(A\) in hundredths with the rejection sign, along with \(R\),
rank count and draw cap. With \(j\) draws and \(i\) hits the score
is \(S_j=iw-jl\), so the two integer hit-count cutoffs can be
tabulated in advance.

First use ideal independent draws at one rank. Monotone coupling
makes the rate endpoints worst for acceptance on composites and
rejection on primes. For workload use an extended walk ignoring
the upper barrier, stopping at the first lower exit or \(R\).
This time \(T\) is increasing in the outcomes, so \(p_0\) also
bounds the composite work. At \(p_0\), \(\exp S_j\) is a mean-one
martingale, giving false advance probability at most \(e^{-100}\).

To sharpen the crude exit bounds, enumerate first lower exits
through step 512 ignoring the upper barrier. For each such exit
let \(m_i\) denote its probability at \(p_0\) and \(o_i=-A-S_i\)
its overshoot in \([0,l)\). There is at most one first-exit
hit count at each step since the boundary in hit counts increases
by \(l/w<1\). Integer path counts propagate by adding neighboring
counts and clearing each exiting count. The likelihood ratio along
an exit path is \(e^{-A-o_i}\). Bounding later ratios by \(e^{-A}\)
gives a prime lower-exit probability at most
\[
 e^{-A}\left[1-\sum_{i\le512}m_i(1-e^{-o_i})\right].
\]
Set \(d_1=p_1 w-l\), with \(R d_1>100\). A timeout without
either exit requires \(S_R<100\), with probability at most
\(\exp(-2(Rd_1-100)^2/(Rw^2))\) by Hoeffding's inequality.

For \(d_0=l-p_0w>0\), stop the centered martingale
\(M_j=S_j+jd_0\) at \(T\). Using the exact early overshoots and
a maximum loss \(A+l\) otherwise gives
\[
 \mathbb E T\le\mu=\frac{A+l-\sum_{i\le512}m_i(l-o_i)}{d_0},\qquad
 \mathbb E T^2\le
 \frac{(A+l)^2+p_0(1-p_0)w^2\mu}{d_0^2}.
\]
The second bound follows by squaring \(0\le d_0 T\le M_T+A+l\),
since \(\mathbb E M_T=0\) and \(\mathbb E M_T^2=p_0(1-p_0)w^2\mathbb E T\).

The [shared sampler and workload proof](bin_budget.md) apply with
one draw per round. Fresh shared 664,385,838-bit seeds make the total
variation error on a pair of complete tapes at most \(R2^{-160}\).
The calculation credits the first two primes, charges up to 16,
and subtracts the probability of more, false advances, the pair
error and the second-moment overrun bound. Of the 27,023,977 seconds
available after the sieve and two proof slots, reserve \(10R\) for
shared seeds and squares. The remaining capacity divided by the
draw cap must cover every per-candidate cost, including arithmetic,
prediction and data movement. For instance the four-center plan
uses 10,190,000 ranks, 6,000 shared squares and at most 178 million
individual draws. Its composite mean bound is 17.205 draws per rank.

## What happens one square before a full root?

On a prime \(p\) in the block, squaring on centered residues is a
permutation \(F\). Equality up to sign after squaring implies equality
up to sign before squaring because \(-1\) is a nonsquare. The uniform
folded distribution has twice the mass on each positive distance as
on zero, and \(F\) fixes zero. Stopping \(j\) squarings short of
\(z^{(p+1)/4}\) therefore returns the centered value \(F^{-j}(d)\),
where \(d=pD(t)\). For **every symmetric loss** its distribution
against \(d\) equals that of \(F^j(d)\) against \(d\) by a change
of variable. Computing the latter takes only \(j-1\) squarings of
the supplied label \(z\). In particular stopping one square early
has exactly the same absolute-error distribution as using \(z\)
itself.

The [fourth-moment bound](power_readout.md) controls every early
stop in the full chain. For \(1\le j\le m-2\) take the smaller
of \(2^j\) and \((p+1)/2^{j+1}\) using this permutation argument.
For the resulting graph \((t,t^e)\), each nonconstant additive
frequency has normalized magnitude below \(2^{-41524103}\).
The distance-strip identity above writes the hit event as the
union of two interval tests on the sum and difference coordinates.
Its Fourier absolute sum is less than \(2^{59}\), since each
indicator costs below \(2^{29}\) and the union uses two indicators
and their product. The independent-coordinate rate is
\(1-(1-(1+2\lfloor p\epsilon\rfloor)/p)^2\).
Thus raw early-stop accuracy differs from \(4\epsilon-4\epsilon^2\)
by less than \(2^{-41524043}\).

Even a decoder using 1.3 million adaptive modular interval tests
on a single intermediate value, each with any fixed multiplier,
is bounded by \(4\epsilon+2^{-2524072}\). For each leaf the
accepted roots form at most two circular intervals with total
mass at most \(4\epsilon+4/p\) and Fourier absolute sum below
\(2^{30}\). Combine this with the path expansion of total weight
at most \(2^{30\cdot1300000}\) and the same fourth-moment bound,
using the weighted interchange from the cited proof for non-even
decoders. The constant terms sum to at most the maximum leaf
acceptance mass.

The replay exhaustively checked 669,056 inverse-map identities on
four small primes, including all the available skipped levels. On
186,172 draws the full root always succeeded. The one-early and
label-only estimates agreed in every error count, with 3.83–4.28%
accuracy at \(1/100\) and 23.64–23.82% at \(1/16\). On six composites
the program independently sorted the distances for each square and
found the best sliding interval. All four semiprimes attained the
exact ceiling at all four widths. It also checked 32,768 complete
12-draw tapes against the lower-exit recurrence.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B bin_tolerance.py
