# The first failing band among joint false positives

Two simulated rankers can have identical accuracy at every failure
depth, the same joint confusion table over the population, and the
same recall after sequential selection, yet fall on opposite sides
of a one-year deadline. At 6,000 µs per added bit of cutoff exponent,
the success floor for independent score errors is **.50465760**.
Concentrating simultaneous false positives on the last-failing fifth
of misses gives a ceiling of **.46892029**.

This is an independent-site sensitivity test. All scores, probabilities
and prices are assumptions. The experiment measures how accurately
a pair of scores must capture expensive failures. An actual ranker
and a producer for the remaining exact answers are both open.

## The joint test

Use the [313 bands and upper survival rates](prime_norm_window_sampler_laddercost.md)
\(s_u\) through \(h=70000000\) as exact probabilities for synthetic
sites. A mark means survival through the entire screen. Set
\(s=s_{32}=.62567110988\ldots\), \(q=s_h=3.32561319\ldots\cdot10^{-7}\).
Conditional on a mark, the proof succeeds with independent probability
\(\theta=(1.072372817422421\cdot10^{-7})/q=.32245867\ldots\).

Each site undergoes the following fixed sequence, stopping on its
first failure.

1. Pay .031 seconds for handling and the screen through exponent 32.
2. Pay .010 seconds for score A. On a pass, pay .500 seconds for
   score B. Include training, input and selection expenses in these prices.
3. On two positive scores, acquire the exact later replies in order
   at \(.010+x(v-u)/10^6\) seconds per visited band \((u,v]\).
   A proof requires two positive scores and an actual mark.

The scores predict marks. They can reject winners. Both independently
retain .99 of marks, giving eligibility probability
\(Q=.99^2q=3.2594334893\ldots\cdot10^{-7}\).
For a site clearing exponent 32 that ultimately misses, write
\(\pi_i=s_{u_i}-s_{v_i}\) for the **unconditional** mass failing
in band \(i\). At every such band, each individual score has pass
probability \(f=.2\). The overall joint pass rate on these misses
is exactly \(f^2=.04\), so B also passes .2 of the misses admitted
by A.

Let \(z_i\) be the joint pass probability conditional on first
failure in band \(i\). The probabilities of \(11,10,01,00\) are
\(z_i,f-z_i,f-z_i,1-2f+z_i\). In the independent case \(z_i=f^2\).
For the opposite extreme, let \(d_i\in[0,1]\) select the latest
fifth of the miss mass. Fill the bins from the end until
\(\sum_i d_i\pi_i=f(s-q)\). The boundary band from 110 to 170
contributes .11648243 of its mass. Set
\[
 z_i=(1-\eta)f^2+\eta f d_i,\qquad 0\le\eta\le1 .
\]
The complete joint table averaged over misses is constant in
\(\eta\). Even auditing each score separately by failure depth
leaves this parameter unidentified. The needed measurement is the
first-failure distribution on the **same joint positives**, including
those with long runs of clear replies.

The choice \(\eta=1\) maximizes all later visit counts simultaneously
among laws with these marginals and this overall joint pass rate.
For any tail starting at \(j\),
\[
 \sum_{i\ge j}z_i\pi_i \le
 \min(f^2(s-q), f\textstyle\sum_{i\ge j}\pi_i).
\]
Filling the latest bins first attains both constraints wherever
each is active. All earlier rejection masses stay fixed. Conditional
on a rejection, the stopped cost is therefore stochastically largest
at \(\eta=1\). Coupling those costs by a common quantile gives the
same ordering for both proof deadlines.

## Which exact answers remain?

Take the full potential prefix of 624 segments of 16,384 positions,
\(N=10223616\). It averages 6,396,621.17 A calls and 1,279,326.92
B calls for every value of \(\eta\). These counts include potential
positions after a success or a deadline would stop the run. Exact
visits to band \(j\) have expectation \(N(Q+\sum_{i\ge j}z_i\pi_i)\).
The unranked expectation is \(Ns_{u_j}\). Multiply each term by
\(v_j-u_j\) to count exponent increments instead.

| Late alignment \(\eta\) | Exact visits after opening | Visits starting above 1M | Starting above 50M | All increments, millions |
| ---: | ---: | ---: | ---: | ---: |
| No scores | 17,719,714 | 6,590.57 | 40.74 | 3,219.53 |
| 0 | 709,789 | 704.72 | 36.79 | 352.52 |
| .35 | 1,169,080 | 1,047.51 | 36.98 | 499.42 |
| .60 | 1,497,145 | 1,292.37 | 37.11 | 604.35 |
| 1 | 2,022,050 | 1,684.13 | 37.32 | 772.23 |

At \(x=6000\), omitting 84.11% of the expected visits above
one million in this family suffices for half odds. Omitting
80.39% already falls short even with the favorable calendar used
for the ceiling below. The same comparison above 50 million
changes by only .13 expected replies. Every retained true mark
needs the entire tail. The reductions in the table come from
discarding sites before that tail.

## Proof clocks and an arrival-weighted time bound

Use the [two-proof calendar](prime_norm_window_sampler_laddercost.md)
with the full projected slow T4, linear operations, reserve, setup,
input and replay charges. Opening is paid in the cost law, so
set the calendar's separately charged position count to zero.
The prefix allows \(T_2=3775208.1287\ldots\) seconds including
openings and scores. If it has no eligible site, allow 320
more segments of 32,768, making \(M=20709376\) sites with a
one-proof deadline of \(T_1=10704452.9575\ldots\) seconds.
Attempt the first eligible site through \(M\) by \(T_1\), then
on failure the next through \(N\) by \(T_2\). Enforce the
appropriate limit before spending on each next operation.

Let \(c\) be the full eligible cost and \(w_i,x_i\) the unconditional
mass and stopped cost of each kind of rejection, including score
rejections of marks. In particular \(c=420003.479\) seconds at
\(x=6000\) and \(\sum_i w_i=1-Q\). Define
\[
 R(z)=\sum_i w_i e^{zx_i},\qquad
 G_k(r,J)=\sum_{j=0}^{J-1}\binom{j+k-1}{k-1}r^j .
\]
Through \(n_k=M,N\) for rank \(k=1,2\) respectively, the probability
of seeing eligibility number \(k\) is
\(Q^kG_k(1-Q,n_k-k+1)\). The probability that it arrives within
that position limit but too late is at most
\[
 Q^k e^{z(kc-T_k)}G_k(R(z),n_k-k+1)
 \qquad(z>0).
\]
Indeed, condition on \(j\) rejections before the last eligible
site, place the \(k-1\) earlier eligible sites, and bound the
late indicator by the exponential of the cost excess. This
weights each possible arrival separately even on very short runs.
The replay uses the finite geometric sum for \(k=1\) and
\((1-r^J(1+J(1-r)))/(1-r)^2\) for \(k=2\). Each row stores
fixed positive values of \(zc\), with no optimality requirement.

Call the differences between the two terms \(L_1,L_2\). Since
the winner coins are independent and a second eligible site by
the tighter deadline implies a first by the looser one, the charged
floor is
\[
 \theta L_1+\theta(1-\theta)L_2-.002102-2^{-60}.
\]

For a ceiling, give all transitions for free and grant one free
chance when two eligible sites cannot be reached. The
[independent queue and renewal bound](prime_norm_window_sampler_reveal.md#a-deadline-ceiling-even-with-interleaved-positions)
applies to opening, both scores and all exact replies. On a live
site each next conditional pass probability depends only on its gate.
This permits arbitrary interleaving in the specified order. Put
\(\mu=\sum_i w_i x_i/(1-Q)\) and
\(\nu=\sum_i w_i x_i^2/(1-Q)\). With
\(t=(3775363.87870967\ldots-2c+\nu/\mu)/\mu\), the ceiling is
\[
 \theta+\theta(1-\theta)\{1-(1-Q)^t(1+Qt)\}.
\]
The replay checks the tangent majorant conditions at each \(t\).

| µs per bit | Late alignment | Rank 2 late debit | Charged floor | Free fallback ceiling |
| ---: | ---: | ---: | ---: | ---: |
| 6,000 | 0 | .00000089 | .50465760 | .53574694 |
| 6,000 | .35 | .01545864 | .50128040 | .51637578 |
| 6,000 | .60 | .18046327 | .46523034 | .49802675 |
| 6,000 | 1 | .57470396 | .37909643 | .46892029 |
| 3,750 | 1 | .01758335 | .50081620 | .51239142 |
| 8,800 | 0 | .00967073 | .50254494 | .52263767 |

Floors round down, late debits and ceilings up. The 3,750 µs
row covers all couplings with the specified marginal and joint
constraints under independent sites. The 8,800 µs row uses
independent errors on misses. The estimates require prices for
the exact remaining answers and for both scores. They give no
measured acceleration of the arithmetic screen.

## Checks

The [192-bit interval replay](prime_norm_window_sampler_retention.py)
checked 250 finite score patterns at five failure depths and 342
eligible paths for a small weighted cost law. Enumeration reproduced
the tilted late sums. One exploratory floating-point sweep overflowed
on an unhelpful positive exponent. A toy budget of nine made one
trial lower bound negative, so the final control uses ten and
includes genuine late paths. Nine low-priority M4 calculations
including both failed probes used 6.43 CPU seconds, 6.66 summed
wall seconds and at most 89,292,800 bytes RSS. All inputs were
synthetic Boolean outcomes and analytic rates.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_retention.py
~~~
