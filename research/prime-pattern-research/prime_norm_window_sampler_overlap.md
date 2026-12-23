# Two screening deadlines with concurrent proof work

At a cutoff exponent of 70 million, the conditional one-year floor
exceeds .50026843 at 10 ms per visited band plus 2,050 µs per added
bit of cutoff exponent. This allows 2.5625 times the variable charge
of the [800 µs schedule](prime_norm_window_sampler_laddercost.md).
It requires a screening service that can work while the first
primary runs. Its actual throughput remains unknown. The calculation
assumes Dirichlet GRH for candidate supply and projected proof times.

## Work and clocks

Use the [same draw and costs](prime_norm_window_sampler_moretime.md#candidate-law-and-actual-clocks)
with \(N=12288,\ w=2048,\ K=2^{219000000}\), wheel through \(2^{20}\)
and disjoint cubic segments
\[
 o+m\{j2^{44}K+a_j+(1+b_j)i+c_ji^2+d_ji^3\}.
\]
The four-coordinate walk uses a shared 1024-bit denominator at
each step and 118,494,084 input bytes in total. Use the initial
pass through \(2^{32}\) and keep only the leading mark per completed
segment. Later bands stop at the first nonzero count modulo 16.
Charge the first possible false continuation over the full input
once, then analyze exact marks. In the finer schedule the endpoint
after \(u\) is
\[
 v=\min(h,u+\max(\lceil\sqrt{10u}\rceil,\lceil u/128\rceil)).
\]
Here \(u\ge32,\ v\le2u\), as required by the
[first-wrap bound](prime_norm_window_sampler_scalar.md).

Keep 75 days in reserve, 10,800 seconds for setup, 120 for tape,
the slower T4 projection and 1 ms per separate linear operation.
Reserve one independent replay. The screening time available
with one or two primaries is respectively
\[
 T_1=10704688.7075\ldots,\quad T_2=3775363.8787\ldots,\quad
 D=T_1-T_2\approx6929324.8288
\]
in seconds. \(D\) is the time for one primary. Include .031 seconds
per position and .25 per segment even on the first. Round each
segment's total charge up to the next integer second, so a fixed
\(H_0=.031w+1.25\) suffices in upper estimates.

Start the first primary at its arrival \(x\le T_1\). If
\(x\le T_2\), continue screening for a second occupied segment
while the first verdict is pending. Stop on first success with
replay, two failures, or exhaustion. Check the remaining budget
before every operation. Let \(\gamma D\) be the guaranteed amount
of normal-rate screening service that fits during a primary if
needed. This includes input, record keeping, host work, transfers
and handoffs, with both processors meeting their respective prices.
If \(y\) is the cumulative screening charge through the second
arrival, its primary can start by
\[
 \max(x+D,y+(1-\gamma)D).
\]
Thus credit the first prime for \(x\le T_1\), or a false followed
by a prime for \(x\le T_2,\ y\le T_2+\gamma D\).

First transfer this timed event to independent uniform segment
vectors by the [walk comparison](prime_norm_window_sampler_moretime.md#weighting-by-arrival-rank).
After an early false we only need the cumulative screening clock
and the fact the first deadline was met. At most
\(L=2(1+\lfloor T_1\rfloor)\) live states occur. For the walk
norm \(\lambda<2.401\cdot10^{-16}\), the loss including finite
tape is at most \((N-1)(L\lambda/4+4\cdot2^{-128})<.000015790\).

## Empty and occupied charges

Let \(P,E,F\) mean leading prime, empty and leading false.
Use the [ordered rates](prime_norm_window_sampler_laddercost.md#ordered-outcomes-in-a-segment)
\(a\le\Pr(P),\ b\ge\Pr(F)\). With all charges held fixed,
either change \(P\to E\) or \(E\to F\) can only remove wins.
In each independent segment thin \(P\) to \(a\), then convert a
constant fraction of the enlarged empty class to bring \(F\)
to \(b\). Use independent coins given the current symbol, retaining
the actual cost even when changing the symbol. Now
\(e=1-a-b\) is the common empty probability and
\(\theta=a/(a+b)\) the prime fraction on occupied segments.
Conditional costs can still depend on the segment index.

Let \(c\) be the full later charge per position, \(m_r\) the
upper stopped moments, \(\ell\) the lower mark rate, \(p_+\)
the upper prime rate, and \(u_*,v_*\) the common residual mean
and second-moment bounds on original occupied segments in the
[conditional cost calculation](prime_norm_window_sampler_moretime.md#conditional-cost-of-the-prefix-through-a-win).
Write \(\delta=2^{-150}\), and \(X\) for the later charge given
a new empty. Bound its mean by
\[
 M_1=\frac{w(m_1-\ell c+\delta c)
          +(wp_++w\delta-a)(c+u_*)}{e}.
\]
The first term bounds original empty costs by removing all full
marks. The second restores the discarded primes with their
residual costs. The last thinning can only reduce the numerator.
For higher moments, drop the conditioning in the numerator,
expand raw moments using the [four-site bounds](prime_norm_window_sampler_laddercost.md#fourth-moments-of-stopped-costs),
and enlarge falling factorials to powers. Then
\[
\begin{aligned}
 eM_2&=wm_2+w^2m_1^2+\delta(wc)^2,\\
 eM_3&=wm_3+3w^2m_1m_2+w^3m_1^3+\delta(wc)^3,\\
 eM_4&=wm_4+w^2(4m_1m_3+3m_2^2)+6w^3m_1^2m_2+w^4m_1^4
       +\delta(wc)^4.
\end{aligned}
\]
The original empty conditional moments are below \(u_*,v_*\)
as checked in the replay. Thus for either new occupied symbol,
including reclassified empties and discarded primes, the charge
is dominated by \(c+H_0+Z\) for a common independent slack with
\[
 \Pr(Z>t)=\min(1,u_*/t,v_*/t^2).
\]
Use fresh independent quantiles to dominate charges conditional
on the symbols and indices. For \(q>v_*/u_*>u_*\), integrating
this tail gives
\[
 \mathbb E\min(Z,q)\le U=u_*(2+\log(v_*/u_*^2)),\qquad
 \mathbb E\min(Z,q)^2=V(q)=2v_*-u_*^2+2v_*\log(qu_*/v_*).
\]
All logs are natural. The exponential series gives
\[
 \mathbb E\exp(s\min(Z,q))\le B(q)
 =1+sU+(\exp(sq)-1-sq)V(q)/q^2 .
\]

## Waiting time before an occupied segment

Choose \(s>0\) by bisection, verifying with intervals that
\[
 e\exp(sH_0)\left[1+sM_1+s^2M_2/2+s^3M_3/6+
 \left(\exp(sT_1)-\sum_{j=0}^3(sT_1)^j/j!\right) M_4/T_1^4\right]<1.
\]
Expand the exponential at \(\min(X,T_1)\), bounding every
power from the fourth onward by \(X^4 T_1^{j-4}\).
Thus for \(Y=\min(H_0+X,T_1)\) the expectation of
\(e\exp(sY)\) is at most one.

Extend past \(N\) using any admissible independent segments.
Starting at any index, independently sample the potential
conditional empty charges in advance. For \(0\le t<T_1\), let
\(\tau\) be the first count with cumulative \(Y\) strictly above
\(t\). Clipping cannot change that crossing. It occurs by
\(1+\lfloor t/H_0\rfloor\). The chance that the empty run costs
more than \(t\) is at most \(\mathbb E[e^\tau]\), where the base
is the empty probability. Stopping the nonnegative product
supermartingale of the factors \(e\exp(sY)\) at \(\tau\)
bounds this by \(\exp(-st)\). The estimate is uniform in the
starting index. Conditional on the first occupied index and
past, use it again for the second wait. Quantile coupling up to
the required horizons permits two independent exponential waits
of rate \(s\), independent of the occupied types and dominating
slacks.

## One or two arrivals

Write \(S=T_1-c-H_0,\ A=T_2-c-H_0\) and
\(Q=T_2+\gamma D-2(c+H_0)\). For the first win the lower
credit is \(\theta(1-\exp(-sS)B(S))\). For the second, fix
slacks \(Z_1,Z_2\) and set \(g=A-Z_1,\ h=Q-Z_1-Z_2\).
The two waits must satisfy \(W_1\le g,\ W_1+W_2\le h\).
For \(h\ge0\) integration gives
\(1-\exp(-sr)-sr\exp(-sh)\) with \(r=\max(0,\min(g,h))\).
A lower bound for all slacks is
\[
 1-\exp(-sA+s\min(Z_1,A))
 -sA\exp(-sQ+s\min(Z_1,Q)+s\min(Z_2,Q)).
\]
For \(0\le h<g\), extending the integral to \(g\) adds a
nonpositive part and \(g\le A\). For \(g<0\) the first
subtraction already costs one. For \(h<0\) the second costs
at least \(sA\ge1-\exp(-sA)\). Average to get the second credit
\[
 \theta(1-\theta)\{1-\exp(-sA)B(A)-sA\exp(-sQ)B(Q)^2\}.
\]
Subtract the credits potentially arising beyond the finite draw,
at most
\[
 \theta e^N+\theta(1-\theta)(e^N+N(1-e)e^{N-1}),
\]
then the walk and tape loss, first-wrap allowance and
\(.002102+2^{-60}\) for execution and arithmetic.

## Interval results

The [192-bit replay](prime_norm_window_sampler_overlap.py)
gives the following rounded-down conditional floors. Only the
first row uses the original 313 bands.

| Cutoff | µs per bit | Concurrent fraction | Bands | Net floor |
| ---: | ---: | ---: | ---: | ---: |
| 70,000,000 | 2,000 | 1 | 313 | .50069038 |
| 70,000,000 | 2,050 | 1 | 1,033 | .50026843 |
| 71,000,000 | 2,060 | 1 | 1,035 | .50018542 |
| 70,000,000 | 1,800 | 1/2 | 1,033 | .50202018 |
| 70,000,000 | 1,500 | 1/4 | 1,033 | .50421029 |
| 57,600,000 | 800 | 1 | 1,008 | .50012968 |
| 60,000,000 | 1,200 | 1 | 1,013 | .50473595 |

An [independent stopped-count argument](prime_norm_window_sampler_stoppedclock.md)
gives .50008040 at 2,000 µs with the original bands and the
same proof and screening assumptions. It uses a different
waiting-time bound and shares the underlying rates and clocks.

For expected work on the ideal exact walk, count up to two
occupied segments even on first wins. With \(\bar e\) the
upper empty probability, independent segments need at most
\(2/(1-\bar e)\) on average by coupling to that empty rate.
The walk comparison adds \(N(N-1)\lambda/4\) for two live
counts. Add \(N\lambda/4\) times each segment's maximum cost
to cover covariance with reaching that segment. At 70 million
and 2,050 µs the resulting bounds are 8,444,149 positions,
22,684,452 band visits, 2,569,713,624 exponent increments
and 5,494,758 seconds of later screening. These include
speculative work before the first verdict.

Controls checked 3,645 six-segment clock paths, 14,580 monotone
replacements and nine exact crossing distributions with varying
cost laws. Eleven low-priority parent runs including exploratory
checks, an interrupted parameter sweep and the original schedule
regression used 8.87 CPU seconds, 9.39 summed wall seconds and
93,749,248 bytes peak RSS on the M4. All data were analytic or
synthetic.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_overlap.py
~~~
