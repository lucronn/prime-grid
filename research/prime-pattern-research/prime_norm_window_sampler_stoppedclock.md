# Screening during the first proof

At a 70-million-bit cutoff, **10 ms per visited band plus
2,000 µs per added bit of cutoff exponent** gives a conditional
one-year floor above .50008040 for two attempts and one
independent replay. At 2,002 µs the bound is .50000267.
This uses Dirichlet GRH, the [conditional arrival cost
model](prime_norm_window_sampler_moretime.md), and an M4
screening process able to work during a T4 primary. Both
processes must meet their stated prices while overlapping.
The required screening service has yet to be demonstrated.

## Physical schedule

Use the same 12,288 increasing cubic segments of width 2,048,
coefficient walk, initial TF32 pass, stopped bands, rounded
segment charges, 75-day reserve, setup, slower T4 projection
and separate linear operation charges as in the arrival model.
Retain only the first mark per completed segment. Let \(C\)
be available seconds after reserve, setup and input, \(P\)
the full primary charge and \(R\) the independent replay charge.
The two deadlines in screening time are
\[
 T_1=C-P-R=10704688.7075\ldots,\quad
 T_2=C-2P-R=3775363.8787\ldots .
\]
Round each segment's screening charge upward to an integer
second. Include .031 seconds per position and .25 seconds
per segment in that charge.

Start a primary at the first mark's arrival \(x\le T_1\).
When \(x\le T_2\), keep screening concurrently for the next
mark until its arrival \(y\), exhaustion, a confirmed win or
\(T_1\). If the first primary fails, the second can start at
\(\max(x+P,y)\le T_1\) whenever \(y\le T_1\).
Stop after the first success and an independent replay or
after two failures. If \(T_2<x\le T_1\), only the first
attempt is credited. This schedule requires speculative work
even on paths where the first proof later succeeds. It assumes
all data preparation, screening operations, transfers and host
work fit the stated times and concurrency constraints.

## Independent costs that dominate the actual charges

First take independent uniform coefficient vectors in successive
segments. Write the leading symbol as \(E,P,F\) for empty,
prime or false mark. The [conditional cost
bounds](prime_norm_window_sampler_moretime.md#conditional-cost-of-the-prefix-through-a-win)
give a lower bound \(a\) on the probability of \(P\), upper
bound \(b\) on \(F\), full later charge \(c\) for one mark,
and the following moment bounds, valid separately in every
segment.

* Given \(E\), the later charge has mean at most \(\mu_0\)
  and second moment at most \(V\).
* Given \(P\) or \(F\), the later charge minus \(c\) has
  mean at most \(u\), second moment at most \(v\), and lies
  in \([0,H]\) for \(H=2048c\).

For each segment independently draw a copy of its conditional
empty charge, even at a nonempty location. Increase it by the
difference of \(\mu_0\) and its own conditional mean. Add
\(.031\cdot2048+1.25\) for positions, movement and upward
rounding. These independent variables \(X_l\) have common mean
\(\mu=\mu_0+.031\cdot2048+1.25\), variance at most \(V\)
and dominate each rounded empty charge. Their distributions
may differ by segment.

Independently draw two identically distributed nonnegative
residuals \(B_1,B_2\), one per mark rank, independent of the
empty charges and the symbols. Use the tail
\[
 \Pr(B>t)=\min(1,u/t,v/t^2)\quad(0<t<H),\qquad
 \Pr(B>t)=0\quad(t\ge H).
\]
Markov's inequality for each conditional moment ensures
stochastic domination. Conditional on the symbol word, use
the same independent quantiles for the first two actual
marked residuals as for their respective \(B_l\). This preserves
the correct conditional laws in every segment. A nonempty
segment of rank \(l\) now costs at most \(X_j+c+B_l\).
The additional empty draw only increases the bound. For
\(0<u<v/u<H\), direct tail integration gives
\[
 m_B=EB=u(2+\ln(v/u^2))-v/H,\quad
 E B^2=2v(1+\ln(Hu/v))-u^2 .
\]
Use \(V_B=EB^2-m_B^2\). This construction only enters the
probability estimate and requires no additional random inputs
in the physical schedule.

## A stopped sum for the affordable count

With \(\rho=1-a-b\) and \(\lambda=-\ln\rho\), define
\(K(T,j)\) as the largest \(k\) up to a deterministic cap \(m\)
such that
\[
 \sum_{l=1}^k X_l+j c+\sum_{l=1}^j B_l\le T .
\]
Take zero if no positive count fits. Use the three counts
\(K_E=K(T_2,1)\), \(K_R=K(T_1,2)\), \(K_P=K(T_1,1)\).
They use the same draws. Their separate caps below are all
within the segment supply, and the first-win cap is largest.
Hence \(K_P\ge K_R,K_E\).

Put
\[
 q=\frac{T-j(c+m_B)}{\mu}-1,\qquad f=\rho^q,\qquad
 A=\frac{1-(1+\lambda q)f}{q^2}.
\]
Use only \(q>0\), \(A>0\) and choose the smallest positive
integer \(m\) with
\[
 \rho^m\le f-\frac{(\lambda f)^2}{4A}.
\]
Let \(D\) be the first count exceeding the budget, stopped
at \(m\), and define
\[
 Z=\frac{\sum_{l=1}^D(X_l-\mu)+\sum_{l=1}^j(B_l-m_B)}{\mu},
 \qquad \sigma^2=\frac{mV+jV_B}{\mu^2}.
\]
The \(B_l\) are known before this analytical stopping process
begins. Each next centered increment is independent of the
decision to include it. Therefore \(EZ=0\), \(EZ^2\le\sigma^2\)
by expanding the stopped sum. On every path,
\[
                \rho^{K(T,j)}\le f+\lambda f Z + A Z^2 .
\]
Indeed when a crossing occurs, \(K=D-1>q-Z\).
For \(Z\le q\), the Taylor remainder
\((\exp(\lambda Z)-1-\lambda Z)/Z^2\) is increasing by
its integral representation. Use its value at \(q\).
For \(Z\ge q\) the quadratic is increasing and at least
one. If all \(m\) costs fit, the choice of \(m\) ensures
the quadratic's minimum covers \(\rho^m\).
This gives the transform bound
\[
              E\rho^{K(T,j)}\le h(T,j)=f+A\sigma^2.
\]
Also \(E K(T,j)\le\min(m,q+2+\pi\sigma/2)\). For each
integer \(k>q+1\), apply Cantelli to the fixed \(k\)-term
sum to get \(\Pr(K\ge k)\le\sigma^2/(\sigma^2+(k-q-1)^2)\)
when \(k\le m\). Charge the first \(\lceil q+1\rceil\) terms
by one, and sum the rest by the integral from zero to infinity.

## Credit for attempts

For fixed dominating costs, credit a prime leading the first
nonempty segment at position \(l\le K_P\), or a first false
at \(i\le K_E\) and a second nonempty segment at \(l\le K_R\)
leading with a prime. The award is monotone in each symbol
under \(F<E<P\). Changing a false to empty can turn a retry
win into a first win, which the larger \(K_P\) permits.
Changing an empty to prime can only advance the winning
position or promote it to the first attempt. The dominating
costs are independent of all symbols. Thus couple the ordered
symbols down to independent probabilities \(b,\rho,a\)
by their common uniform ranks.

Given these counts, the first credit is \(a(1-\rho^{K_P})/
(1-\rho)\). For the retry, sum \(ab\rho^{l-2}\) over
\(i<l,\ i\le K_E,\ l\le K_R\). This is bounded below by
\[
 \frac{ab}{(1-\rho)^2}\big(1-\rho^{K_E}
                -(1-\rho)K_E\rho^{K_R-1}\big).
\]
If \(K_E>K_R\), the extra terms in this closed form are
nonpositive. Each affordable count is decreasing in the same
independent costs. Harris's inequality therefore gives
\(E[K_E\rho^{K_R}]\le E K_E\, E\rho^{K_R}\).
Writing \(h_E,h_R,h_P\) for the three transform bounds
and \(k_E\) for the upper mean of \(K_E\), the combined
credit is at least
\[
 \frac{a(1-h_P)}{1-\rho}
 +\frac{ab}{(1-\rho)^2}
 \left(1-h_E-\frac{1-\rho}{\rho}k_E h_R\right).
\]

Return to the actual walk on the original timed win event.
At a cut, keep the integer elapsed screening time up to
\(\lfloor T_1\rfloor\) and whether the first mark is still
needed or was a false arriving by \(T_2\). A later false
ends credit. The exact time of an early false is unnecessary
since its proof finishes by \(T_1\). Thus at most
\(2(\lfloor T_1\rfloor+1)\) live states suffice for the
[walk transfer](prime_norm_window_sampler_moretime.md#weighting-by-arrival-rank).
Charge the full finite tape, first occupied band wrap,
arithmetic and execution allowances.

## Interval checks

At 2,000 µs the empty-cost mean is 1,323.02434 seconds,
the full mark costs 140,003.066 seconds, and the dominating
residual mean is 10,553.55041 seconds rounded up.

| Count | Cap | Center \(q\) | Transform upper |
| --- | ---: | ---: | ---: |
| Early first | 3,146 | 2,738.7888 | .15695058 |
| Retry | 7,915 | 7,862.4800 | .00585956 |
| First win | 8,026 | 7,976.2774 | .00548425 |

The mean early count is at most 3,008.083. The first and
retry credits exceed .32064655 and .18155164. Movement and
tape cost less than .000015790, wraps below \(3.586\cdot10^{-9}\),
and arithmetic and execution .002102 plus \(2^{-60}\).
At 2,003 µs the same calculation gives .49996384, below the
required floor.

The [192-bit replay](prime_norm_window_sampler_stoppedclock.py)
checks 8,748 weighted symbol cases, 29,160 monotone changes,
3,584 stopped paths with differing increment distributions
and 2,688 pointwise quadratic bounds. Dropping the cap
condition led to 201 failures. Two interval runs and one
exploratory sweep used 2.35 CPU seconds, 2.42 summed wall
seconds and 89,473,024 bytes peak RSS. The initial independent
arrival estimate used another .84 CPU seconds and .86 elapsed.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_stoppedclock.py
~~~
