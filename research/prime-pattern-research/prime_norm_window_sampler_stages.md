# Charging deeper screens only to positions that survive

## Result

Use the [stationary walk](prime_norm_window_sampler_walk.md)
with 300 blocks of 32,767 slots, at most three primary proofs
and one independent replay. Each block gives one 15-bit XOR of
positions with no hit through \(2^{72000000}\).
The [exact bitmap](prime_norm_window_sampler_bitmap.md) can mark
a position occupied as soon as any earlier stage detects a hit.

Under the stated prime supply and proof calendar, the 9,830,100
positions leave 7,494,679.88 seconds for screening. Evaluating
the final screen on every position would allow .76242 seconds
each. With incremental work proportional to the **increase in
cutoff exponent**, a price of 120,000 seconds per full span
plus .01 seconds per visited stage gives a conditional net
floor above .52557. The expected number of positions entering
the last stage is at most 3.551 over the full run.

This is a sufficient service specification. Only a
[small-cutoff generator](prime_norm_window_sampler_bitmap.py)
and the downstream bitmap have been timed. The cost of producing
the responses at full scale remains open.

## Pricing two schedules

Write \(L\) for the final exponent. Start at \(h_0=20\),
covered by the wheel. A position reaches the stage ending at
\(h_j\) exactly when it has no hit through \(2^{h_{j-1}}\).
A hit ends work on that position. Use one of these contracts,
in seconds per visited position, with \(P\) the variable price.

* **Restart.** Start the list at \(L\), repeatedly take integer
  thirds while strictly above 20, append 20 and reverse.
  Charge \(a_j=.01+P h_j/L\).
* **Incremental.** Take the increasing sequence \(16+4i^2\)
  for \(i\ge1\) strictly below \(L\), then append \(L\).
  Charge \(a_j=.01+P(h_j-h_{j-1})/L\).

The sum of these fixed allowances must cover generation, checks
with no hits, handling repeated hits, moving state, decoding and
any work shared among positions. A producer may pool these
allowances. A run that overruns the calendar is counted as a
failure. The probability calculation controls the hypothetical
sum of fixed charges on the full walk, including all blocks after
the stopping rule would have finished. This avoids treating
the realized times of adaptive calls as independent.

## Uniform upper bounds for earlier stages

Use the original [straight lines](prime_norm_window_sampler_bulk.md),
\(K=2^{219000000}\), \(w=32767\), \(V\ge.04049846092781\),
and \(\epsilon=2^{-122}\). Let \(S_i(h)\) be the event of no
hit at position \(i\) through \(z=2^h\). The claim for all
\(i\ne j\) and all indicated depths is
\[
 \Pr(S_j(h))\le f(h),\qquad
 \Pr(S_j(h)\mid S_i(g))\le f(h).
\]
Here \(f(20)=1\). For higher integer \(h\), use
\[
 f(h)=
 \begin{cases}
 \min(1,22/h)&h\le36000000,\\
 \min(22/36000000,23/h)&36000000<h\le54000000,\\
 \min(23/54000000,26/h)&54000000<h\le72000000.
 \end{cases}
\]

Freeze \(x+iy\) for the first position, as in the
[smooth harmonic majorant](prime_norm_window_sampler_smooth.md).
The conditioning event depends solely on this frozen value.
Every prime position survives, so its probability is at least
\(\rho>2^{-24}\) under the same Dirichlet GRH assumption.
The step at \(j\) includes \(|j-i|\), whose primes all belong
to the wheel. The wheel density stays \(V\). For denominator
limit \(R\le2^{109499900}\), summing the endpoint terms over
the possible frozen values costs a relative factor at most
\(1+wR^2(1+2\ln R)/(K\rho)<1+\epsilon\).
The unconditional calculation can simply freeze the slope.

For successive ranges take \(r=3,2,3/2\), \(R=z^r\), and
\(a=\ln z\). For the last range reduce odd \(h\) by one,
so \(R\) is integral. The smaller cutoff majorizes survival
at the original cutoff. Write \(S(R,z)\) for the reciprocal
sum over all \(z\)-smooth positive integers through \(R\).
Both probabilities are at most \((1+\epsilon)/(V S(R,z))\).
For a lower bound keep just the first subtraction
\[
 S(R,z)\ge H_R-\sum_{z<p\le R} H_{R/p}/p .
\]
The measure of prime reciprocals on \(u=\ln p/a\) differs
on every interval \([1,t]\) from \(\ln t\) by at most
\(2/a^2\) from the [product estimates](quadratic_line_radius_strip_square_budget.md).
Indeed \(1/(a^2-1/2)+2^{-h}<2/a^2\) from \(h=20\)
onward. The integrand \(a(r-u)+1\) decreases and bounds
\(H_{R/p}\). Integrating against \(du/u\), adding the endpoint
error, and using \(H_R\ge ra+.4\) gives
\[
 S(R,z)/a\ge 2r-1-r\ln r
 -\frac{\ln r-.4+2((r-1)a+1)/a^2}{a}.
\]
The right side increases with \(a\) for each of these \(r\).
At the lower endpoints the implied coefficients in \(f(h)\)
are below 21.826, 22.076 and 25.596, including the possible
one-bit reduction in the last range. The constant parts of the
minima follow by nesting. The final success calculation continues
to use the tighter smooth sum through triples.

## Cost moments without independent slots

For one position let \(X=\sum_j a_j[S_i(h_{j-1})]\).
By nesting with \(F_j=f(h_{j-1})\),
\[
 \mathbb E X\le m=\sum_j a_jF_j,\qquad
 \mathbb E X^2\le v=\sum_j a_j(a_j+2\sum_{k<j}a_k)F_j.
\]
For distinct slots, expand the products using the conditional
bound to obtain \(\mathbb E X_iX_j\le m\mathbb E X_i\).
Let \(\mu\) be the actual average slot mean in a block.
The variance of the block sum is at most
\(w[v+(w-1)m\mu-w\mu^2]\le w[v+w\mu(m-\mu)]\).
The step contraction \(\lambda=6843749/2^{64}\) gives a
geometric covariance sum with multiplier
\(\kappa=(1+\lambda)/(1-\lambda)\). Hence the variance of the
full sum over \(N=Bw\) positions is at most
\(N\kappa[v+w\mu(m-\mu)]\).

For available time \(T\), put \(b=T/N-m\). If \(b\le0\)
charge failure probability one. Otherwise set \(u=m-\mu\).
Cantelli gives the uniform upper debit
\[
 \frac{D}{D+N(b+u)^2},\qquad
 D=\kappa(v+w u(m-u)),\qquad
 u=\max\left(0,\frac{wmb-2v}{w(2b+m)}\right).
\]
This choice maximizes the ratio over \(0\le u\le m\) by
differentiation. The bound is nondecreasing with \(P\) since
increasing \(m,v\) enlarges the admissible set of \(\mu\) and
increases the variance bound at every fixed \(\mu\).

## Calendar and numerical results

The [service calculation](prime_norm_window_sampler_service.md)
gives the probability before charging stage overflow. Retain the
.0001 arithmetic debit even with the exact bitmap. The calendar
includes 75 reserve days, setup, inputs, .001 second per position,
.25 second per walk transition, .0066899224 projected T4 seconds
per square, 652,514,127 squares per primary and 664,385,680 for
one replay. Competition and publication delays are excluded.

| Level | Blocks | Proofs | Plan | Stages | Chosen \(P\), s | Net floor | Largest passing integer \(P\) |
|---:|---:|---:|---|---:|---:|---:|---:|
| 32,000,000 | 320 | 4 | Restart | 13 | 5,000 | .50010298 | 5,194 |
| 32,000,000 | 320 | 4 | Incremental | 2,828 | 11,000 | .50005587 | 11,244 |
| 32,000,000 | 400 | 4 | Restart | 13 | 6,500 | .50411434 | 6,788 |
| 32,000,000 | 400 | 4 | Incremental | 2,828 | 15,000 | .50176666 | 15,276 |
| 51,000,000 | 333 | 3 | Restart | 14 | 32,000 | .51070456 | 32,754 |
| 51,000,000 | 333 | 3 | Incremental | 3,570 | 80,000 | .50397948 | 80,727 |
| 72,000,000 | 300 | 3 | Restart | 14 | 50,000 | .52189996 | 51,474 |
| 72,000,000 | 300 | 3 | Incremental | 4,242 | 120,000 | .52557438 | 125,269 |

For the last row the expected number of calls is below 34,709,771.
The expected sum of variable work in units of \(P\) is below
47.888. At \(P=120000\), the first transition \(20\to32\)
costs .030 seconds. A position reaching the last stage costs
120,042.39 seconds across all stages. The expected total charge
is below 6,093,632 seconds. The success floor before the cost
debit is .56984739. These quantities depend on actually being
able to restrict deeper work to the surviving positions.

## Explicit processing fails much earlier

Even at a single position, a producer emitting one bit for every
prime above the wheel through \(t=2^{73}\) would take over
50,309,556 seconds at 320 decimal GB/s. At \(2^{71}\) it takes
over 12,931,681 seconds, already exceeding the available screening
time. For these even values,
\(2^t/(t+1)\le\binom{t}{t/2}\le t^{\pi(t)}\) by the valuation
formula, giving \(\pi(t)\ge.69t/\ln t\). Subtract \(2^{20}\)
for the wheel. All successful positions have to reach the final
stage. The calculation rules out a full prime list even if
the list is shared by all slots and the rest of the work is free.

## Reproduction

The [control](prime_norm_window_sampler_stages.py) uses 180-bit
intervals. It matched eight exact exit laws, 49 joint lines and
122 cost tails. An independent 64-digit decimal calculation using
direct exit masses and a stopping-state recurrence reproduced the
two final integer crossings and both neighboring failures. Its
initial incremental check charged the first 20 wheel bits twice.
Removing the extra \(20N/L\) units gave 47.8877783815 and
125,269 seconds. The analytical bound uses .4 of the Euler
constant term. Dropping it in the first scalar check failed to
justify the rounded coefficient 22. Three offline M4 runs used
1.38 CPU seconds, 1.45 summed wall seconds and peak RSS
72,466,432 bytes, plus two preliminary probes and the decimal
replay.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_stages.py
~~~
