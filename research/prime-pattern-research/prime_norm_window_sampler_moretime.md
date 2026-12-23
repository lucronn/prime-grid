# Charge the screens through the winning segment

A two-attempt schedule at screening exponent 70 million permits
**1,030 µs per added bit plus 10 ms per visited band**, a 28.75%
higher slope than the [previous 800 µs schedule](prime_norm_window_sampler_laddercost.md).
The conditional one-year probability floor is .50052783. At the
original 800 µs price, 61 million suffices and lowers the upper
estimate of expected later screening time from 1,888,394 seconds
to 1,578,098 seconds. The source for those replies remains open.
Both calculations assume Dirichlet GRH for prime supply and the
same slow T4 projection for proof and independent replay.

The change is to price the arrival of the winning mark. A path
winning at its first proof gets the full one-proof allowance.
A second-proof win needs to meet the tighter clock only through
its winning segment. Conditioning on the leading symbol in each
reached segment also removes the most expensive full survivors
from the cost distribution of empty segments.

## Candidate law and actual clocks

Use \(K=2^{219000000}\), the original wheel and offset, and
\(N=12288\) segments of width \(w=2048\). The label at
\(0\le j<N,\ 0\le i<w\) is
\[
 o+m\{j2^{44}K+a_j+(1+b_j)i+c_ji^2+d_ji^3\}.
\]
The smaller segment spacing is enough since \(w^3+w^2+w+1<2^{44}\).
With \(N\le 2^{16}\), all labels lie in the same disjoint range
budget \(m2^{60}K\) of the [short cubic proof](prime_norm_window_sampler_thin.md).
The marginal four-site estimates and proof conditions apply.

Start with four independent uniform words in \([0,K)\). For
each transition use one [1024-bit denominator](prime_norm_window_sampler_rails.md#sampling-law)
with top bit set. For each coordinate separately reduce a fresh
1,152-bit word modulo the denominator \(q\) for the numerator
\(u\), add a fresh 56-bit jitter \(v\), and advance by
\(\lfloor Ku/q\rfloor+v\bmod K\). Given the common denominator,
the Fourier multiplier factors over coordinates. Any nonzero
coordinate frequency gives the same bound as for one dimension.
The ideal centered norm is \(\lambda<2.401\cdot10^{-16}\).
The finite tape costs at most \(4\cdot2^{-128}\) per step.
The 732 bytes per transition and 109,500,000 initial bytes total
118,494,084 bytes, within the earlier 120 seconds at one decimal
MB/s.

Use the same 75 reserve days, 10,800 setup seconds, slow
\(35.73/26.11\) proof multiplier and .001 seconds per separate
linear operation. After reserving one primary and independent
replay the available time is \(T_1=10704688.7075\ldots\) seconds.
Reserving two primaries and replay gives
\(T_2=3775363.8787\ldots\) seconds. Both clocks include all
screening, .031 seconds per position for the initial pass through
exponent 32 and handling, and .25 seconds per transition. Charge
the transition even on the first segment. Use the same
[stopped bands](prime_norm_window_sampler_laddercost.md#schedule)
and four-bit counters, retaining each position's status.

Finish a segment before trying its first mark. Skip any other
marks in that segment. After a failed proof switch to the
second clock and continue on the next segment if time permits.
Stop on success with replay, two failures, exhaustion, or
insufficient time. Round each segment's accumulated charge up
to an integer second for the clock. Check the time limit before
paying for each operation, preserving the proof and replay reserve.
The analysis may generate the entire path in advance, coupling
to exact marks once by the first-wrap allowance.

## Conditional cost of the prefix through a win

Take independent uniform coefficient vectors initially for this
comparison. A segment has symbol \(E,P,F\) according as it has
no mark, its first mark is prime, or its first mark is composite.
Let \(a\) be the lower probability of \(P\) and \(b\) the upper
probability of \(F\) from the
[ordered outcomes](prime_norm_window_sampler_laddercost.md#ordered-outcomes-in-a-segment).
Write \(p_-,p_+\) for the prime rates, \(\ell,m_+\) for the
final mark rates and \(f=m_+-p_-\). A lower bound for \(F\) is
\[
 b_- = w(\ell-p_+)-\binom w2 m_+ f -w^3 2^{-170}.
\]
This subtracts every earlier mark at a false position. The
replay checks \(a,b_->.0001\) and \(wp_+<2a,\ wf<2b_-\).

At each site let \(C\) be its exact stopped charge for the later
bands and \(c\) the full charge. For a band starting at \(u\)
write \(B_u,B_{u^-}\) for cumulative cost after and before
that band. Let \(U_u\) be the survival upper rate. For \(r=1,2\)
define
\[
 m_r=\sum_u U_u(B_u^r-B_{u^-}^r),\qquad d_r=m_r-\ell c^r .
\]
For \(D=C-c\,1_{\rm mark}\), we have
\(D^r=C^r-c^r1_{\rm mark}\). Thus \(m_r,d_r\) bound the
corresponding moments of \(C,D\), up to additive endpoints.
The upper bounds on mixed products at distinct sites are also
products of these rates with small additive endpoints. In the
[coefficient line argument](prime_norm_window_sampler_thin.md#four-address-probabilities),
freeze the full earlier labels so their nonnegative cost weights
are constant on each new line. Bound the positive increments
using survival upper rates and subtract the full-mark term
using its lower rate. Normalized by \(c^r\), each step uses
positive coefficients summing to one and a subtraction of
at most one. The line endpoint per rate is below \(2^{-180}\).
Up to three sites cost less than \(2^{-176}\) in normalized
units. The replay pads with \(\epsilon=2^{-155}\), including
after division by a symbol probability above .0001.

On \(E\), the later segment cost \(X\) equals \(\sum_i D_i\).
Upper bounds on its conditional first and second moments are
\[
 \mu=\frac{w(d_1+\epsilon c)}{1-w(m_++\epsilon)},\qquad
 V=\frac{wd_2+w(w-1)d_1^2+\epsilon(wc)^2}{1-w(m_++\epsilon)} .
\]
Indeed, bound the nonnegative numerators without the condition
and use a union bound for the denominator.

On \(P\) or \(F\), remove the leading mark's cost \(c\).
For an upper bound on the remaining cost \(X-c\), sum over
possible leading positions, requiring only the requested mark
type at that position. Each term involves at most two further
sites. The rate multipliers after division by the symbol
probability are at most \(wp_+/a\) and \(wf/b_-\).
Consequently both conditional laws admit the common moment bounds
\[
 \mu_* = 2w(m_1+\epsilon c),\quad
 V_* = 2\{wm_2+w(w-1)m_1^2+\epsilon(wc)^2\}.
\]

For any fixed prefix of symbols ending in a winning \(P\) at
segment \(j\), let \(k=1\) or \(2\) be the number of nonempty
segments through that win. Conditional segment costs are
independent. Pad the empty-segment count to \(j\), and upper
bound variance by raw second moments. Put
\[
 r_k(j)=T_k-k(c+\mu_*)-j(.031w+1.25+\mu),\qquad
 g_k(j)=\frac{[r_k(j)]_+^2}
 {[r_k(j)]_+^2+jV+kV_*}.
\]
The .25 seconds and the extra second cover movement and rounding.
Cantelli gives probability at least \(g_k(j)\) of meeting the
relevant clock. For a second win the earlier proof also fits
because \(T_1>T_2\). Neither bound requires the suffix to fit.

## Weighting by arrival rank

The lower award for a symbol sequence is zero on failure and
\(g_k(j)\) on a win. Both schedules decrease with later arrival,
and \(g_1(j)\ge g_2(j)\). Replacing a \(P\) by \(E\), or an
\(E\) by \(F\), can only reduce this award. Independently in each
segment first thin \(P\) to \(a\), then turn enough empty outcomes
into \(F\) to reach \(b\). These replacements compare awards
**after** conditioning away the actual costs. With \(e=1-a-b\)
the independent lower bound is
\[
 \sum_{j=1}^N ae^{j-1}g_1(j)+
 \sum_{j=2}^N (j-1)ab e^{j-2}g_2(j).
\]

Restore the walk on the original timed success event. At any cut
the live state consists of proof rank and integer screening time.
There are at most \(2+\lfloor T_1\rfloor+\lfloor T_2\rfloor
=14480053\) states. Each prefix and suffix probability function
has centered norm at most \(1/2\). Replacing one transition at
a time therefore costs at most
\((N-1)(14480053\lambda/4+4\cdot2^{-128})<.00001068\).
Subtract the full first-wrap debit below \(3.586\cdot10^{-9}\)
and the usual \(.002102+2^{-60}\) once.

## Price and volume

The two credit columns are before movement, wrap and execution
losses. Floors round down. Failure of a floor to clear half only
tests this certificate.

| Exponent | µs per bit | First credit | Second credit | Net floor |
| ---: | ---: | ---: | ---: | ---: |
| 70,000,000 | 800 | .32232374 | .19833906 | .51855012 |
| 70,000,000 | 1,030 | .32230753 | .18033298 | .50052783 |
| 70,000,000 | 1,040 | .32230654 | .17950057 | .49969443 |
| 61,000,000 | 800 | .30667985 | .19727447 | .50184165 |
| 57,300,000 | 250 | .29486310 | .20769056 | .50044098 |

For expected volumes on the ideal exact walk, ignore the deadline
and use the [earlier reach calculation](prime_norm_window_sampler_laddercost.md#results).
For zero-based segment \(j\), reaching it requires either no
earlier nonempty segment or exactly one with leading \(F\).
Thus the reach bound is \(\bar e^j+jb\bar e^{j-1}+j\lambda/2\),
where \(\bar e\) bounds an empty segment. Add \(\lambda/4\)
times each segment's maximum response count or charge to cover
its covariance with the reach indicator.

The 70-million plan at 1,030 µs has ideal expected volume below
8,155,244 positions, 14,134,783 band replies, 2,568,178,696
increments and 2,786,572 seconds of later acquisition. At 61
million and 800 µs the corresponding bounds are 5,914,806
positions, 10,251,617 replies, 1,844,476,871 increments and
1,578,098 seconds. These estimates use the hypothetical linear
price. There is still no measured source at that price.

The [192-bit replay](prime_norm_window_sampler_moretime.py)
checks the rank weights by a six-segment enumeration with 729
words and 2,916 downward symbol changes. Two exploratory sweeps
and the replay used 2.56 low-priority M4 CPU seconds, 2.69 summed
wall seconds and at most 89,915,392 bytes RSS. Inputs were
analytic probabilities and synthetic symbols.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_moretime.py
~~~
