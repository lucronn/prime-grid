# Skipping synthetic events at one start and the cost of missing evidence

On a synthetic timeline with 523,264 periods and independent random
phases, drawing only the events that could change a 512-position
window took **1.392 ms**. The direct window median was 3.295 ms
and the whole timeline took 12.385 ms. The conditional completion
reproduced every visited count. Drawing an unrelated timeline
changed **7,273 of 10,752** first-band labels across all tests.

The independence used to skip events is a distributional assumption.
The phases of an actual [affine grid](prime_norm_window_sampler_rails.md)
are already determined by its coefficients. The experiment supplies
no method to generate their correct conditional values. Two other
synthetic controls below quantify the sensitivity to losing that
connection and to paying more for the sequential responses.

## One window

Use periods \(d=B,\ldots,2B-1\) with independent uniform phases,
for successive powers \(B=2^{10},2^{11},\ldots\).
Place one pulse per period. Query positions 187391 through 187902
on a timeline of length \(2^{18}\). Retire each slot at its first
occupied band and retain the exact count there. Record a separate
value for surviving every band. The [replay](prime_norm_window_sampler_reveal.py)
approaches the selected start directly, extending the
[shared timeline experiment](prime_norm_window_sampler_foldrank.md)
to first-occupied bands.

For \(a>0\) live slots in a band, each period has at most one live
pulse. Generate proposals by geometric gaps with parameter \(a/B\).
Accept a proposal at period \(d\) with probability \(B/d\), assigning
it uniformly among the \(a\) slots. Keep the whole live set fixed
until the end of that band. Its selected residues each have probability
\(1/d\), independently across periods. A missing event may be completed
by choosing a uniform rank among the other \(d-a\) residues. If the
sorted slot offsets are \(x_j\), starting with \(j=0\), lift rank \(r\)
to \(r+\#\{j:x_j-j\le r\}\) relative to the start.

Each band needs an expected \(a\) proposals and one terminal gap.
Expected survivors are \(a\prod_d(1-1/d)=a(B-1)/(2B-1)<a/2\).
Hence fewer than 1,024 proposals in expectation over any number of
bands. Geometric gaps can skip empty regions here because all the
phases are free to be drawn from the specified independent law.

| Periods at seed zero | Proposals | Accepted | Live slot visits | Final clear | Lazy ms | Direct window ms | Whole timeline ms |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 7,168 | 912 | 615 | 915 | 72 | 1.168 | .092 | 1.922 |
| 64,512 | 1,048 | 703 | 1,037 | 9 | 1.330 | .480 | 4.593 |
| 523,264 | 1,064 | 716 | 1,050 | 1 | 1.392 | 3.295 | 12.385 |

Times are medians over seven seeds per size on one low-priority M4
thread, from initializing the RNG through the last live decision.
They include event generation, all earlier blanks and locating the
first hit. This uses NumPy's floating-point geometric sampler.
The exact probability calculation assumes ideal independent draws.
Repeating the largest timing gave 1.459, 3.527 and 13.494 ms.
The two direct controls shared the same seed and generated all
phases explicitly. A separate untimed validation completed the lazy
draw and built its full timeline. All 41,120 live slot visits in
the two comparisons matched, including 10,356 negative lazy replies.
The lifting and single-phase probabilities passed 11,838 exact cells.
The disagreement count compares the lazy and independently generated
direct draws. It includes final survival as a label.

## How much independent evidence may be replaced?

Consider a separate synthetic law with \(N=12582912\) independent
sites, each having independent pass/fail gates. A site's chance
of passing all gates is \(q=3.3256133015941993\cdot10^{-7}\).
Conditional on this, it wins with probability \(p/q\), with
\(p=1.0723728174224210\cdot10^{-7}\). These are the ideal comparison
rates of the [original two-attempt schedule](prime_norm_window_sampler_meter.md).
Give a pass of probability \(s\) weight \(-\ln s\). Total weight
is \(H=-\ln q\). An observer may reveal gates across sites in any
adaptive order, with total distinct queried weight per site at
most \(H-d\). Independent replacements have zero charge and give
no information on the hidden draws. Grant two proof verdicts.

An upper bound is obtained by revealing survival to weight \(H-d\)
everywhere. For each site take an independent exponential of mean
one. Read fresh gates up to the first failure by comparing this
variable to cumulative weight. Further gates at a failed site
can use fresh independent draws. This simulates the adaptive
record, storing each repeated answer. To see why the deeper
information cannot help here, construct all these replies from
the truncated exponential and the indicator of exceeding the
cap. Given the latter event, the remaining exponential is fresh.
In particular the full win conditional on exceeding the cap
has probability \(p/(qe^d)\), independently across survivors.
Run the observer on the all-failure proof path to obtain its list.
This handles interleaved guesses. There is no need to reveal any
actual proof outcomes during the simulation.

Write \(r=qe^d,\ z=p/r,\ M\sim\mathrm{Bin}(N,r)\). Even with
this extra disclosure, the best two proposals have success
\[
 z\Pr(M=1)+z(2-z)\Pr(M\ge2).
\]
It decreases with omitted weight by simulation of the smaller
disclosure from the larger one. At \(d=0\) the value is .51877756557.
At .05433586 and .05433587 it is .5000000015617 and .4999999980954.
Thus for half odds, omitted weight must be less than **.3643%**
of all weight under the uniform cap. At \(r=.625\) even free
verification gives less than \(3.432\cdot10^{-7}\).
The replay checks 1,296 adaptive paths and 28 binomial calculations
by enumeration. This weight measures loss of log survival probability.
Its relation to cost depends on the producer.

## A deadline ceiling even with interleaved positions

Use another independent-site control calibrated at the upper survival
figures of the [313-band schedule](prime_norm_window_sampler_laddercost.md)
at 70 million. Set \(s_{32}=.62567110988\ldots\), then take each
\(s_v\) from that schedule's upper envelope. These values decrease
strictly to \(q=3.325613191836374\cdot10^{-7}\). Opening a site
costs .031 seconds and returns its first flag at depth 32.
From \(u\) to \(v\) the cost is \(.010+x(v-u)/10^6\) seconds.
A live site passes independently with probability \(s_v/s_u\).
Only a fully clear site may be nominated. Each such mark wins
independently with probability
\(\theta=(1.072372817422421\cdot10^{-7})/q\). Use an unlimited supply
of sites. Allow arbitrary adaptive interleaving and discarding,
keeping the prescribed order of gates for each site.

The two-proof screening budget including openings is
\(T=3775363.87870967\) seconds, using the same reserve, setup,
input, slow T4, linear operation and replay prices and giving
all displacements for free. Allow a free single mark if two
cannot be reached by \(T\). On the all-failure path, two chances
to win require two eligible marks by this deadline. The maximum
success is therefore at most \(\theta+\theta(1-\theta)\Pr(\text{two by }T)\).

For each gate independently prepare an infinite queue of its
Bernoulli replies. Every call at that depth uses the next unused
reply, whichever eligible position is chosen. To get two marks,
at least the index of the second pass is required in the last
queue. At the previous depth, at least that many passes are
then required. Continue backwards to openings. A serial scan
that follows each live site to its first failure or final mark
before opening another site attains all these lower counts at
once. Thus it maximizes the chance of reaching two marks by \(T\).
The replay checked 715 reachable two-mark endpoints over all
4,096 three-queue inputs of length four.

In that serial law write \(c\) for full cost, \(\mu\) for the
mean cost conditional on failing. If \(C\) is the unconditional
cost then
\[
 \mathbb EC=.031+\sum_{u\to v}s_u(.010+x(v-u)/10^6),
 \qquad \mu=\frac{\mathbb EC-qc}{1-q}.
\]
The number of failures before two marks has the negative binomial
law and is independent of the ordered failure costs. Draw an infinite
stream of these costs and let \(M\) be the most fitting in \(T-2c\).
The first overshoot \(M+1\) is a bounded stopping time since each
opening costs .031. For a failed site's cost \(X\), Wald's identity
and Lorden's mean overshoot inequality give
\[
 \mathbb E(M+1)\le (T-2c+\mathbb E X^2/\mu)/\mu=t .
\]
Compute the unconditional second moment by weighting each increment
in squared cumulative cost by the probability of reaching that
gate. Subtract \(qc^2\) and divide by \(1-q\) to obtain \(\mathbb E X^2\).

For a direct proof, let \(S_n\) sum the first \(n\) failure costs,
\(J(b)\) be the first index strictly exceeding budget \(b\),
\(R(b)=S_{J(b)}-b\), and \(r(b)=\mathbb E R(b)\). Restart at
\(S_{J(a)}\) for \(0\le a\le b\). A further independent passage
of length \(b-a\) suffices, so \(\mathbb EJ\) and hence \(r\)
by Wald are subadditive. Integrate over \(a\). The remaining
cost drops linearly between successive sums. Its integral through
\(b\) adds half of every squared cost up to \(J(b)\), less the
final triangle of area \(R(b)^2/2\). Thus
\[
 b r(b)\le2\int_0^b r(a)\,da
 =\mathbb E X^2\,(b+r(b))/\mu-\mathbb E R(b)^2
 \le\mathbb E X^2\,(b+r(b))/\mu-r(b)^2 .
\]
Division by \(b+r(b)\) gives the overshoot bound above.

For \(y=M+1\), the chance that at most \(M\) failures precede
the second mark is \(F(y)=1-(1-q)^y(1+qy)\).
Put \(a=-\ln(1-q)\). This increasing function is convex before
\(2/a-1/q\) and concave afterwards. The replay checks \(t\) is
in the concave part and \(F(t)-tF'(t)>0\). Hence its tangent there
dominates the entire nonnegative axis, by concavity on the right
and the endpoint comparison on the convex piece. This gives
\(\mathbb E F(M+1)\le F(t)\).

| µs per added bit | Full cost in seconds | Mean failed cost | \(F(t)\) | Success upper |
| ---: | ---: | ---: | ---: | ---: |
| 800 | 56,003.1354 | .28163682 | .92976866 | .52559368 |
| 1,172 | 82,043.123496 | .39012398 | .81280276 | .50003908 |
| 1,173 | 82,113.123464 | .39041561 | .81246073 | .49996435 |

At **1,173 µs or more** this control fails even with a free fallback.
Increasing the price only reduces feasibility. A separate decimal
calculation summed the failure masses directly and reproduced the
two threshold values within \(10^{-13}\). This is a ceiling on an
independent model with the stated gate order. Correlation, new
observations, shared work between positions and changed gates require
their own analysis. The price in the arithmetic schedule remains
a target. No synthetic gain enters the discovery ETA.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_reveal.py
~~~
