# Shorter screening schedules and deadlines by proof rank

Keep the [incremental prices](prime_norm_window_sampler_stages.md)
of .01 second per visited stage and \(1/600\) second per added
bit of cutoff exponent. A 48-stage plan through \(2^{72000000}\)
gives a conditional probability floor above .52741 on 260 blocks
of 32,767 positions. Allowing more blocks when fewer primary
proofs are needed raises this floor above .55471. A separate
14-stage plan clears .50158. Every plan assumes a producer meets
the same price slope, even over large jumps. The cost of producing
the screening information remains open.

## Stage spacing

Write \(h_0=20,\ h_1=32\), with \(2^{h_i}\) the stage cutoff.
Charge a visited stage \((h_i-h_{i-1}+6)/600\) seconds per
position. The earlier conditional survival probability bound
uses \(22/h\) over much of this range. Minimize the proxy
\(\sum_i(h_i-h_{i-1}+6)/h_{i-1}\) at fixed length and endpoints.
The stationary equation for a free interior checkpoint is
\[
                h_{i+1}=h_i^2/h_{i-1}-6.
\]
In ratio form the next ratio is the previous one minus \(6/h_i\).
Shoot for the chosen final exponent by bisection on the second
ratio. The [replay](prime_norm_window_sampler_spacing.py) uses
24 decimal places in fixed point, rounding each generated value
down internally and to the nearest integer for actual use.
It validates the endpoints and reprices every interval with the
full survival upper bound, including saturation and the two
changes of slope. Optimality of this proposal is unnecessary.

The 48-stage schedule at final exponent 72,000,000 has the
following prices in seconds, rounded to six decimal places.
Read each pair of columns downward.

| Exponent | Price | Exponent | Price | Exponent | Price |
|---:|---:|---:|---:|---:|---:|
| 32 | 0.030000 | 7901 | 3.385000 | 876403 | 371.993333 |
| 54 | 0.046667 | 10618 | 4.538333 | 1175846 | 499.081667 |
| 85 | 0.061667 | 14263 | 6.085000 | 1577595 | 669.591667 |
| 128 | 0.081667 | 19153 | 8.160000 | 2116603 | 898.356667 |
| 186 | 0.106667 | 25715 | 10.946667 | 2839764 | 1205.278333 |
| 265 | 0.141667 | 34518 | 14.681667 | 3809996 | 1617.063333 |
| 371 | 0.186667 | 46328 | 19.693333 | 5111711 | 2169.535000 |
| 515 | 0.250000 | 62174 | 26.420000 | 6858160 | 2910.758333 |
| 707 | 0.330000 | 83433 | 35.441667 | 9201290 | 3905.226667 |
| 966 | 0.441667 | 111956 | 47.548333 | 12344957 | 5239.455000 |
| 1313 | 0.588333 | 150224 | 63.790000 | 16562667 | 7029.526667 |
| 1778 | 0.785000 | 201566 | 85.580000 | 22221371 | 9431.183333 |
| 2403 | 1.051667 | 270449 | 114.815000 | 29813389 | 12653.373333 |
| 3242 | 1.408333 | 362867 | 154.040000 | 39999243 | 16976.433333 |
| 4367 | 1.885000 | 486859 | 206.663333 | 53665126 | 22776.481667 |
| 5876 | 2.525000 | 653213 | 277.266667 | 72000000 | 30558.133333 |

The upper mean number of visits is 2.947569 per position and
the upper mean price is .682151 seconds per position. A survivor
through all stages costs 120,000.447 seconds. Fewer checkpoints
let more positions reach expensive tests, so the reduction
in stage count cannot be used as a runtime multiplier. In
particular, a full stream of one bit per prime would exceed the
entire year by exponent 73, before the third checkpoint ends.

## Proof-dependent deadlines

Specify a nonincreasing list \(B_1,\ldots,B_d\).
If the next attempt would be the \(r\)-th primary proof, allow
blocks through \(B_r\). On block \(j\), start that block only if
\(j\le B_r\) and enough time remains to allow its eventual proof
and replay. Stop screening when the remaining time reserved for
screening runs out. Each successful path charges exactly the
primary attempts through its first success and one independent
replay. A run ending on failure also respects the calendar by
checking available time before further work. The proof debit
can jump on a failed primary, so enforce the new limit before
starting another block.

Use the [15-bit XOR rule](prime_norm_window_sampler_walk.md).
For the estimate treat every nonempty block as consuming an
attempt and credit only singleton primes. A collision that
returns zero may actually skip a proof. Smaller proof rank
increases both the deadline and the available screening budget.

Use the [same mark bound and prime density](prime_norm_window_sampler_iid.md)
under Dirichlet GRH, and denote the upper nonempty probability
by \(q=wf\) and the lower singleton-prime probability by
\(g=w\rho(1-(w-1)(1+2^{-20})f)\), with \(w=32767\).
On independent blocks the pessimistic law replaces some primes
and empty blocks by failures. Each such change can only lose
wins, because the deadlines descend. The probability of winning
before any price debit is bounded below by
\[
 \sum_{r=1}^{d}\ \sum_{j=r}^{B_r}
 \binom{j-1}{r-1}g(q-g)^{r-1}(1-q)^{j-r}.
\]
Each term specifies the unique winning block and exactly \(r-1\)
earlier marked failures. The preceding deadlines hold automatically.
Transfer this event to the stationary walk by charging
\((B_1-1)d\lambda(q+\lambda\sqrt q)\) once, using the
[transition hybrid](prime_norm_window_sampler_walk.md).
A deterministic deadline kills continuing states independently
of the current input, so the centered-norm proof still holds.
The prior loss \(.002102+2^{-60}\) is also charged once.

## Two cost debits

Write \(T(j,r)\) for the time left for screens after charging
75 reserve days, three setup hours, 120 input seconds, .001 second
for each of \(jw\) slots, .25 second for each of \(j-1\) walk
steps, \(r\) primary proofs and one replay at the
[existing square prices](prime_norm_window_sampler_service.md).
Let \(m,v\) be upper bounds for the mean and second moment of a
single position's fixed stage charges and \(F\) the cost for
a position surviving to the end. Use the
[uniform Cantelli tail](prime_norm_window_sampler_stages.md)
\(C(n,t)\) for \(n\) positions in complete blocks at threshold
\(t\), taking \(C(0,t)=0\) when \(t>0\).

**Prefix debit.** For each distinct horizon \(b\) take the largest
\(r\) with \(B_r=b\). Sum \(C(wb,T(b,r))\) over these horizons.
On the complement of these tails each credited path fits the
time available at its rank, since the earlier stages and attempts
form prefixes with weakly larger budgets.

**Winning-block debit.** For block \(j\), take
\(r_j=\max\{r:B_r\ge j\}\). This is the most expensive proof
rank that could produce a credited win there. Consider each slot
in that block in turn. Grant every prime at the slot the status
of a possible winner, whether or not the other slots let it win.
With \(J=65536\), put
\[
 n=(j-1)w,\quad t=(1-1/J)T(j,r_j)-F,\quad b=t-nm .
\]
All listed schedules have \(b>0\) for every block.

Use the [bucket coupling](prime_norm_window_sampler_service.md)
to make the prefix independent of the last block at cost
\(\lambda\sqrt{(J+1)p}\) per possible winning slot. The factor
\(1-1/J\) above covers the bucket width, and the last block's cost
includes \(F\) at the prime position. Here
\(p=1.073\cdot10^{-7}\) bounds the probability of a prime by the
[progression upper estimate](prime_norm_window_sampler_records.md)
using the tighter wheel lower endpoint .04049846092781.
Conditional on that prime, the cost \(Y\) of other positions in
the block has mean at most \((w-1)m\) by the conditional survival
bound. No joint independence within the winning block is needed.

For a prefix with actual mean \(n\mu\le nm\) and variance bound
\(D\), put \(L=t-n\mu\ge b\). For \(y\ge0\),
\[
 \frac{D}{D+(L-y)_+^2}\le
 \frac{D}{D+L^2}+\frac{y}{L}.
\]
For \(y\ge L\) use the trivial upper bound one, including at
zero variance. Otherwise set \(u=L-y\) and cross multiply. The
required difference is \(D^2+Du^2+L^2u^2-DLu\ge0\).
The result also holds for the zero-length prefix by Markov.
Applying this bound at \(y=Y\), then averaging over \(Y\),
bounds the loss on the independent prefix. The total debit is
\[
 B_1w\lambda\sqrt{(J+1)p}+
 wp\sum_{j=1}^{B_1}\left(C(n,t)+\frac{(w-1)m}{b}\right).
\]
This covers actual calendar overruns on any credited winning
path by a union bound. The analytical coupling and charging
scheme require no knowledge of which positions will be prime.

## Verified prices and failures

The three probability columns include the earlier execution and
walk losses. Each of the last two subtracts its own cost debit
from the first. Values round down to six decimal places.

| Exponent in millions | Stages | Horizons | Before price | Prefix | Winning block |
|---:|---:|---|---:|---:|---:|
| 72 | 48 | 260, 260, 260 | .537965 | .507370 | .527417 |
| 72 | 48 | 418, 369, 238 | .567641 | .537944 | .554718 |
| 72 | 21 | 368, 312, 191 | .534501 | .502121 | .521514 |
| 72 | 14 | 345, 300, 190 | .529766 | .375612 | .501583 |
| 72 | 13 | 334, 286, 180 | .520529 | .359106 | .492078 |
| 56 | 32 | 390, 350, 231 | .529809 | .504545 | .518188 |
| 48 | 32 | 384, 384, 277, 91 | .524812 | .435756 | .502000 |
| 46 | 48 | 395, 395, 295, 107 | .523980 | .436084 | .501305 |
| 45 | 72 | 400, 400, 305, 114 | .523102 | .438270 | .500895 |
| 44 | 192 | 405, 405, 316, 122 | .522319 | .437558 | .500258 |

The 13-stage schedule misses .50 under both bounds. The
44-million schedule reaches .49999083 with the previous loose
\(p=1.086\cdot10^{-7}\). The tighter enclosure is needed for
that row. Reducing the number of checkpoints leaves the high
final cutoff and its acquisition cost as open dependencies.

## Reproduction

The [offline check](prime_norm_window_sampler_spacing.py) verifies
the rank formula against a separate recursion and both moment
bounds against direct exit-mass sums with 180-bit intervals.
Three small deadlines cover 3,159 ordered outcome paths and
1,895 adverse replacements on losing paths. The shifted Cantelli
control checks 4,032 rational triples. Two low-priority M4 runs
including the earlier prime upper estimate used 1.00 CPU second,
1.05 summed wall seconds and 72,384,512 bytes peak RSS.
Seven scalar probes used 3.97 CPU seconds, 4.13 summed wall
seconds and peak RSS 77,545,472 bytes. An exploratory deadline
search initially allowed the final tail to be omitted. The
reported replay charges every possible winning block explicitly.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_spacing.py
~~~
