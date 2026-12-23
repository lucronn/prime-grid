# One shared pair of seeds per comparison round

The [free comparison](adjacent_mirror.md#a-second-sampler-with-no-inverse)
asks which of two square labels has the larger centered root
distance. A single pair of fresh integers supplies the labels for
every active candidate in a round. Pairwise control of the random
draws suffices for both existing schedules.

With **10 seconds provisionally charged per shared square**, the
95% predictor has **0.757174 seconds per candidate comparison** for
all other work. The exact predictor has **1.509290 seconds**. These
are conditional one-year allowances. The available exact construction
uses long modular powers. The analysis assumes a predictor meeting
both its accuracy and timing targets.

| Quantity | Exact | 95% accuracy |
| --- | ---: | ---: |
| Candidate positions | 4,400,000 | 7,450,000 |
| Comparison cap | 17,900,000 | 35,650,000 |
| Rounds per candidate at most | 384 | 1,536 |
| Prime retention lower bound \(r\) | 1 | 0.599999991 |
| Mean comparisons per composite at most | 4.000001 | 4.687484 |
| Composite second moment at most | 28.000001 | 59.812066 |
| Modeled hit before risk deductions | 0.507236632 | 0.501305500 |
| Workload overrun upper bound with 16 prime slots | 0.001426731 | 0.000899931 |
| Modeled success lower bound after deductions | **0.505809902** | **0.500405570** |
| Double-width squares | 768 | 3,072 |
| Shared square allowance in seconds | 7,680 | 30,720 |
| Random bytes, rounding each word up | 63,781,040,640 | 255,124,162,560 |
| Remaining seconds | 27,016,297 | 26,993,257 |

[Code](crt_cost.py) · [Recorded results](crt_cost.json)

## Pairwise distribution

Use the [30-bit sieve survivors](paired_band.md), with
\[
 m=332192808,\quad Q=2^m,\quad b=m+31,\quad
 k_i=2^{30}+1+6i,\quad n_i=k_iQ-1,\quad 0\le i<2^{27}.
\]
Two surviving moduli are coprime. A common prime would divide
\(6|i-j|<2^{30}\), contradicting the sieve cutoff.

In each round generate two independent uniform \(2b+160\)-bit words
\(A,B\), independently of earlier rounds. At position \(i\) take
\[
 c_i=k_i^2 2^{m/2},\qquad
 x_i=c_i A\bmod n_i,\quad y_i=c_i B\bmod n_i .
\]
Here \(c_i\) is a unit and \(c_i^2=k_i^3\bmod n_i\). The two
integer squares \(A^2,B^2\) therefore supply all the square labels.
For example, write \(A^2=Z_0+QZ_1+Q^2Z_2+Q^3 Z_3\), allowing an
unrestricted final limb. Then
\[
 x_i^2\equiv ((k_iZ_0+Z_1)k_i+Z_2)k_i+Z_3\pmod {n_i}.
\]
This uses three multiplications by a 31-bit integer.

Each predictor invocation sees its own modulus and two reduced square
labels only, with fresh independent private randomness if needed.
The scoring routine retains the roots and credits ties. A shared
state disclosing the other inputs or seed to the predictor falls
outside the comparison model.

For \(D=2^{2b+160}\) and \(v=n_i n_j\), each residue modulo \(v\)
occurs either \(\lfloor D/v\rfloor\) or \(\lceil D/v\rceil\)
times. Writing \(a=D\bmod v\), total variation from uniform is
\[
 \frac{a(v-a)}{Dv}<\frac vD<2^{-160}.
\]
The Chinese remainder theorem and the two unit scalings are bijections.
Thus one word supplies two almost independent uniform roots at any
specified two positions. For two words over \(R\) rounds, the pair
of complete candidate tapes has total variation from its ideal
independent counterpart at most
\[
                  \delta=2R\,2^{-160}.
\]
Single tapes satisfy the same bound by projection. Preassign all
rounds in the analysis, including the unused parts after a stop.
Executing one round at a time on the surviving positions realizes
the same decisions and permits discarding both words after each round.

## Walks and marginal bounds

With ideal uniform draws, the [free comparison bound](adjacent_mirror.md#a-second-sampler-with-no-inverse)
gives composite accuracy below \(3/4+2^{-59}\). Use \(q=0.750000001\)
as the upper endpoint. For a prime use 1 or 0.949999999, respectively.
These bounds apply separately to each fixed modulus.

* The exact schedule advances after 384 consecutive passes and
  rejects at the first miss.
* The noisy schedule starts at zero. Add 1 on a pass and subtract 7
  on a miss. Check the barriers after every update, rejecting at
  or below zero and advancing at 420. Reject after 1,536 trials
  if neither barrier has been reached.

Use the [integer probability recurrence](shift_budget.md#finite-walks-with-directed-rounding)
with outward rounding. For composites charge the rejection step or
the full \(R\) at an advance or timeout. Both this charge and the
event of advancement are increasing in the pass indicators. Thus
the ideal composite endpoint bounds the first two raw moments
\(m_1,m_2\) of each charge and the false advance probability \(f\).
On primes the low endpoint bounds retention from below. The
probability of any false advance is at most \(N(f+\delta)<2^{-115}\)
for each list of \(N\) positions.

## Crediting the primes with pairwise information

Fix all prime locations. Among the first \(k\) primes, for
\(1\le k\le16\), let \(Y\) count their advances in the uncensored
tapes. For this lower bound only, independently thin each advancement
by the factor \(r/r_i\), where \(r_i\ge r\) is its own ideal retention.
This gives ideal single and pair probabilities \(r,r^2\), and
each corresponding probability under the shared seeds differs by
at most \(\delta\). The thinning is only a proof device.

For any positive integer \(h\),
\[
 {\bf1}_{Y>0}\ \ge\ \frac{2hY-Y(Y-1)}{h(h+1)} .
\]
At zero both sides vanish. At a positive integer the difference
multiplied by \(h(h+1)\) is \((Y-h)(Y-h-1)\ge0\).
Consequently a lower bound for at least one advance is
\(H_k-2\cdot16^2\delta\), with
\[
 H_0=0,\qquad
 H_k=\max_{1\le h\le k}
        \frac{2hkr-k(k-1)r^2}{h(h+1)} .
\]
The correction covers the errors in both moments. For the noisy walk,
crediting only the first two primes gives a modeled 0.499800400
before risk deductions. For four primes the quadratic with \(h=2\)
raises the conditional credit from about 0.84 to 0.88. The replay
checks monotonicity of all 17 entries for each schedule.

The [campaign model](screen_band.json) assumes independent prime
locations. The heuristic densities \(30e^\gamma/\log_2 n_i\)
lie between \(d=160846852/10^{15}\) and \(d_+=161/10^9\).
For \(X\) the prime count, the modeled hit before deductions
is bounded below by
\[
 \sum_{k=1}^{16}(H_k-H_{k-1})
       \Pr\{\operatorname{Binomial}(N,d)\ge k\}.
\]
This credits \(H_{16}\) for every larger count. Separately subtract
\(\Pr(X>16)\le(Nd_+)^{17}/17!\) by counting subsets of 17 primes.
The noisy bound is below \(62\cdot10^{-15}\). The probabilities
depend on the location model, the assumed predictor and the
available proof and verification time.

## Workload and time

Condition on fixed prime locations with \(X\le16\). Reserve \(16R\)
comparisons for the primes and let \(W\) be the total charged
composite work on the whole list. In the ideal independent model
\(\mathbb E W\le Nm_1\) and \(\operatorname{Var} W\le Nm_2\).
In the shared model
\[
 \mathbb E W\le N(m_1+R\delta),\qquad
 \operatorname{Var}W\le Nm_2+3(NR)^2\delta .
\]
Indeed each individual charge lies in \([0,R]\) and each product
in \([0,R^2]\). Comparing with the ideal moments term by term
bounds the changes in \(\mathbb E W,\mathbb E W^2\) by
\(NR\delta,(NR)^2\delta\). The square of the first moment changes
by at most \(2(NR)^2\delta\).

With cap \(C\), Chebyshev gives the overrun bound
\[
 \frac{Nm_2+3(NR)^2\delta}{[C-16R-N(m_1+R\delta)]^2}.
\]
The margin is positive for both schedules. Subtract this bound, the
prime count tail, the pairwise hit correction and the false advance
bound from the modeled hit. All calculations use unrounded moments.

The [existing time allocation](screen_band.json) leaves 27,023,977
seconds of a 365-day year after sieving, one deterministic proof and
one independent verification. Charge both shared squares in every
round, even in the sparse final rounds. Dividing the remaining time
by \(C\) gives the comparison allowance. It includes generating the
seeds, folding labels and roots, prediction, scoring, memory traffic
and schedule overhead. If a shared square takes \(t\) seconds, replace
the numerator by \(27023977-2Rt\).

## Replay

The small controls enumerate every 15-bit seed at each of six pairs
of coprime moduli, checking unit scaling, both histogram heights and
the exact total variation formula. The walk controls exhaust the
binary outcomes of six short walks and check both directed rounding
bounds. The budget uses rational arithmetic and 192-bit Arb intervals
for the binomial probabilities.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B crt_cost.py
~~~
