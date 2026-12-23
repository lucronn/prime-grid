# A weighted projection for the absence of further strikes

## Protocol · December 20, 2026

Extend the [68-bit record bound](prime_norm_window_wheel_earlymask.md)
to all prime strike identities and multiplicities
through at least \(2^{1000}\), including selection
from every intermediate mask. Same long independent
192 and 256 panels, wheel, guard, supply, proof and
verification costs. Give the record and binary prior
proof results for free on the upper bound. Require
an eight-attempt ceiling below .0001 even for an
arbitrary adaptive ranking or cutoff selection based
on that information. Retain the complete observation
scope and numerical losses, and price a literal
pass on both panels separately from the information
bound.

* Freeze the exact nonempty records on their shortest
  sufficient CRT moduli. For \(p>2^{100}\) expose
  only strike flags and debit any higher valuation
  anywhere. For smaller primes cap at seven, using
  \(p^{\min(7,1+\max v_p)}\) when an actual strike
  is present. Check the unconditional and
  unit-anchored laws, including common strikes.
* For the complementary primes test a squared
  projection onto products of centered strike
  indicators of total index weight at most \(Z\),
  with weights \(\log_2 p\). Normalize at the empty
  record. Predict that the relative inflation in
  the ideal law is the reciprocal probability of
  an independent reference strike set fitting that
  weight. The support of a square costs at most
  \(2Z\) more bits. Charge every absolute cross
  term when comparing to the finite CRT box.
* Use a one-sided estimate on reference-typical exact
  records to get total variation for arbitrary events,
  even events targeting atypical observed records.
  Bound typical log costs by a Chernoff calculation
  with increments in \([0,b]\), \(b=\log_2 z\), starting
  with means \(l(b+105)\) and \(l(b+2)\) and a 6.5%
  margin. Test \(b=1000\), then all integers from
  700 to 2,000 for the largest certified bit lengths
  on each panel count, including failed successors.
  Compare to a truncation by number of striking primes
  and a weighted signed expansion before claiming a
  wider input class.
* Enumerate independent nonuniform categorical primes
  with empty and multiple kinds of strike, all frozen
  subsets, all projection thresholds on small sets
  and both exclusive and overlapping pairs. Check
  moments, signs, support, squared inflation, atypical
  events, finite-box domination and the need to price
  both factors. Check omission of the complement
  error with a fabricated law. Use only symbolic
  physical sizes and tiny low-priority M4 calculations,
  no production samples, training, cloud or GPU.

### Stronger test before numerical work

The prime-researcher pointed out two changes. First
freeze only the cylinder through the **observed**
maximum valuation \(e_p\) for that prime. A further
lift, if needed, becomes a failure bit for the
projection, even when several ranks tie at the
maximum. Second, upper bounds on typical atoms do
not control actual atypical mass by themselves.
Bound that mass separately by a positive truncated
exponential expansion stopping when a prefix first
exceeds the frozen weight allowance.

Use a variable cap \(m_p=\lfloor b/\log_2 p\rfloor\)
and debit any \(e_p>m_p\) by the split at \(\sqrt z\).
This keeps every charge \(e_p\log_2 p\le b\) without
a second modulus for low primes. Compare both
\(l(b+105)\) and \(l(b+3)\) as the frozen means,
and \(l(b+2)\) for the projection. Reserve two
million bits beyond the combined CRT support.
For comparison use the signed expansion of the
clipped records, starting at one and stopping
at accumulated log cost, with Chernoff parameter
optimized under the same bounded-increment mean
and reciprocal-prime upper bound. Charge a worst
overshoot. Check the simpler cardinal cutoff with
K chosen for the original exponential remainder.
Require analytical error exponents before using
any physical bound.

## Result

Under the same Dirichlet GRH assumptions, eight adaptive
proof choices based on **all prime strike records through
\(2^{1631}\)** on 256 panels have probability below
**.000070076** of finding a prime. On 192 longer panels
the corresponding cutoff is \(2^{1223}\) and the upper
probability is **.000052546**. At \(2^{1000}\) the bound
on either schedule is .000042965. These bounds also
cover every shallower record set and adaptive choices
between them. They concern the information in a sieve
transcript, including exact multiplicities. They give
the predictor the complete transcript for free.

### The record to compare

Use the [same observation model](prime_norm_window_wheel_earlymask.md).
In each independent panel \(N_i=N(v+iw)\),
\(w=1+2t\), with uniform independent \(v<V=2^{173058884}\)
and \(t<R=2^{173058804}\). The step of the affine map
\(N\) is \(18DP\), supported on the fixed wheel through
\(Y=2^{25}\). For \(p\in(Y,2^b]\) observe the entire
vector of \(p\)-adic valuations at all \(l\) ranks.
The two panel lengths are 43,690 and 32,768.
We compare two laws at a time.

* In the ordinary law compare the actual finite box
  of \(v,t\) to independent uniform local CRT draws
  at each prime.
* In the anchored law fix \(y=v+iw\) at rank \(i\)
  with \(N(y)\) prime. Use the full interval of \(R\)
  slopes. At each prime divide the line by the unit
  \(N(y)\), which preserves every valuation. The
  reference is exactly the local CRT law conditional
  on rank \(i\) surviving. It has independent local
  slopes. The derivative of every other rank with
  respect to \(t\) is a unit modulo \(p\), since
  \(p>l\). In the ordinary law the \(v\) derivative
  is a unit.

The local draws may be taken modulo \(p^{m_p+1}\)
for \(m_p=\lfloor b/\log_2 p\rfloor\). Write
\(w_p=\log_2 p,\ e_p=\max_j v_p(N_j)\).
Charge any \(e_p>m_p\) as overflow. Per panel the
actual probability is at most
\[
 l\left(\sum_{Y<p\le2^b}p^{-m_p-1}+2^b/R\right)
 \le l(3\cdot 2^{-b/2}+2^b/R)<2^{-300}
\]
for \(b\ge700\) on this grid. Split at \(2^{b/2}\).
Below that split each summand is at most \(2^{-b}\),
above it sum \(1/n^2\) by integration. The reference
has the same bound with no endpoint term. One can
extend the local draws to arbitrary powers since
the clipped events already have the required law.

### Freeze through the reported power

For one possible full record without overflow, let
\(C_p\) be the local cylinder that fixes the valuations
truncated at **that record's** \(e_p\). When \(e_p=0\)
it is the full space. Otherwise this costs \(e_pw_p\)
bits of modulus. Every lower coordinate is already
exact, and the remaining requirement \(E_p\) is that
none of the maximal entries lifts one further power.
Conditionally on \(C_p\) each such lift fails the
requirement with probability \(1/p\), by the unit
derivatives above. Thus
\[
  q_p=\Pr_*(E_p\mid C_p),\quad
  s_p=1-q_p\le l/p,\quad F=\sum_p e_pw_p .
\]
This works even when many ranks tie for the maximum
and also when the whole record at \(p\) is empty.
A cylinder of zero reference measure is impossible
in the actual box. Conditional on all cylinders the
remaining reference requirements are independent.

The two mean costs needed below are
\[
 E_*\sum_p \min(e_p,m_p)w_p\le l(b+3),\qquad
 \sum_p s_pw_p\le l(b+2).
\]
Use \(\sum_{p\le 2^b}\log_2 p/p\le b+2\) by
the [factorial bound](prime_norm_window_wheel_buchstab.md).
For the first estimate the higher powers cost at
most \(\sum_{p>Y}w_p/[p(p-1)]<1\) per rank by
integration. Also \(\sum s_p\le4.41l\) from
\(\sum_{Y<p\le2^b}1/p<\log(b/25)+.02\).
The same calculation bounds
\(\sum_p\sum_{1\le j\le m_p} l/p^j\) by \(4.41l\),
including the higher-power tail.

### Actual probability of large frozen weight

Take \(A=\lceil1.065l(b+3)\rceil\) and
\(Z=\lceil1.065l(b+2)\rceil\), using natural
exponentials with \(t=\log(1.065)\).
A reference sum of independent costs in \([0,b]\)
with mean at most \(M\) has exponential moment at
\(t/b\) at most \(\exp((e^t-1)M/b)\), by the chord
bound on the exponential. At threshold \(1.065M\)
the failure probability is at most
\[
 \exp(-(1.065t-.065)M/b)<2^{-96}
\]
for either displayed choice of the upper mean \(M\).
The actual draws need their own proof.

Use the positive expansion
\[
 \prod_p\left(1+\sum_{j=1}^{m_p}
    (e^{tjw_p/b}-e^{t(j-1)w_p/b})[e_p\ge j]\right).
\]
Retain only terms whose total selected weight
\(\sum jw_p\le A+b\). When the capped weight
exceeds \(A\), take the first prefix crossing \(A\)
in any fixed prime order. All nonzero terms of the
expansion on this prefix fit, since its overshoot
is at most \(b\). Consequently the retained sum
is at least \(e^{tA/b}\) on that event. Each term
depends on at most \(A+b\) bits of CRT modulus.
For modulus \(M_0\) the relative finite-box error
per residue is at most \(3M_0/R\), by complete
periods in each coordinate. This bound applies to
all positive sums. Hence the actual large-weight
probability is at most
\((1+3\cdot2^{A+b}/R)2^{-96}\). An upper estimate
for typical records alone would not imply this
tail bound.

### Square a truncated projection

For a fixed typical record with \(F\le A\),
under the conditional reference law put
\[
 d_p=1_{E_p}/q_p-1,\qquad
 K=\sum_{\sum_{p\in S}w_p\le Z}\prod_{p\in S}d_p .
\]
At the requested atom every \(d_p=s_p/q_p\).
The terms are orthogonal, \(Ed_p=0\) and
\(E d_p^2=s_p/q_p\). Thus both the value there
and the conditional second moment are
\[
   K_0=\sum_{\sum_{p\in S}w_p\le Z}
           \prod_{p\in S}s_p/q_p
       =\frac{\beta}{\prod_p q_p},
\]
where \(\beta\) is the probability that independent
Bernoulli variables of means \(s_p\) have total
weight at most \(Z\). By the preceding moment
bound \(1-\beta<2^{-96}\). The nonnegative
function \(1_{\cap C_p}(K/K_0)^2\) majorizes
the exact record indicator. Its reference mean
is the exact atom mass divided by \(\beta\).

On expansion every pair of terms needs the frozen
modulus and at most one further power at each prime
of the union. Total log modulus is at most \(A+2Z\).
Only use schedules with
\(A+2Z\le173058804-2000000\). The relative error
for each signed term has to be charged against
its **absolute** expectation. Since
\(E|d_p|=2s_p\), the sum of these absolute
expectations divided by the reference atom mass,
allowing even all the omitted cross terms, is
bounded by
\[
 \frac{1}{\beta^2}\prod_p q_p(1+4s_p+s_p/q_p)
       =\frac{1}{\beta^2}\prod_p(1+4q_ps_p)
       \le\frac{\exp(4\sum_p s_p)}{\beta^2}.
\]
This amplification costs under 1,200,001 bits.
The relative upper bound for the actual mass of
each typical atom is therefore
\[
          \beta^{-1}+3\cdot2^{-2000000}
              \exp(4\sum_p s_p)/\beta^2
          <1+2^{-95}.
\]
Sum over any selected typical atoms, then add
actual overflow and the large-weight probability.
This gives a one-sided excess below \(2^{-93}\)
on arbitrary events. Applying the same bound to
their complements gives total variation below
\(2^{-93}\) for each panel, including the anchored
version. The argument allows many intervals and
decisions to use the same record.

### Numerical limits and controls

For \(g\) panels, the error in replacing the product
law by its reference is at most \(g2^{-93}\).
In a comparison anchored at one prime rank use the
translated outer rectangle of relative length
\(1+\delta,\ \delta=2lR/V\), and the prior prime
upper bound \(p_+\). With
\[
 \theta_0=\frac{25}{b}\frac{1-1/(2\log^2Y)}
                  {1+1/(2b^2\log^2 2)}
\]
the [all-fail path argument](prime_norm_window_wheel_earlymask.md)
now gives
\[
 \Pr(\text{any prime in eight attempts})
   \le 8p_+(1+\delta)/\theta_0+2^{-75}.
\]
Indeed the total variation contribution to the
weighted union is at most
\(2^{23}p_+(1+\delta)g2^{-93}<2^{-83}\).
The selector sees all rankings and multiplicities,
private independent randomness and binary proof
outcomes. Revealing the input tape itself, arbitrary
nonzero residues or partial proof states would
change the information available.

| Panels | Ranks | Last passing \(b\) | Spare modulus bits | At \(b+1\) | Eight-attempt ceiling |
|---:|---:|---:|---:|---:|---:|
| 192 | 43,690 | 1,223 | 2,015,073 | 1,875,484 | .000052546 |
| 256 | 32,768 | 1,631 | 2,058,994 | 1,954,300 | .000070076 |

These boundaries refer to the two-million-bit
reserve in this certificate. A failed successor
says nothing about the existence of a predictor.
As a check, freezing a full additional power for
struck primes through \(2^{100}\) and clipping
to identities above it gives the earlier mean
allowance \(l(b+105)\), passing only through
1,189 and 1,597. The extra 102 covers
\(\sum_{p\le2^{100}}w_p/p\). Charging any squared
prime above \(2^{100}\) loses less than \(2^{-76}\)
on the entire ordinary draw. A separate calculation
by the prime-researcher agent, with 56 million
bits for each of the three supports, confirmed
the 1,200- and 1,600-bit cases with independent
tail budgets.

For the signed alternative expand each local record
by its changes at successive lifts. A change at \(j\)
has norm at most two and requires \(e_p\ge j\).
Charge \(jw_p\) bits. The sum of the upper probabilities
is at most \(\lambda=l(\log(b/25)+.02)\), and the
weighted sum is at most \(M=l(b+3)\) since the
higher lifts add at most \(\sum_{p>Y}4w_p/p^2<1\)
per rank. Stopping by cardinality at \(6\lambda\)
rounded up, the crude modulus allowance at 1,000
bits exceeds 972 million and 729 million bits for
the two lengths respectively. Instead stop at
weight \(D_0=173058804-2000000-b\), allowing the
final overshoot. The reference absolute tail bound
using the chord at parameter \(s\ge0\) is
\[
   \exp(2\lambda+2M(e^s-1)/b-sD_0/b).
\]
This follows by summing all products of absolute
increment bounds with weight at least \(D_0\).
Even its optimum at \(s=\max(0,\log(D_0/(2M)))\)
has positive log at both endpoints in the table
and at 1,000 bits. The test rules out that particular
error estimate. It is not a lower bound on actual
error or on the required computation.

### Checks, cost and implications

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_wheel_projection.py
~~~

The [replay](prime_norm_window_wheel_projection.py)
checked 88 squared projections, 968 overlapping
products and 384 products exceeding a single
support budget. Of 192 positive-tail cases, 61
needed the overshoot. It checked 39 finite-box
atoms, 14 exact cylinders and two common strikes.
A fabricated distribution shows that bounding
only the typical atom leaves its complement free.
One low-priority M4 run used .17 CPU and .18 wall
seconds, peak RSS 20,103,168 bytes. No GPU, cloud,
training or production draw.

The actual schedules still have over \(2^{173058861}\)
prime lifts per rank under GRH. The [forward price](prime_norm_window_wheel_buchstab.md)
keeps 75 reserve days, 9,400 seconds per panel,
.0010003 seconds per original slot, eight primaries,
one CPU second each and an independent replay of
the successful proof. It leaves 1,155,987.73 or
554,387.73 seconds for the two schedules. The
explicit prime walks exceed \(2^{1212}\) and
\(2^{1620}\) visits respectively even with perfect
sharing. Both information ceilings already grant
all this work for free. A staged search would need
a further source of information or a cheap way to
process the surviving positions. No measured
end-to-end saving follows.

