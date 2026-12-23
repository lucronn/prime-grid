# A disclosed bank of 1,300,000 linear probes after TF32

On one fresh [300-row cubic grid](prime_norm_window_sampler_cubic.md),
give the selector all [first-strike observations](prime_norm_window_sampler_transcript.md),
then allow **1,300,000 random linear probes** in any adaptive
order. Every probe can return a 64-bit phase word at **every**
one of the 9,830,100 slots. Three choices still have probability
below **.00002486** of including a prime. The upper bound is
unconditional and averages over the grid and the public bank.
It grants free evaluation and proof.

## Inputs and conclusion

Use \(U=2^{219000000}-3\), the hidden uniform intercept
\(a=a_0\), and \(z_{ji}=x_j+i y_j,\ n_{ji}=o+m z_{ji}\).
Reveal the other seven coefficients, every wrap decision,
fixed high and low windows totaling 9,000 bits, every residue
of \(a\) at primes in \((2^{20},2^{25}]\) and the first
strike on each remaining slot through \(2^{32}\), including
survival. Independent training and randomization are allowed.

Set \(Z=64\cdot5190514\). Announce \(F=1300000\) independent
coefficients \(C_j\) uniform modulo \(2^Z\) before using the
bank. Here the probe index \(j\) is separate from a row index.
At each query choose an unused bank index. Obtain the high
64 bits of each residue
\[
                  C_j t_s+B_{js}\pmod{2^Z}.
\]
Here \(s\) runs over slots. Each bank entry uses \(t_s=z_s\)
or \(t_s=n_s\), fixed in advance. Allow the offsets to depend
on every public coefficient, all granted observations and all
previous replies. Fix all offsets for this entry before reading
its response. All slots share one coefficient per entry. Charge
every announced coefficient against \(F\), including unused ones.

The result allows binary proof feedback by following the
all-failure branch. The first true success must be in its list.
The [phase measurements](prime_norm_window_sampler_phase.md)
address evaluation cost. The analysis here concerns the extra
information available for ranking.

## Counting the allowed side records

Freeze the seven coefficients. Within at most \(301\cdot2^{9000}\)
wrap and window cells the labels are affine in \(a\) with a
common slope. Retain the paths satisfying the original
[first-strike cost bound](prime_norm_window_sampler_transcript.md)
\(47776108+C\le203410000\), using its \(C\) and \(M_h\)
for the count of survivors through \(2^h\). The original
exceptions and tape cost are below \(.000002242\) and
\(8.763\cdot10^{-10}\). The proof there bounds the expected
number of selected primes on these paths by
\[
   \frac{3(1+2^{-450})}{(1-.000021)\cdot.02528726\cdot7570000\log 2}.
                                                               \tag{1}
\]
This follows by summing the individual upper squares over the
three selected positions. It applies to any independent
randomization of the first-strike selector.

For the bank comparison truncate the side records further.

* Through \(2^{25}\) the product of primes above \(2^{20}\)
  has fewer than 47,000,000 bits. For each such prime \(p\)
  put \(h=\lceil\log_2p\rceil\). The
  [quotient counts and moments](cf_sieve.py) give
  \(\sum h=47776108\) and average \(p/2^h<3/4\) over
  1,981,664 primes. AM–GM and \(3/4<2^{-2/5}\) suffice.
* Require \(M_{25}\le8100000\). Use the
  [row occupancy bound](prime_norm_window_sampler_occupancy.md)
  of order 3,900 at threshold 27,000. With
  \(u=.03240054817058/.04049846092781+2^{-352}\) using the
  [TF25 wheel estimate](quadratic_line_radius_strip_singular_one_word.md),
  the union bound over 300 rows is below
  \(300\binom{32767}{3900}(u^{3900}+2^{-65536})/
  \binom{27000}{3900}<2^{-78}\). Use the same full-box
  coupling as in (1), charging its loss once.
* In the auxiliary process with independent uniform residues
  at successive primes, let \(w_+\) be the probability of the
  later record after fixing the TF25 residues. Require
  \(-\log_2 w_+\le 6.523\cdot8100000+540000=53376300\).
  The next section bounds the additional probability loss
  by \(2^{-99}\). There are at most \(2^{53376300}\) such
  records for any earlier answer since their probabilities
  sum to at most one.

For each named slot \(t\), append **one** bit of primality
for that slot, used solely for analysis. Replace excluded
records by a single dummy. This gives a variable \(S_t(a)\)
with at most \(2^B\) values, where
\[
 B=47000000+53376300+9000+9+2=100385311.
\]
The selector sees the allowed observations alone. The
single-slot comparisons will be summed over targets.

## Information cost of the later first strikes

In the auxiliary process, suppose \(M\) slots are live just
before prime \(p>2^{25}\). They give \(\nu\le M\) distinct
strike residues. A hit has probability \(\lambda=\nu/p\)
and removes at least one slot. Each distinct hit reply has
probability \(1/p\) since a single struck slot determines
the residue. A miss has probability \(1-\lambda\).

Let \(c=\log_2 e\). Define the future cost per slot backwards
from zero after the last prime by
\[
 d_-=(1-1/p)d_++(\log_2p+c)/p.
\]
The subscripts refer to just before and just after \(p\).
For \(q(v)=\prod_{2^{25}<p\le2^v}(1-1/p)\), summing the
cost of the first hit of one slot gives
\[
 d_{\rm start}=25+c+\int_{25}^{32}q(v)\,dv-(32+c)q(32)<6.523 .
\]
In detail, use the [Euler product bounds](quadratic_line_radius_strip_square_budget.md),
\(l=\log 2,\ \sigma=1/(50l^2)\), and
\(V_-=.03239948080246,\ V_+=.03240054817058\) to write
\[
 q(v)\le\frac1{V_-e^\gamma l(v-\sigma)},\qquad
 q(32)\ge\frac1{V_+e^\gamma l(32+1/(64l^2))}.
\]
Integrate the first bound directly. All future costs are
at most \((32+c)(1-q(32))<8\).

Use the potential equal to the accumulated negative base-two
log probability plus \(M\) times the future cost. Its increment
is at most \(X-M(d_--d_+)\), where \(X=\log_2 p-d_+\) on
a hit and \(X=-\log_2(1-\lambda)\) on a miss. Since
\(-(1-\lambda)\log_2(1-\lambda)\le c\lambda\), the conditional
mean of \(X\) is at most \(M(d_--d_+)\). Also \(0\le X\le32\)
and its conditional variance is at most \(32^2\lambda\).
For \(t>0\), the centered exponential series therefore gives
a conditional moment bound
\(\exp(\lambda(e^{32t}-1-32t))\) for the exponential of
\(t\) times the increment. Use
\(\sum\lambda\le-8100000\log q(32)\) on every path.
At \(t=.00027\) the chance of an increase of 540,000
is below \(2^{-101}\), uniformly over all permitted earlier
answers.

To transfer this last tail to actual paths, use the
[first-strike upper square](prime_norm_window_sampler_transcript.md)
with only its missed-prime factor. The prime-label factor can
be omitted since the event is a property of the record. For
each retained path the endpoint spacing cost only decreases.
In the notation there its upper count is
\[
  \frac{w}{1-\delta}
    \left[J+D\{1+2^{2L}(1+2L\log2)\}\right].
\]
The auxiliary weights \(w\) of expensive paths with the live
cap sum to at most \(2^{-101}\) in each cell. The same summed
endpoint estimate as in (1), with \(\delta<.000021\), gives
actual loss below \(2^{-99}\) on retained paths.

## Exact simulation with variable prefix lengths

Independently add public uniform shifts \(b_j\bmod 2^Z\).
The hidden phase per bank entry is
\[
 Y_j=C_j d_j a+b_j\bmod 2^Z,\qquad d_j\in\{1,m\}.
\]
Subtract \(b_j\) and add the known slot translations when
forming the replies. For \(d_j=m\), the effective coefficient
is uniform on multiples of eight. For \(d_j=1\) it is uniform
over all residues.

For distinct \(a,a'\) the valuation of \(d_j(a-a')\) at two
is at most \(219000002\). The difference of the corresponding
phases is uniform over multiples of this power of two and
independent of the first phase by the uniform shift. Hence
their high \(k\) bits are independent uniform words whenever
\(k+219000002\le Z\). This calculation averages over the
public bank and shifts.

Compare to an ideal experiment where the \(Y_j\) are independent
uniform words independent of the public data and the grid.
For each query start with the leading 89 bits, then request
one further bit at a time until every translated top word
is certain. Keep these internal prefixes private. Pad unused
entries to 89 bits for counting. For an ideal query the
probability of needing at least \(r\ge1\) additional bits
conditional on all prior replies and all public data is at
most \(p_*2^{1-r}\), where \(p_*=9830100\cdot2^{64-89}\).
Indeed at depth \(k\) at most \(2^{64}\) dyadic bins per
slot can straddle a word boundary. The fresh ideal phase is
uniform even for an adaptive choice of the next unused entry.

For \(v=1.015\), the conditional expectation of \(v\) to the
number of extra bits is at most \(1+2p_*(v-1)/(2-v)\)
by the tail sum. The probability of exceeding a total
\(J_*=793000\) extra bits in the ideal experiment is below
\[
          (1+2p_*(v-1)/(2-v))^F v^{-J_*}<2^{-373}.
\]
Each retained prefix length is at most \(89+J_*\), within
the independence range above.

## Comparing a public bank and the ideal experiment

Fix a vector \(\mathbf k\) of retained lengths, put
\(K=\sum k_j\), and write \(R\) for all public seeds and
shifts. For fixed \(R\) let \(P_R(s,h)\) be the true joint
probability of \(S_t=s\) and the concatenated \(K\)-bit
prefix \(h\). The ideal mass is \(Q(s,h)=\Pr(S_t=s)2^{-K}\).
For this fixed vector, expanding the squares gives
\[
 \mathbb E_R\sum_{s,h}(P_R(s,h)-Q(s,h))^2=(1-2^{-K})/U .
\]
Distinct hidden intercepts have zero cross-covariance by
the pair calculation. Equal intercepts give the diagonal.
The public seeds remain available to the selector.

Consider any event of interest restricted to completion
within the bit cap. For each \(\mathbf k,R\), mark the
pairs \((s,h)\) on which the simulation terminates with
exactly that length vector and realizes the event. The
prefixes determine this test by replay, including adaptive
index order. For fixed \(R,s\), each marked pair occupies
mass \(2^{-K}\) in the ideal phase space. Across all vectors
these cylinders are disjoint. Thus the sum over vectors
of the expected marked counts divided by \(2^K\) is at
most \(2^B\). Cauchy–Schwarz over marked pairs, public
seeds and vectors bounds the event discrepancy by
\[
 \sqrt{\frac{2^B}{U}\sum_{\mathbf k}2^K}
 \le\sqrt{\frac{2^{B+89F+J_*}}U\binom{F+J_*}{J_*}}.
\]
The binomial coefficient counts all weak compositions of
up to \(J_*\) extra bits among \(F\) entries. Its base-two
logarithm is below 2,003,522 by the binomial entropy bound.
The exponent slack inside the square root exceeds 118,166.

Apply the completed-event estimate also to the complement
to upper-bound a true event by its ideal probability plus
the ideal overflow and this discrepancy. The total error
per target is below \(2^{-369}\). Take the event that the
record is retained and \(t\) is selected and prime. Sum
over the 9,830,100 targets. In the ideal experiment the bank
provides independent randomization usable by a selector in
(1). Adding all exceptions gives **.000024853226** as an
upper bound for three choices.

## Checks

The [replay](prime_norm_window_sampler_prefixbank.py) uses
192-bit interval arithmetic. It checked 7,293 direct residue
cases against 175 first-strike paths including 42 simultaneous
groups. All 50 valid pair checks passed. All eight deliberately
overlong cases failed independence. A two-entry bank with
adaptive order and offsets matched direct replies on 16,384
actual cases and all three squared discrepancy identities.
The miniature cap admitted 31,744 ideal cases and rejected
492,544, exercising both outcomes and checking the exact
size of every admitted prefix cylinder.

Two low-priority offline M4 runs used 1.26 CPU seconds,
1.31 summed wall seconds and 75,481,088 bytes peak RSS.
No target labels, predictive holdouts, GPU or Colab.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_prefixbank.py
~~~
