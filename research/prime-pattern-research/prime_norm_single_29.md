# A single signed divisor count in characteristic 29

## Protocol · 2026-12-19

Use the fixed wheel and three independent rows of the
[one-sum protocol](prime_norm_single.md), with the
[22-answer survivor schedule](prime_norm_split.md).
Lower the characteristic to 29. Keep the finite-field
zero test on each **individual** label and aggregate the
resulting bits modulo 29. Test whether the conditional
floor still exceeds .502 after ordered collisions,
survivor overflow, execution and proof-distance charges.

Use 14- and 15-subsets of 29 prime factors. For each
product at most the square root, sieve the residual
against inert primes with a cutoff shrinking with the
log of that product. Bound the extra weight by partial
summation and the unweighted reciprocal sums by 16 bins
in the log of a prime. Count repeated primes separately.
Use \(4L\) as the normalization, then compare the row
scaling and cancellation penalty to the seven-sum replay.
These choices used preliminary numerical estimates.

Check the multiplicative order, exponent chain, first
squarefree collision and the inequality on a small set
of actual split primes. Compare the bin recurrence
to enumerated ordered tuples allowing repetitions, with
a control that removes the final occupied bin. Check
the increasing-weight bound by exact rational endpoint
arithmetic. The [one-sum replay](prime_norm_single.py)
covers the common label and divisor-count checks.
No full population or training.

## Marker and necessary conditions

Keep \(k=166096420,\ X=2^{2k},\ K=2^{k+400},\,
Y=2^{25},\ L=2^{21}\). Every label is a nonsquare,
one modulo three and a unit on the wheel. With
\(\chi=\chi_{-3}\) put
\[
   A(n)=\sum_{d\mid n,\ d^2<n}\chi(d)
       =\frac12\sum_{d\mid n}\chi(d),\qquad
   w(n)=1-(A(n)-1)^{28}\pmod{29}.
\]
Complementary divisors have equal character. This is the
[ordinary positive norm count](prime_norm_ideal_read.md)
before applying the field test. The exponent chain
\(2,3,6,7,14,28\) uses six multiplications. Every nonzero
weight is one. At a prime \(A=1\). At a squarefree
composite the weight vanishes unless all prime factors
are split, meaning one modulo three. With \(r\) such
factors \(A=2^{r-1}\). Two has order 28 modulo 29 since
\(2^{28}=1,\ 2^{14}=-1,\ 2^4=16\) in the field.
Thus a squarefree composite that contributes has at
least 29 distinct split prime factors.

## Sieve a cofactor at a variable cutoff

Assume Dirichlet GRH. For \(25\le a<b\le k\), on the
split primes in \(2^a<p\le2^b\) use
\[
 \sum\frac1p\le \tfrac12\log(b/a)+.0012,\qquad
 \sum\frac{\log_2p}{p}\le (b-a)/2+1.
\]
These are the [weighted endpoint estimates](prime_norm_split_six.md)
for just one class modulo three. In the explicit prime
count use \(.11\sqrt y\log y\) for \(y\ge Y\). The first
error can be replaced by \(10^{-9}\) at \(a\ge200\).
The [replay](prime_norm_single_29.py) checks the constants.

Hold a slope and slot fixed. If \(d\le2^k\) is coprime
to the wheel, the quotients at \(d\mid N_i\) form a
progression with step \(m\) and at most \(K/d+1\)
terms. For an all-split quotient sieve out every inert
prime above \(Y\) through \(2^z\), where
\[
 z=\left\lfloor (k-\log_2 d)/2\right\rfloor+129 .
\]
The [additive sieve and harmonic denominator](prime_norm_split.md)
give an upper count \((K/d+1+2^{2z})/G\). Here the
omitted primes are all wheel primes and split primes
above \(Y\). Consequently
\[
 G\ge\frac{z\log2}{31\exp(.0012+1/Y)\sqrt{z/25}},\qquad
 C=\frac{31\exp(.0012+1/Y)(1+2^{-100})}{5\log2}.
\]
The count divided by \(K\) is at most \(C/(d\sqrt z)\)
since \(2z+\log_2d\le k+258\). Set
\[
   x_d=(\log_2d)/k,\qquad f(x)=(1-kx/(k+256))^{-1/2}.
\]
The bound is then at most
\(C f(x_d)/(d\sqrt{k/2+128})\).

### Charging the shrinking cofactor interval

For \(t\ge1\), write \(M_t=\sum_d1/d\) over squarefree
products of \(t\) split primes exceeding \(Y\), with
product at most \(2^k\). Put \(M_0=1\). The following
inequality controls the weight through the last bin.
\[
                \sum_d f(x_d)/d
                    \le M_t+.69316 M_{t-1}.
\]
Indeed \(g(x)=(f(x)-1)/x\), extended by continuity,
is increasing by convexity and \(g(1)<810\).
Expand \(x_d=\sum_{p\mid d}(\log_2p)/k\) in
\(x_d g(x_d)/d\). At fixed \(v=d/p\) the measure
placing mass \((\log_2p)/(kp)\) at \(x_{vp}\le1\)
has upper tail on \((s,1]\) at most
\((1-s)/2+1/k\), by the second endpoint estimate.
Discarding the restriction \(p\nmid v\) can only
increase this measure. Integrating these tails against
the increments of \(g\), including its initial value,
gives an integral of \(g\) bounded by
\[
  \frac12\int_0^1\frac{(1-x)^{-1/2}-1}{x}\,dx+\frac{810}k
                   =\log2+\frac{810}k<.69316.
\]
Summing \(1/v\) yields the claimed bound.

Group primes by \(j=\lfloor16\log_2p/k\rfloor\) and set
\(b_0=\tfrac12\log(k/400)+.0012\),
\(b_j=\tfrac12\log((j+1)/j)+10^{-9}\) for \(1\le j<16\).
The index sum is below 16 because the product is odd
and cannot equal \(2^k\). Allow all repetitions before
dividing by \(t!\). Thus
\[
 M_t\le \frac1{t!}\sum_{a=0}^{15}[z^a]
                     \left(\sum_{j=0}^{15} b_j z^j\right)^t.
\]
The respective uppers at \(t=13,14,15\) are
49.886873, 26.669813 and 13.275149.

### Expected composite count and final proposal

Take any 29 factors of a squarefree composite mark.
For every partition into 14 and 15, one product is
at most \(2^k\). Distinct partitions supply distinct
products, and every such cofactor is split. Dividing
the summed bounds by the number of required products
gives the expected squarefree debit per \(4L\) slots
\[
 \frac{4LC}{\sqrt{k/2+128}\binom{29}{14}}
     \sum_{t=14}^{15}(M_t+.69316 M_{t-1}) < .009887.
\]
For one squared prime through \(2^{64}\) the residual
must be all split if squarefree and the weight is one.
The same sieve at \(z=80000000\) and the [repeated-prime
tails](prime_norm_single.md) give a further
\[
  4L(2^{-64}+3/(2Y^2)+C/(Y\sqrt{80000000})+2^{-100})
           <.000251.
\]
Use an expectation cap of .0103 per \(4L\). The bounds
are uniform per slot. The actual widths
\(2676000,1338000,1338000\) therefore cost at most
.006571484 in total expected extras.

Every mark, including one with a repeated factor, has
the same unit weight. Apply the [ordered search and
public sieve bound](prime_norm_split.md) at \(h=29\).
In a row of width \(n\), use
\[
 e_n=.0103n/(4L),\quad b_n=e_n(n-1)v/(2L)+2^{-100},\quad
 p_n=nu/L-\binom n2 c/L^2.
\]
Starting with zero, apply
\(s\mapsto p_n+(1-p_n)s-e_ns-(28/27)b_n(1-s)\)
from last row to first. Deduct .000020731 for public
overflow, .002002 for execution and \(2^{-60}\) for
proof distance. This gives **more than .50216019**
with zero prior exclusions. There is no random wheel
sampling cost. The 22 replies, selected-row sieve,
deterministic primary and independent signed replay
use the [fixed-wheel calendar](prime_norm_public_sieve.md)
with the new widths. Acquisition of these interval
sums at the budgeted cost remains open.

The [rational replay](prime_norm_single_29.py) matched
2,800 ordered tuples, 432 in the last bin, and the
existing policy routine after accounting for its
extra sampler allowance. It took .08 M4 CPU seconds,
.09 wall seconds and 30,179,328 bytes peak RSS.

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_single_29.py
~~~


