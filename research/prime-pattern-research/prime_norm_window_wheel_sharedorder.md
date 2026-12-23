# A common test exponent with fresh starting values

## Protocol · December 20, 2026

Test whether lowering the [sufficient two-power order](prime_norm_window_wheel_vieta.md)
can be combined with one short odd exponent across the
[direct reciprocal panel](prime_norm_window_queueprice.md).
A universal full-group LCM was previously expensive on
[a different panel](quadratic_line_share.md). Permit missed
primes, arbitrary subsets, nonuniform group sizes and fresh
randomly chosen bases. Bound the chance of **any** pass on
a prime from low-coverage choices. This is a power-chain
question. Such a bound needs its sampling law stated.

1. On each visit use the endpoint \(b^E=-1\bmod N_i\)
   and \(b=c x^t\), \(c\) a unit, \(t\ge1\), with
   \(E,c,t\) fixed before the fresh draw. Allow different
   \(c\) at different slots and reuse the same draw on
   one panel. Work with \(D=Et\), including the work to
   form the base. Include the special case \(t=2,c=3\)
   and a negative control at a fixed base. Count
   \(2^{22}\) panel visits of up to \(2^{27}\) slots,
   allowing adaptation to earlier visits. Require a union
   loss below .00001.
2. For \(x\) uniform on \([1,L]\), use the multiplicative
   energy of this interval to test a 320-bit deficit in
   \(\log_2\gcd(D,N_i-1)\) below \(2r\). Check the
   prime-researcher agent's alternative with \(x\) uniform
   among primes below \(2^{2048}\), allowing a deficit
   \(96\lfloor(2r-1)/2048\rfloor\). Charge selection
   at least at a zero-cost floor and give explicit draw
   sizes. Test whether a deterministic exceptional choice
   can pass outside the typical coverage condition.
3. Bound how many indices one \(D<2^{2r+2100}\) can
   cover. For arbitrary-length common exponents, account
   for overlap by prime-power valuations in the odd
   cofactors. Price an ideal chain over 1,926,362
   distinct indices, then the same total split into
   independently paid groups. Compare to the full direct
   proof and independent replay. Do not apply a sum of
   chain costs to a circuit sharing intermediate powers
   across different exponents.
4. Test by exhaustive small direct trials at \(4\le r\le10\),
   \(u=3,9,\ldots,\min(45,L-1)\), odd parts
   \(1,3,5,7,L+u\), all lower two-adic levels and
   \(c=1,3,\ t=1,2\). Require agreement with independently
   counted full-group solutions on the smallest cases,
   the interval and prime-product inequalities, and the
   exact multiplicative energy by pair enumeration.
   Test anonymous and nonconsecutive groupings on short
   transposed progressions, including a bad-stride
   control. Keep all production labels and the ranking
   confirmation partition untouched. Aim below two
   CPU seconds for a low-priority local numerical pass.

## Result

Under either draw law, an ordinary-length common exponent
can cover at most one prime slot with appreciable probability.
The bound counts exceptions over the whole specified search.
There are genuine fixed-base exceptions to the intuition that
a full odd cofactor is always needed. The calculation leaves
deterministically constructed starting values open.

### One visit to a prime slot

Write \(L=2^r,\ r=166096404,\ M_i=L+u_i,\ N_i=1+LM_i\)
on the positive transposed line. At a prime, successful
draws solve \(x^D=-c^{-E}\) in its multiplicative group.
If nonempty this is one coset of a subgroup of size
\(H_i=\gcd(D,LM_i)\). Products of any fixed number of these
solutions lie in one coset of the same size. There is no
assumption that the solutions are uniformly spread across
a short input range.

For the first law let \(S\subseteq[1,L]\) be all successful
draws. Their twofold products are at most \(L^2<N_i\), so
at most \(H_i\) distinct **integer** products occur.
Cauchy–Schwarz gives
\[
 |S|^4\le H_i\,\mathcal E([1,L]),\qquad
 \mathcal E([1,L])=L^2+2\sum_{j=2}^L\varphi(j)
       \lfloor L/j\rfloor^2 \le 2L^2(1+\ln L).
\]
Indeed equal products correspond to equal ratios. A reduced
positive ratio of largest coordinate \(j\ge2\) has
\(\lfloor L/j\rfloor\) representations. There are
\(2\varphi(j)\) such ratios. Thus if
\(H_i\le 2^{2r-320}\), the per-incidence success probability
is below \(2^{-73}\), using \(2(1+r\ln2)<2^{28}\).

For the second law use the prime-researcher agent's distinct
product argument. Put \(X=2^{2048}\), \(k=\lfloor
(2r-1)/2048\rfloor=162203\). If \(s\) prime choices work,
all \(k\)-fold unordered products with repetition are distinct
by unique factorization and are below \(L^2\). Consequently
\[
  (s/k)^k\le \binom{s+k-1}{k}\le H_i .
\]
Using the classical Rosser–Schoenfeld inequality
\(\pi(X)>X/\ln X\) for \(X\ge17\), at
\(H_i\le 2^{2r-96k}\) the probability is at most
\(k\ln X\cdot2^{2r/k-96-2048}<2^{-68}\).
For a direct numerical bound,
\(k\ln X<(7/8)2^{28}\) and
\(2r/k-2048<1/8,\ 2^{1/8}<8/7\).

Call a slot covered if \(H_i>2^{2r-\delta}\) with the
corresponding deficit \(\delta\). The chance of even one
prime passing in an uncovered visit among \(2^{49}\)
incidences is below \(2^{-24}\) or \(2^{-19}\) respectively.
This union bound holds conditionally on any preceding history
for a fresh visit. Within a visit the same multiplier may be
used on every slot. Choosing the exponents or coefficients
after seeing the fresh draw would require a new argument.

### Distinct indices

Every \(M_i\) is coprime to six. Its difference from \(M_j\)
is \(6\cdot2^{2048}(i-j)\), so
\(\gcd(M_i,M_j)\mid i-j\). For two covered indices at one
\(D\), the lcm of the two \(H_i\)'s divides \(D\), and
their gcd is below \(L2^{27}\). Therefore
\[
    \log_2 D > 3r-2\delta-27 .
\]
This lower bound is 498,288,545 and 467,146,209 bits
respectively, both above \(2r+2100\).

Assign \(B\) distinct covered indices among \(J\) nonempty
groups, each with its own common \(D_j\). Write
\(H_i=2^{v_i}g_i\) with \(g_i\) odd. Within each group
the repeated two-parts cost at most \(r\) bits per member
after the first. For every odd prime power \(q\), if some
\(g_i\)'s are divisible by \(q\), their indices agree
modulo \(q\). The total number of repeated occurrences
within groups after the first in each is at most
\(\lfloor(2^{27}-1)/q\rfloor\). Summing these valuations
shows that the product of the repeated odd factors divides
\((2^{27}-1)!\). This proof applies to arbitrary noncontiguous
indices and assignments. Hence
\[
 \sum_j\log_2 D_j >
 B(2r-\delta)-(B-J)r-\log_2((2^{27}-1)!).
\]
The factorial term is zero for singleton groups if we
count their actual overlap. Otherwise charge the looser
upper bound \(27(2^{27}-1)\).

### Costs and scope

An ordinary multiplication chain starting with \(x\) and
constants independent of \(x\) can at most double the
largest formal exponent of \(x\) per product. Pricing
the formal power \(x^D\) thus charges construction of
\(x^t\) even if it is moved ahead of the test. This is
a count for ordinary powering. It does not constrain
algorithms evaluating an equivalent function by some other
arithmetic representation, or a preselected exceptional
fixed base. The one-group comparison generously prices a
step shared across a whole panel like one scalar step. The
many-group figures charge the groups independently.

Use \(B=1,926,362\) distinct indices, the ideal final-list
workload from the [order study](prime_norm_window_wheel_vieta.md).
Even crediting the entire exceptional probability to discovery
changes this supply target by zero or eleven positions at
the same .002002 loss and independent rate. The next table
holds \(B\) fixed. Charge .0066899224 s per formal operation,
one complete old base-six replay with 2,078 corrections at
.003 s, a handoff second and 75 reserve days. Set all other
generation, prime selection, queue, transfer, discarded draw,
full-width batch and extraction prices to zero for these
optimistic conditional floors.

| Draw | Groups | Minimum charged products | Fraction of old primary squares | Years |
|---|---:|---:|---:|---:|
| Interval | 1,926,362 | 639,922,985,568,656 | .99999904 | 135,658 |
| Small primes | 1,926,362 | 609,927,279,237,840 | .95312515 | 129,299 |
| Interval | 1 | 319,957,726,784,183 | .49999363 | 67,828 |
| Small primes | 1 | 289,962,020,453,367 | .45311975 | 61,470 |

At ordinary sizes this limits possible operation savings
to .000097% and 4.688% under the two laws. The one-group
numbers are lower bounds on cost, with no demonstrated
algorithm at those prices. A raw interval draw occupies
20,762,051 bytes and a prime value at most 256 bytes.
At one stored fixed-width value per visit the specified
cap represents 87,082,353,557,504 or 1,073,741,824 bytes
of input before sampling retries. Generating and proving
uniform auxiliary primes would add cost. The earlier
[full direct projection](prime_norm_window_queueprice.md)
retains the actual overlapping release model, at least
4,828,308 expected final survivors and about 138,000
years at .50 on one M4 thread plus one T4. No rate
or hardware advantage has been measured.

### Controls

The [integer replay](prime_norm_window_wheel_sharedorder.py)
found 17 small prime labels and checked 2,480 endpoint
choices with 1,085,440 interval draws, 16,520 prime draws
and 414 prime-draw hits. On the smallest cases direct
enumeration of 2,955,520 full-group draws matched 760
coset predictions. There were 303 nonempty product-set
checks, seven exact energy counts, 20,808 index pairs,
1,152 grouped schedule checks and four deliberately
invalid strides. Putting five into a stride with an
appropriate origin lets adjacent odd cofactors share five.

Five fixed-base exceptions occurred. In particular,
\(N=75521,\ r=8,\ u=39,\ M=295\) is prime by trial
division and \(6^{640}=-1\bmod N\) with odd seed 5.
This passes even though the odd cofactor is 59 times
the gcd. A claim requiring the full odd exponent from
every successful fixed base would be false.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -u prime_norm_window_wheel_sharedorder.py
~~~

Two runs used 1.48 CPU and 1.53 wall seconds on one
low-priority M4 thread, peak 23,822,336 bytes. No GPU,
cloud, training or production labels.
