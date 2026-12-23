# Could a rough regulator estimate identify primes?

## Protocol · 2026-12-16

Use \(N=2^m k+1\) with odd \(m\)-bit multipliers and
\(m=166096404\). Use the same trial sieve through \(2^{26}\)
for every target method. Put \(h^+\) equal to the narrow class
number of the order of discriminant \(N\), \(R^+\) equal to
the log of its least totally positive unit above one, and
\(\chi_N(n)=(N/n)\) in Kronecker notation.

* Check whether \(h^+\) is odd precisely for primes, including
  orders of nontrivial conductor. Use the analytic product
  \(h^+R^+=\sqrt N L(1,\chi_N)\). Test a prediction that
  \(P_z=\prod_{p\le z}(1-\chi_N(p)/p)^{-1}\), for \(z=4096\),
  satisfies \(|L/P_z-1|<0.15\) on all survivors of a uniformly
  translated block of 150 million raw inputs with risk below
  \(10^{-4}\). Aim for an unconditional bound via a short
  character sum estimate, splitting off smooth terms and
  bounding moments over the whole progression. Also compute
  attainable errors at smaller prime cutoffs.
* Given a 15% relative estimate \(\widehat R^+\) of \(R^+\),
  select \(\sqrt N P_z/\widehat R^+<\sqrt2\). Check separation
  of \(h^+=1\) from all larger values. Count any false selection
  as a failed run. Price the estimator, sieve, proof, independent
  replay, interruptions and all rejected inputs together. Use
  the [TF26 scenario](overlap.md) with a separate sensitivity
  parameter for the fraction of prime inputs with \(h^+=1\).
  Treat the selection as heuristic and require a Proth proof.
* Test whether computing or compressing the continued fraction
  of \(\sqrt N\) can supply this estimate. Bound period length
  from below when the method succeeds. Try to prove that cyclic
  words of length \(4m+10\) in a minimal period are distinct,
  then charge the size of any construction by concatenations
  and repetitions. Seek a way to infer the circumference
  without building this word.
* Exhaust all plus inputs for \(m=5,6,7,8\). Label by trial
  division. Check the regulator and sign via continued fractions,
  independently count cycles of reduced primitive forms and
  compare with the log-sine formula for the primitive character
  times the missing Euler factors. Include nonmaximal orders.
  Check the sign of each local Euler factor from the strike
  offset, the period separation and any ambiguous classification.
  Treat every identity mismatch as a failure.
* On these small inputs compare the score with exact regulator
  against uniform selection from survivors through 17 and
  trial division extended through 97. Count all selected
  primes, missed primes and false selections. Include generation,
  sieve, prediction, testing, proof and replay. These are
  arithmetic controls with no fitted parameters or inference
  about the target prime rate. Keep earlier confirmation sets
  reserved. Additional checks should exercise the moment and
  shift bounds with exact small sums.

### Factor information control

The first 120 discriminants are all below \(4096^2\). Reading
the zero Euler factors' character values up to 4096 would
already expose a factor of every composite. As a separate
control restrict the Euler product on the same TF17 pool
to \(z=17\), with the same score threshold. Count misses,
false selections, cost, and identity errors separately. Check
the full \(z=4096\) score again on a disjoint pool at
\(m=15\), after giving the uniform and extended trial
controls every strike through 4096. Use 512 raw positions
drawn without replacement by Python's `Random(20261216)`,
extend trial division through 8192, and verify all labels
by trial division and separate Proth tests. For this control
use the sum of log complete quotients to avoid storing Pell
solutions. Check its agreement on the first 120 periods.
The two controls test the effect of known factors at small
sizes. No threshold is fitted on either.

## Which class numbers separate the inputs?

The [power argument](quadratic.md) excludes perfect powers in this
interval. In particular \(N=f^2d\) with \(d>1\) squarefree,
\(d\equiv1\bmod8\), and every composite has at least two distinct
prime factors. The real quadratic order \(\mathcal O_N\) has
discriminant \(N\) and conductor \(f\) in the field of discriminant
\(d\). The analytic class-number formula in these conventions is

\[
 h^+(N)R^+(N)=2h(N)R(N)=\sqrt N\,L(1,\chi_N).
\]

Here \(R\) is the log of the least unit above one. If its norm is
negative, \(R^+=2R\) and \(h^+=h\). Otherwise \(R^+=R\) and
\(h^+=2h\). The order class-number formula multiplies the maximal
order's \(h\) by
\(f\prod_{p\mid f}(1-\chi_d(p)/p)\) divided by the unit index.
The regulator multiplies by that index. These factors give precisely
the imprimitive Euler factors on the right.

**Composite case.** On the subgroup of narrow classes represented
by invertible ideals prime to \(N\), take the vector of Legendre
symbols of the ideal norm at the distinct \(p\mid N\). This is
well-defined. A totally positive multiplier between two such ideals
is a local unit at each \(p\). Its norm is positive and a square
modulo \(p\), since the two conjugates coincide after setting
\(\sqrt N=0\bmod p\) in the norm calculation. For any desired
signs \(\eta_p\) satisfying
\(\prod_{p\mid N}\eta_p^{v_p(N)}=1\), CRT and Dirichlet's theorem
give a prime \(\ell\equiv1\bmod4\) with \((\ell/p)=\eta_p\).
Then \((N/\ell)=1\), so an invertible ideal of norm \(\ell\)
realizes that vector. Thus \(2^{\omega(N)-1}\mid h^+\), even
when some primes divide the conductor.

**Prime case.** For \(N=p\) take the least positive Pell solution
\(a^2-pb^2=1\) with \(b>0\). Modulo four, \(b\) is even. The
coprime integers \((a\pm1)/2\) have product \(p(b/2)^2\).
If the larger is a square, the smaller is \(p\) times a square,
giving a smaller positive Pell solution. The other allocation
gives a unit of norm \(-1\). If a narrow ideal class has order
dividing two, conjugation preserves it. Write
\(\bar I=\alpha I\) with \(\alpha\) totally positive of norm one.
Then \((1+\alpha)I\) is conjugation-invariant. Up to a positive
rational factor, prime ideal factorization leaves only a power
of the single ramified ideal \((\sqrt p)\). Multiplying its
generator by a suitable unit of norm \(-1\) makes it totally
positive. This leaves no nonidentity class of order two, so
\(h^+\) is odd.

Consequently \(h^+=1\) suffices for primality. With
\(|L/P_z-1|\le0.15\) and \(|\widehat R^+/R^+-1|\le0.15\),
the score divided by \(h^+\) lies in
\([1/1.15^2,1/0.85^2]\). Even allowing 1% additional relative
rounding error, the \(h^+=1\) scores are below \(\sqrt2\) and
the \(h^+\ge2\) scores above it. A candidate selected from
estimates still requires the full deterministic test.

## Estimating the analytic product

Write \(K=2^{m-2}\), \(N_j=2^{2m-1}+2^m+1+2^{m+1}j\),
\(0\le j<K\). Each odd trial prime already has a strike offset
\(u_p\) with \(p\mid N_{u_p}\). Then

\[
 \chi_{N_j}(p)=(2/p)^{m+1}((j-u_p)/p),\qquad \chi_{N_j}(2)=1 .
\]

Here the parentheses denote Legendre symbols. The orientation for
even \(m\) is \((2/p)\). Tables of the signs of \(j-u_p\) are
sufficient, or one can evaluate the symbols individually. The
following bounds hold for **every TF26 survivor in a uniformly
translated block of 150 million inputs**, except for the indicated
probability over the start. Wrap the indices modulo \(K\).
Each row is a separate bound. The same primes occur in the
screening information and the products.

| \(z\) | Bound on \(\lvert L/P_z-1\rvert\) | Block failure below | \(t\) | \(h\) | Upper bound on \(10^6\sum_{p>z}p^{-2}\) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 448 | 15% | \(2^{-15}\) | 0.138 | 30 | 315 |
| 512 | 15% | \(2^{-23}\) | 0.138 | 36 | 266 |
| 4,096 | 15% | \(2^{-481}\) | 0.138 | 353 | 27 |
| 4,096 | 5% | \(2^{-35}\) | 0.0485 | 44 | 27 |
| 4,096 | 4% | \(10^{-4}\) | 0.03908 | 29 | 26.77 |
| \(2^{26}\) | 0.04% | \(2^{-22}\) | 0.000398 | 34 | 0.00230 |

The estimates use no assumption about zeros of L-functions or
the distribution of primes in the candidate progression.

### Uniform truncation on sieved inputs

Take \(X=2^{\lfloor15m/16\rfloor}\). For each survivor,
\(S(H)=\sum_{n\le H}\chi_N(n)\) satisfies
\(\lvert S(H)\rvert/H<2^{-m/20}\) for \(H\ge X\).
Here is a Burgess shift argument with explicit slack.

First remove the primes of \(f\) missing from the primitive
character by inclusion and exclusion. The [elementary
Pólya–Vinogradov bound](overlap.md) gives

\[
 |S(H)|\le 2^{\omega(f)}\sqrt d(1+\log d)
 \le 2^m f^{-25/26}(1+2m\log2).
\]

This suffices if \(H>2^{5m/4}\) or \(f>2^{m/8}\).
For the rest let \(A=2^{\lfloor15m/32\rfloor}\),
\(B=2^{\lfloor13m/32\rfloor}\), let \(a\le A\) run over
positive units modulo \(N\), and \(1\le b\le B\). There
are \(C>4A/5\) choices of \(a\) by the union bound
\(\omega(N)/2^{26}<1/5\). Shift \(n\) by \(ab\).
Let \(\nu(r)\) count the pairs \(n,a\) with \(1\le n\le H\)
and \(n/a=r\bmod N\). Two such fractions must be equal as
rationals since \(AH<N\). In the equation
\(n_1/n_2=a_1/a_2\) group the reduced ratio by the larger
entry \(v\le A\). There are at most \(2v\) ratios and at
most \((H/v)(A/v)\) lifts per ratio. Hence
\(\sum\nu^2\le2AH(1+\log A)\).

Set \(M_4=\sum_{r\bmod N}(\sum_{b\le B}\chi_N(r+b))^4\).
The endpoint loss is at most \(2AB\). Multiplicativity,
the triangle inequality and Hölder with exponents \(2,4,4\)
give

\[
 \frac{|S(H)|}H\le\frac{2AB}H+
 \left(\frac{4(1+\log A)}{AH}\frac{M_4}{B^4}\right)^{1/4}.
\]

Indeed the shifted numerator is bounded by
\((CH)^{1/2}(\sum\nu^2)^{1/4}M_4^{1/4}\) before division
by \(CBH\).

At most \(3B^2\) ordered quadruples have all multiplicities
even. On any other quadruple choose a singleton \(b_i\).
For \(p^e\parallel N\) with \(e\) odd and
\(p\nmid\prod_{j\ne i}(b_i-b_j)\), the complete local sum
has magnitude at most \(p^{e-1}(2\sqrt p+1)\). Four distinct
roots give a smooth genus-one double cover with two rational
points at infinity, so this follows from Hasse's theorem.
With repeated roots, removing a square factor leaves the
quadratic sum \(-1\) with at most one missing term. For
all other local factors use \(p^e\).

By CRT the unpaired bound has a factor \(\sqrt N f\), at
most \(2+2^{-13}\) per prime and the extra factor
\(\prod_{j\ne i}\sqrt{\gcd(\operatorname{rad}N,b_i-b_j)}\).
For a fixed \(b_i\), expand each square root using
\(\sqrt g\le\sum_{a\mid g}\sqrt a\). At most
\((B-1)/a\) of the other choices have nonzero difference
divisible by \(a\). Summing over all four possible singleton
positions gives

\[
 \frac{M_4}{B^4}
 \le \frac{3N}{B^2}
   +4\sqrt N f\left[(2+2^{-13})(1+2^{-13})^3\right]^{\omega(N)}
 <16\cdot2^{1.198m}.
\]

For the last inequality use
\(\operatorname{rad}N\le df=N/f\),
\(\omega(N)\le(2m-\log_2 f)/26\) and bound the bracket by
\(2^{1.001}\). Since \(AH\ge2^{45m/32-2}\), the two terms
in the shifted bound are each below \(2^{-m/20-1}\).
Partial summation to \(N\), then the primitive bound above
for the remaining integral, show that
\[
 \left|L(1,\chi_N)-\sum_{n\le X}\frac{\chi_N(n)}n\right|
 <2^{-8300000}.
\]
In detail, the endpoint at \(X\) and the integral to \(N\)
cost at most \((1+\log N)2^{-m/20}\), and the remaining
integral costs at most \(2^m(1+2m\log2)/N<2^{-m/20}\).

### Smooth completion and the first random error

Let \(W=2^{1024}\). This is a proof parameter. The calculation
never sieves that far. Complete the \(W\)-smooth part of the
truncated sum to \(P_W\). The absolute error is at most
\[
 X^{-\alpha}\prod_{p\le W}(1-p^{\alpha-1})^{-1},\qquad
 \alpha=1/1024 .
\]
The log of each factor is below \(5/p\), and
\(\sum_{p\le W}1/p\le e\log\zeta(1+1/\log W)
\le e\log(1+\log W)<21\). The error is below \(2^{-151900}\).

The other part is a sum over \(n\le X\) having some prime
factor \(>W\). Average its square over **all** \(K\) indices.
If the odd part of a product \(P\) of two arguments is
nonsquare, the sum of \(\chi_{N_j}(P)\) has absolute value
at most \(\sqrt P(1+\log P)\) by [reciprocity and the
imprimitive progression bound](overlap.md). The power of two
contributes one. Thus off-diagonal terms cost at most
\(X(1+2\log X)(1+\log X)^2/K<2^{-10000}\).

For the other terms write \(n=2^\epsilon u v^2\) uniquely
with \(u\) odd squarefree and \(\epsilon=0,1\). The two
arguments have the same \(u\). Bound the mass of all \(n>W\)
for a given \(u\le W\) by \((2+\sqrt2)/\sqrt{uW}\), using
\(\sum_{v>y}1/v^2\le2/y\). For \(u>W\) the bound \(3/u\)
suffices. The sum of these squared masses is at most
\([12(1+\log W)+9]/W\). By the second moment and the union
bound, the chance of any absolute error over \(2^{-40}\)
in the block is below \(2^{-900}\). The random positions
need only uniform marginals. Combining the bounds gives
\(|L-P_W|<2^{-39}\) on all covered TF26 survivors.

### A shorter product

Write \(T=\sum_{z<p\le W}\chi_N(p)/p\). The terms of degree
at least two in \(\log(P_W/P_z)\) have absolute sum at most
\(\sum_{j>z}1/(2j(j-1))=1/(2z)\).
For the \(2h\)-th moment of \(T\), pair positions carrying
the same prime when the product is square. The remaining
terms obey the same progression bound, giving
\[
 \mathbb E T^{2h}\le
 (2h-1)!!\left(\sum_{p>z}p^{-2}\right)^h+
 \frac{W^h(1+2h\log W)\,21^{2h}}K .
\]
For the table's \(h\le400\) and \(t>2^{-12}\), the second
term even after multiplying by \(150000000/t^{2h}\) is
below \(2^{-10000}\). On \(|T|\le t\),
\[
 |L/P_z-1|<\exp(t+1/(2z))-1+2^{-35}
\]
since \(P_z\ge2\prod_{3\le p\le2^{26}}(1-1/p)>0.114\),
with products over primes. This proves the table by Markov's
inequality and a union bound. Use the exact \(2h\)-th power
of the threshold in each row.

The [calculator](regulator.py) rounds the finite reciprocal
squares up through \(U=2^{18}\) when \(z<U\). Above
\(V=\max(z,U)\), the [binomial bound](probe.md) gives
\(\theta(x)\le(2x+\log_2 x+1)\log 2<1.387x\). Partial
summation bounds the tail by \(2.774/(V\log V)\).
All comparisons use rational bounds. Independent derivations
checked the imprimitive truncation and supplied the linear
prime moment in place of a weaker moment over rough integers.

## The cost of recovering the regulator

For an input with \(h^+=1\) covered by the 15% estimate,
\[
 R^+>0.85\cdot0.114\cdot2^m/\sqrt2>0.068\cdot2^m .
\]
A unit \((a+b\sqrt N)/2\) with odd coordinates cannot have
norm \(\pm1\), by reducing modulo eight. Thus the units are
the same as in \(\mathbb Z[\sqrt N]\). In the regular continued
fraction of \(\sqrt N\), the product of the reduced complete
quotients around one minimal period is the fundamental unit.
This follows by multiplying the digit matrices around the
period, or by the Pell convergent at its end. Each quotient
\(x=(P+\sqrt N)/Q\) has \(0<P<\sqrt N,\ 0<Q<2\sqrt N\)
and \(-1<\bar x<0\), and \(x<2\sqrt N\). With an odd period
the unit has negative norm and the totally positive cycle
goes around twice. The number \(\ell\) of digits in one
minimal period therefore satisfies
\[
 \ell\ \ge\ R^+/(2\log(2\sqrt N))>2^{m-32}.
\]

**Distinct words.** For different reduced quotients \(x,y\)
with denominators \(Q,Q'\), the norm of \(QQ'(x-y)\) is a
nonzero integer. Since \(|\bar x-\bar y|<1\),
\(|x-y|>1/(16N^2)\). The cylinder of a common prefix of
\(L\) regular digits has width at most
\(1/(F_L F_{L+1})\le2^{2-L}\) by the convergent denominator
recurrence, with \(F_1=F_2=1\). For \(L=4m+10\) this is too
small. Every cyclic word of this length in the minimal period
is distinct.

Each binary concatenation can introduce at most \(L-1\)
new length-\(L\) words across its join. An arbitrary positive
integer power of a shorter word introduces at most its
length in different offsets. For a base word of length at
least \(L\) there are at most \(L-1\) new offsets. Taking
substrings creates none. Starting from individual digits and
charging one extra power to read all cyclic words, the number
of rules is at least \(\ell/(L-1)-1>2^{m-61}\), using the
unrounded bound on \(R^+\). Even with reversals, count
equivalence classes of words up to reversal to get
\(\ell/(2(L-1))-1\). This applies to building the word.
It leaves a direct estimate of its total log distance open.

### Distance comparisons

One way around the period length is to compose ideals, jump
in the principal cycle and detect two nearby positions.
If initial lifts and additive distance corrections have
magnitude at most \(2^{40}\), a depth-\(a\) circuit of
additions and subtractions with one such correction per
gate reaches magnitude at most \((2^{a+1}-1)2^{40}\).
Through \(a=m-47\) even the difference of two positions
plus \(2^{40}\) is below \(2^{m-4}\). On a covered
class-one input no comparison this close can represent a
nonzero turn around the cycle. A method needing such a turn
on each attempt would have about 12 ns per layer at the
price below. Early rejection may cost much less.

An independent review supplied a comparison bound even with
arbitrary free jumps, in the following restricted oracle model.
Fix \(M_0=2^{m-5}\), \(B_0=2^{40}\), \(\delta=2^{-12}\).
The hidden circumference \(R\) is uniform either on
\([M_0,(1+\delta)M_0]\) or on twice that interval, with
equal prior. Assign class numbers two and one respectively.
Both cases have the same distribution of \(hR\), known
to the algorithm only through the common interval. Its
relative width is below 0.04%. The algorithm chooses any
real distances, receiving every residual \(u-jR\) of a
pairwise difference \(u\) within \(B_0\) of zero. All other
comparisons return a miss.

Freeze randomness and follow the path on which only the
public \(j=0\) matches occur. For \(u\ge0\), a nonzero match
needs \(u\ge M_0-B_0\), with the possible positive integers
\(j\) between \((u-B_0)/(2.2M_0)\) and \((u+B_0)/M_0\).
The endpoint ratio is at most 4.4, so the sum of \(1/j\)
is at most \(1+\log(4.4)<2.5\). Each interval of possible
circumferences has length at most \(2B_0/j\). For \(q\)
distances including the origin, the probability of any
nonzero match is at most
\[
 {q\choose2}\frac{5B_0}{\delta M_0}.
\]
This also bounds the advantage over one half in telling
the intervals apart, necessary for a 15% estimate in this
model. It is below \(2^{-20}\) even for
\(q=2^{m/2-40}\). The continuous prior and hidden states
are assumptions of this comparison experiment. Actual
reduced ideals provide arithmetic data outside the model.

## Price and uncertainty

The [sieve variance bound](overlap.md) scales with the number
of positions. Multiplying the block length and both gaps to
the mean bounds by \(3/2\) gives 8.4–10.35 million TF26
survivors except with probability below 0.000454, including
wrap and the 15% error at \(z=4096\). There are \(K\)
distinct raw positions. A bitmap for the block takes 18.75 MB.
The 563 odd primes through 4096 require at most 5,827,050,000
small symbol lookups at the survivor cap. Setup includes
constructing the initial offsets for the full trial sieve.

Assume a fresh block, independent class-one prime indicators
on its survivors with probability
\(p\,r,\ p=e^\gamma26/(2m)\), and an estimator within
15% on the entire block. Here \(r\) is the fraction of
prime discriminants with \(h^+=1\). For reference, the
Cohen–Lenstra heuristic for the odd part of a real quadratic
class group suggests
\(\prod_{j\ge2}[\zeta(j)(1-2^{-j})]^{-1}\simeq0.75446\).
Its transfer to these primes and to this short block is
unverified. In particular the estimate imposes no class
number distribution on the composites. Under the independent
model, budgeted success is at least
\[
 1-(1-pr)^{8400000}-0.000454 .
\]
The break-even recall is about 59.28%. At \(r=0.60,0.75,1\)
conservative lower values are 50.40%, 58.38% and 68.92%.
Selection misses a fraction \(1-r\) of primes on the good
event. A block-wide regulator failure probability would
have to be charged separately. Independence between sieve
size, the Euler error and the event of discovery is unnecessary
for subtracting the two proven risks.

Reserve 30 days for preparation, candidate generation,
sieving, I/O and cleanup, 45 for downtime and retries, and
26.11 days each for one deterministic Proth test and a
separate replay. Count a false selection as a failed run.
The 365.25-day cap allows 1.98703 seconds per survivor,
including Euler evaluation, regulator estimation, selection
and all discards. At 1.98 seconds the total is 364.4075 days.
Proof rates extrapolate earlier T4 measurements. No regulator
algorithm here meets the budget. The ordinary TF26 model
still requires 4,972,340 tests plus replay, about 355,449
T4-years before overhead.

## Finite controls

Run [python3 -B regulator.py](regulator.py) and
[python3 -B regulator_check.py](regulator_check.py).
The latter enumerates primitive reduced forms of discriminant
\(N\) using \(P\) odd, \(Q\) even, \(2Q\mid N-P^2\) and
\(\gcd(Q/2,P,(P^2-N)/(2Q))=1\).
One continued fraction step sends \(P,Q\) to
\(P'=aQ-P,\ Q'=(N-P'^2)/Q\) with \(a=\lfloor x\rfloor\).
The change of basis has determinant \(-1\). The two-step
cycles count narrow classes. Each such cycle, counting both
digits per step, must return at distance \(R^+\).
Separately, evaluate
\(\sqrt d L(1,\chi_d)=-\sum_{a=1}^{d-1}
\chi_d(a)\log(2\sin(\pi a/d))\) using prime residue bitmaps
and apply the conductor correction. Floating-point agreement
to \(10^{-8}\) in the product is a numerical control.

All 120 inputs, including 21 nonmaximal orders, agreed in the
cycle, unit and analytic checks. All 18,577 reduced forms,
9,985 period words and 67,560 strike signs passed. The largest
observed \(|L/P_{4096}-1|\) was 1.042% rounded up. The 17
cutoff missed the 15% tolerance on two of 45 survivors, with
zero changes to the class-one decision. All 7,200 singleton
terms, 24 multiplicity estimates and five prime moments
passed their independent checks.

| Common pool and screen | Selected | Primes | Missed primes | Seconds through replay |
| --- | ---: | ---: | ---: | ---: |
| \(m=5\ldots8\), through 17 | 45 | 25 | 0 | 0.000253 |
| Extension to 97 | 29 | 25 | 0 | 0.000209 |
| Regulator and \(P_{4096}\) | 20 | 20 | 5 | 0.021584 |
| Regulator and \(P_{17}\) | 20 | 20 | 5 | 0.001042 |
| \(m=15\), through 4096 | 83 | 59 | 0 | 0.002080 |
| Extension to 8192 | 75 | 59 | 0 | 0.002929 |
| Regulator and \(P_{4096}\) | 47 | 47 | 12 | 0.222454 |

On the two matched-information pools the precision lifts
over uniform draws were 1.8 and 1.407, with 80% and 79.66%
recall. Uniform draws of the same sizes would average
11.11 and 33.41 primes. The \(m=15\) calculation traversed
1,851,378 period digits with maximum length 81,189. It
included complete trial labels in the separate checks and
Proth proofs with repeated-square verification in the timed
paths. The real-period traversal dominates there. These are
fixed arithmetic controls. No inference from this small
sample enters the target success scenario. Apple M4, Python
3.14.6, NumPy 2.5.1, combined CPU time 0.68 s and peak
resident size below 35 MiB. No GPU work.
