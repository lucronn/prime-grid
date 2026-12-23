# A dense positive-inverse progression with no high power lookup

## Protocol before the checks · December 21, 2026

Replace the [indexed powers](gfn_theta_line.md) by \(1+H(1+3j)\).
Move the primes from five through \(Y=2^b\) into H,
leaving \(H=1\bmod3\), and force every positive coefficient
below Y. Use b = 25 with a 170,000,000-bit shift and b = 26
with a 112,000,000-bit shift. Build on the [negative
inverse table](inverse_block.md), testing the opposite
sign, a base-three proof, and the [new binary
policy](gfn_theta_line_mass.md). Check if a low threshold
on \(-H^{-1}\bmod d\) at the **smaller** divisor d
suffices for every nontrivial pair. Include endpoint
orientation, the remaining trivial pair, low-bit aliasing
and positive shifts when the coefficient bound is removed.

* Choose uniform w in the fixed interval and residue below.
  Use the earlier primorial bounds, a small-cofactor
  Brun–Titchmarsh estimate and a direct root count on the
  rest. Require all ordinary false marks together below
  \(10^{-6}\) over the true sampler, independent of prime
  calibration. Compare to the cruder tail over all odd
  integers. Test a 22-answer ceiling assuming the
  wheel-only rate at arbitrary progression step of up to
  333,192,839 bits. No arbitrary feature or extra sieve
  ceiling is intended.
* At b = 25 require 23 unweighted interval answers on
  \(2^{23}\) positions to clear .500087571661 with the
  earlier .0040042001 execution debit, the .99 density
  sensitivity and all-even path squared-mass ratio .34.
  At b = 26 test 5,400,000 and 5,420,000 dense positions,
  25 answers, ratio .15. Also optimize the group sizes
  for equal-rate concentration at 23, 24 and 25 answers.
  Check minima in the primary quadratic certificate under
  a .005 additive concentration margin, including the
  previous integer. Charge fixed generation, proof, replay,
  retries, every raw visit and the evaluator still needed.
* In exact small panels test the proper-pair inverse sum
  and direct division for every prefix, including a
  negative control on both boundaries. Compare the
  base-three proof with trial division and an independent
  exponentiation. Use a retained 5-wheel and 7-wheel
  for development and an 11-wheel for transfer. Add
  square-bearing and deliberately ambiguous fixtures
  if required. Exhaust small unbalanced interval trees,
  charging failed all-even paths. Reject on a mismatch.
  One low-priority M4 thread, target 1.5 CPU seconds,
  no physical candidate, GPU, cloud or label fitting.

### Additional checks after the first run

The first controls gave 107 occurrences and five false
ordinary marks. Some small starts can coincide when a
factor moves between w and the wheel. Count overlaps
explicitly and add a transfer panel through 13, retaining
only blocks disjoint from all earlier valid and
out-of-range fixtures. Test exact mod-three orientation
in the full inverse table on the smaller examples,
and look for a false result on truncating the residue
before comparing to the upper endpoint. Check the
sum-and-product discriminator separately on all pairs
of small positive factors within the cubic bound.
Compare the conditional time to uniform direct testing
on the same fixed panel with the same wheel, charging
one replay on the expected winner and reserving the
same execution risk.

At shifts 6 through 12 no intact 13-wheel block was
disjoint from the deliberately extended earlier tests.
Use shifts 13 and 14 for this wheel, w = 1 or 5,
retaining the disjointness rule before any labeling.

## Two complete progressions

Put \(M=332192808,\ Y=2^b,\ P=\prod_{5\le p\le Y}p\)
over primes and \(A=2^sP\). Choose w uniformly among odd
integers with \(H=Aw=1\bmod3\) and
\[
               2^M\le H<2^M(1+2^{-26}).
\]
This is one residue class modulo six. Write W for the
number of choices and use the following strict bounds.

| b | s | Lower bound on \(\log_2 W\) | Main panel size n |
| ---: | ---: | ---: | ---: |
| 25 | 170,000,000 | 113,700,000 | 8,388,608 |
| 26 | 112,000,000 | 123,192,776 | 5,420,000 |

Indeed \(W\ge2^{M-26}/(6A)-1\). For b equal to 25
the [full odd primorial](quadratic_heath.md#full-target-size-preparation)
has 48,402,919 bits. For b equal to 26 its [quotient
sieve](cf_sieve.md#a-finite-sieve-calculation-without-constructing-the-primorial)
gives fewer than 96,987,711.8 bits in the logarithm.
Draw an integer using \(\operatorname{bits}(W)+128\) fair
bits, rejecting beyond the largest complete multiple of W,
then reduce modulo W. One attempt has abort risk below
\(2^{-128}\). At deployment generate just P, w and H
and the needed indices. The 25-bit primorial in the
related construction took 1.39528 M4 CPU seconds for
primes and products. No new large wheel was built here.

For \(0\le j<n\) use
\[
             k_j=1+3j,\qquad N_j=1+Hk_j.
\]
Allow n up to \(2^{23}\) in either case.
All \(k_j<2^{25}\le Y\). The candidates are strictly
between \(2^{332192808}\) and \(2^{332192835}\), giving
at least 100 million digits. Every candidate is one
modulo primes dividing A, and two modulo three.
Thus every prime factor **exceeds every coefficient**.
A common factor would divide a nonzero difference of
coefficients, so the block is pairwise coprime.
The full ranges for two distinct k cannot meet, since
\(k2^{-26}<1\). Across all w in one design this gives
nW different numbers. Any J prior exclusions cost at
most \(J/W\) in probability if charged as a union over
starts. Reported floors take J zero.

### Certificate

Let \(T=2^s\). Since \(N=5\bmod12\), a prime passes
\(3^{(N-1)/2}=-1\bmod N\). Conversely a pass forces
every prime divisor to equal one modulo T by the order
of three. At b equal to 25 already \(T>\sqrt N\).
At b equal to 26, \(2N<T^3\) leaves at most two factors.
For a composite pass write
\[
 N=(1+Tx)(1+Ty),\quad K=(N-1)/T=Txy+x+y.
\]
Here \(x+y\le xy+1<T/2+1<T\). Consequently
\(v=K\bmod T=x+y\) and \(u=\lfloor K/T\rfloor=xy\).
For positive u, a nonnegative square \(v^2-4u\)
recovers the positive integer pair by the quadratic
formula. Conversely any such pair proves compositeness.
Zero u leaves no pair. This is a deterministic test.
An independent implementation can rederive the input,
use the negative base with even exponent, and verify
the same terminal criterion and discriminator.

## Exact answer from one low threshold

For a prefix of h positions put \(C=3h-2\), taking
the empty answer as zero. Each N is a nonsquare by
the congruence modulo three. Its ordinary parity
\(\tau(N)/2\bmod2\) counts unordered divisor pairs
modulo two. This agrees with parity of positive
odd-even sums of two squares. A prime three modulo
four to odd valuation forces at least two such primes
since \(N=1\bmod4\), making both parities zero.
Otherwise the sum-of-two-squares count is half the
product of the split-prime divisor counts. The remaining
factors in the ordinary divisor count are odd.

For each nontrivial pair d,e of \(1+Hk\), both members
are below H since the other exceeds k. Exactly one
is one modulo three and the other is two modulo three.
Thus the answer equals h plus the number of d in
\([1,H)\) coprime to H, one modulo three, with
\(e=d^{-1}\bmod H\) in the same positive range,
\(e=2\bmod3\) and \(de\le 1+HC\), reduced modulo
two. Conversely these conditions force
\(1\le(de-1)/H\le C\) and \((de-1)/H=1\bmod3\).

A shorter formula orients instead by the **smaller**
divisor, using \(r_d=-H^{-1}\bmod d\) in \([0,d)\).
Every nontrivial d exceeds C. Since a possible k is
less than d, the congruence fixes it exactly.
For \(h>0\) the ordinary prefix bit is
\[
 P(h)=h+\sum_{\substack{Y<d\le\sqrt{1+HC}\\(d,H)=1}}
 [r_d=1\bmod3]\,[r_d\le C]\,[d^2\le 1+Hr_d]\pmod2 .
\]
Both directions hold, including when h is odd.
Inside a general interval replace the h term by its
length and restrict r to the two corresponding endpoints.
All intervening physical slots are admissible.
The first region \(d^2\le1+H\) automatically passes
the last test. The upper region needs this orientation.
The computation requires one modular inverse per tested
d, with the full comparison of its value to a **small**
integer. A truncated residue alone loses this information.
There is no power membership test, no repeated lift
branch and no correction for a sparse sieve bitmap.

For a cost obstruction to literal traversal, take
\(X=2^{166096403}\). Every prime \(X/2<d\le X\) is
coprime to H, since \(w<2^{M+1-s}/P<X/2\) by the
primorial widths (for b equal to 26 the lower bound
on P in the [older inverse proof](inverse_block.md#orienting-all-the-factors)
suffices). They all lie in the first region. The
[Rosser–Schoenfeld bounds](https://doi.org/10.1215/ijm/1255631807)
\(\pi(X)>X/\log X\) and
\(\pi(X/2)<1.25506(X/2)/\log(X/2)\) already leave
over \(2^{166096374}\) such d. This rules out that
traversal under any of the annual scenarios. The open
question is a simultaneous count over modular inverses.

## Risk from ordinary false marks

The following bound is unconditional over the specified
uniform w, without randomizing prime factors of N.
A composite ordinary one has a unique prime of odd
valuation, so \(N=qf^2\) with q prime and \(f>Y\).
For \(f\le2^{192}\), f is coprime to \(6Ak\). The
possible q form a single reduced class modulo \(6Ak\)
in an interval of length \(6AkW/f^2\). Since k has
all prime factors in the wheel,
\(\varphi(6Ak)/(6Ak)>.031\) by the [odd survival
product](cf_sieve.md#a-finite-sieve-calculation-without-constructing-the-primorial).
The Brun–Titchmarsh inequality divided by W bounds the
probability by \(2/(.031f^2\log(W/f^2))\). The sum of
reciprocal squares of odd integers above Y is at most
\(1/(2Y)\) by convexity on intervals of length two.

Up to \(2^{111000000}\) charge the remaining f by
\(1/f^2+1/W\) per value, since one residue of the w
index modulo \(f^2\) is possible. Above this cutoff,
the cofactor c satisfies \(c<2^{110192835}\).
At b equal to 25 the congruence \(cf^2=1\bmod2^s\)
allows at most four f since \(f<2^s\). At b equal to
26 use \(cf^2=1\bmod A\), with
\(\log_2 A>181118510\) by the earlier primorial lower
bound. There are at most \(4\cdot2^{3957809}\) roots,
again at most one f per root. Each c and f fix at most
one w per slot. These two tail ranges together cost
less than \(2^{-191}\) per slot in either design.

With the tabulated lower bound D for \(\log_2 W\), the
total probability of even one false ordinary mark is
therefore at most
\[
 B_f=n\left(\frac1{.031Y(D-384)\cdot.69314}+2^{-191}\right).
\]
This is below .000000102329 for the first panel
and .000000030511 for the second. By comparison,
charging \(n/(2Y)\) for all odd square denominators
in the first range gives .125 and .040383 before
the tails. The bound on true false marks uses the
prime cofactor. A single deterministic start has no
such guarantee from this argument.

## Conditional prime model and the number of replies

In the [local model](theta_block.md) for primes \(q>Y\)
use fresh independent uniform w residues and independent
terminal decisions. A fixed q has strike probability
\(1/q\) at each enabled slot. The forbidden residues
\(-(Ak_j)^{-1}\bmod q\) are distinct because all k
are distinct and below q. Thus at most one slot is hit.
The comparison with independent strikes of the same
marginals has total variation at most
\[
                         B_g=1.2^2/(Y-1).
\]
Indeed condition on the r enabled survivors of every
other gate and terminal decision. Only singleton outcomes
have excess probability in the shared gate. Their total
excess is \(r(1-(1-1/q)^{r-1})/q\le r(r-1)/q^2\)
for positive r. At all other gates pairwise survival
is at most the product of the marginals. Replacing one
column at a time and writing T for the total prime mean
therefore costs at most \(T^2\sum_{q>Y}(q-1)^{-2}\).
The claimed result follows by integrating over all
integers and assuming \(T\le1.2\). This is a model
of the block before choosing w. The uniform sampler
alone does not imply independence of the columns.
The analytical false-mark risk is subtracted separately
from the modeled chance under the genuine prime labels.

Use the conservative rate
\[
 p_b=\frac{1.781 b\rho}{333192839}
 \left(1-\frac1{2(.69314 b)^2}\right),
 \qquad \rho=1,.99 ,
\]
by the [wheel density calculation](prime_cube_wheel.md#parameters-and-a-bounded-size-certificate)
and an assumed transfer to this interval of starts.
Set \(t=np_b\) and assume \(t\le T\le1.2\).
For a q-answer rule choose q contiguous groups followed
by one implicit singleton. The size capacities are
\(2^{q-1},2^{q-2},\ldots,1,1\).
On the first odd group, descend by ordinary halving.
On the all-zero path nominate the implicit singleton.
The [same quadratic bound](gfn_theta_line_mass.md#separate-sufficient-37-bit-estimate)
with squared group means summing to at most \(cT^2\)
gives the floor
\[
   1-\exp(-t+ct^2/2)-.0040042001-B_f-B_g-2^{-128}.
\]
The exponent decreases up to T of 1.2 for these c.
Every group has mass below one, allowing even an
individual rate above half in the sign estimate.

| b | Answers | n | c | Nominal floor | .99 floor |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 25 | 23 | 8,388,608 | .34 | .591940296460 | .589120614970 |
| 26 | 25 | 5,400,000 | .15 | .502976629772 | .499684558225 |
| 26 | 25 | 5,420,000 | .15 | .504189315022 | .500894679841 |

To minimize the equal-rate concentration, fill the
smallest capacities first whenever they are at most
the remaining average, then equalize the rest up to
one unit, larger groups first. Moving one slot from
a larger to a smaller unsaturated group reduces the
squared sum whenever they differ by at least two,
which proves optimality for this criterion. Each group
has at least its own size remaining after it, including
the implicit singleton. Indeed this holds for the filled
small groups by the binary capacities, and the first
larger group adjoining them has size at most their total
by its own capacity. For an odd group of size g the
query plus its descent costs at most \(2g-1\) visits.
Thus the all-zero path attains the maximum \(n-1\).

Set \(c=\sum_j(g_j/n)^2+.005\), charging a fixed margin
over equal rates for each split. Within the same
quadratic certificate the first passing sizes at .99 are

| b | Answers | n | Score at n−1 | Score at n |
| ---: | ---: | ---: | ---: | ---: |
| 25 | 23 | 5,894,864 | .500087544485 | .500087593301 |
| 25 | 24 | 5,704,340 | .500087520587 | .500087575436 |
| 25 | 25 | 5,621,146 | .500087561587 | .500087618930 |
| 26 | 23 | 5,650,860 | .500087544402 | .500087595634 |
| 26 | 24 | 5,478,214 | .500087543193 | .500087600515 |
| 26 | 25 | 5,400,892 | .500087571108 | .500087630834 |

The threshold is .500087571661. Increasing n by one
increases the optimal squared sum by at most \(2n+1\)
by adding one position to an unsaturated group.
Hence up to 6,400,000 the exponent decreases by at
least \(p_b(1-1.005p_b(n+1/2))>10^{-8}\). The gain
exceeds the additional false-mark debit. These are
certificate crossings, with no general optimality claim
for arbitrary inhomogeneous rates. The last row uses
first groups 870,464 and four of 870,463, followed by
\(2^{19},\ldots,1,1\). It saves 1.77385% of raw visits
or 1.018059× against the [37-bit line](gfn_theta_line.md),
at the price of three more replies, different probability
hypotheses and a different arithmetic budget.

### A wheel-only ceiling for 22 replies

For a common progression step S of at most 333,192,839
bits, the wheel boost \(S/\varphi(S)\) is maximized at
a prime prefix by replacing larger prime divisors by
smaller missing ones. The full primorial through
\(x=2^{29}\) already exceeds this width. In fact
\(\binom{x}{x/2}\ge 2^x/(x+1)\), each prime valuation
is at most \(\lfloor\log_p x\rfloor\) by the floor
formula, and after retaining the first copy the remaining
contribution is at most \(29\sqrt x\) bits. Using the
[upper wheel bound](quadratic_line_radius_strip_square_budget.md)
at x and a lower size of \(2^{332192808}\), the modeled
wheel-only rate is below
\[
 p_*=\frac{1.782\cdot29}{332192808}
             \left(1+\frac1{2(.69314\cdot29)^2}\right)
 <1.558\cdot10^{-7}.
\]
Under independent marks with each rate capped by this
value, even a nonlinear 22-answer strategy with one
nomination has at most \(2^{22}\) outputs per seed.
Its success is at most \(1-(1-p_*)^{2^{22}}
<.479675\), even with free flawless execution.
The small gate debit above cannot close this gap in
either design. The ceiling requires the wheel-only
cap. Further survivor information changes the model.

## Price and reproducibility

Use the [generic arithmetic scenario](inverse_block.md#cost-and-arithmetic-tests)
with 75 days for setup, the full wheel, w sampling,
generation, checkpointing, interruptions, retries,
the occasional discriminator and handoff. Allow an
additional S seconds for any setup overrun. Budget
one proof and a separately implemented replay. A
binary ladder on base three takes at most
\(2\cdot332192835-s\) full operations per path by
charging a full multiply even for a scalar triple
and using the \(s-1\) trailing zero bits. At the
scenario of twice 6.6899224 ms per operation,
the remaining inequalities for the **main panels** are
\[
\begin{aligned}
 S+23Q+8388607V&\le11847992.928,\\
 S+25Q+5419999V&\le10295930.931.
\end{aligned}
\]
Here Q is the fixed cost of an answer and V its marginal
cost per visited position. The second allows 411,837.237
seconds per entirely fixed answer or 1.899618 seconds
per purely marginal position. At the earlier unit cost
the two panels allow 18,462,796 and 17,686,765 seconds
respectively for the reader. Generic arithmetic on these
moduli is unmeasured.

Under equal independent comparison rates, allowing
the local gate and execution debits, uniform direct
testing needs 5,257,258 / 5,310,361 candidates at
b equal to 25 and 5,054,419 / 5,105,474 at b equal to
26 for nominal / .99. The same twice-unit tariffs
with one replay and the same 75-day allowance imply
1,101,977 / 1,113,108 and 1,183,753 / 1,195,710 T4-years
respectively rounded up. These comparison projections
show the cost of generic moduli. Credit **0% savings,
1.0000×** without a priced aggregate evaluation.

The [checker](gfn_theta_line_linear.py) found 107 initial
occurrences with 60 distinct labels, 45 prime occurrences
and five false ordinary marks. None of the attempted
13-wheel blocks at the first shifts was disjoint from
earlier extended controls. The fresh transfer at shifts
13 and 14 retained five new labels with three primes.
Direct divisor counts and the two power implementations
agreed throughout, with 12 extra complete inverse tables
and 1,089 small semiprime discriminator checks. Dropping
the lower orientation changed four blocks. Extending
beyond the coefficient condition broke 36, and keeping
only as many residue bits as the last coefficient
broke 37. Exhaustive tree checks on 19 size/depth
panels matched the minimum squared sum and all query
and visit bounds on 131,560 supports, including 4,110
missed nonempty supports. These are arithmetic checks
only. No learning, inference, GPU, cloud, production
claim or independent full review of this variant.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_linear.py
~~~

The final run used .40 CPU / .42 elapsed M4 seconds,
peak 18,169,856 bytes. The three runs including the
empty transfer control used .97 CPU / 1.02 elapsed,
peak 20,119,552 bytes. The next decisive test is
to sum the oriented residues without walking through
each d below \(\sqrt H\), retaining the upper boundary.
