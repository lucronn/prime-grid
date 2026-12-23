# How much can a shorter divisor sum see?

## Protocol · 2026-12-18

Use one sign of the [sparse quartic](quadratic_line_power.md)
at a time. Start with the [full wheel through \(2^{27}\)](quadratic_line_rank.md)
and both primitive gcds. Give a proposed rule every unitary
integer divisor through \(Y=2^{36}\) and extra data determined
by the raw index modulo one fixed \(R\le 2^{36}\).
This includes residue characters of the observed divisors
and their complements whenever the data have that period.

1. Test a finite obstruction. In every index class containing
   a prime, try to prove that at least 1.7% of all its positions
   have no prime factor through \(Y\) and pass both gcds. First
   use the old \(2^{26}\) sieve and the extra octave separately.
   Compare against grouping through \(2^{27}\) using the mixed
   product bound. Use the Brun–Titchmarsh theorem above it.
2. Force a hidden composite in every such class. Search
   \(q=h2^{32}+1,\ h=17,19,\ldots,999\), in that order, for
   the first prime certified by a base from 2 through 17
   giving \(a^{(q-1)/2}=-1\bmod q\), with \(q\nmid AD\).
   Require an actual root of the quartic there. Test a
   two-group lower bound on the progression also constrained
   by one of these roots. Use the prefix through \(2^{16}\),
   orders \(11,10,9,6\) against zero through three large
   exclusions, and charge every endpoint. Require a strictly
   positive fraction even at length \(2^{174}\). Give an
   elementary verification of the prime certificate.
3. On the existing miniature line at \(k=12,14,16,18\)
   and \(j=k-4\), both signs, use every position passing
   the wheel through 63 and both gcds. Set the visible cutoff
   to 127. Check exact unitary parity by direct factorization
   and count indistinguishable prime and composite pairs
   within the same exponent and sign for periods 1, 4 and
   16. Check the two-group polynomial pointwise through 32
   hits in each group, including a control with the last
   negative term removed. Check its complete mean and the
   finite error by direct enumeration on small moduli.
4. Separately price a hypothetical power cutoff \(N^\alpha\)
   assuming an explicit distribution of balanced semiprimes
   and conditional exchangeability. State the role of prime
   powers, class restrictions, sieve costs and the information
   allowed in a final guess. Compare with an incidence model
   for a short strip at the square root. Keep the finite and
   distributional statements distinct.

Use one low-priority core, the previous census beyond the
small prefix and small modular powers. No target-size integers,
new prediction samples, GPU or Colab.

## Finite result on the actual line

Fix the sign and any \(1\le R\le2^{36}\). In **each raw
index class modulo \(R\) that contains a prime**, there
are more than \(2^{174}\) screened composites with exactly
the same list of unitary divisors through \(2^{36}\).
That list consists of 1. Every one of these composites
also has the same index residue, so adding any function
of that residue leaves the observations identical.

Here \(M=2^{252}\), \(0\le i<M\),
\(m=2^{253}+1+2i\), \(X=2^{83048208-256}\),
\(K=2^{83048208}\), and
\[
 c=\sigma-K-mX,\quad A=2K^2-1,\quad D=2(K+1)^2-1,
 \quad d=K^2+(K+1)^2-c^2,\qquad N=A^2-2d^2.
\]
The result applies to any proposed exact rule using
only these observations. It also rules out an identity
for every singleton interval with only these inputs.
On screened labels, a [unitary ideal divisor](quadratic_line_ideal.md)
is determined by its integer norm. The observed ideal
list in the collision consists of the unit ideal as well.
The same collisions work for every smaller cutoff.
For example, residue characters of \(N\) of combined
period dividing \(R\) agree since \(N\) is an integer
polynomial in \(i\). The linear generator
\(\gamma=1+K\theta^2+c\theta\) likewise agrees modulo
any integral ideal containing \(R\). The additive
ideal bit on the unit divisor is zero and on its
complement is one throughout the line. The statement requires a common
period for all the extra observations. Characters with
larger joint period, arbitrary operations on \(N\) or
the full index, and a scalar sum over one specified
batch lie outside this information bound.

The proof is conditional on the **presence** of a prime
in the chosen class. It proves no classwise prime count.
It also gives a positive supply of composites in every
class where the fixed residues at prime divisors of \(R\)
pass the required filters.

## Sieve for a fixed class

Require \((A,d)=(D,c)=1\) and no prime divisor of \(N\)
through \(Y=2^{36}\). All these small primes are below
every target \(N\). A prime input passes the requirements.
At primes dividing \(R\) the forbidden residues are
therefore already avoided. At all other odd primes every
allowed index progression still has invertible step.
The prime 2 always passes.

Use the [quartic root counts](quadratic_line_start.md),
[independent wheel check](quadratic_line_window.md) and
[next octave](quadratic_line_rank.md). Through \(2^{26}\)
the wheel has \(C=3957718\) forbidden classes, mass
\(s=\sum\nu_p/p<2.005\) and product
\(\prod(1-\nu_p/p)>0.12651\). In the next octave
there are \(4(455472+455836)\) additional fully split
classes with mass below 0.037727 and reciprocal product
below 1.038448. After both gcds all remaining prime
divisors are \(1,15\bmod16\). Charge the entire earlier
large-gcd bound again,
\[
 g=2(0.00003714)+0.058664890
     +(6643856-6283258)2^{-28}<0.0602,
 \qquad F=2(3610184)+6643856
\]
for mass and class count. At any one prime combine
overlapping forbidden classes before forming a sieve.
There are at most four classes since both gcd failures
imply divisibility of \(N\), and the count at a prime
above \(Y\) is at most two.

Brun–Titchmarsh gives
\(\pi(t;16,a)\le t/[4\log(t/16)]\) for \(t>16\)
and either fully split class. Partial summation for
both classes, charging four roots apiece and dropping
the nonpositive lower endpoint, gives
\[
 \sum_{\substack{2^{27}<p\le Y\\p=\pm1\bmod16}}\frac4p
 \le \frac{2}{32\log 2}+2\log(32/23)
 <0.751 .
\]
Counting even the smaller fully split primes costs
at most \(2Y/(32\log2)\) classes. Including \(F\)
still gives fewer than \(2^{33}\). The replay checks
both comparisons by 112-bit balls.
[H. L. Montgomery and R. C. Vaughan, *The large sieve*,
Mathematika 20 (1973), 119–134](https://doi.org/10.1112/S0025579300004708)

### Direct comparison of the two wheel sizes

Let \(P\) be the wheel product after deleting primes
that divide \(R\). It can only increase. Write \(s\)
for a bound on the original wheel mass and \(b\)
for a bound on all remaining excluded mass. For a class
of length at least \(T=2^{216}\), a lower fraction is
\[
 (1-b)P-\frac{s^{10}}{10!}
 -b\frac{s^9}{9!}-
 \frac{E_9(C)+2^{33}E_8(C)}{T},
 \qquad E_j(C)=\sum_{h=0}^j\binom Ch .
\]
Indeed the order-nine and order-eight alternating
sums differ from the product in the relevant directions
by at most the next elementary sum, bounded by the
corresponding mass power over a factorial. Use the
lower bound on the class and the upper on each excluded
subprogression. Each compatible CRT combination,
including the empty wheel choice, costs at most one
position of endpoint error.

At \(2^{26}\), use \(b=g+0.751+0.037727\).
This gives **over 1.7612%**. At \(2^{27}\) use
\(P\ge0.12651/1.038448\), add the extra classes
and mass to the wheel, and take \(b=g+0.751\).
The bound improves to **over 2.1259%**.
The earlier mixed upper fraction 0.12185903 concerns
the full population. Deleting primes that divide \(R\)
changes the product, so the comparisons here use the
same \(P\) in both terms of \((1-b)P\).

## Forcing a composite above the cutoff

The [replay](quadratic_line_visible.py) finds
\[
 q=184683593729=43\cdot2^{32}+1,\qquad
 3^{(q-1)/2}=-1\bmod q .
\]
For every prime divisor of \(q\), the order of 3
has two-part \(2^{32}\). Each prime divisor therefore
exceeds \(2^{32}\). Two factors counted with multiplicity
would exceed \(q\), proving primality. Modular powers
give \(q\nmid AD\). Using \(\zeta=3^{(q-1)/16}\bmod q\)
and \(z=\zeta^a+\zeta^{-a}\) for \(a=1,3,5,7\),
the four values \(-Kz-z^{-1}\bmod q\) are
\[
 35145259092,\quad 69594928842,\quad
 115088664887,\quad 149538334637
\]
in sorted order. Each satisfies \(N=0\bmod q\)
and \(cd\ne0\bmod q\) by direct substitution.

For each such \(c\), solve for \(i\bmod q\) using
the unit \(-2X\). Since \(q>Y\ge R\), this fixes a
subprogression of length at least
\(\lfloor M/(Rq)\rfloor\ge2^{178}\) in the chosen
class. All four are disjoint. The extra prime avoids
the wheel up to \(Y\) and both gcds. Every resulting
label is a multiple of \(q\) strictly greater than \(q\).

### A lower bound on each shorter progression

Use \(S\) for the number of excluded primes through
\(2^{16}\) and \(T'\) for the count of remaining
exclusions, including the gcds. Use a single hit
indicator per prime. For \(B_r(a)=\sum_{i=0}^r
(-1)^i\binom ai\) take
\[
 L(S,T')=\sum_{j=0}^3(-1)^j\binom{T'}j B_{r_j}(S),
 \qquad (r_0,r_1,r_2,r_3)=(11,10,9,6).
\]
For \(S>0\), \(B_r(S)=(-1)^r\binom{S-1}r\),
so each signed term is nonpositive. For \(S=0\)
the sum is \(B_3(T')\). This proves the pointwise
lower bound for every pair of counts.

Before deleting primes of \(R\), the small prefix
has 6,526 forbidden classes, product
\(P_0=0.20542095177\ldots\), and mass
\(s_0=1.52004312904\ldots\). The calculation uses
an exact product and both bounds on \(s_0\) from
integer flooring at scale \(2^{64}\). For the large
group the total mass after deletions is bounded by
\[
 x=2.005+0.037727+g+0.751-\underline s_0
 <1.333767,\qquad \eta=4/2^{16}.
\]
Here \(\eta\) bounds each individual mass. If the
actual total is \(z\), its second elementary sum is
at least \((z^2-\eta z)/2\) and its third at most
\(z^3/6\). The resulting cubic lower bound decreases
in \(z\) and is positive at \(x\). On complete residues,
the two groups are independent by CRT. Replacing each
small alternating sum by the common small product
costs at most its next elementary sum. Thus a valid
lower fraction at length \(H\) is
\[
 P_0\left(1-x+\frac{x^2-\eta x}2-\frac{x^3}6\right)
 -\sum_{j=0}^3\frac{x^j}{j!}
       \frac{\overline s_0^{\,r_j+1}}{(r_j+1)!}
 -\frac1H\sum_{j=0}^3\binom{2^{33}}j E_{r_j}(6526).
\]
The endpoint numerator has 164 bits. The lower result
is **0.03142008** on the original class and exceeds
**0.03085663** even at the declared shorter length
\(2^{174}\). Applying the weaker fraction to the four
actual root classes gives at least
\(4(0.03085)\lfloor M/(Rq)\rfloor>2^{174}\)
hidden composites. The 3.085663% fraction refers
to each forced progression. The fraction of the
entire class with no small factor can include primes.

## How far can this be extrapolated?

The following two models concern much larger cutoffs
and require extra assumptions about the sparse values.
Neither distribution follows from a global prime count.

### Balanced semiprimes

Take \(Y=N^\alpha\) with \(0<\alpha<1/2\). A product
\(N=pq\), \(Y<p<q\), still has just the visible
divisor 1. Assume the local prime probability is
\(C_\pi/\log N\), the prime-divisor mass near \(p\)
averages \(dp/(p\log p)\) after all restrictions,
and conditional on such divisibility the cofactor
prime probability is \(C_\pi/\log(N/p)\).
Assume these estimates hold in aggregate to the
square root. Counting the smaller prime once predicts
a ratio of hidden semiprimes to primes
\[
 \kappa=\int_\alpha^{1/2}\frac{du}{u(1-u)}
       =\log\frac{1-\alpha}{\alpha}.
\]
For example, at \(\alpha=1/3\) this gives
\(\log 2\) hidden semiprimes per prime, or roughly
0.77 to 0.90 per full plan under the previous mean
hypothesis. Repeated powers and other composites
have been omitted from this favorable calculation.

For a one-output ceiling assume further that, given
all the allowed observations, the prime and hidden
semiprime types remain exchangeable within the
indistinguishable set in this proportion. Under that
assumption choosing a single candidate, even with
complete access to those observations, has posterior
prime probability at most \(1/(1+\kappa)\). At
\(Y=2^{252}\) it is about 6.63%. Reaching half
would require \(\alpha\ge1/(1+e)\), about
89,340,413 norm bits at this height. This model
does not cover extra label-dependent information,
multiple final guesses or a method exploiting unequal
conditional rates in different cells.

### An omitted strip at the square root

For each prime let \(\beta_p\) be the local probability
of divisibility after screening. It is zero at the
wheel and at divisors of \(A\), generically \(4/p\)
on fully split primes above the wheel, and \(2/(p-1)\)
at fully split divisors of \(D\) above it. Other
primes have zero mass. These come from the simple
[remaining roots](quadratic_line_start.md). Thus the
local probability of exact valuation \(a\ge1\) is
\(\beta_p(1-1/p)p^{1-a}\). A unitary divisor uses
the entire prime power. Multiplying the local
weights gives \(f(d)/d\) with multiplicative \(f\)
and \(f(p^a)=(p-1)\beta_p\).

Assume the mean of these weights on the strip
\(\sqrt N e^{-\Delta}<d<\sqrt N\) transfers to
the actual sparse labels as \(C_\tau\Delta\) expected
incidences, where the local mean factor is
\[
 C_\tau=\prod_p(1-1/p)(1+\beta_p).
\]
Using the same local
\(C_\pi=\prod_p(1-\beta_p)/(1-1/p)\), their product
is \(\prod_p(1-\beta_p^2)\), between
\(1-16/(2^{27}-1)\) and 1 by the inverse-square
tail bound. The [previous scenario rates](quadratic_line_rank.md)
give \(C_\tau\) around 0.02741 to 0.03001.
For a one-bit cut, \(\Delta=\log2\), this corresponds
to about 0.019–0.021 omitted incidences per survivor.
Different omitted terms can cancel in a parity.

The full four-block plan has at most
\(0.12185903\cdot2^{26}\) expected survivors.
At the high end of the model, a one-bit cut at
that population corresponds to about 170,055
omitted incidences. Charging every incidence as
a possible error across the whole plan would spend
the 0.03128616 success margin at
\(\Delta\approx1.275\cdot10^{-7}\). This is a
sufficient first-moment calculation only under the
stated strip model. Its error allowance gives no
lower bound on the probability of a wrong XOR.

### Cost and validation

The finite obstruction applies to exact recovery
with a short list and fixed-period data. A literal
sweep over even one bit for every integer through
the conditional 89-million-bit cutoff would greatly
exceed the roughly \(2^{66}\) bits transferable in
237.78 days at 320 GB/s. A compact scalar computation
could avoid that sweep. Setup, all 23 adaptive
answers and candidate recovery must fit the same
budget after the 75-day reserve, 1 ms per raw slot,
one proof and one independent replay costing
25.721604 days each. No training or inference is used.
The direct projection remains 308,334–337,421 T4-years
for 50%. The single-output model, divisor statistics
and execution rates have no target validation.
[Proof and price](quadratic_line_power.md) ·
[Full-length schedule](quadratic_line_rank.md)

Run from the project directory.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_visible.py
~~~

Of the previous 1,406 miniature survivors, 222 were
prime and 974 composite with every prime divisor
above 127. Direct factorization and unitary parity
agreed on all candidates, with no proper prime powers.
The counts of prime–rough-composite pairs in the
same exponent, sign and index class were 60,306,
14,956 and 3,605 at periods 1, 4 and 16 respectively.
At \(k=14,\sigma=-1\), indices 33 and 1 give the
prime 239271753003317249 and the composite
\(211902191550085121=383\cdot3313\cdot166999525999\).
Both visible lists through 127 consist of 1.

The lower polynomial passed all 1,089 hit-count
pairs. Omitting the final term violated 30. Direct
enumeration of 15,015 residues on primes
3, 5, 7, 11, 13 agreed with the predicted complete
sum 3,880 and all 12 shorter endpoint checks.
The one-core M4 replay used 1.48 CPU seconds,
1.58 wall seconds and 59,850,752 bytes peak.
A pilot used 1.50 CPU seconds. An [independent
replay](quadratic_line_isolation.md) using trial
primes, direct substitution and rational logarithm
bounds reproduced both lower fractions and gives
over 0.03139642 at the actual minimum forced length.
Together the four roots give more than \(2^{175}\)
hidden composites in each class containing a prime.
