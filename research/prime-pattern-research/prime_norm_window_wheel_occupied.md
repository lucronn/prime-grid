# Skipping empty ranks and stopping at two sites

## Protocol · 2026-12-20

Keep the [wide progression](prime_norm_window_wheel_extension.md)
with the full wheel through 105,250,000, no prior exclusions and
no more than 256 independent starts of up to 262,144 ranks each,
at most \(2^{24}\) slots. Retain the
[previous site budgets](prime_norm_window_wheel_sitecost.md)
and execution assumptions. Compare the whole site stream with
a stream that advances to the next occupied rank, then stops
reading at two distinct signed sites. A singleton needs a
certificate of exhaustion, and so does an empty suffix. Compare
against scanning each rank and against finding the occupied
leaves by interval emptiness. Price the calls in addition to
the number of sites, including a final empty call when needed.

Predict an unconditional occupied fraction below .001 and
a joint fraction below \(10^{-6}\) at any two distinct ranks.
Use the even valuation condition at inert primes and test
an elementary convolution with the character of discriminant
\(-8\), plus a one- or two-root Selberg bound. Keep all boundary
and wheel errors. Also price a sharper marginal only if
independently established under the same GRH assumption as the
prime counts. Test actual signed sites against divisor counts
and compare jumps, singleton recovery and empty ranges with
exhaustive scans at small widths. Exercise a lost sign, skipped
square exception, missing second hit and wrong pair density.
Verify the sieve quadratic form and an independent-start
moment tail on finite laws with within-start dependence.
Reject any false certificates or invalid probability bound.

Compare Markov, second-moment and one-sided variance caps
at .50 net for the original 35 starts, the previous stopped
winner and its same grid of equal lengths. Charge the entire
scheduled setup and slot count, proof and independent replay
including the reserve. Quote allowances per jump and for a
reader testing intervals. Compare time at one second per
returned site and explicitly charge the missing searches.
Do not credit an oracle as a speedup. Use tiny low-priority
single-thread arithmetic, no target draw, production sieve,
predictive holdout, GPU or cloud.

### Refinement before numerical tests

The prime-researcher suggested grouping several two-root
sums by the union of their primes and bounding the elementary
convolution on consecutive thirds. Use a **product cutoff**
on the grouped sums, retaining the entire log simplex.
For even orders through 16 bound joint probabilities,
odd factorial moments by Cauchy, and the centered moments
of sums by independence of starts. Try shifted powers of
orders 4 through 16 by twos with shifts from 0 through
4 standard deviations at half steps. Verify the preceding
cap for each winner. For a second check use exact small
laws and test whether the product cutoff gives strict
improvements over equal boxes and permits repeated primes.
Count a query that both finds the least nonempty rank in a
suffix and returns its first site, and a separate search for
another site on the same rank. For the interval alternative
use a binary partition followed by a two-site test at a
positive leaf. Price every visited node. Require the suffix
of the start to be certified or an explicit abort on overflow.

## Result

A **2,864 occupied rank** cap suffices on 157 independent
starts of 32,768 positions each under Dirichlet GRH. The
net lower probability after overflow is **.5000481220**
if all charged work finishes. This allows 5,885 searches,
including empty suffixes and checks for a second site, at
3,285.54 seconds each. With interval emptiness instead,
70,035 tests and leaf reads fit at 276.08 seconds apiece.
These are break-even costs. A physical implementation of
either primitive in this budget remains open.

The [earlier two-site test](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryoccupied.md)
treated other forms and a different sampling law. Here a
scalar sieve bounds the dependence between ranks on the
new wide line. Its joint bounds do not assume GRH.

## The two searches

Write \(r=166096404,\ X=2^{2r},\ D=2^{110730965},\ A=D/4\)
and \(Q=105250000\). The odd integer \(M\) has radical
\(W=\prod_{5\le p\le Q}p\) over primes and lies in
\([2^s,(1+2^{-22})2^s)\), \(s=221461820\). One independent
start is a uniform \(u\in[0,M)\) with \(N_0\) prime to \(W\).
There are \(M/B\) starts with \(B=W/\varphi(W)<11\). Use
\[
 N_i=X+1+D(3+18(u+iM)),\quad t_i=(N_i-17)/72,\qquad
 F(x,z)=2x^2+x+9z^2-2z.
\]
The occupied ranks have \(F(x,z)=t_i\) for at least one
integer pair. All sites lie in the original energy clips.
By [the signed correspondence](prime_norm_window_thinning.md),
\(N_i=9(4x+1)^2+8(9z-1)^2\) and the number of sites equals
\((1*\chi)(N_i)/2\), with \(\chi=\chi_{-8}\). Each prime
has one site. A second different site proves compositeness.
A sole site gives an odd mark, subject to the earlier false
mark debit and a deterministic final proof.

Ask for the least occupied rank in the remaining suffix
and its least signed \(z\), or certify emptiness. On that
rank ask for a site with a larger \(z\), or certify that
there is none. Two different \(x\)'s cannot give the same
\(2x^2+x\) since their difference quotient is odd. These
two replies therefore distinguish every singleton. Skip
to the next rank on a second site. Stop on the first
singleton. For at most \(C\) occupied ranks over \(g\)
starts this costs at most \(2C+g\) calls. Abort before
exceeding the cap, even on an unfinished certificate.

An alternative tests nonemptiness at each root, then at
both children of every positive nonsingleton interval,
bisecting into lengths differing by at most one.
At each occupied leaf ask for up to two sites with
exhaustion at one. At depth \(d\) at most \(C\)
internal nodes are positive and at most \(2^d\) nodes
per tree of width \(n>2^d\) can still be internal.
The total call bound including leaf acquisition is
\[
 g+C+2\sum_{0\le d<\lceil\log_2\max n_j\rceil}
                 \min(C,2^d\#\{j:n_j>2^d\}).
\]
A direct reader can instead ask for two sites or exhaustion
at every rank. A cap on outputs alone cannot charge these
empty and uniqueness tests.

## An elementary joint bound

For \(k=1\) or even \(2\le k\le16\), fix any \(k\) distinct
ranks in one start. Put \(z=110728000,\ Z=2^z\).
At an inert prime \(Q<p\le Z\), occupancy forbids
\(p\parallel N_i\) for each chosen rank. Distinct ranks
give distinct roots modulo \(p\), since every prime of
\(18DM(i-j)\) is at most \(Q\). The union of these bad
events has density \(g_k(p)=k(p-1)/p^2\). Exact-one
divisibility is essential. A square of an inert prime
can occur on an occupied label.

On squarefree products of these primes take
\(h_k(p)=g_k(p)/(1-g_k(p))\), extending multiplicatively.
Write \(G_k(V)=\sum_{d\le V}h_k(d)\) on that support,
including 1. The [Selberg square](prime_norm_window_thinning.md)
uses
\[
 \lambda_d=\frac{\mu(d)}{g_k(d)G_k(Z)}
              \sum_{d\mid e,\ e\le Z}h_k(e).
\]
Its constant is one, \(|\lambda_d|\le1\), and the complete
period square has mean \(1/G_k(Z)\). Apply it before
conditioning, multiplying by the nonnegative degree-128
Bonferroni upper for wheel survival. Its complete-period
mean is at most \(1/B+3^{128}/128!\), since the wheel
has reciprocal prime sum at most \(\log B<3\).
The wheel and off-wheel factors separate by CRT.

In each lcm in the square replace each exact-one test
by \(1_{p\mid N_i}-1_{p^2\mid N_i}\). This leaves at most
\(2k\) signed congruences per prime. Each CRT term costs
at most one endpoint count. The sum of \((2k)^{\omega(d)}\)
through \(Z\) on squarefree indices is at most
\(Z(1+\log Z)^{2k-1}\) by counting ordered products of
\(2k\) integers. There are fewer than \(2^{2944}\) wheel
terms. After conditioning, the endpoint charge is at most
\[
 B\,2^{2944}Z^2(1+\log Z)^{4k-2}/M <2^{-450}.
\]
Together the two errors cost less than \(2^{-405}\).
The sieve is a probability proof and requires no scan to \(Z\).

### Lower bounds with a product cutoff

Set \(h=1*(\mu\chi)\) in Dirichlet convolution. Then
\(h*\chi=1,\ h(p^a)=1-\chi(p)\) for \(a\ge1\). The
partial sums of \(\chi\) from 1 lie in \([0,2]\) and
equal 1 up to just before 3. Summing \(h*\chi\)
through \(V\) therefore gives
\(\sum_{V/3<d\le V}h(d)\le V\), so
\(\sum_{d\le V}h(d)\le3V/2\). With
\(c=L(1,\chi)=\pi/(2\sqrt2)\), partial summation
bounds the harmonic character sum through \(y\ge1\)
above by \(c+2/y\). Thus
\[
 \log V\le\sum_{n\le V}1/n
 \le c\sum_{d\le V}h(d)/d+3 .
\]
The small Euler factors of \(h(d)/d\) multiply to
\(2B\Gamma\), where \(\Gamma=\prod_{p\mid W}(1-\chi(p)/p)\).
The factor 2 is from the prime 2, and 3 contributes one.
At a larger inert prime the positive powers sum to
\(2/(p-1)\). Group by the radical outside \(6W\).
For either \(a_p=h_2(p)\) or \(a_p=(1+h_1(p))^2-1\),
\[
     2/(p-1)\le a_p+4/(p-1)^2 .
\]
For example \(h_1(p)\ge(p-1)/p^2\), which suffices
in both cases. Expand this additive error independently
at each prime, drop the size restriction on its product
and charge at most \(e^{4/(Q-1)}\). The remaining
squarefree sum is bounded by \(G_2(V)\) or \(G_1(V)^2\)
respectively, grouping two inputs by their lcm. Hence
\[
 \min(G_2(V),G_1(V)^2)\ \ge
 \frac{(\log V-3)_+}{2cB\Gamma\, e^{4/(Q-1)}}.
\]

For \(k=2j\), group \(j\) two-root indices by their
lcm, retaining every tuple whose **product** is at most
\(Z\). At a prime with \(x=(p-1)/p^2\) their combined
local mass is at most
\[
      (1+h_2(p))^j-1=(1-2x)^{-j}-1\le h_{2j}(p)
\]
by Bernoulli's inequality. Overlapping prime support is
allowed. If \(a=2cB\Gamma e^{4/(Q-1)}\), the two-root
measure on log indices has cumulative mass at least
\((t-3)_+/a\) throughout \(0\le t\le\log Z\).
Replacing any one measure by \(dt/a\) above 3 can only
decrease the mass of the simplex by integrating the
other coordinates first. After all replacements,
\[
        G_{2j}(Z)\ \ge\ \frac{(\log Z-3j)^j}{j!\,a^j}.
\]
This gains \(j^j/j!\) over an equal box with the same
log budget. Use \(2cB\Gamma=3B\pi\Gamma/\sqrt{18}\)
and the [wheel census](prime_norm_window_wheel_sitecost.md).
The replay uses \(v\) equal to the upper bound on
\(a/(\log Z-24)\) plus \(10^{-23}\), covering the two
earlier errors even at \(j=8\). With outward display
rounding \(v<4.286553850\cdot10^{-7}\).
One occupied rank has probability at most \(\sqrt v
<.000654718\). Any \(2j\) prescribed distinct ranks
are jointly occupied with probability at most \(j!v^j\).
Neither estimate uses independence of ranks.

## From joint bounds to a charged search

Let \(K\) count occupied ranks in a start of length \(n\).
Write \(l\le E K/n\le m\). Use \(0,\sqrt v\) for the
elementary bound. The independent [two-character contour](prime_norm_window_wheel_density.md)
under Dirichlet GRH permits the tighter
\[
             l=.00042652323,\qquad m=.000426523282 .
\]
For falling factorials set \(f_a=E(K)_a\). Then
\(f_{2j}\le(n)_{2j}j!v^j\). For odd \(a\ge3\) use
\[
 f_a^2\le f_{a-1}(f_{a+1}+f_a)
\]
by Cauchy, expanding \((K)_{a-1}(K-a+1)^2\).
Take the positive quadratic root with the two even upper
bounds. Stirling numbers of the second kind convert to raw
moments. Subtract \((nl)^2\) from the second raw bound to
bound the variance. At higher even order \(a\), the raw
moment itself bounds the centered moment. Indeed for \(x\ge0\)
and \(b=E K\),
\(x^a-(x-b)^a\ge b^{a-1}(x-b)\), checked on either side
of \(b\). For odd orders at least three use the geometric
mean of the adjacent centered bounds. The first centered
moment vanishes exactly.

Over independent starts multiply the exponential generating
polynomials of these bounds through degree 16. Absolute
upper bounds on each coefficient follow by independence,
despite any dependence inside one start. Let \(S\) denote
total occupancy, \(E_+=m\sum n_j\), and \(V\) the resulting
variance upper. For an even order \(d\) and \(a\ge0\), use
\[
   \Pr(S>C)\le
   \frac{E(S-E S+a\sqrt V)^d}
        {(C+1-E_++a\sqrt V)^d},\qquad C+1>E_+.
\]
The numerator is bounded with the polynomial and the
positive binomial expansion. The comparison includes the
first raw moment, raw second moment and Cantelli. The
higher-order grid uses half steps through four. The
reported cap is verified with 65-digit arithmetic, a
\(10^{-38}\) probability cushion and the preceding cap
under the chosen inequality. A floating grid identifies
candidate designs, without a global optimality claim.

### Charged costs at 50 percent

Keep \(p_-=14288242377/10^{17}\),
\(p_+=14288242912/10^{17}\). The prime rate and pair
bound give per-start credit
\[
 q_n=n(1-10^{-6})p_- -12.000099\binom n2p_+^2 .
\]
This step uses Dirichlet GRH in **both** price comparisons.
The net before overflow is
\[
 U=1-\prod_j(1-q_{n_j})-.002002
                 -N p_+/2^{23}-2^{-59}-2^{-259}
\]
for \(N=\sum n_j\). Debit the full probability of exceeding
the cap even on a losing path. The actual reader can stop
earlier. Repeated independent starts are allowed, with more
than \(2^{221461793}\) prime choices per rank under GRH.
No historical exclusions enter. The earlier execution,
false-mark, proof guard, input rejection and digit charges
cover this draw. Pay 75 reserve days, 4,999,094.86 projected
T4 seconds total for the base-3 primary and independent
base-6 replay, one CPU second, .0010003 seconds per slot
and an assumed 4,700 per start. Every other cost including
input movement, finding empty runs, checking uniqueness,
transfers, decoding, records and retries has to fit the
remaining annual allowance.

| Schedule | Marginal | First | Second | Cantelli | Best cap | Net after cap |
|---|---|---:|---:|---:|---:|---:|
| Original 35 | Elementary | 46,521 | 16,473 | 8,294 | 7,657 | .50015000 |
| Original 35 | GRH | 30,307 | 10,787 | 5,686 | 5,247 | .50023312 |
| 256 × 65,536 | Elementary | 27,812 | 17,513 | 11,843 | 11,842 | .50074722 |
| 256 × 65,536 | GRH | 18,118 | 11,417 | 7,808 | 7,808 | .50001018 |
| 157 × 32,768 | Elementary | 361,428 | 35,007 | 6,203 | 4,219 | .50004348 |
| 157 × 32,768 | GRH | 235,456 | 22,833 | 4,351 | 2,864 | .50004812 |

The original 35 lengths are 32 of 262,144, one of 131,072
and two of 65,536. The equal-width comparison takes widths
32,768 through 262,144 by 8,192 and up to 256 starts with
\(N\le2^{24}\). On the best jump price found, the 157
starts require at most 4,346,190,023 random input bytes
for 5,144,576 positions. Their pre-cap net is .50931926955
and the mean occupancy upper is 2,194.282. Order ten
at shift .5 gives the cap of 2,864. With 19,335,458.01
seconds remaining, a rank-by-rank two-site reader would
have 3.7584 seconds per rank. A suffix reader would
have 3,285.54 seconds per call, and a binary interval
reader 276.08 seconds. The elementary occupancy route
on the same draw allows 8,595 suffix and second-site
calls at 2,249.61 seconds each.

For a matched comparison on the prior 256-start plan,
the [earlier stopped cap](prime_norm_window_wheel_sitecost.md)
is 16,840,657 sites. The jump cap now costs at most
15,872 calls, including 256 possible terminal calls.
At one assumed second per returned site or empty search
the charged calendar falls from .93605772 to .40291246
years, saving 56.96% or 2.3232×. On the original 35
starts the matching figures are 1.82261481 and
.36957114 years, saving 79.72% or 4.9317×. These are
comparisons of sufficient budgets under a hypothetical
unit price. With a single visit to every rank instead,
the 157-start reader needs 5,144,576 priced visits.
The [direct projection](prime_norm_window_reciprocal.md)
remains about 138,222 years for .50 on one T4 plus
one concurrent M4 thread.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_wheel_occupied.py
~~~

The [replay](prime_norm_window_wheel_occupied.py) checked
1,000 convolution endpoints, 12 exact Selberg forms,
4,932 pointwise squares and 240 shifted tail comparisons.
All nine small product cutoffs strictly improved on
equal boxes, including 175 repeated-prime tuples. False
independence changed 27 root densities. The 384 streams
cover 3,000 ranks with 2,853 sites on 2,006 occupied
ranks. All 1,247 primes were singletons. There were 35
composite singletons. A missing second site gave 724
false uniqueness reports, losing negative coordinates
emptied 1,307 occupied ranks and 36 occupied ranks had
an inert square divisor. The miniatures are structural
controls only. One low-priority M4 run took .55 CPU
and .61 wall seconds, peak RSS 19,529,728 bytes.

The independent [exponential stopping calculation](prime_norm_window_wheel_density.md)
improves the two older fixed schedules further. A measured
[rank elimination procedure](prime_norm_window_wheel_jumps.md)
still needs an unaffordable traversal of vertical classes.
The next test is to change the start law so two ranks have
independent flags while retaining one affine modular equation,
then check the work required to decode the ranks in bulk.
