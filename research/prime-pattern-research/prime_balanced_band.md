# A balanced prime divisor in the binary family

## Protocol before the finite controls · December 21, 2026

Take the [binary plus block](overlap.md#an-explicit-budget-for-a-working-evaluator)
with \(s=166096404,\ M=2^s,\ N=Mk+1\) and uniformly
distributed odd k in \([M/2,M)\). A potential early
screen via a vanishing symbol might benefit from a
prime divisor near the square root of N. Count all
such events for \(M/2^{80}\le p\le 2^{80}M\), even
if they do not lead to a vanishing symbol. Require
probability below \(5\cdot10^{-5}\). Separately
bound the joint event of a hit and passing the
common sieve through \(2^{26}\). Target below
\(2.7\cdot10^{-7}\) in raw probability. Charge
zero screening cost for this ceiling.

Use the inverse box bound at a power of two and a
Selberg square on the possible prime. Split each
octave into \(2^{20}\) rectangles on paper only.
Control the other coordinate by an upper Bonferroni
sieve after imposing the prime weight. Check both
rounding budgets, the contribution of long intervals
and the exact cost of conditioning on supply.

At s from 6 to 10 use the narrower band \([M/4,4M)\),
four subintervals per octave, prime-weight cutoff 7
and cofactor trial sieve through 7. Use order two
as an upper bound and the full order three as a
second check. Compare every scaled inverse count to
a direct list of integer pairs. Include noncoprime
odd divisibility conditions, wrapped intervals and
rejection of pairs from the wrong multiplier parity.
Compare the square expansion to direct weights and
the true counts to separate trial division on each row.
Require containment, both pointwise majorizations,
the ideal main term and the discrepancy inequalities.
No extrapolation of the small frequencies, fitted
predictor, accelerator or cloud work. Keep the test
under one low-priority local CPU second.

## Result on the target population

The raw chance of any prime divisor in the stated band
is below **0.000003853380**. The joint probability of
such a divisor and passing trial division through
\(2^{26}\) is below **0.000000262416**. Both are
upper bounds over the original \(M/4\) multipliers.
They require no assumption on prime density, on a
base used in a test or on independence of factors.

Take the [fixed-volume comparison](prime_early_equality.md#matched-cost-and-probability-of-saving-time)
with 100 million raw positions in one randomly translated
block. The preceding joint bound gives at most 26.242
expected affected positions before conditioning. Grant
arbitrary selection of 4,972,340 survivors from the block
and condition on sufficient supply, of probability
above .999319. The expected fraction affected is at most
.000005281095. At equal discovery odds this saves at most
**1.877161 T4-years** on the 355,449.208789 T4-year binary
plus projection, even with free exact early rejection
of every affected row before the first power operation.
This is at most .00052811% or 1.000005282×. The final
deterministic proof and independent replay retain their
original charges. No timing or actual saving is inferred.

## Uniform box count for two divisibility conditions

Write \(Q=2M=2^n,\ n=s+1\). In intervals of consecutive
integers for p and f of lengths U and V, both at most
\(2^{81}M\), impose
\[
 pf\equiv M+1\bmod Q,\qquad r\mid p,\qquad d\mid f .
\]
Here d and r are arbitrary positive odd integers. They
may share primes. Substituting \(p=rx,\ f=dy\) gives
two intervals of lengths \(U/r+O(1), V/d+O(1)\) with
each absolute error below one, and \(xy\equiv c\bmod Q\)
for the odd \(c=(M+1)/(rd)\bmod Q\).
The number satisfies
\[
 \left|C_{r,d}-\frac{UV}{4Mrd}\right|<2^{s/2+70}.
\]

For two intervals of lengths at most Q use the
[binary inverse estimate](quadratic.md#divisors-with-a-specified-set-of-symbols).
Multiplying the inverse argument by an odd c preserves
the common power of two in a frequency pair. In detail,
complete the two intervals by Fourier inversion. The
joint zero gives the product of lengths divided by
\(2Q\). For all other pairs \(u,v\), put
\(g=\gcd(u,v,Q)\). The complete sum with phase
\(ux+vc/x\bmod Q\) over odd x is bounded by
\(8\sqrt{Qg}\). Indeed, after removing g and writing
\(Q/g=2^a\), split x into its low \(\lceil a/2\rceil\)
bits and a multiple of \(2^{\lceil a/2\rceil}\).
The high sum vanishes unless
\((u/g)x^2\equiv vc/g\bmod 2^{\lfloor a/2\rfloor}\).
For \(a\ge2\) both coefficients must then be odd.
There are at most four square roots at the smaller
modulus and at most two lifts of each. The case \(a=1\)
is immediate.

For an interval the normalized zero Fourier coefficient
is at most one. Summing the geometric bound
\(1/(2\min(u,Q-u))\) over nonzero u divisible by
\(2^j\) gives at most \(n/2^j\). Majorizing
\(\sqrt g\) by the sum of \(2^{j/2}\) over common
powers, the remaining weight is at most
\[
 \sum_{j\ge0}2^{j/2}(2n/2^j+n^2/4^j)<10n^2 .
\]
Thus the error on the two remainders is at most
\(80n^2\sqrt Q\). Remove complete periods separately
on each side. Two complete periods give exactly \(Q/2\)
pairs. One period against a remainder counts its odd
entries, with error at most one half. These cross terms
and replacing the scaled lengths by \(U/r,V/d\) together
cost below \(2^{84}\). The claimed bound follows since
\(n<2^{28}\).

## Applying the two upper sieves

Use the [Selberg square](quadratic_line_cells.md#numerator)
on odd squarefree \(a\le Z=2^z,\ z=s/4-2048=41522053\),
with \(h(a)=1/a,\ g(a)=1/\varphi(a)\). Write
\[
 G=\sum_{a\le Z}g(a),\qquad
 \lambda_a=\mu(a)a g(a)
 \frac{\sum_{b\le Z/a,\ (a,b)=1}g(b)}G
\]
on this support. Including every b times every divisor
of a in G shows \(|\lambda_a|\le1\). The square of
\(\sum_{a\mid p}\lambda_a\) equals one at every prime
in our band, as all exceed Z. Its ideal density is
\[
 \sum_{a,b}\frac{\lambda_a\lambda_b}{[a,b]}
 =\sum_l\varphi(l)\left(\sum_{l\mid a}\lambda_a/a\right)^2
 =1/G .
\]
The middle equality follows by expanding the gcd over
common divisors. In the inner sum, grouping products of
a with its coprime b leaves only product l by Möbius
cancellation. Grouping odd integers through Z by radical
gives \(G\ge \sum_{j\le Z,\ j\ {\rm odd}}1/j\ge
\frac12\ln Z\), since the full reciprocal mass at a
squarefree radical a is \(1/\varphi(a)\).

For the joint result multiply the square by the
order-128 Bonferroni upper weight on f for odd trial
primes through \(2^{26}\). It is nonnegative and
majorizes trial survival. Its [ideal density](prime_early_equality.md#a-centered-moment-after-the-common-sieve)
is below \(.068+19^{129}/129!<.0681\). The square
contributes at most \(Z^2\) terms with \(r=[a,b]\).
The second sieve contributes at most \(2^{3328}\)
terms indexed by d, by padding a sorted list of
128 trial primes with zeros. Apply the box count
**after** expanding both weights. The main term
separates even when r and d share primes. Per box
it is at most \(UV/(4MG)\) for the raw result and
.0681 times that for the joint result.

## Summing the actual band

For \(P=2^j,\ s-80\le j<s+80\), divide \([P,2P)\)
into \(q=2^{20}\) equal subintervals
\([A,C)=[iP/q,(i+1)P/q)\) for \(q\le i<2q\).
The excluded right endpoint of the full band is
a power of two. For \(p\in[A,C)\) and \(N=pf\)
the cofactor lies in
\[
 [\lfloor M^2/(2C)\rfloor,\ \lceil M^2/A\rceil)
\]
by \(M^2/2<N<M^2\). The odd k condition implies
the required congruence modulo Q. Every qualifying
row gives at least one counted pair, with any
duplicates increasing the upper bound.

The sum of \(UV/M^2\) for each octave is at most
\[
 \sum_{i=q}^{2q-1}\left(\frac1i-\frac1{2(i+1)}\right)
 +\frac{2P}{M^2}
 \le \frac{\ln2}2+\frac1{2q}+\frac{2P}{M^2}.
\]
For the last step use the integral bound starting
at q after separating \(1/q\), and
\(\ln(1-1/(2q))\le-1/(2q)\). Divide the pair count
by \(M/4\), use \(1/G\le2/(z\ln2)\), and sum.
The main raw fraction is bounded by
\[
 \frac{160}{z}\left(1+\frac1{.69 q}\right)+2^{-1000}.
\]
The tiny last term covers the geometric sum of
endpoint rounding. For the joint count multiply
the main bound by .0681. For either count the
total additional box discrepancy after normalizing
is bounded by
\[
 2^{28+2z+3328+s/2+70-(s-2)}=2^{-668}.
\]
This proof uses the upper weights as a counting
argument. No target-size sieve is required.

## Reproduction and controls

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_balanced_band.py
~~~

The [exact checker](prime_balanced_band.py) compared
4,480 inverse counts to direct enumeration. Of these,
258 positive boxes had \(\gcd(r,d)>1\). Five original
boxes exceeded one full period in a coordinate.
The congruence modulo M alone included 974 pairs
of the wrong parity alongside 847 correct pairs in
the enlarged boxes. In all 80 boxes the order-two
and full sieve expansions matched the direct weights.
The ideal Selberg identity and the discrepancy
envelopes passed. Separate trial enumeration confirmed
the following incidences, counting prime divisors
separately when a row has more than one.

| s | Prime incidences | Passing trial sieve through 7 |
| ---: | ---: | ---: |
| 6 | 14 | 9 |
| 7 | 13 | 5 |
| 8 | 31 | 21 |
| 9 | 59 | 27 |
| 10 | 108 | 60 |
| Total | 225 | 122 |

One priority-19 Apple M4 thread used .25 CPU seconds,
.29 elapsed and peak 17,940,480 resident bytes. No
GPU or cloud work. Outside this band a different
estimate is needed to price the full early screen.
