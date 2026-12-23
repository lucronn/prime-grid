# Canceling the missing prime-power hits in a whole interval

## Protocol before checking · December 21, 2026

The [small-residue recurrence bound](gfn_theta_line_shared.md)
charges a full primitive period at \(p^2\) for a simple
hit. Test whether this cost survives regrouping *all*
unitary pairs by the radicals of their two sides.
The smaller radical r should be a squarefree divisor
of N and satisfy \(r^2<\operatorname{rad}(N)\).
Check bijectivity, zero and endpoint conventions,
and failed cases for orienting directly by N.

Use \(X=2^{222212}\), the same uniform start and
5,420,000 slots. Seek a bound below \(2^{-30000}\)
on even one input with radical at most \(X^2\) by
weighting multiplicities with exponent \(1/16384\).
Require this bound before identifying the low part by
squarefree divisor hits without knowing the radical.
Prove the new partial count has stationary binary order
at most \(X^2\), then test whether primes in the
upper half force exponential order even with **all**
composite squarefree terms in the low part. Charge
any discarded event and leave the complementary high
part explicit.

Test every odd nonsquare below 5,000 with a separate
enumeration of coprime pairs, transferring to
5,001 through 9,999. Include prime powers. Compare
several whole low polynomials including composite
moduli with a binary Hankel check. Include an explicit
repeated-prime cancellation and challenge the
hypothesis that the low part can replace the full
answer. Target .6 M4 CPU seconds with no GPU, cloud or
physical prime labels.

## An exact regrouping

For \(N>1\), let \(R=\operatorname{rad}(N)\) be the
product of its distinct prime divisors. Each unordered
coprime pair \(ab=N\) corresponds to the unordered
pair \(rs=R\) of the two radicals. Indeed each prime
power in N must be assigned as a whole to one side.
Conversely the two supports prescribe those assignments.
There is no tie at \(\sqrt R\). Counting these pairs
gives \(2^{\omega(N)-1}\), which on the
[physical progression](gfn_theta_line_lift.md#the-short-and-the-unbalanced-branches)
is the exact prime bit modulo two. The
[previous mod-three argument](quadratic_heath.md#a-bilinear-term-survives)
uses either character class of all squarefree divisors.
Here the orientation by size of the radical permits
an initial segment containing **both** classes.

Write \(L_X(N)=\sum_{r\le X}\mu^2(r)[r\mid N]\).
Let A count the unordered pairs of radicals with
both above X, and B count those with both at most X.
Then as integers
\[
                2^{\omega(N)-1}=L_X(N)+A-B.
\]
A mixed pair enters just once in the low sum, a large
pair zero times and a small pair twice. This identity
holds for every N. If \(R>X^2\) then \(B=0\). Even when
B vanishes the large pairs still need to be counted.

For example, all of \(5^a\cdot7\) for positive a have
the radical pair \(\{5,7\}\). The actual smaller factor
changes from five to seven, yet the hit at five in
\(L_5\) persists, because the five side now contains
the whole power. In general
\[
   \sum_{a\ge1}[p^a\mid N][p\nmid N/p^a]=[p\mid N],
\]
where division is only taken on divisible terms.
This is why a missing lift no longer costs a
\(p^2\)-period in the low sum. The transformation
changes which part of the total is being evaluated.

## Uniform risk of a double-small pair

Use \(X=2^{222212},\ \epsilon=1/16384\). For fixed
\(R\le X^2\) supported on primes exceeding \(2^{26}\),
the number of integers below \(2^{332192835}\) with
this radical is bounded by the positive series
\[
   2^{332192835\epsilon}
   \prod_{p\mid R}\sum_{a\ge1}p^{-a\epsilon}
        =2^{332192835\epsilon}\prod_{p\mid R}(p^\epsilon-1)^{-1}.
\]
Each admissible integer contributes weight above one
after scaling. The leading exponent is below 20,276.
There are at most 17,093 primes in the product and
\(p^\epsilon-1>26\cdot.693/16384>2^{-10}\).
Summing over all possible R gives fewer than
\(2^{20276+170930+444424}=2^{635630}\) integers.
Across the [narrower J panel](gfn_theta_line_signature.md#a-shorter-common-table)
every start and slot pair gives a different integer.
With over \(2^{666639}\) starts, the chance of even
one such input in the whole random panel is below
**\(2^{-31009}\)**. This is an unconditional count
over successful uniform sampling. It charges every
query jointly without a further factor of 5,420,000.
For a rule dropping B charge this extra debit, or
retain B for deterministic equality. Always check
a nominated integer by the independent proof path.

## What still costs an exponential recurrence

Let \(H=F(w_0+6i)\) and fix any h distinct slots of a
single panel. The XOR of \(L_X\) on those slots has
stationary binary recurrence order at most
\(S=\sum_{r\le X}r<X^2\). Each contributing squarefree
r is coprime to \(6F\), with all prime factors above
the wheel. It gives one class per slot modulo r,
including the constant for \(r=1\). A product of
the corresponding shift polynomials \(E^r-1\)
annihilates the sum. The remaining moduli contribute
zero. No primitive prime-square frequencies survive
in this calculation.

For every prime \(X/2<p\le X\), only \(r=p\) can
contribute any nontrivial p-th frequency. The h
positions are distinct modulo p. Their binary signal
has shift rank at least \(\lceil p/h\rceil\), since
a basis of shifts must cover p positions and each
shift covers just h. The shift is diagonalizable on
odd periods. Discard at most one constant frequency.
Summing the [upper-half prime count](gfn_theta_line_shared.md#scalar-prefixes-and-the-limit-of-the-obstruction)
gives an order at least
\[
 \sum_{X/2<p\le X}(\lceil p/h\rceil-1)>2^{444380}.
\]
In fact \(p>2^{222211}, h<2^{23}\), so each term
exceeds \(2^{222187}\) and the prime count exceeds
\(2^{222193}\). The physical W exceeds twice S, so
any smaller finite recurrence would propagate to
the infinite sequence by the same annihilator applied
to its residual. The period must include every one of
these primes, since each has a nonconstant contribution.

These ranks describe \(L_X\) itself across starts.
The restricted [simple-prime subtotal](gfn_theta_line_shared.md)
had order above \(2^{666592}\). This smaller upper
bound for the regrouped sum shows why such a lower
bound on one part cannot automatically be charged
to the final answer. Neither computation supplies
the cost of A, or a single-start runtime lower bound.

## Results and next test

The [checker](gfn_theta_line_radical.py) compared
2,465 odd nonsquares on development and 2,485 on
transfer with literal coprime pairs. All exact identities
passed, including ten proper prime powers counted as
one. The physical shift excludes that ambiguity.
The smaller radical reversed the ordinary ordering
139 and 158 times. Replacing \(\sqrt R\) by \(\sqrt N\)
in the squarefree count gave 195 and 174 parity errors.
At the three cuts 5, 11 and 23 there were 1,811 and
2,374 mismatches on dropping A even after requiring
\(R>X^2\). These are comparisons across multiple cuts.

| X | Squarefree moduli | Guaranteed by upper-half frequencies in controls | Full ranks at h = 1, 2 | Sum of included periods |
| ---: | ---: | ---: | ---: | ---: |
| 35 | 11 | 98 | 161, 160 | 191 |
| 43 | 14 | 198 | 278, 278 | 312 |
| 55 | 17 | 274 | 411, 410 | 467 |

Every control included 35 and used direct divisor
indicators at all starts, then a polynomial shift
annihilator, primitive-root gcds and a Hankel matrix.
The independent hand review confirmed the radical
exception and finite rank bounds.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_radical.py
~~~

One M4 thread used .10 CPU / .11 elapsed seconds,
peak 18,579,456 bytes. No GPU, cloud, learning or
physical primality labels. Retaining A and B gives
the [previous exact model and price](gfn_theta_line_signature.md#price-controls-and-scope).
Dropping B alone costs at most the extra debit above
and changes none of the displayed floors. No reader
meets that price. Next test how the low linear order
changes when several radical cutoffs are combined,
retaining the cost of the unresolved pair counts
between cutoffs.
