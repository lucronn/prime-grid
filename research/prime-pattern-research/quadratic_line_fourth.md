# A binary fourth-power marker and its theta representation

## Protocol · 2026-12-18

Follow the [ordinary triple experiment](quadratic_line_cubes.md)
on its original long line. Compare the prime bit with
\(\tau_4(N)/4\bmod2\) for nonsquare \(N\), where
\(\tau_4\) counts ordered quadruples with product \(N\).
The [real ideal study](quadratic_line_content_theta.md)
investigates a separate evaluator. Here test the following.

1. Check whether a square gcd in \(x<y,\ xy=N\)
   gives the same bit. Determine all exceptional exponent
   patterns, and bound the probability of any error using
   fourth powers. At a prime dividing \(A\) distinguish
   valuation one from all higher valuations. Use the
   order of two and the established wheel. Test a
   proposed strengthening by bounding any primes whose
   square divides \(A\). Charge the whole sample on error.
2. Compare the positive representations
   \(x^2+8y^2=N\), counting all, primitive, and those
   with square content. Test the equivalence to unweighted
   dilations and to the single parity for odd \(y\).
   Determine the effect of inert factors, imprimitive input
   coordinates and their parity rule. Test whether one
   fixed list of ordinary binary theta coefficients, even
   with congruence filters, can implement the correction.
   Seek simultaneous collisions using two primes inert in
   all the definite forms. State which input limitations
   of the finite line this argument respects.
3. Use the exact two-prime exponent grid on \(2,5\)
   through exponent 12, and all \(7,17,23\) exponents
   through four. Use the prior 2,720 quartic inputs and
   the [192 long-line controls](quadratic_line_cubes.py).
   Check the four-factor identity there by local
   allocations and actual divisor pairs. For positive
   sums enumerate all \(7\bmod8\) coordinates \(A<256\)
   and positive \(d=0\bmod8\) with positive nonsquare
   \(N=A^2-2d^2\). Also use the seven coefficient-only
   toy progressions of [the direct study](quadratic_line_triple_sum.py)
   wherever the norm is \(1\bmod8\). Include
   deliberately planted square and fourth powers.
   Demand an explicit failure of an unrestricted odd-\(y\)
   assumption and of discarding imprimitive positive
   representations. Use forms \(x^2+y^2,x^2+2y^2,x^2+8y^2\)
   with sign and coordinate residues modulo eight for
   the simultaneous collisions. Verify by direct enumeration.
4. Compute an actual wrapped coefficient on the even-\(d\)
   toy progressions from the line coefficients only.
   Include odd-\(y\) projections, all \(y\), the literal
   square-content rule and explicit odd dilations. Test
   the cost of acquiring the parity, counting even terms
   which miss every sampled position. Compare the expense
   of the power correction with its effect on the true
   and false marks, and price the uncorrected alternative
   separately if it has a bound.
5. Use \(W=2^{23}\), the global mean band 1.10–1.30,
   independent uniform odd-affine draws, one candidate
   proof and replay. Derive a 23-bit parity procedure if
   possible. Compare three, four and more blocks and solve
   for how few raw positions suffice with 23 calls.
   Check a 22-bit converse, price the same T4 scenarios
   as for triples, and separate the conditional schedule
   from the price of a working algorithm.

No target powers, GPU, cloud expenditure or new prediction
sets. Use prior wheel estimates and a single low-priority
core. These are arithmetic tests with exact outcomes.

### Refinement before the full replay

For any incorrect mark write \(N=p^r w^4\),
\(r=1,3\). Compare a bound on **all** fourth
powers with a sharper bound on these particular
hits. At \(r=3\) use the unique cube root at
the dyadic modulus for fixed \(w\). At \(r=1\),
charge \(w\le2^{100}\) using the conditional
prime sieve on the progression defined by each
root. For larger \(w\), test the two cases of a
prime above this cutoff and a divisor between the
cutoff and its square. Include endpoints and
allow \(p\mid w\). For the prime-order estimate
sum reciprocal squares over the seven nontrivial
orders with \(q>2^{26}\), test the effect of
requiring \(q^2\mid A\), and use the smaller
valid upper bound. Replay fourth lifts through
prime 19 at \(A=1,q,q^2,q^3\). Compare the
two cofactor tests and their incorrect versions.

On positive representations test the predicted
sign \((-2/(A/g))\) with \(g=(A,d)\) when
\(A=7\bmod8,\ 8\mid d\) and all prime divisors
split for two. At the even toy slopes also keep
the cases of \(v_2(d)=1\) where only the
all-\(y\) identity is proposed. Include a second
set of toy parameters \(Z=8\), same heights, with
\(t_0\) solving the corresponding modulo-nine
equation and the range enlarged to \(d<A/2\).
Omit empty instances. At the planted examples
test \(17\cdot7^e\) for \(e=2,4\) and a second
inert prime 23, comparing all three definite
forms before and after scaling by \(7\cdot23\).
Also check the nonzero total orientation by the
quadratic character modulo three on every 3-unit
in the two fixed data sets having residue two.

An exploratory equal-length cap calculation
suggests about 6.13 million slots at depth 23.
For each number of independent blocks from 3
through 24 determine the smallest total using
balanced lengths below each capacity, validating
on every small capped partition. Test the broad
and narrow endpoints, and compare false-hit
budgets \(0,.0005,.005,.01\) per \(W\) with
the fourth-power certificate. Full-capacity
and reduced schedules are separate alternatives.

### Acquisition refinement before the section replay

The prime-researcher has an ordinary pair bound
of .000387 per \(W\) after retuning the exponent
to 55,365,475 and using the actual split wheel bit
length. Compare a direct positive dyadic section
with both literal evaluators on the same six lines.
Use the signed \(x=1\bmod4\) lift in the
[real section replay](quadratic_line_content_theta.md)
with \(2y^2\) replaced by \(-8y^2\). Test the
ordinary projection with odd \(y\) only, and
all \(y\) with a terminal square-content check
on the recovered points. Include a bad constant
lift on all sections through precision parameter
five. Test the exact factor \(3\mid x,\ y=\pm4\bmod9\)
at \(N=2\bmod9\). Require a correct nonzero
prime parity and count every discarded prefix
and reconstruction. No candidate factors may
enter this stage. Use the same query optimization
for the .000387 allowance.

### Further sign and cofactor tests

The prime-researcher proposes the more general
sign \((-1)^{(N-1)/8}(2/h)(-2/(A/g))\),
where \(g=(A,d)\), \(h=(x,y)\). Compare all
odd \(A<128\), positive even \(d\), positive
nonsquare \(N\), and every \(x^2+8y^2=N\).
Delete each factor or gcd reduction in turn.
For \(N=p^r w^4,\ r=1,3\) verify the power
reconstruction directly on synthetic marked
examples whenever the base fits the modulus.
Test \(G=2^{13}\) and both exponents. Include
a hidden factor shared by \(p\) and \(w\).

## An exact bit from the fourth divisor function

For nonsquare \(N\), set \(T(N)=\tau_4(N)/4\bmod2\).
The local counts \(\binom{e+3}3\) are divisible
by four at odd \(e\), and after division are odd
exactly for \(e=1,3\bmod8\). At even \(e\) the
count is odd exactly for \(4\mid e\), by the factors
\((e+1)(e+2)(e+3)/6\). Consequently \(T=1\)
exactly when there is one exponent in \(1,3\bmod8\)
and all others are divisible by four. With the
[exclusion of proper powers](quadratic_line_cubes.md),
each false mark requires \(N=p^r w^4,\ r=1,3,\ w>1\).
Here \(p\mid w\) is allowed.

Let \(Z\) temporarily denote the constant-one
Dirichlet series in formal product notation,
\(Z^{[2]}=\sum_{h\ge1}[h^2]\) and \(U\) count
pairs \(a<b\) of given product. Over the integers
\(Z^2=Z^{[2]}+2U\). At a nonsquare index both
\((Z^{[2]})^2\) and \(U^2\bmod2\) vanish, the
latter by Frobenius. Squaring the identity gives
\[
 T(N)=\sum_{h^2\mid N}\frac{\tau(N/h^2)}2
     =\sum_{xy=N,\ x<y}[\gcd(x,y)\text{ is square}]\pmod2 .
\]
Indeed \((ha,hb)=(x,y)\) has one preimage for
each divisor of the gcd. Alternatively at
\(N=2\bmod3\) choose the factor \(a=2\bmod3\)
of every unordered pair \(ab=N/h^2\). Grouping
by \(q=h^2a\) gives the unweighted sum
\[
 T(N)=\sum_{\substack{q\mid N,\ q=2\bmod3}}
 \prod_{\ell^e\parallel q}[e=0,1\bmod4]\pmod2 .
\]
There are \(\prod(\lfloor e/2\rfloor+1)\)
possible squares removed from \(q\). This
orientation still needs divisor information.
The [real ideal proof](quadratic_line_content_theta.md)
independently gives an unweighted count by
a quarter-turn and reflection.

## Probability of a false fourth-power mark

Return to \(N=A^2-2d^2\), \(d=Z(t_0+18i)\)
with the [original parameters](quadratic_line_cubes.md).
All divisor primes split for two and exceed \(B=2^{25}\).
For \(q^4\mid N\), the number of residue classes
in \(d\) is at most two modulo \(q^4\) if \(q\nmid A\),
two modulo \(q^3\) if \(q\parallel A\), and one
modulo \(q^2\) if \(q^2\mid A\). In the middle
case divide by \(q^2\) after imposing \(q\mid d\).
In the last case \(q^2\mid d\) is equivalent.
The change from \(i\) to \(d\) is invertible
at each such prime.

**Exceptional mass.** Write \(a_*=2k+1=67\cdot751\cdot3301\).
Every divisor prime of \(A=2^{a_*}-1\) exceeds
\(2^{26}\) by the [complete split census](quadratic_line_window.md).
At each of the seven possible orders \(e>1\)
dividing \(a_*\) it is \(1\bmod 2e\). If
\(q^2\mid A\) then \(q^2\mid 2^e-1\), by lifting
the exponent since \(q\nmid a_*/e\). For
multiplicity at least \(l=1,2\), at most
\(n=\lfloor e/(26l)\rfloor\) such primes occur.
Let \(b\) be the first integer above \(2^{26}\)
in that progression. Monotone integration bounds
their reciprocal-square mass by
\[
 b^{-2}+\frac{1/b-1/(b+2e(n-1))}{2e}
\]
when \(n>0\). Summing gives \(E_1<1.809840\cdot10^{-13}\)
and \(E_2<1.408467\cdot10^{-13}\).
The common local fourth-power mass is at most
\[
 D_1=\frac1{3B^3}+\frac{2E_1}{2^{26}}+E_2 ,
\]
using midpoint convexity over odd integers.
Since \(q<\sqrt2 K\), all class endpoints together
cost at most \(4K/R\). Even charging every fourth
power gives \(W(D_1+4K/R)<1.182\cdot10^{-6}\).

**Refinement by the cofactor.** For \(r=3\)
each \(w<\sqrt2 K\) fixes the cube \(p^3=w^{-4}\)
modulo \(G=2^{2u+1}\). Cubing permutes odd units,
\(p<N^{1/3}<G\), and \(N\) fixes the index uniquely.
Thus this branch costs at most \(2K/R\).
For \(r=1,\ 1<w\le2^{100}\), on each root
of \(w^4\mid N\), count only prime \(N/w^4\).
The [Selberg numerator](quadratic_line_triple_sum.md)
applies since each progression exceeds \(2^{73000000}\)
positions and the quotient exceeds \(2^{36000000}\).
Outside \(w\) the root counts agree. Omitting the
at most four primes of \(w\) costs at most
\(\exp(8/(B-1))\), giving a cap of .00000124
including the finite error.

For \(q^e\parallel w\) the density of the required
\(q^{4e}\) divisibility is at most \(2/q^{2e}\):
divide by the square of the common power up to
\(q^{2e}\) and use the simple-root count, or require
\(q^{2e}\mid d\) directly. The total local sum
for \(e\ge2\) is bounded by
\(2/(3B^3(1-B^{-2}))\) via the integer integral.
Add this to \(D_1\) to get \(D_*\). The nontrivial
Euler mass is at most \(D_* /(1-D_*)\).
Multiply by the prime cap and \(1+2^{-100}\)
for rounding the original root progressions.

For \(w>2^{100}\) a larger prime factor costs
at most \(2/2^{100}\) by the inverse-square sum,
plus endpoints as above. Otherwise multiply its
prime factors with multiplicity until first crossing
\(2^{100}\). This gives a divisor \(v\le2^{200}\)
with local mass at most \(2^{\omega(v)}/v^2
\le v^{-1.96}\). Summing costs at most
\((25/24)2^{-96}\). Even charging \(v^4\)
endpoints per \(v\) here, the combined endpoint
and cube-branch loss is below \(2^{-300}\).
Together the small and large contributions give
**less than \(1.466\cdot10^{-12}\)** probability
of any false mark per \(W=2^{23}\) uniform slots.
The independent prime-researcher calculation
gave \(1.46506885488\cdot10^{-12}\).

## Positive theta series and the sign of every point

For \(N=1\bmod8\) on the line, positive solutions of
\(x^2+8y^2=N\) give the ordinary bit modulo two.
Indeed \(\mathbb Z[\sqrt{-2}]\) is norm-Euclidean
by rounding both coordinates. In the norm
\(x^2+2v^2=N\), \(v\) must be even. For nonsquare
\(N\), both coordinates are nonzero. With the
two units and conjugation, the positive count
is half the product of \(e+1\) at split primes,
or zero if any inert exponent is odd. In the
latter case at least two inert exponents are
odd since \((-2/N)=1\), so \(\tau(N)/2\) is
even too. Even inert exponents contribute odd
factors. The same argument applies after any
odd square is removed. Thus the count with
\(h=\gcd(x,y)\) square gives \(T(N)\) modulo
two. Requiring \(h=1\) instead gives a different
bit at \(17\cdot7^4\), whose unique point
\((147,49)\) has square content.

For any odd \(A\), even \(d\), nonsquare positive
\(N=A^2-2d^2\), put \(g=\gcd(A,d)\). Every positive
point satisfies the prime-researcher identity
\[
 (-1)^y=(-1)^{(N-1)/8}(2/h)(-2/(A/g)),
\]
using Jacobi symbols. The primitive real
representation supplies a square root of two
modulo \(N/g^2\), with Jacobi symbol \((-2/(A/g))\)
by reciprocity. The primitive positive one
supplies a square root of minus two modulo
\(N/h^2\), with symbol \((2/(x/h))\).
Only the primes of odd exponent matter in the
two symbols. Each admits both roots, hence is
one modulo eight. Their ratio is a square root
of minus one, itself a square, so the symbols
agree. Reducing \(x^2=N-8y^2\) modulo 16 and
using \((2/x)=(-1)^{(x^2-1)/8}\) gives the identity.

On the target, \(N=1\bmod16\) and all primes
of \(h\) split for two. Thus all points in one
label have the same \(y\) parity, even if \(g>1\).
Every prime has \(g=1,\ A=7\bmod8\), hence odd
\(y\). Restricting to odd \(y\) can only remove
false marks. Also \(N=2\bmod9\) requires \(3\mid x\)
and \(y=\pm4\bmod9\) by direct reduction.
With \(\Delta(q)=\sum_{j>0,\ j\ {\rm odd}}q^{j^2}\)
modulo two, the uncorrected single bit on any set
of raw indices \(I\) is
\[
 [q^{A^2}]\,\Delta(q)^9\sum_{i\in I}q^{2d_i^2}.
\]
For the square-content version replace the first
factor by \(\sum_{h>0,\ h\ {\rm odd}}\Delta(q^{h^2})^9\).
The [inverse-square argument](quadratic_line_differences.md)
now justifies the simpler ordinary coefficient
even on this original line.

### Fixed definite forms cannot implement the correction universally

For any finite set of positive definite integral
binary forms and fixed congruence filters, take
\(M\) divisible by 144, every residue modulus
and four times the absolute discriminant of
each form. Choose two distinct large primes
\(q,r=-1\bmod M\) using Dirichlet's theorem.
Each splits for two but is inert for every
negative discriminant by quadratic reciprocity.
If a form represents \(p(qr)^2\) for a third
prime \(p\), both coordinates are divisible
by \(qr\) by anisotropy modulo each prime.
Division gives a bijection with its representations
of \(p\). Since \(qr=1\bmod M\), even the exact
coordinate histograms agree. The fourth marker
is one at \(p\) and zero at \(p(qr)^2\).
Take \(p=64554977\) from the [real collision](quadratic_line_content_theta.md)
to keep split support, the \(2^{25}\) wheel
and residues \(2\bmod9,\ 1\bmod16\). On tiny
tests \(q=7,r=23\) preserved the complete spectra
of three forms modulo eight at \(p=17,41,73\).

The prime-researcher extension also allows
the reduced real cone with multiplicities modulo
any fixed \(2^m\). In the units of
\(\mathbb Z[\sqrt2]/M\), let \(u\) be \(1+\sqrt2\)
raised to the odd part of its order. Then
\(u\bar u=-1\) and the order of \(u\) is
a power of two. Take \(s\ge2\) a power of two
divisible by that order. Choose \(s2^{m-1}\)
distinct prime elements \(\pi_j=u\bmod M\)
with both real embeddings positive in a sufficiently
small angular sector around the rational axis,
using [Mitsui's theorem](https://arxiv.org/pdf/2209.11816#page=2)
as in the real proof. Their distinct prime norms
are \(-1\bmod M\), inert for all definite forms.
The product of their norms is 1 modulo \(M\).

In the real cone each extra squared prime gives
three allocations. The sector can be made small
enough to preserve the strict cone inequalities
for all products with the fixed original generator.
For the histogram in the commutative residue
group ring the multiplier in a batch of \(s\)
is \(([u^2]+[-1]+[\bar u^2])^s=[1]\bmod2\)
by Frobenius. Repeating \(2^{m-1}\) batches
gives the identity modulo \(2^m\) by squaring.
Thus even the combined data have a collision.
These unbounded constructions do not exhibit
two positions on the finite line with fixed \(A\).

## Actual acquisition and size

The [direct evaluator](quadratic_line_fourth.py)
uses the quadratic coefficients only. It compares
literal square content, all odd dilations without
a divisibility sieve, and recovery by dyadic
sections. For the latter use \(x=1\bmod4\)
with either sign allowed. Write
\[
 Y=\lfloor\sqrt{(N-1)/8}\rfloor,\quad
 D=2^{\lceil2\,{\rm bitlength}(Y)/3\rceil},
 \qquad M=4D^2 .
\]
For \(y=y_0+Dj\) solve \(x_0^2=N-8y_0^2\bmod 2M\)
uniquely modulo \(M\) by the odd-derivative
lift for \(x_0=1+4w\). Then
\[
 x=x_0-8y_0D x_0^{-1}j\bmod M .
\]
Squaring proves the formula since \(8D^2=2M\).
Use [two floor sums and bisection](quadratic_section.py)
to recover every point in the box, retaining
the exact norm equation. When needed, test
content only on the recovered points. For each
hit the form value is \(N\bmod 2M\) and \(O(N)\).
There are \(O(N/M+1)\) such integers, with at
most \(O_\epsilon(N^\epsilon)\) representations
each by the divisor bound. The total work is
\(O_\epsilon(N^{1/3+\epsilon})\) per label
including the \(D\) prefixes. Restricting to
odd \(y\) halves their count. At target height
\(Y\ge2^{2k-1}\) and \(D/2\ge2^{110730943}\).
The prefix count alone retires this implementation.
A more implicit parity calculation would be needed.

The 64 inputs on six even lines passed all 48
wrapped coefficient checks. Literal positive
enumeration used 146,439 probes. The 69,046
odd scales gave 632,890 probes and four solutions
with nonunit scale. The all-\(y\) section evaluator
used 14,080 prefixes, 85,396 floor sums and 9,153
box hits, recovering 41 points in .07267 CPU
seconds. The odd-only version used 7,040 prefixes,
42,588 floor sums and 4,552 box hits, recovering
14 points in .03659 seconds. At small \(d\) of
valuation one an unconditional odd projection
gave nine incorrect bits. Among 32,736 affine
lift checks, omitting the slope lost 22,176.

## Shortest schedules within the independent parity scheme

Fix \(\mu\in[1.10,1.30]\) as the total prime
fraction times \(W=2^{23}\). For \(j\) independent
odd-affine scans of lengths \(n_i\), query each
total until odd, or assume the last. Descend to
one guess by parity bisection. With 23 calls
the capacities in order are
\(2^{22},2^{21},\ldots,2^{24-j},2^{24-j}\)
where the final two are equal. Equivalently
\(n_i\le2^{22-\min(i,j-2)}\) for zero-based
\(i\). The [22-query converse](quadratic_line_cubes.md)
also covers parity.

By the affine pair bound with contamination
allowance \(\phi\) per \(W\), the success floor is
\[
 1-\max_{\mu=1.10,1.30}\prod_i
 (1-x_i+x_i^2)-\phi\sum_i n_i/W,\qquad x_i=\mu n_i/W.
\]
The log of each miss factor is convex for
\(0\le x_i\le.65\). Hence it suffices to use
the two **common** endpoints. For a fixed total
balance all lengths to within one, filling the
smaller caps first. Transferring a slot from a
longer list to a shorter unsaturated one when
they differ by two or more cannot increase
either product. This proves optimality for this
particular lower bound and scheduling rule.

For totals at most \(7W/8\) and at least three
blocks, the largest balanced length is at most
\(3W/8\). Thus \(x_i\le.4875\).
Since \(1-x+x^2\ge e^{-x}\), increasing a
length as a fraction of \(W\) increases the
clean lower bound with derivative at least
\(1.10(1-2x_i)e^{x_i-1.1375}>.0143\).
This dominates every tested debit through .01,
so integer binary search for the threshold
is valid. Splitting the final capacity into two
halves only improves the bound after balancing,
as the two old capped positions can always
be replaced by the old first position and a
balanced split of the second one. An implicit
single block of \(W\) or a two-block schedule
cannot reach .5 since a single \(x-x^2\)
never exceeds \(1/4\).

| Risk allowance per \(W\) | 3 scans | 4 scans | 6 scans | 12 scans | 24 scans |
| ---: | ---: | ---: | ---: | ---: | ---: |
| Zero or fourth-power bound | 6,685,769 | 6,236,867 | 6,138,480 | 6,133,032 | 6,133,031 |
| .000387 | 6,696,416 | 6,244,588 | 6,145,897 | 6,140,433 | 6,140,432 |
| .0005 | 6,699,548 | 6,246,849 | 6,148,070 | 6,142,600 | 6,142,599 |
| .005 | 6,833,891 | 6,340,026 | 6,237,152 | 6,231,480 | 6,231,479 |
| .01 | 7,013,358 | 6,453,657 | 6,342,949 | 6,336,942 | 6,336,940 |

An independent prime-researcher implementation
reproduced the first two rows. All 1,402 small
integer allocations agreed with balancing.
At the [signed strategy's](quadratic_line_cubes.md)
6,377,292 slots take six lengths
2,182,988, 2,097,152, 1,048,576, 524,288,
262,144 and 262,144. The corrected floor is
.50876245, ordinary .50846824, compared with
.54117581 for 15 signed trits or up to 28
ordinary trits. Under the narrower mean range
1.124–1.125 the binary floors become .51458825
and .51429404. With 24 full scans totaling
\(W\), ordinary parity gives .53523170.
All presume affordable aggregate computation.

At 6.6899224 ms per square and free, 1 ms or
one-square-cost extra doublings, the original
proof path costs 25.722, 28.223 or 42.454
T4-days. Charge 75 reserve days, 1 ms per slot,
the full proof and independent verification.
For the six scans each of 23 parities has
10.369, 10.151 or 8.914 days on average,
including all setup and recovery beyond those
charges. This is 2.778–3.231 seconds per
position when sharing all queries. At the
[retuned width](quadratic_line_square_tail.md)
the lower allowance is 8.878 days per answer.
The [difference bound](quadratic_line_differences.md)
lets the ordinary method use the original width.
Neither direct implementation meets this price.

## Other controls and resource use

The two exponent grids gave 294 inputs including
76 squares outside the identity. There were 42
mixed false marks. The 2,720 old quartic labels
gave 19,653 factor pairs, 49 ordinary errors
and six corrected errors. All 1,406 screened
positions, including 222 primes, were correct
under both rules. All 192 long-line controls
including four imprimitive inputs and 29 primes
passed. There were 478 cofactor reconstructions
including two shared primes. The wrong exponent
failed all 478. Twenty-eight local fourth-power
profiles covered 1,040,604 residues, with 16
failures from assuming two simple lifts.

The 354 small norms with \(A=7\bmod8,\ 8\mid d\)
gave 122 primes, 336 positive representations,
50 ordinary errors and four corrected errors.
At 31 labels there was an even second coordinate.
The independent general sign check covered
1,234 points on 871 represented inputs among
1,349 nonsquares. Deleting the residue, content
and input-gcd terms caused 625, 154 and 63 errors.
An independent prime-researcher replay agreed.

Run [the program](quadratic_line_fourth.py) with
the [single-thread setup](quadratic_line_supply.md).
The final M4 run took 2.53 CPU seconds, 2.57 wall
seconds and 69,894,144 bytes peak RSS. Earlier
passes took 2.04 and 2.64 CPU seconds. No target
powers, new prediction sets, GPU or Colab.
