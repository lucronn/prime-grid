# Extracting the interval coefficient by digit sections

The [52-bit locator](proth_binary_interval.md) has an explicit numerator
with at least \(2^{68}\) nonzero monomials at an intermediate step of
every ordering of binary and ternary digit extraction. Cancelling common
polynomial factors makes this particular sparse representation even larger.
A different test of jumping many digits together gives a lower bound on
the heights of shared rational formulas for the shifts. Both results
concern these algorithms. Computing the one desired coefficient by
another route remains open. [Arithmetic replay](proth_interval_sections.py)

## The first step with distinct residues

Use the interval construction with \(K=2^{23}, N=6K-1, A_j=6j+5\),
\(d_j=Y+A_j=A_j n_j,\ E=Y/2,\ Z=Y(3^E+1)\), \(0\le j<K\).
Put \(Q=50331707,\ t=1+Q\) in \(\mathbb Z/Q^2\).
The original series is the sum of
\((d_j+6)tx^{d_j}/(1-tx^{d_j})\).
After a sequence of binary and ternary sections with cumulative radix
\(B\), retain the terms of degrees \(r+Bv\), where \(r=[Z]_B\),
and map each to degree \(v\). Define
\[
 M=B/\gcd(B,Z),\quad D=M/\gcd(M,6),\quad
 u_j=[r/d_j]_B,\qquad b_j=(u_jd_j-r)/B.
\]
All \(d_j\) are units modulo \(B\).
Two \(u_i,u_j\) coincide exactly when \(D\mid i-j\).
Each step multiplies \(D\) by at most three. At its first crossing
of \(K\) we have \(M\le18K,\ r>0\), with all \(u_j/B\) distinct
multiples of \(1/M\). This step occurs before exhausting the index
digits, since \(Z\) has 2-adic valuation \(m+1\) and is a unit at 3.
For pure ternary sections it occurs at digit 16 and for pure binary
at digit \(m+25\), where \(m=186964201\).

At this step the denominator is \(\prod_i(1-t^B x^{d_i})\) and
the joint numerator is
\[
 R(x)=\sum_j (d_j+6)t^{u_j}x^{b_j}\prod_{i\ne j}(1-t^B x^{d_i}).
\]
This follows by retaining \(u_j+Bv\) multiples of \(d_j\) in the
original geometric series. For a subset \(S\) of \(a\) other indices
the exponent is
\[
 (a+u_j/B)Y + (u_j A_j-r)/B + \sum_{i\in S} A_i.
\]
The last two terms together belong to \((-1,KN]\).
Different pairs \((j,a)\) give disjoint exponent bands since
\(Y/M>(K+1)N\). Within a band, equal exponents correspond exactly
to equal sums of the selected indices. The coefficient is the
multiplicity times a common unit, since \(Q\nmid d_j+6\).

## Counting through modular cancellations

Translate the available indices by \(-j\) modulo \(K\), obtaining
all nonzero residues. For each residue \(s\) and \(0\le a<K/2\),
add the counts of subsets of sizes \(2a\) and \(2a+1\) with translated
sum \(s\). The result is \(\binom K{2a+1}/K\). Indeed adjoining the
zero residue to the even subsets gives all odd-size subsets of
the full group with this sum. Translation of those full-group
subsets acts transitively on sums because \(2a+1\) is a unit modulo
\(K\).

The result is nonzero modulo \(Q>K\). For every \(s\) at least one
actual coefficient in the two bands must survive reduction modulo
\(Q\), hence also modulo \(Q^2\). Different \(s\) use distinct
coefficients. With \(K\) choices of the omitted index, \(K/2\) pairs
of sizes and \(K\) sums, the support is at least \(K^3/2=2^{68}\).
Even one byte per term exceeds 295 decimal exabytes.

For the characteristic-three locator replace \(t\) by the field
marker and \(d_j+6\) by \(d_j\). The same argument works for each odd
size with nonzero binomial coefficient modulo three. Lucas's theorem
for \(K=(120210012000012)_3\) gives 1,296 surviving sizes, half odd
by pairing a size with the size obtained by flipping a digit where
\(K\) has a 1. This yields at least \(648K^2=45598946227126272\)
nonzero coefficients.

### Trying a common polynomial cancellation

Work modulo \(Q\) so the marker becomes one. All \(1-x^{d_j}\)
have simple roots since \(d_j\) is a unit. At a root belonging to
just one factor the corresponding summand of \(R\) is nonzero and
all others vanish. A root shared between two factors has order
dividing \(A_j\) at each of them, since each \(n_j\) has no prime
factor through \(N\) and \(|d_i-d_j|<N\). Thus a common factor
\(G\) has degree \(g\le\sum_j A_j\le KN<2^{49}\), with multiplicities.
The root one is shared.

The lowest monomial of \(R\) is unique, from the smallest \(u_j\)
and the empty subset. The next occupied exponent is at distance
at least \(Y/(18K)-(K+1)N>2^{332192812}\). For any common factor
of positive degree, normalize \(G(0)=1\). Starting at the first
occupied exponent, the coefficients of \(R/G\) up to the next one
are a nonzero multiple of the initial coefficients of \(1/G\).
These have no run of \(g\) zeros, since the recurrence of order
\(g\) is reversible and starts with one. Hence the quotient has
more than \(2^{332192762}\) nonzero terms. A cancellation over the
original ring either reduces to a constant unit modulo \(Q\), leaving
the first support bound intact, or satisfies this second bound.
Factored expressions can store many terms implicitly.

## Jumping through binary prefixes of the ternary section length

Set \(\lambda=332192815,\ U=332192842\), so
\(n_j>2^\lambda,\ Y+N<2^U\).
Generate successive nonempty binary prefixes \(k\) of \(E\), updating
\(k\mapsto2k+\epsilon\) with \(\epsilon\in\{0,1\}\). For \(k>U\)
the retained residue modulo \(3^k\) is \(Y\), so
\(b_j(k)\equiv-Y3^{-k}\pmod{n_j}\).
At each prefix allow a new arbitrary partition of the labels into at
most \(R_0\) groups. In each group suppose the shifts modulo \(n_j\)
are given by one rational function \(P(j)/T(j)\) with integer
coefficients and unit denominators. The numerator is a unit too.

Substitute \(j=-(Y+5)/6\), valid simultaneously modulo every \(n_j\)
in this group. The rational number \(-YT/P\) at that point, reduced
to \(a/b\), represents \(3^k\) at every member. Charge
\(C=1+\lceil\log_2\max(|a|,|b|)\rceil\) bits of formal height.
For degrees at most \(D_0\) and coefficients below \(2^w\) in magnitude,
clearing \(6^{D_0}\) gives
\[
 C\le 1+w+(D_0+1)U+\lceil\log_2(D_0+1)\rceil.
\]
This uses the common substitution even when coefficients and groups
depend on the entire input.

For an old group and a new one with intersection \(I\), use primes
on symbols to denote the new state. The pairwise coprime \(n_j\)
with \(j\in I\) divide
\(\Delta=a'b^2-3^\epsilon a^2 b'\). If \(\Delta\ne0\), taking
absolute values gives \(\lambda |I|<2C+C'\).
If a label encounters only exact transitions during \(l\) steps,
its final rational number is
\[
 (a/b)^{2^l}3^v,
\]
where \(v\) is the integer represented by those \(l\) update bits.
The final charge exceeds \(2^l\) unless the starting ratio is
\(\pm1\) or \(\pm1/3\). Indeed a numerator of magnitude at least
two survives powering, as does any denominator prime other than
three. A denominator \(3^s\) with \(s\ge2\) retains more than
\(2^l\) powers of three.

### Unconditional bound on the actual input

In any block of 64 states where the first eleven of its 63 update
bits contain both digits, \(v\) and \(2^{63}-v\) are each at least
\(2^{52}\). Even the exceptional ratios then require a final charge
above \(2^{52}>K\lambda\). If no label has an entirely exact path,
the nonexact intersections cover all labels. Sum
\(\lambda|I|<2C+C'\) over these intersections. Each charge appears
with total weight at most \(3R_0\) from the two neighboring partitions.
Thus the sum of charges in this block exceeds \(K\lambda/(3R_0)\).
For one group a single nonexact transition covers all labels and
gives the stronger bound \(K\lambda/2\).

The replay built \(h=L^2\) as in the interval construction.
Its 145,228,641 bits consist of 33 leading bits and 2,269,197 whole
64-bit words. Each word supplies 64 consecutive prefix states, so
the eleven bits below its leading bit are the first eleven updates.
Every tested prefix is above \(U\). Exactly 2,266,956 words qualify.
Summing just their bounds and dividing by all \(U-1\) states of
the binary exponent gives the following lower bounds in units of
one \(U\)-bit width per state, rounded down.

| Maximum groups | Average total formal height per state in widths |
|---:|---:|
| 1 | 28,622.83 |
| 76 | 251.07 |
| 256 | 74.53 |

For example, 76 independently chosen groups each with a linear
numerator and denominator and coefficients of at most one width
would have total charge below 229 widths per state. The bound rules
out that model even without knowing whether the batch contains a prime.

### Stronger bound for one group if the batch contains a prime

At such a label the order of 3 has 2-adic valuation \(m\) by the
interval proof. A ratio \(\pm1\) or \(\pm1/3\) at the start of an
exact path would require \(2^{m-1}\mid k\) or \(2^{m-1}\mid k+1\).
Every proper nonempty prefix is either at most \(h<2^{m-1}-1\)
or has the form \(2^s h\) with \(1\le s<m-1\). Neither condition
can hold. Thus every 53-state block starting after \(k>U\) requires
a total charge above \(K\lambda/2\), by exact growth over 52 steps
or one nonexact transition. This is over 79,137 widths on average
within the block. Formal heights can be large for short descriptions
such as unevaluated powers. The bounds measure the size of rational
representatives and constrain dense coefficient models. A computation
of the final hit indicator alone could bypass the prefix states.

## Replay

The sparse checks used sizes 2, 4, 8 and 16 with the five repeated
digit schedules 2, 3, 23, 2223 and 32222. Support sizes at the
crossing were 4, 32, 548 and 9,724 modulo \(Q^2\), with 4, 32, 464
and 7,016 in characteristic three. Literal polynomial sectioning
independently checked all coefficients for sizes 2 and 4. At
\(Y=7040\), cancelling \(x-1\) modulo \(Q\) increased the support
from 4 to 9,396. The rational checks replayed 1,696 individual shifts
on changing groups and verified 36 exact transitions and 1,000
nonexact intersections. Full-size work evaluated the input parameters
and block counts.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u proth_interval_sections.py
~~~
