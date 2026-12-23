# How much of the search can short rational recurrences reach?

## Protocol · 2026-12-19

The [rational trace theorem](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalhankel.md)
determines the order of a recurrence along a fixed rational
slope as the period doubles. Can choosing a different
short-order rational lift after seeing a target cover a
substantial part of the original prime supply? Give the
algorithm all such lifts and cost-free choice among them,
including a choice of period if desired. Use only the
original signed-start distribution, without assuming GRH,
equidistribution of primes, or independent points within rows.

Claim at most \(4T^2/(D Q)\) raw positive pairs in the full
box for one paired slope modulo \(Q\), using only the low norm
condition. Test the exact count before clipping on
\(T=64,128,256,\ D=16,32,64\) at every dyadic
\(4\le Q\le T\). Test dropping a sign and using the wrong
square class. Compare the rational-lift union to the cap
\(6H+3\) for order cutoffs \(H=2,3,8,16,32,64\), and test
the predicted overlap of the two rational slopes of norm 55.
Compare the exact binary matrix ranks for both individual and
combined slopes after specializing already determined
polynomials at small finite-field points. Treat rank drops
under specialization as possible and compare these checks
to the formal proof. Reject any claimed universal bound on
its first counterexample.

## No order collapse from mixing arbitrary fixed rational slopes

For \(a_{s/t,n}\) use the normalized polynomials of the
[order proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalhankel.md) at periods
\(4\cdot2^n\). Consider any finite sum over reduced positive
odd ratios and shifts
\[
            f_n=\sum_{s/t,j}e_{s/t,j}a_{s/t,n+j},
              \qquad e_{s/t,j}\in\mathbb F_4,\quad j\ge0.
\]
Cancel equal summands and drop zero weights. This includes
ordinary forward differences and repeated differences. Put
\(g=(s,3)\), \(L=(s^2+6t^2)/g\) for each retained ratio.
Then \(L\ge5\), \(L\) is prime to six, and \(L=7\) or
\(5\bmod8\) according as \(g=1\) or 3. Define \(d(f)\)
as the minimum order of a recurrence
\(f_{n+d}=\sum_{i<d}c_i^{4^n} f_{n+i}\) with fixed
coefficients in a perfect extension of the series field.
Allowing an initial finite prefix to be skipped gives the
same lower below.

Call \(L\) maximal here when no \(m^2L\) for integer \(m>1\)
occurs among the retained ratios. For each such \(L\), let
\(j_L\) be its smallest retained shift and \(s_L\) the
number of distinct ratios at that shift for this \(L\).
The bound is
\[
 d(f)\ \ge\sum_{L\ \mathrm{maximal}}\frac{\varphi(L)}{2s_L}
       \ \ge\sum_{L\ \mathrm{maximal}}\frac{\varphi(L)}{2^{\omega(L)}} .
                                                               \tag{1}
\]
In particular even a single large participating \(L\) forces
a large order. This result concerns uniform recurrences along
the sequence of periods. One may choose a different finite
combination for each desired target and still apply the
bound to the recurrence for that combination.

### Proof of (1)

Use the two Moore matrices of the individual proof. To see
how dependencies between different lengths enter, first write
the whole sequence as a finite sum
\(f_n=\sum_i \beta_i \alpha_i^{4^n}\) after the constant
changes of basis. Include one constant coordinate for the
exceptional lines if needed. Choose independent bases over
\(\mathbb F_4\) for the two lists separately and compress the
coefficient matrix in those bases. The rank of the compressed
matrix is the recurrence order. Indeed a rank factorization
over \(\mathbb F_4\) writes the sequence with that many
independent entries on each side, and the square matrix of
twisted coefficients is then a product of two invertible
Moore matrices. A constant shift of the sequence preserves
the two ranks, by injectivity of the fourth-power map.

Remove the common \(X^{-7}\) on the left. For length \(L\)
the row entries before the constant change have exponents
\(g w^2/L\), and the column entries have exponents
\(16(6/g)k^2/L\), with \(k\) replaced by \(2^j k\)
on shift \(j\). Work over one common fractional series
field. Both exponents have reduced denominator **exactly**
\(L\) on the unit classes modulo \(L\). An overlap at
a different length \(L'\) requires \(L\mid L'\).
The valuation at three forces the same \(g\), since its
parity is determined by \(g\) on each side. Hence \(L'/L\)
must be an integer square. The exceptional lines have
integer exponents. It follows that the unit coordinates at
each maximal \(L\) are isolated from all other blocks.
The permutation by two preserves the unit and nonunit
classes, as does the constant change of basis on its cycles.

Within the unit block the row entries have disjoint nonempty
supports before the constant change. On the column side
restrict the square index \(2^j k\) to valuation \(j_L\)
at two. Just the shift \(j_L\) survives, with \(k\) odd.
Every unit class still has representatives, including when
\(3\nmid k\) is required. These series have disjoint supports
before applying the unit permutations. The two support
restrictions are linear over the constants. A matrix rank
after either restriction gives a lower bound for the full
rank. In particular, after the invertible change on cycles,
the restricted coefficient matrix has the rank of
\[
                 \sum_{\lambda} e_{\lambda,j_L}\Pi_\lambda
\]
on the units up to sign, with the common permutation by
\(2^{j_L}\) harmless. Equivalently, conjugating by the cycle
matrix gives an \(\mathbb F_4\)-matrix since these permutations
commute with the permutation by two. Each side's restricted
series stays independent over the constants. These isolated
blocks add in rank, even if the other entries have arbitrary
dependencies. This is the same argument for a single shift
or many.

Each distinct paired ratio supplies a distinct translation
\(\lambda=(s/g)t^{-1}\bmod L\), by the primitive
representation argument in the [order proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalhankel.md).
There are at most \(2^{\omega(L)-1}\) such translations from
the paired roots of minus six. Every row and every column of
the sum has exactly \(s_L\) nonzeros. A basis of columns must
cover every row. There are \(\varphi(L)/2\) rows, proving (1).
A second researcher checked the maximal-block argument and
the square-multiple refinement.

### Finite lower bounds

For \(p\ge7\), \((p-1)/2\ge\sqrt p\). Only five needs a
factor \(2/\sqrt5\), at most once. For large lengths use
\(2p/(p-1)\le p^{1/15}\) at \(p\ge2^{16}\) and charge
two extra bits at each of at most \(2^{15}\) smaller odd
primes. Thus every participating length satisfies
\[
 d(f)\ge \max\left\{\frac2{\sqrt5}\sqrt L,\,
                              2^{-65536}L^{14/15}\right\}.
\]
Apply (1) to a maximal length at least as large as \(L\).
The result is independent of the number of other summands.

For any real \(R\ge1\), the two ellipses
\(g u^2+(6/g)t^2\le R\) with \(u=s/g,\ g=1,3\)
contain at most \(\pi R/(2\sqrt6)<R\) positive integral
points in total. Use the unit square immediately southwest
of each point inside its quadrant. This count already allows
all parities and common divisors. In particular order at most
\(H\) for individual differences allows fewer than
\(2H+1\) rational lifts. It also gives a bound on the union
of **all** ratios that can occur in any mixture of prescribed
maximum order, even when the choice uses the current start.

## Coverage of the actual samples

Keep \(K=166490646,\ T=2^K,\ d=111490646,\ D=2^d\).
For every dyadic \(4\le Q\le T\), the full box of positive
odd \(r,z<T\) with \(r^2+6z^2=D-1\bmod2D\) has exactly
\(4T^2/(DQ)\) pairs on each paired slope. For \(Q\le D\)
lift to the \(D/Q\) paired slopes at \(D\). The class of
\(z^2\) fixes two roots modulo \(D\), and each has two
choices for the sign of \(r\bmod D\). For \(Q>D\), use
those two \(z\) classes modulo \(D\) and then the two
\(r\) classes modulo \(Q\). This is a count before clipping.

For any fixed set of \(S\) paired classes, the
[unconditional filter bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalfilter.md)
gives probability at most \(2^{255}\sqrt{S/Q}\) of even
one positive pair anywhere in 256 starts. It uses the
second moment of the divisor count to cover the number of
centered representations of one norm. For a prime one
can simply use its unique centered representative, giving
\(2^{40}S/Q\) even before any additional sieve. The class
set may be the union of all possible choices under a rule.

At \(Q=D\) allow every mixture with order at most
\(2^{103990000}\). A length \(L\ge 2^{d-802}\) would require
\[
     \log_2 d(f)\ge (d-802)14/15-65536>103991651.
\]
All participating ratios therefore lie in a single fixed
union of fewer than \(D/2^{802}\) paired slopes. A hit at
any forward shift implies a hit in its base class modulo
\(D\). Regardless of how many such mixtures are chosen
after looking at the data, the probability of even one
contributing representation is **below \(2^{-146}\)**.
The elementary prime-only upper is below \(2^{-762}\).
The [one-root sieve](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalfilter.md)
improves the upper for a prime on the 172-start plan
to **below \(2^{-775}\)**. On each lattice line it selects
one forbidden index per split prime up to \(2^{13749000}\).
It uses ideal counts to bound the required sieve sum, with
no distribution hypothesis. These restricted families alone
cannot supply the required discovery probability.

A short expression at one fixed period need not be a short
recurrence for its rational lifts at all future periods.
For example, summing every slope at one period returns the
constant polynomial one. Nor does the order measure the
time for a scalar evaluation by another algorithm. The
remaining opportunity is to use period-dependent sets of
slopes and their cancellations directly at a single energy.

## Finite checks

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalorder.py) verified 663 equal-size
fibers in 63,168 pair visits. Keeping only one sign missed
31,584 visits. Using minus one in place of \(D-1\) in
the square-class comparison changed 38,976. All 42 unions
passed, with 64 collisions on reduction. The six order caps
gave \(1,2,2,4,7,14\) rational lifts, respectively, all
distinct modulo 256. For the two slopes \(7\) and \(1/3\)
of length 55, the permutation on 27 paired classes has seven
fixed points, and the binary sum has rank ten. Among the 40
lengths through 511 represented by primitive odd slopes,
64 nonempty binary subsets included 12 mixtures. Every
unit rank attained its support lower bound.

Use the [earlier field arithmetic](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlycarry.py)
at points 0 through 7 in degree seven and 2 through 5 in
degree 31. At the eleven nonzero points the leading square
ranks of slope one, slope three and the difference at one
were 4, 2 and 3. They fell to 1, 1 and 0 at zero. A
four-row prefix of the length-55 sum had rank four at the
nonzero points and two at zero. The full rank ten there
comes from the permutation proof. Using the [proved two
recurrences](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalfib.md) to continue the series,
the seven-row matrices for the raw sum of slopes one and
three and the difference at one plus the shifted slope
three had ranks six and five at all eleven nonzero points,
two and zero at zero. The tests include specialization losses.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalorder.py
~~~

The first version and the extended rank replay used .67 and
.42 CPU seconds, .72 and .46 wall seconds on Apple M4 with
Python 3.14.6. Peak RSS was 42,631,168 bytes. No production
powers or fitted models entered the tests.
