# Distinct low products at one actual tilted height

## Protocol · 2026-12-19

The [two-carry join](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelmixedtower.md)
has few surviving pairs on miniature rows.
Check whether that permits retaining only a
small set of low summation indices in an exact
product at the supplied height, or a low rank
across these indices and the high part of a
physical start. Use the fixed low period
\(B_0=2^{K-4000000}\), then refine through all
powers of two dividing the address step. Seek
an unconditional exception below \(2^{-700000}\)
for any duplicated low product, across all
90 starts and all physical terms at their
height and low address, **even before** the
wheel and the center cut on those terms.

Use the exact difference of two squares over
\(\mathbb Z[\sqrt2]\) for fixed energy and
address gaps, rather than uniformity of the
two input addresses. Combine it with the
[earlier fiber count](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelfiber.md)
adapted to the fixed-length signed blocks.
Compare giving the entire odd wheel to the
join with postponing the high choice of the
wheel residue. Require a bound on the
probability of *both* an odd root and a small
span. Treat every clipped subarray as a subset
of the same root and account for adaptive
choices.

On every tilted miniature row with \(n=2\),
\(a=b=1,\ D=16,\ M=1,5\), test the gap identity,
the zero-gap rigidity at sufficient binary
precision, the number of CRT starts and the
binary rank after joining all legal terms.
Use the cuts from \(D/2\) through the exact
binary part of the step. Demand counterexamples
at small precision to universal noncollision
and to replacing ranks by nonempty-row counts
without a support check. Check the large
exponents with small integer arithmetic.
All tests concern exact representations and
sampled masks, without training or new
primality heuristics.

## Result for actual inputs

Write \(K=166490646,\ d=111490646,\ D=2^d,\ T=2^K\).
Consider one of the [tilted starts](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregularbilinear.md)
at \(h,t_0\) with signed step \(S=3M v_i2^{K-47730}\).
The two input energies and addresses are
\[
 n=b^2+2a^2,\quad m=g^2+2f^2,\quad x=ab,\quad y=3fg,
 \qquad b,g>0\ {\rm odd}.
\]
With probability of exception below \(2^{-852923}\)
over 90 draws, the following holds for every draw.
Among **all** raw terms satisfying
\[
           n+3m=2h,\qquad x+y=t_0\bmod B_0,
                  \quad B_0=2^{K-4000000},                  \tag{1}
\]
each value \(x\bmod B_0\) occurs at most once.
The same holds for \(y\bmod B_0\).
This remains true when refining the modulus or
taking any subset of these terms. No GRH or
uniformity of representation counts is required.

### Counting collisions by two ideal divisors

Take a pair of tuples with common height and
the same two low addresses. Use primes on
variables to denote the second tuple. If
\(n'=n\), put \(w=b^2-2a^2=n-4a^2\), and
likewise for \(w'\). Since \(w,w'\) are odd
and agree modulo four, \(v_2(w+w')=1\).
From \(w^2=n^2-8x^2\) and \(x'=x\bmod B_0\),
\[
         4B_0\mid w'-w,\qquad 2B_0\mid b'^2-b^2 .
\]
One of \(b'\pm b\) is divisible by \(B_0\);
both have magnitude below \(B_0\), and positivity
gives \(b'=b\). Hence \(a'=a\) by the odd
multiplier and the size bound. Repeat this for
the other factor using \(m'=m\) and the fact
that three is odd. This case yields no distinct
pair.

Otherwise set \(\Delta=n'-n\ne0\), \(x'-x=kB_0\)
and \(f'g'-fg=lB_0\). The first two ordered inputs
give the factorization
\[
 \begin{aligned}
 \eta&=\Delta+2kB_0\sqrt2\\
 &=((b'+a'\sqrt2)-(b+a\sqrt2))
     ((b'+a'\sqrt2)+(b+a\sqrt2)).
 \end{aligned}                                               \tag{2}
\]
Use \(-\Delta/3,l\) in the second equation, discarding
nonintegral differences. Both elements are nonzero.
The energies are below \(2T\); each unscaled
address has magnitude below \(T\) by the arithmetic
and geometric mean inequality. Thus the absolute
norm of either element is below \(2^{2K+6}\).
There are fewer than \(2^{K+2}\) possible energy
differences and \(2^{4000003}\) choices per
address gap.

For each divisor ideal of \((\eta)\), generators
of the first parenthesis in (2) differ by the
units \(\pm(1+\sqrt2)^j\). Both absolute embeddings
are below \(8\sqrt T\) and each is at least
\(1/(8\sqrt T)\) by its nonzero integral norm.
This leaves fewer than \(2^{40}\) choices, using
the [unit bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelradiusjoint.md).
The other parenthesis is then fixed, and halving
recovers at most one ordered input pair.

Count **ideal** divisors directly, since both prime
ideals above one split prime may occur. Fewer than
65,536 prime ideals have norm below 65,536, with
one above two and at most two above each odd
integer in the range. For a prime ideal of norm
\(Q\) at exponent \(e\), use \(e+1\le Q^{e/16}\)
when \(Q\ge65536\). For the smaller norms use
\(e+1\le16\,2^{e/16}\), seen by grouping the
exponents in blocks of 16. Multiplying gives
\[
          \tau_{\rm ideals}((\eta))
                \le 2^{262144}|{\rm Norm}(\eta)|^{1/16}.
\]
Thus at most \(2^{21073516}\) choices per side
suffice, including units. The number of distinct
colliding pairs before any sampling restriction
is below
\[
             2^{K+2+2(4000003)+2(21073516)}
                    =2^{216637686}.
\]
Each pair fixes the height and a start modulo
\(B_0\). In the first strips there are fewer
than \(2^{4000002}\) lifts, even allowing both
signs in the entire physical range. The joint
population exceeds \(2^{2K-d-28}\) and is sampled
uniformly. Multiplying by 90 and rounding up
gives the asserted exception. This also explains
why it was possible to omit all the wheel, norm
and real restrictions during the collision count.

## What remains at one height after the low join

For \(S=3M v_{\rm odd}2^s\), \(v_{\rm odd}\) odd,
take **any** \(B=2^j,\ K-4000000\le j\le s\).
Group starts by height, sign, class at three
and \(t_0\bmod B\). Allow one of two choices:
also specify \(t_0\bmod M\), or keep every
wheel-accepted start in the group. For each
fixed group form the binary matrix with one
row per start and one column per \(x\bmod B\).
An entry counts the raw terms at that index
whose physical sum \(x+y\) belongs to the
start's root block, reduced modulo two.

All columns have at most one contribution
over the entire group outside the exceptional
event for (1). Different starts have disjoint
slots by Euclidean division in the first strip.
Thus all entries there are single bits even
before reduction, and the nonempty rows have
disjoint support. **The rank is exactly the
number of nonempty rows** over every field.
The two carries give the same lower if they
are kept in separate columns. This is a rank
of the contribution matrix before summing
the low indices, not a rank of the final
single output bit.

Conditioned on the group, the draw is uniform.
In the order just stated the group sizes are
\[
 H_1=v_{\rm odd}2^{s-j},\qquad
 H_2=H_1\prod_{p\mid M}\#\{z\bmod p:h^2-2z^2\ne0\bmod p\}.
\]
Indeed the first strip has length \(S\), and
\(B\) already forces the norm graph. Combine
its residue with the class at three and each
wheel choice by CRT. By the [odd-product lower](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelfiber.md)
the product is at least \(3M/65535>2^{47677}\).
Every odd row is nonempty. In a good group of
rank at most \(2^{-110}H_i\) the conditional
probability that the drawn row is odd is at
most \(2^{-110}\). Goodness at \(B_0\) is
constant on each group, so no resampling
assumption is needed. Taking both choices at
all cuts and 90 starts uses fewer than \(2^{30}\)
possibilities. Hence except on an event of
probability at most
\[
                 2^{-80}+2^{-852923},                       \tag{3}
\]
**every drawn odd root** simultaneously has
rank greater than \(2^{-110}H_i\) in each
of its groups. This is a joint bound on an
odd read and the specified rank failure, not
a probability conditioned on finding a prime.

At the earliest cut, even with the whole
wheel class granted, the result is greater
than \(2^{3952160}\) since \(s\ge K-47730\).
At the finest dyadic cut, if the high choice
of wheel residue is postponed, the rank
still exceeds \(2^{47567}\). Even \(10^{15}\)
explicit operations per second for the entire
17,612,443-second upper budget allows fewer
than \(2^{74}\) operations. An algorithm that
requires one operation per basis member in
these representations cannot cover a successful
schedule at the target price. In contrast,
giving **both** the high binary bits and
the entire wheel early can give a singleton
group. The remaining problem is to isolate
its summation indices without first forming
the large matrix. The proof also allows a
direct calculation of a row sum in a different
representation.

### Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelmixedprivate.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelmixedprivate.py)
matched 10,296 factorizations and checked
178 equal-energy pairs. At insufficient
precision 66 of those pairs collided. The
7,680 conditional groups included 160 with
private indices. All their rank equalities
held. There were 620 counterexamples to
the nonempty-row rank rule without the
support hypothesis. All 23,040 small-rank
comparisons and the production exponent
bounds passed. On the M4 the run cost
.36 CPU seconds, .38 wall and 36,290,560
bytes peak RSS. The miniature results check
the local rules. Their collision frequencies
are not used to estimate the production tail.

### Wider cut after the fixed-gap check

Replace the two worst-case divisor bounds by
a common second moment in the energy gap.
Test the same conclusion at \(K-18000000\)
bits with exception below \(2^{-850000}\).
Verify the local split, ramified and inert divisor
inequalities for exponents through 64 and all
fixed gaps in a small box, including zero address
gaps. Compare a pointwise rational divisor count
in place of ideal divisors. Recheck the number
of cuts, the probability debit and the first-cut
rank with small integers.

## A shared second moment reaches 18 million free bits

The following refinement by a prime-researcher
uses the same input law. Put \(B_0=2^{K-18000000}\)
in (1) and \(L=2^{K+3}\). Fix the first gap \(k\)
and write \(\eta=\Delta+2kB_0\sqrt2\), of nonzero
absolute norm below \(L^2\). Let \(\tau_R\) count
ideal divisors in \(R=\mathbb Z[\sqrt2]\).
Then
\[
 \tau_R((\eta))^2 \le
 4\!\!\sum_{\mathfrak d\mid(\eta),\ \mathrm N\mathfrak d\le L}
                                    \tau_R(\mathfrak d)^6.    \tag{4}
\]
If a prime ideal norm exceeds \(L\), it occurs
just once and all remaining factors fit one
group, giving (4) with the factor four. Otherwise
greedily pack the prime ideal factors, with
multiplicity, into groups of norm at most \(L\).
Close a group only when the next factor would
overflow. Four groups would give norm greater
than \(L^2\) from the first two and the next
two. By submultiplicativity the square of the
full divisor count is at most the sixth power
of the largest group count.

Write \(\mathfrak d\cap\mathbb Z=q\mathbb Z\),
\(q>0\). Then \(q\le\mathrm N\mathfrak d\le L\)
by the order of one in the quotient, and
\(\mathfrak d\mid(q)\). For fixed \(k\) the
condition \(\eta\in\mathfrak d\) admits at most
one class of \(\Delta\bmod q\), giving at most
\(3L/q\) choices. For \(\tau_s\) the number
of ordered factorizations into \(s\) positive
integers, we have
\[
 \sum_{\mathfrak d\mid(q)}\tau_R(\mathfrak d)^6
                       \le \tau_{4225}(q).
\]
Indeed for a rational split prime at exponent
\(e\) the left local factor is
\((\sum_{i=0}^e(i+1)^6)^2\). For an inert prime
only the unsquared sum occurs. For a ramified
one the sum runs to \(2e\) and is bounded by
the split factor, by sending \(i\) to the pair
\((\min(i,e),i-\min(i,e))\). The product of
the two successor integers is at least \(i+1\).
The inequality \(\tau_a(n)\tau_b(n)\le\tau_{ab}(n)\)
follows by refining the two ordered factorizations
into an \(a\)-by-\(b\) table with the prescribed row
and column products, prime by prime. Therefore
\((i+1)^6\le\tau_{64}(p^i)\), the sum through
\(e\) is at most \(\tau_{65}(p^e)\), and its
square is bounded by \(\tau_{4225}(p^e)\).

After summing (4) we obtain, uniformly including
\(k=0\),
\[
 \sum_\Delta\tau_R((\eta))^2
 \le 12L\sum_{q\le L}\tau_{4225}(q)/q
 \le 12L(1+\log L)^{4225}<2^{K+7+114075}.
\]
For the second factor use the same bound on
\(-\Delta/3\) with \(l\) fixed, restricting to
multiples of three. Cauchy–Schwarz bounds the
sum of the product over the shared energy gap
by this same number. Charge \(2^{80}\) for
units on the two sides, both gap choices, the
start lifts and all 90 draws. The new exponent
of the union bound is
\[
 K+7+114075+80+3(18000000)+15-(2K-d-28)=-885795.
\]
There are fewer than \(2^{32}\) joint choices
of cut, draw and wheel convention. Thus the
exception in (3) can be replaced, over the
larger range, by \(2^{-78}+2^{-885795}\).
At \(j=148490646\) even a group with the full
wheel class supplied has rank greater than
\(2^{17952160}\) for every drawn odd root
outside this event. The finest-cut conclusion
still holds. This does not assign any probability
loss to a solver that bypasses the matrix.

The expanded replay, using the same command,
tested 65 local exponents and 3,840 ideal
counts at fixed gaps. The largest sum of
squared counts was 43,616. Substituting the
ordinary divisor count of the norm undercounted
130 cases. The second execution cost .36 CPU
seconds, .38 wall and 36,470,784 bytes peak.
No prime distribution or fitted parameter
enters the proof.
