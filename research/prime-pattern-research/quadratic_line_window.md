# How often does a random interval supply a full batch?

## Protocol · 2026-12-18

Use \(j=256\), the two signs separately,
the [sparse parameter law](quadratic_line_power.md)
and the deeper \(2^{26}\) cutoff with both
primitive gcds. For a uniform starting position
among all complete windows of \(W=2^{26}\)
successive odd parameters, bound the chance
of getting at least 5,171,096 accepted slots.
The earlier guarantee was 12.50904% on disjoint
blocks. Aim for at least 80% on sliding windows.
Keep actual prime density separate from the
finite sieve calculation.

Independently recompute the active prime counts
and fractions through \(2^{26}\) using a different
sieve and power algorithm. Check the exceptional
roots and both accepted-density estimates. Use the
absence of any divisors of \(A\) below the new
wheel or, if needed, include its inert exceptions.
Avoid products or powers on target-size integers.

For each parameter let \(S,T\) count the primes
where it is excluded, below and above a split
point \(P\) respectively. The second group includes
all larger gcd exclusions. With
\(B_r(a)=\sum_{i=0}^r(-1)^i\binom ai\), try
\[
 L(S,T)=\sum_{j=0}^5(-1)^j\binom Tj B_{r_j}(S)
\]
where \(r_j+j\) is odd. Use a decreasing degree
profile, with \(P=256,512,1024,2048,4096,8192\)
and maximal degrees up to 17 subject to an
endpoint budget. Minimize a rigorous one-sided
second moment upper bound. Test the expansion
of the square on complete residues, nonzero
frequency bounds, geometric window sums and
finite-interval rounding. Use both weighted
and unweighted controls. Check the lower bound
pointwise even on inputs with many exclusions.

Use small toy moduli \(3,5,7,11,13\), varying
the number and location of forbidden residues,
a direct cyclic enumeration and a Fourier
transform. Compare all nonconstant coefficients
and window variances, including a window longer
than the period. On short intervals compare exact
first and second moments against the endpoint
charges. A negative control should detect a
failure of naive independent positions or naive
truncation. No prediction training, full powers,
GPU or Colab.

### Finite certificate design before measurement

Use a separate sieve on arithmetic progressions
modulo 16 and binary powers from low bits first.
Recompute power sums through degree 11, and
multiply truncated generating series independently
of the earlier interval Newton calculation.
For the window bound allow elementary symmetric
sums of the large group to vary within intervals
given by its total mass, maximum element and
the upper bounds on the unknown gcd losses.

For a fixed large-prime support the prime-researcher
proposal is to compute the squared derivative norm
of the small-prime polynomial by a bivariate
integer product. Bound its maximum over the
large-coefficient box at vertices by convexity.
When the large support modulus exceeds the
window length, also test a sharper bound using
Parseval on the small support. Try term budgets
of \(2^{111}\) through \(2^{119}\), selecting
the smallest certified failure bound over valid
polynomials. Check both crossing and noncrossing
window kernels. Budget includes every discarded
term, even if the large gcd primes are unknown.

## A direct density check

Use the [independent program](quadratic_line_window.py).
We sieve four progressions modulo 16, starting the
sieve at the first composite multiple for each
sieving prime, and use low-bit-first modular powers.
The prime counts in classes 1, 7, 9 and 15 through
\(W=2^{26}\) are 494,573, 494,894, 494,342 and
494,856. The check of \(A,D\) in all four classes
again found only 7 and 7,207 in \(D\), none in
\(A\). The other classes cannot divide \(AD\).
Thus 989,431 primes give 3,957,718 forbidden
residues through \(W\), including the earlier
515,861 primes with 2,063,438 residues.

Write \(z_p=\nu_p/p\) for the fraction forbidden
at an active prime. Repeat the [earlier power sum
bounds](quadratic_line_supply.md) with integer
scale \(10^{17}\) and outward rounding. The sum
on each progression segment fits a signed 64-bit
integer, even using \(4(1+\log W)10^{17}<2^{63}\).
The actual division numerators never exceed
\(4\cdot10^{17}\). Compute elementary symmetric
sums by multiplying the degree-11 truncations of
\[
    \prod_{i=1}^{11}\exp\left((-1)^{i-1}
              \frac{z^i}{i}\sum_p z_p^i\right)
\]
in 112-bit ball arithmetic. An order-11 lower
and order-10 upper sieve, applied **directly**
to both complete wheels, gives the following
outward bounds.

| Wheel | Lower before large gcds, complete residues | Upper | Lower after gcds and endpoints |
|---|---:|---:|---:|
| \(2^{25}\) | 0.13157416 | 0.13158649 | 0.12366811 |
| \(2^{26}\) | 0.12651375 | 0.12652981 | 0.11891152 |

For the lower bound after conditioning, subtract
the upper sieve times the large gcd mass, at most
\[
 G=2(0.00003714)+0.058664890+
 (6643856-6283258)/2^{28}.
\]
Use the previous order and split-prime estimates.
At most \(G_0=2\cdot3610184+6643856\) further
residues occur. With \(C_0\) wheel residues, charge
\(\sum_{i=0}^{11}\binom{C_0}i\) endpoint errors
on the initial sieve, plus \(G_0\sum_{i=0}^{10}
\binom{C_0}i\) on the union bound. Each combined
CRT class, including the term with no wheel
restriction, costs one absolute error. Divide
by the raw length \(2^{252}\).

## A lower polynomial with controlled variance

Work first with independent uniform residues at
all active primes, including the unknown larger
ones. The local exclusion indicator is \(I_p\),
and \(S,T\) are the two groups of hit counts.
The proposed \(L(S,T)\) is pointwise at most
the survivor indicator. For \(S>0\),
\(B_r(S)=(-1)^r\binom{S-1}r\), so every term
is nonpositive. At \(S=0\) it is \(B_5(T)\).
The multilinear expansion selects at most one
residue per prime. If \(C_s,C_l\) are upper
bounds on the total numbers of forbidden
residues in the two groups, a term count is
\[
 C=\sum_{j=0}^5\binom{C_l}{j}
               \sum_{i=0}^{r_j}\binom{C_s}{i}.
\]
Take \(C_l=3957718-C_s+G_0\). This counts even
incompatible choices of residues.

Let \(L_W\) be the average over offsets \(0\)
through \(W-1\) and \(\mu\) the complete-residue
mean. The following variance bounds hold without
knowing any of the root locations. For a squarefree
support of primes \(Q\) let \(q\) denote their
product. At a frequency with reduced denominator
\(q\), the coefficient of \(L\) is the product
of the local nonconstant coefficients of \(I_p\)
for \(p\in Q\) times the mixed partial derivative
\(\partial_Q L\) of its multilinear expansion at
the means \(z_p\). This follows by multiplying
the one-prime Fourier series. Each local
coefficient is bounded by \(z_p\).

Over all nonconstant frequencies with denominator
dividing \(q\), the sum of the squared normalized
window factors is \(r(q-r)/W^2\le q/W\), where
\(r=W\bmod q\). Count ordered equal-residue
offsets by orthogonality and subtract the constant.
Thus the variance is bounded by
\[
 W^{-1}\sum_{Q\ne\varnothing}
       (\partial_Q L)^2\prod_{p\in Q}\nu_p^2/p .
\]
If the product of just the large primes in \(Q\)
is \(q_l\ge W\), fix any frequency on the small
support. Sum the squared window factors over all
frequencies modulo \(q_l\), including nonprimitive
ones. Only equal offsets survive, giving \(q_l/W\)
even with the translation by the small frequency.
We can therefore sum the small factors by Parseval,
replacing \(\nu_p^2/p\) there by \(z_p(1-z_p)\).
At the chosen split this applies from two large
primes onward.

### Computing the derivative sums

For the small group, construct a matrix \(G_{uv}\)
by summing the coefficients through bidegree
\((u,v)\), i.e. over the full prefix rectangle,
in
\[
 \prod_{p\ {\rm small}}\left(
  1-z_p x-z_p y+(z_p^2+w_p)xy\right).
\]
Use \(w_p=\nu_p^2/p\) or \(z_p(1-z_p)\) as just
derived. This Gram matrix is positive semidefinite:
it is the second moment of the polynomials
\(B_u,B_v\) expanded at independent variables
of means \(z_p\) and variances \(w_p\).
Equivalently, expand both in centered monomials
and use orthogonality to get the mixed derivative
sum, including the empty small support. The code
uses integer coefficients after clearing \(p^2\)
in every factor. It encloses the final entries
by rounding down and up in units of \(10^{-17}\).

Let \([\lambda_-,\lambda_+]\) contain the total
mass of the large group. Subtract the exact small
mass from the wheel mass and allow up to \(G\)
extra. Put \(\eta=4/P\) at split point \(P\).
After deleting any \(s\) large support primes,
the remaining mass is at least
\(a=\max(0,\lambda_--s\eta)\). For \(l\ge1\)
its symmetric sums satisfy
\[
 \frac{a^{l-1}(a-\binom l2\eta)_+}{l!}
 \le e_l\le\frac{\lambda_+^l}{l!}.
\]
The lower bound follows by charging every equal
pair in the expansion of the mass to power \(l\).
The upper bound drops the distinctness condition.

For that support the residual small polynomial
has degrees \((r_s,\ldots,r_5)\) with coefficients
\(v_l=(-1)^l e_l\), \(0\le l\le5-s\), up to a
common sign. Maximize \(v^{\mathsf T}Gv\) on
this coefficient box by testing the vertices,
using the appropriate submatrix of \(G\).
Convexity justifies the maximum there. The mass
of all large supports of size \(s\) is at most
\((4\lambda_+)^s/s!\), since \(\nu_p\le4\).
At \(s=0\) subtract a lower bound on \(\mu^2\)
for the empty support. The mean lower bound uses
the same coefficients and \(G_{r_j,0}\), with
the lower endpoint of each interval product.

### Returning to finite windows

There are \(J=2^{252}-W+1\) complete sliding
starts. Each expanded CRT term in an offset
has mean error at most \(1/J\). Each term pair
at two offsets is either incompatible or one
class modulo the lcm, with the same bound.
Since the constant term of \(L\) is one and
\(0<\mu\le1\), the centered expansion of \(L-\mu\)
has absolute coefficient sum at most \(C\).
Consequently the finite mean is at least
\(\mu-C/J\), and its variance is at most the
complete variance plus \(C^2/J\). This allows
arbitrary dependence within the interval.
Use the one-sided variance bound \(v/(v+g^2)\)
where \(g\) is the gap from the lower mean to
\(5171096/W\).

## Result and independent controls

For \(P=8192\) the 252 small primes have 1,002
forbidden classes. The winning orders are
\((15,10,7,4,1,0)\). They give
\(C=15778860879331877583391087791048037\).
The complete mean exceeds 0.0979430525, and
the finite variance is below \(5.719892\cdot10^{-7}\),
including about \(3.44\cdot10^{-8}\) for endpoints.
The failure probability is below 0.00130930.
Thus **over 99.86907% of all sliding starts**
supply the full threshold after the deeper wheel
and both gcds, for either fixed sign. This strengthens
the earlier guarantee by changing the window law.
It is a guarantee on the number of screened
candidates. Every such window still has pairwise
coprime real ideals by the difference argument.

For comparison, splits at 1,024, 2,048 and 4,096
gave failure caps of 0.005922, 0.002592 and
0.005126. The smaller two declared split points
did not give a qualifying decreasing profile with
positive gap in the search. Every bound is a
finite inequality on the same population, with
no fitted prime labels.

The prime-researcher check used trial division
on the prefix and independently exponentiated
the bivariate log in \(x+y,xy\) at 64 decimal
digits. With the wider wheel mass interval
\([2.00473550270,2.00473550410]\), the success
floor was 0.99869070702, agreeing through nine
decimal places. The production certificate uses
integer Gram bounds and rational vertices.
The [replay](quadratic_line_window.py) verified
60,060 toy Fourier coefficients, both Gram
contractions by direct mixed derivatives and
16 windows including a wrap beyond the period.
Dropping the final negative term caused an
overcount in all four controls. The final M4
run used 0.69 CPU seconds, 0.71 wall seconds
and 68,599,808 bytes peak on one low-priority
core. The independent small Gram check used
0.07 CPU seconds and 16,646,144 bytes peak.
No target powers or additional holdouts.

Expected independent draws until a sufficiently
populated window are below 1.00132. At 1 ms per
raw slot this costs less than 0.778 days including
rejected windows. Three attempts fail below
\(2.25\cdot10^{-9}\). The signed proof and replay
price is unchanged. Uniformly choosing candidates
inside accepted windows still requires a model of
the location of primes in those windows.
