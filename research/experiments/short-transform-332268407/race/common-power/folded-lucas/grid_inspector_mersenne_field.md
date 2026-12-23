# A shared binary-field parity for Mersenne primality

Put \(Q=2^p,\ M=Q-1\) for odd \(p\ge3\). Use the same two bits at
every nonzero element a of every binary field of odd degree.
The first is its absolute trace. The second is
\(T(a)=[\operatorname{ord}(a)=3\bmod4]\). Then
\[
              [M\ {\rm prime}]=
       \bigoplus_{a\in\mathbf F_Q^\times} T(a)\operatorname{Tr}(a).
\]
The formula agreed with independent FLINT primality on all seven
odd exponents through 15. On the [December 20 selection](grid_inspector_mersenne_budget.md)
even sampling from the best class selected by the trace probes below
needs **over 6.27 quadrillion draws** for a 50% chance of seeing
a discrepancy on one composite. This grants the order bit for free.

A second approach tries to compute the summands using simple traces
and then sum those traces all at once. At the smallest eligible prime
exponent, even **155,715,357 adaptive trace bits** per field point
cannot compute T everywhere on a composite under the degree condition
below. An aggregate-only algorithm could avoid computing individual
summands. [Offline replay](grid_inspector_mersenne_field.py)

## From one complete square sum to two bits

Lift a to the unique M-th root of unity A reducing to it in the
unramified 2-adic extension. All formulas with A are exact before
reduction. Write
\[
 G(A)=\sum_{x\bmod M}A^{x^2},\qquad
 H(a)=\sum_{x=1}^{(M-1)/2}a^{x^2}.
\]
Multiplication by \(2^{(p+1)/2}\) permutes the pairs \(\{x,-x\}\)
and doubles their square exponents. Thus \(H^2=H\) and
\(G(A)=1+2H(a)\bmod4\), using the integer bit on the right.

For \(d=\operatorname{ord}(a)\) and \(s\) coprime to d,
\[
 G(A^s)=(s/d)G(A),\qquad
 G(A)G(A^{-1})=M^2/d,\qquad G(A)^2=(-1/d)M^2/d.
\]
In fact the sum repeats the complete d-term sum \(M/d\) times.
On an odd prime modulus the first equality follows by counting
squares. At prime power \(q^e,\ e\ge2\), summing over lifts of a
residue modulo \(q^{e-1}\) forces that residue to be divisible by
q and leaves q times the sum at exponent \(e-2\). The Chinese
remainder theorem multiplies these ratios. For the product use the
invertible substitution \((x,y)\mapsto(x+y,x-y)\) modulo d
and sum the resulting geometric series.

Every primitive input therefore gives \(G(A)^2=-M\) and the same
unit-shift rule as at a prime, at **all** precisions. Modulo four
the product gives
\[
 H(a)+H(a^{-1})=T(a)\quad\text{in }\mathbf F_2.
\]
For a direct verification of the parity, orthogonality gives
\[
 \sum_a H(a)\operatorname{Tr}(a^{-1})
   = p\,\#\{1\le x\le (M-1)/2:x^2=1\bmod M\}\pmod2 .
\]
Each trace component gives the same count by the doubling symmetry.
The count is \(2^{\omega(M)-1}\) since each odd prime power has
exactly two roots of one. The corresponding sum with
\(\operatorname{Tr}(a)\) is zero since \(-1\) is a nonsquare
modulo at least one prime dividing M. Add the sums and invert the
variable in the first. A prime power here must be prime. An even
power cannot be seven modulo eight, and for odd \(e>1\) the odd
integer \((b^e+1)/(b+1)>1\) cannot divide \(2^p\).

Independently, on all field points of exact order d the sum of a
is \(\mu(d)\bmod2\) by Möbius inversion of the sums over d-th roots.
Its trace has the same value. Among squarefree divisors of M
exactly half are three modulo four, by toggling a prime of that
class. This gives the same parity, including on repeated factors.

## How far the shared calculation goes

Distinct prime degrees have only the elements zero and one in common.
The nonzero shared element has \(T(1)=0\). Within one degree, group
by squaring and inversion. On any orbit of size \(2p\) take one
representative and use only
\[
        T(a)\operatorname{Tr}(a+a^{-1}).
\]
For prime p all points other than one have this orbit size.
Inversion cannot be a power of the odd-order Frobenius action
unless the point equals its inverse. For composite odd degrees the
same rule works with the actual orbit length because the half orbit
still has odd size.

Put \(K_0=-2,\ K_1=1,\ K_n=-K_{n-1}-2K_{n-2}\).
For prime p the number of orbits with nonzero trace weight is exactly
\[
                        \frac{Q-1-K_p}{4p}.
\]
Indeed the curve \(y^2+xy=x^3+1\) has four points over the binary
field. For \(x\ne0\) the two possible y values are counted by
\(1+(-1)^{\operatorname{Tr}(x+1/x)}\), by dividing by \(x^2\)
and using trace invariance under squaring. The point at zero and
the point at infinity give two more. The elliptic curve point count
recurrence therefore gives
\(K_p=\sum_{x\ne0}(-1)^{\operatorname{Tr}(x+1/x)}\) and
\(|K_p|\le2\sqrt Q\). Even the smallest exponent in the current
pool, 332,237,683, needs over \(2^{332237651}\) orbit visits.

On a composite the only discrepancies from the prime prediction
\(T(a)=1\) away from one occur at nonprimitive a. At reported
trial depth b, every prime divisor is at least \(2^b\). The
fraction of nonprimitive points is bounded by
\[
 \sum_{q\mid M,\ q\ {\rm prime}}1/q \le p/(b2^b).
\]
On the 2,032,620 highest-probability candidates the largest upper
bound is \(7.966614\cdot10^{-17}\) rounded up.
One uniform draw per label over all 2,329,787 inputs has probability
below \(1.551\cdot10^{-10}\) of seeing even one nonprimitive point
before conditioning. These estimates assume the recorded depths
and apply even if the drawn points on different labels are correlated.

## Can a short list of traces compute T?

Fix an archived candidate. On \(U=\mathbf F_Q^\times\setminus\{1\}\)
permit adaptive queries \(\operatorname{Tr}(f(a))\) with arbitrary
rational functions over the field, regular on U. Allow arbitrary
postprocessing and dependence on p. On each path require total
rational degree at most \(D=2^{p/32}\), using the maximum of reduced
numerator and denominator degrees. Linear observations of a,
its inverse and power traces are included. Every realized path of
length at most \(\lfloor15p/32\rfloor-32\) contains a primitive point.

Here and below use the additive character
\(\psi(z)=(-1)^{\operatorname{Tr}(z)}\). A phase f that equals
\(g^2+g\) over the algebraic closure is constant **after applying
the character** on U. Coefficient Frobenius sends g to either g or
\(g+1\), so the trace of \(g(a)^2+g(a)\) is fixed. Otherwise, reducing
partial fractions by subtracting terms \(g^2+g\) leaves a nonempty
set of poles of odd order. For odd j these persist under \(X^j\).
Away from zero and infinity each pole has j distinct preimages.
At zero and infinity its reduced order multiplies by j.

For a nonconstant reduced phase and \(j\mid M\) this gives
\[
 \left|\frac1j\sum_{\substack{x\ne0\\ x^j\ne1}}\psi(f(x^j))\right|
                       \le 8D\sqrt Q .
\]
The standard additive Weil bound uses at most the sum of the pole
orders and the number of poles times \(\sqrt Q\), with the excluded
regular points charged separately. The degree is at most jD and
there are at most \(j+2\) further excluded points. The same argument
bounds two distinct odd substitutions with degrees at most KD
each by \(16KD\sqrt Q\) before normalization, excluding preimages
of one under either substitution. The difference has a reduced pole
because the two lists of reduced poles differ in cardinality away
from zero and infinity, or in order at zero or infinity.

Expand a realized path of length r as a product of r signed
character indicators divided by \(2^r\). The constant phases all
contribute with positive sign by evaluation on a witness for the
path. Their total weight is \(c\ge2^{-r}\). The count on the j-th
powers in U is therefore \(c(M/j-1)\) with absolute error at most
\(8D\sqrt Q\). Start with \(j=1\) and subtract counts for all
prime divisors j. There are at most \(p/76\) of these and the sum
of their reciprocals is below \(1/152\) since each is at least
\(2p+1\). The surviving count is at least
\[
             c(151M/152-1)-8(1+p/76)D\sqrt Q>0
\]
through the stated depth for \(332192831\le p<10^9\).
On a composite, a proper pair of factors includes a member \(d>1\)
equal to one modulo four. A point of order d has \(T=0\), and its
path also contains a primitive point with \(T=1\).

## Can a learned sampler concentrate the discrepancies?

At p = 11 the traces of a and its inverse raise the discrepancy
rate from 88/2,046 to 33/495 in the best class, a **1.55×** lift.
At prize size any realized path of at most \(\lfloor7p/16\rfloor\)
queries in the same rational model changes the absolute rate by
less than \(2^{-3450000}\). The conclusion holds for arbitrary
mixtures of uniform draws from selected paths. This includes
filtering for \(\operatorname{Tr}(a+a^{-1})=1\), which selects the
orbits with nonzero trace weight uniformly because their sizes agree.

For the proof use ordinary integer signs. Let \(I_j(a)\) indicate
that a is a j-th power, for \(j\mid M\). Then
\[
  1-T(a)=\frac12\left(1-
  \prod_{\substack{q^e\parallel M\\q\equiv3\bmod4}}
       \left(1+2\sum_{i=1}^e(-1)^i I_{q^i}(a)\right)\right).
\]
Indeed \(I_{q^i}=1\) up to the q-adic valuation of
\(M/\operatorname{ord}(a)\), making the inner expression minus
one precisely at odd valuation. The product gives the sign of
this quotient modulo four. The minus sign uses \(M=3\bmod4\).
The expansion uses individual \(I_j\) since coprime indices
multiply under intersection. Its absolute coefficient sum is
bounded by \(A=\prod_{q^e\parallel M}(1+2e)\le3^{p/76}\).

Let C be the path and \(\rho\) the discrepancy rate on U. The
preceding count for each j gives
\[
 \left|\Pr(T=0\mid C)-\rho\right|
 \le\frac{(A+1)8D\sqrt Q}{c(M-1)-8D\sqrt Q}
 <2^{-3450000}.
\]
Here \(c\ge2^{-7p/16}\) and \(3^{200}<2^{317}\).
Thus each fresh draw, even with the filter chosen from previous
results, has conditional discrepancy probability below
\(7.97\cdot10^{-17}\) on the specified selection. Multiplying by
\(6.27\cdot10^{15}\) gives less than one half. The same union bound
applies to uniform draws without replacement from a fixed class.
This argument concerns selection by the allowed observations.
It gives no lower bound on computing a parity directly.

## Could the unsymmetrized bit be easier to predict?

On uniform U the prediction accuracy for H from **any** fixed
\(\lfloor p/5\rfloor\) such queries exceeds the best constant
accuracy by at most \(2^{-5700000}\). The same bound holds for
\(\lfloor p/10\rfloor\) adaptive queries. At a squarefree M the
constant accuracy is exactly one half. Centering handles the
possible bias from orders that are squares.

Write \(h(a)=(-1)^{H(a)}\). At order d the complete sum gives
\(h(a^s)=(s/d)h(a)\) for every unit s modulo M. On nonsquare d
a negative symbol pairs the two signs. Let
\(K=2^{\lfloor15p/64\rfloor}\) and S be the odd positive units
through K. The reciprocal bound gives \(|S|\ge K/4\).
On each order class \(U_d\) average the sum of \(h(a)\psi(f(a))\)
over substitutions \(a\mapsto a^s\). Apply Cauchy–Schwarz and extend
the squared norm of the inner average to all nonzero elements,
defining \(\psi(f(1))=0\) in that norm. For a nonconstant reduced
phase the diagonal costs at most M per pair. The preceding two-map
bound controls every off-diagonal pair. The normalized absolute
correlation is at most
\[
 \frac M{M-1}
 \sum_{\substack{d\mid M\\ d>1}}\sqrt{|U_d|/M}
 \left(\frac4K+\frac{16DK\sqrt Q}{M}\right)^{1/2}.
\]
Indeed the Jacobi weights for each d have modulus one and are fixed
during its norm bound. The sum of square roots is at most
\(\sum_{j\mid M}j^{-1/2}\le(1-2^{-38})^{-p/76}<1.00005\).
Subtracting the mean of h adds at most \(8D\sqrt Q/(M-1)\)
on nonconstant phases and gives zero on constants. Thus every
centered correlation is at most \(2^{4-15p/128}\).

A fixed Boolean decoder of r bits has Walsh coefficient absolute sum
at most \(2^{r/2}\) by Parseval. An adaptive tree has at most \(2^r\)
leaves, with coefficient absolute sum at most one per path. The
advantage over the best constant is at most half the centered
correlation with the decoder. Since \(11p/640>5709564\), both
claims follow. This bounds prediction of a summand under the
specified observations. It leaves the global parity itself open.

## Replay

The reduced replay checked 43,681 field points, 403,525 power shifts
and 299 direct quadratic sums against the trace implementation.
It checked 49 points in a subgroup at degree 21, including the
square order 49. For the reduced fields the fixed probes were an
initial segment of the traces of \(a,a^{-1},a^3\). At p = 11
all 88 exceptional nonidentity points shared their probe answers
with primitive points. The best two-bit truth table predicted H
with 51.61% accuracy on that field. The counts with nonzero trace weight
were 1, 1, 5, 15, 45, 161 and 543 for odd degrees 3 through 15.
Three of the 45 at degree 11 disagreed with the prime prediction.

One low-priority single-thread M4 replay took 0.87 CPU seconds for
the finite fields and 5.09 CPU seconds including archive bounds.
Only the bounds and selection used prize-size data.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_mersenne_field.py
~~~
