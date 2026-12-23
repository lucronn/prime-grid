# The Gaussian class product and one more binary digit

## Protocol · 2026-12-18

Use the accepted [one-layer family](quadratic_single.md).
A query asks for odd multiples of \(\ell=Zj/2=2^k m\)
with \(m\) odd, \(j\) a positive odd label divisor and
\(k\ge3\). Test a product over Gaussian norms that sums
the [odd projective directions](quadratic_line_orbits.md)
and the dyadic directions together. Recover all original
labels by descending divisibility inversion. Count integer
solutions before reducing to parity. Keep both zero
outcomes and multiplicities. No predictive holdout or
accelerators.

1. Use the two unsigned horizontal rows of squared norms
   \(a,b\), \(a+2b=A\), with \(a,b=5\bmod8\).
   Multiply the first Gaussian row by the conjugate of the
   second. Test the Hecke common-divisor corrections and
   whether a single extra dyadic digit breaks the
   conjugation tie. Test the exact local division of odd
   content before passing to the group of unit directions.
   Include primes dividing one or both row norms, powers,
   vanishing rows and mixed moduli. Find counterexamples
   to dropping nonunits, to quotienting the full product
   by conjugation after reducing modulo two, and to
   forgetting corrections outside the admitted domain.
2. Given the small rational factorization, use Gaussian
   prime factors and the second binary character layer on
   the odd wheel to solve for allocation bits. Test the
   genus condition, ranks, conjugation and high-bit lifts.
   Compare the complete class product, allocation solver
   and direct positive-square counts for the same 252
   small blocks through degree 1,023 and all 526 labels.
   Separately test additional compositions of small
   split primes through 97 with exponents one through
   four and odd levels including \(7,17,23,31,41\)
   and products. Measure one-time setup, construction,
   branches, empty terms, exact verification and recovery.
   Include the cost of acquiring each factorization.
   A gain conditional on factoring and a supplied norm
   pair needs a separate bound on the remaining sum.
3. Bound how often more than one exact angular allocation
   survives at the same pair of norms. Use the actual
   \(2^{25}\) split wheel and the full distribution of
   starts. Try a deterministic lower bound on the number
   of distinct norm pairs left by all separate local
   conditions, before requiring an integral allocation.
4. Test a linear separation of the two norm variables
   **after** the class sum, retaining the full weighted
   degree test and admissible inputs. Seek a triangular
   minor near the boundary \(ab=\ell^2\), first in
   unrestricted small controls and then with every
   diagonal entry arising on an accepted start at a
   common \(Z\). Use the previous angular incidence
   estimates, a third divisor moment and a spacing
   argument. Distinguish an intermediate rank from
   the work for a single weighted coefficient.
   Charge generation, verification, recovery and
   independent replay before crediting any gain.

### Controls fixed before measurement

Use every pair of distinct \(1\bmod4\) primes up to 97
with exponents one to four and product \(1\bmod8\).
Use odd moduli \(1,5,7,9,17,23,31,41,49,119\).
Add squarefree triples with the same residue at
\(7,17,119\), and planted \(u^2+(8m)^2\) for every
odd \(u\le127\) coprime to \(m\) on the same modulus
list. Time the complete branch search with final
Gaussian products and compare all outputs to explicit
allocations. Check the group algebra including local
lifts on the small original queries. For the integral
Hecke correction use all pairs of norms five modulo
eight through 255, including rejected inputs.

For the rank test use the previous 100,000-bit angular
cell theorem at slope one. Test the proposed stochastic
rounding proof of the third moment by exact inequalities.
For small controls at \(Z=16,32,48,64\) find minor
witnesses with \(A=7\bmod8\) through 1,023 and
\((A,Zs)=1\) at every allowed slope. Verify the full
minor by explicit norm pairs and direct class equality.

### Single pass and local extension

The first divisor-query pilot returned 405 positive
representations in the 526 slots. The surviving Gaussian
product itself carries the slope in its imaginary part.
Replay the 252 blocks with one traversal per block at
the base spacing, clearing the arithmetic caches first.
Recover all labels from these products and compare with
the 21-level calculation and direct square pairs.
Keep the per-pair controls, including content, conjugation
and exact integer multiplicity. Test the stronger count
of locally possible norm pairs with the *first slope
already fixed*, requiring solvability at every prime
power of the full wheel and determinant. Check the
finite-field count on primes through 43 and the special
three-adic construction through precision \(3^6\).

Also add a binary equation from the angular condition
at two itself. Allocation bit \(b\) can first affect
the slope at bit \(b+2\), and the affected columns
should be exactly the primes five modulo eight.
Check the equation through the requested valuation,
keeping the ordinary conjugation convention. Compare
its complete cost and the number of final verifications
against the first pilot with only odd equations. Apply
both to all 6,020 supplementary coefficient cases.

## A single product for all directions

Write \(N_s=A^2-2Z^2s^2\), and reserve \(N\) without a
subscript below for a product of two row norms. The
two integral rows of the [line calculation](quadratic_line_theta.md)
are Gaussian integers \(x,y\) with squared lengths \(a,b\)
and \(a+2b=A\). Make each horizontal, meaning odd real
part and even imaginary part, and identify opposite
vectors. For rows sharing the dyadic line of slope
two modulo four, both norms are five modulo eight.
The two horizontal choices of chart related by conjugation
had been distinguished using slope two versus six modulo
eight. Here a different choice eliminates that tie.

Take \(\ell=Zj/2=2^k m\) for the odd-multiple query \(j\).
Let \(G_m=(\mathbb Z[i]/m)^\times/(\mathbb Z/m)^\times\),
the group of nonisotropic projective directions.
It acts on the odd lines by multiplication. Quotienting
also by the image of \(i\) would identify quarter turns
and lose the horizontal convention. At two use the
horizontal slope group modulo \(2^{k+2}\), with law
\((u+v)/(1-uv)\) on even slopes. These are the two
components of the group used here.

For each row of norm \(a\), insert its dyadic slope and
**every** nonisotropic odd line containing the row in
a group algebra element \(F_a\), with multiplicity.
Use inversion of group elements for \(F_b^*\). In
\(F_a F_b^*\) extract the coefficient of
\[
       (2^k,1_{G_m}).
\]
At a prime dividing \(m\), at least one row has unit
norm because \(A\) is a unit. Thus the common line is
unique whenever the determinant vanishes modulo \(m\).
At two write \(z=x\bar y=u+iv\). The test is exactly
\[
       m\mid v,\qquad v=2^k u\bmod 2^{k+2}.
\]
Here \(u\) is odd. For the two separate slopes their
difference agrees with the group difference at this
target modulo \(2^{k+2}\), since the denominator differs
from one by a multiple of four. Equivalently the selected
slopes differ by \(2^k\) on this lifted level.

At the shorter modulus \(2^{k+1}\) the desired element
is its own inverse. Conjugation gives equal contributions
in pairs, so reducing there modulo two gives zero. On
the new level **exactly one conjugate** satisfies the
displayed test whenever \(v_2(v)=k\). This is a direct
binary readout with no division by two in the field.
A row with both coordinates zero at some odd prime can
contribute through several lifts. Dropping such rows
would already lose 273 incidences across the small
divisor queries in the replay.

### From classes to one integer norm

Let \(R(c)\) be the formal sum of all horizontal Gaussian
integers of odd norm \(c\), modulo sign, in the integral
multiplicative monoid algebra. This is invariant under
conjugation. The prime-researcher Hecke identity is
\[
 R(a)R(b)=\sum_{d\mid(a,b)}
  \chi_{-4}(d)[d]\,R(ab/d^2).
\]
At a split prime this is the convolution of the two
intervals of exponents allocated to one Gaussian prime
over it. Each inner interval shrinks by one step at
both ends and gains one real prime factor. At an inert
prime only even norm exponents occur and each gives a
single real factor. The alternating sum cancels for
two odd exponents, vanishes for unlike parities and
equals the product for two even exponents. Multiplication
across odd primes proves the identity.

Every \(d\) divides \(A\). A selected term has
\(0<|v|\le\sqrt{ab}\le A/\sqrt8\) and
\(|v|=(Z/2) s\) with \(s\) a positive odd label divisible
by \(j\). Since \((A,Zs)=1\) at **every** admitted
label, \(d\mid v\) forces \(d=1\). This also explains
why the identity cannot be simplified off the admitted
domain. At \(a=b=5\) the horizontal real product 5 has
multiplicity two on the left and one in \(R(25)\).

Thus for a fixed row pair it suffices to use \(R(N)\)
at \(N=ab\) and the two congruences. With \(j=1\) every
selected \(z\) returns its label directly as \(2|v|/Z\).
This gives one traversal of the norm pairs for **all**
labels. The integrated integer formula is
\[
 H_s=\sum_{\substack{0<b<A/2\\b=5\bmod8}}
 \#\{u>0:\ u^2+(Zs/2)^2=b(A-2b)\}.
\]
Completing the square gives
\((A-4b)^2+8u^2=A^2-2Z^2s^2\), the original one-layer
equation. The class multiplication removes the explicit
direction table but leaves the original difficulty in
this scalar form.

## Computing a supplied coefficient

### Content and the two-primary part

For each \(p^f\parallel m\) let \(e=v_p(N)\). If
\(e<2f\), the condition \(p^f\mid v\) forces \(e\)
even by the norm equation. Otherwise no parity condition
is needed. Put
\[
 c=\prod_{p^f\parallel m}p^{\min(f,\lfloor e/2\rfloor)},
 \qquad N'=N/c^2,\qquad m'=m/c.
\]
Every selected \(z\) is divisible by \(c\) in both
coordinates. Conversely multiply any selected \(z'\)
of norm \(N'\) at odd level \(m'\) by \(c\). The
dyadic condition is preserved, and \((N',m')=1\).
This implements all the vanishing-row cases without
listing the preimages of the odd lines.

Equivalently at the operand level put
\(d_x=\gcd(m,\Re x,\Im x)\). A compatible row divided
by \(d_x\) has unit norm at \(m/d_x\) and contributes
the sum of lifts of its line to \(m\). At the requested
degree \((d_x,d_y)=1\), and compatible partial lines
then have one common lift from the two moduli, by CRT.
At a completely missing prime power the lift includes
every element of its local group. In the binary group
algebra this full sum is nonzero even when the group
has even order. Replacing it by its augmentation loses
the term. For example on a cyclic group of order
\(2^r\) the full sum equals \((1+g)^{2^r-1}\).

### Binary systems from odd primes

If any inert rational prime has odd valuation in \(N'\),
there is no allocation. Even inert exponents supply a
real scalar. For the split primes \(q_i^{e_i}\parallel N'\)
choose horizontal Gaussian primes \(\pi_i\) and write
the remaining factors as
\(\pi_i^{e_i-a_i}\bar\pi_i^{a_i}\),
\(0\le a_i\le e_i\).
At \(p\mid m'\) put
\[
 M_p=p-\chi_{-1}(p),\quad
 u_i=\pi_i/\bar\pi_i,\qquad
 (-1)^{v_{pi}}=(q_i/p).
\]
In the norm-one group modulo \(p\),
\(u_i^{M_p/2}=(-1)^{v_{pi}}\). For a split \(p\)
evaluate in the two factors of \(\mathbb F_p[i]\)
and use the quadratic character of the ratio. For an
inert \(p\), conjugation is the \(p\)-power map and
\(u_i=\pi_i^{1-p}\), giving the same assertion.
Reality of the product requires
\(\prod u_i^{e_i-2a_i}=1\).
The first test is therefore the genus equation
\(\sum_i v_{pi}e_i=0\bmod2\).

Suppose \(l_i\) is the current low part of \(a_i\)
modulo \(B_0=2^j\). For each \(p\) with \(4B_0\mid M_p\),
the next bit \(\epsilon_i\) must satisfy
\[
 (-1)^{\sum_i v_{pi}\epsilon_i}
   =\prod_i u_i^{(e_i-2l_i)M_p/(4B_0)} .
\]
A right side outside \(\{1,-1\}\) rules out this branch.
An exponent with \(l_i+B_0>e_i\) cannot set this bit.
The mask of the system is the same quadratic-character
matrix restricted to the available columns and rows.
Every original wheel prime has \(8\mid M_p\), allowing
at least two such bit layers whenever it remains active.

If some \(e_i\) is odd, fix one such \(a_i\) even in the
first layer. Conjugation complements all \(a_i\) to
\(e_i-a_i\), making this a unique choice per pair.
In the squarefree case a matrix with kernel consisting
only of zero and the exponent parity vector now gives
at most one allocation. If all exponents are even,
retain both choices and use the extra dyadic digit in
the final test. No assertion of random independent
columns is needed.

### A simultaneous bit at two

For \(4B_0\le2^k\) compute the slope of the current
product modulo \(8B_0\), ignoring odd real scalars.
It is the slope of \(\prod\pi_i^{e_i-2l_i}\).
Negative powers may be reduced modulo \(8B_0\) in
the exponent since each horizontal unit is one modulo
two and repeated squaring raises the precision by at
least one bit. For one allocation increment the angular
multiplier is \(\bar\pi_i/\pi_i\). Its slope is
\(-2\Re\pi_i\Im\pi_i/((\Re\pi_i)^2-(\Im\pi_i)^2)\).
This is four modulo eight exactly when \(q_i=5\bmod8\)
and zero modulo eight otherwise. Doubling an angle with
slope \(t\) gives \(2t/(1-t^2)\). Raising the multiplier
to \(B_0\) therefore toggles the bit of value \(4B_0\)
exactly on those same columns. Adding to any even slope
does not change this conclusion modulo \(8B_0\).
The current slope must first agree with \(2^k\) modulo
\(4B_0\). Its mismatch at the next bit is one more
linear equation on \(\epsilon_i\).

The replay enumerates the affine solutions of each
binary system. Every terminal allocation is checked
against the **full** odd prime powers and dyadic target.
When one conjugate was fixed early, either sign of the
last lifted digit is accepted, returning the same positive
pair. These equations filter actual allocations. They
require the input factorizations and do not establish
a bound on the number of remaining branches in general.

### Refinement after the first minor

The first finite bounds gave a third-moment exponent
of 57,200 and a rank exponent of 21,288. Test the
prime-researcher refinement with a rounding weight
of 512 per prime factor and a 1,300-bit tail, targeting
29,400 and 35,188 respectively. Also audit the earlier
collision and mask arguments, distinguishing a residual
kernel in the linear system from a verified second
solution.

## Two bounds on ambiguity

### Exact collisions

Take the base spacing \(\ell=Z/2\). For fixed \(Z\),
two different surviving products for the same \(a,b\)
require different positive slopes. At a single slope
the positive real part and both magnitudes are already
determined. For \(s_1<s_2\) the two real coordinates obey
\[
 (u_1-u_2)(u_1+u_2)=\ell^2(s_2^2-s_1^2).
\]
There are at most \(\tau(\ell^2(s_2^2-s_1^2))\) choices,
each fixing \(N=ab\). The at most \(\tau(N)\)
factor pairs determine \(A=a+2b\). Both divisor
arguments are below \(X^2\), where \(X=2^{166096422}\).
For every positive integer \(t<X^2\),
\[
 \log_2\tau(t)<332192844/17+65536\cdot29<21441300 .
\]
Primes at least \(2^{17}\) cost at most one bit per
factor with multiplicity. Smaller primes number at
most 65,536 and each exponent plus one is below \(2^{29}\).

There are fewer than \(2^{50}\) slope pairs and
\(2^{86590820}\) possible \(\beta\) in \(Z=hL\beta\)
by the [wheel bounds](quadratic_spectrum.md).
Dividing by the more than \(2^{141096327}\) accepted
starts gives
\[
 \Pr(\text{a multiple allocation anywhere in the block})
 <2^{-11622857}.
\]
The same bound holds for the expected number of unordered
colliding pairs. Thus the incidence rows for distinct
slopes have disjoint norm-pair supports outside this
event. Even an occupied slope with even parity still has
its own support. The certificate concerns final solutions,
not the number of partial branches of the binary systems.

### A restricted kernel bound on real incidences

Use the original \(W=1031727\) primes of the split
wheel \(L\). On a true pair of rows call a wheel prime
masked if it divides \(ab\). The common line has unit
norm there, so one of the two rows vanishes at a
masked prime. The other has unit norm. For a specified
set of 1,024 such primes choose which row vanishes at
each. At a fixed nonisotropic direction in the
[reverse lattice](quadratic_reverse.md), either row's
scalar is freely uniform modulo the prime before the
other wheel restrictions. This remains true when a
slope raises the prime-power level. Hence for product
\(d\) the selected density is \(1/d\).
The main union bound, including the original full-block
normalization with four extra bits of slack, is
\[
 2^{44}\frac{(\sum_{p\mid L}2/p)^{1024}}{1024!}
 < 2^{44}6^{1024}/1024! <2^{-6056}.
\]
Use \(\prod_{p\mid L}(1-1/p)^{-1}<16\).
For each choice the linear restrictions are a union
of cosets of \(d\Lambda\). The [absolute Fourier
error](quadratic_line_orbits.md) acquires at most
\(d^4\) from the enlarged frequency scale. We have
\(d\le2^{25600}\), with at most \(2^{21504}\) choices
of primes and rows. Even with \(2^{40}\) for the
block, their total error is below \(2^{-6783700}\).

Let \(w\) be a kernel vector of the quadratic-character
matrix at the unmasked wheel primes. Denote by \(e_x\)
the parity vector of split rational prime exponents
in the first row norm, and similarly \(e_y\). Removing
even content leaves these parities well-defined on
the split columns. For \(D\) the squarefree product of
columns selected by \(w\mathbin{\oplus}e_x\), one has
\((D/p)=(a/p)\) on every unmasked prime. This equals
the quadratic character of the squared length of the
common projective direction, since the scalar is a
unit. The same conclusion holds for \(w\mathbin{\oplus}e_y\).

Each prescribed vector of these \(W\) characters occupies
exactly \(2^{-W}\) of the nonisotropic wheel lines.
The norm onto the base units is surjective in each
local split or inert algebra, and quotienting by
rational units leaves its square class unchanged.
Fewer than 1,024 masks allow fewer than \(2^{20480}\)
bit changes, by summing \(\binom Wj\) and using \(W<2^{20}\).
For every \(D<2^{1000000}\) together the prescribed
direction bound therefore costs at most
\[
 2^{44+1000000+20480-W}=2^{-11203}
\]
plus the full absolute error. Combining the exceptions,
the chance that **any genuine pair** has at least
1,024 masks or such a small product relative to either
row is below \(2^{-6055}\). This does not settle the
rank of the intermediate system. A kernel vector can
have large symmetric differences from both rows.

## How many row norms pass even all tested local levels?

Fix an accepted start and even fix the first slot
\(v=\ell=Z/2\). Use
\[
 b\in[X/8,X/4),\quad b=5\bmod8,\quad a=A-2b,\qquad
 F(b)=b(A-2b)-\ell^2.
\]
The interval lies well inside the real range \(F>0\).
At two \(a,b\) are five modulo eight and \(F=1\bmod8\),
so the required square exists to arbitrary precision.
For example choose a row of norm \(a\) with second
coordinate two and first coordinate a square root of
\(a-4\). Recover the other from the product with real
part a square root of \(F\) and imaginary part \(\ell\).
An odd real component makes the row invertible at two.
The root sign can meet the extra slope bit.

For each odd \(p\) in the full wheel through \(2^{25}\)
or dividing \(\ell\), both \(A\) and \(A^2-8\ell^2\)
are units. For \(p\ge5\) select \(b\) where \(F(b)\)
is a nonzero square modulo \(p\). There are
\[
 \frac{p-\#\{F=0\bmod p\}-\chi_p(-2)}2\ \ge\ (p-3)/2
\]
choices by the quadratic character sum for a quadratic
with nonzero discriminant. Each square root lifts.
At three with \(3\nmid\ell\) there is one such residue.
For \(3\mid\ell\) take \(b=9w\) with
\(Aw=1+(\ell/3)^2\bmod3\), so \(F/9=1\bmod3\).
This fixes one residue modulo 27 and again gives roots
to every precision. At any odd place at least one row
has unit norm. The sum of two squares represents every
unit there by norm surjectivity modulo the prime and
a unit derivative. Divide the prescribed product by
that row to obtain the other. Thus these are actual
local solutions of the row equations at **all powers**
of all the specified primes, including the determinant.
Other primes and the simultaneous integral solution
remain to be tested.

Since the odd part of \(\ell\) has fewer than 110,730,947
bits in its logarithm and contains the split wheel of
logarithm above 24,140,073, at most
\[
 2063688+\lfloor(110730947-24140073)/25\rfloor=5527322
\]
different odd primes are used. The product of the
required residue moduli has logarithm below
\(49323715+110730947-24140073+8=135914597\),
using the [full wheel bound](quadratic_single.md).
Whole periods occupy at least half the interval.
The product of \(1-3/p\) at the primes at least five
exceeds \(2^{-256}\), since the reciprocal sum is below
\(\log(5527323)<16\), and
\(-\log(1-3/p)\le(15/2)/p\).
Charging another three bits for the dyadic progression
and five for the exceptional prime three gives more than
\[
 2^{166096422-4-3-5-256-5527322}
 =\mathbf{2^{160568832}}
\]
possible \(b\)'s. For the fixed slot there are fewer than
\(2^{21441300}\) actual representations by the divisor
bound. A uniform selection from that locally possible
set hits a representation with probability below
\(2^{-139127532}\) for every accepted start. This
rejects an explicit scan or uniform sampling of those
local survivors. It leaves methods for aggregating
them or deriving additional informative conditions open.

## Rank after summing the classes

At fixed \(Z\), let \(K_Z(a,b)\) count the selected
products with the two separate norm variables. For the
unmasked matrix use the two-row group product, which is
defined also off the accepted domain. For a masked version
set entries to zero whenever \(a+2b\) is not an accepted
\(A\) for this \(Z\). In both cases, for more than
\(2^{-164709}\) of the raw \(\beta\) choices, the matrix
has rank **greater than \(2^{35188}\)** over every field.
The same minor works for any mask retaining its diagonal.
The conclusion concerns representations as sums of
separable functions of the two row norms. It does not
bound a direct computation at one specified \(A\).

### A third moment on the accepted progression

Fix a permitted \(A\) before the gcd test on \(\beta\).
Let \(n=N_1=A^2-2Z^2\) on accepted inputs. All its prime
factors exceed \(2^{25}\) and are prime to \(AhL\).
We show \(E[\tau(n)^3]<2^{29400}\) uniformly in \(A\).
This uses a stochastic divisor rounding argument from
the independent prime-researcher review.

For a fixed integer \(n=\prod p^a\), independently round
each \(a/4\) to one of its adjacent integers with that
mean, keeping integral values fixed. Let \(d\mid n\)
have the rounded exponents, with mass \(\Pr(d)\). By
Markov on \(\log_2 d\), the chance of \(d\le Y=2^{86000000}\)
exceeds \(1-332192844/(4\cdot86000000)>0.034\).
Define
\[
 T=9\Omega(d)-\log_2\Pr(d)-3\log_2\tau(n)
\]
with \(\Omega\) counting multiplicity. The mean per prime
is \(9a/4+h_2(\{a/4\})-3\log_2(a+1)>0.06\).
At \(a=1\), \(h_2(1/4)>0.81\) by \(3^{75}<2^{119}\).
At two the entropy is one. From three the linear
part already suffices and the difference increases.
Each summand ranges over an interval of length below 11.
Writing \(\omega\) for the number of distinct primes,
Hoeffding's inequality gives
\[
 \Pr(T<-1300)
 \le\exp\left(-\frac{2(1300+0.06\omega)^2}{121\omega}\right)
 \le e^{-8\cdot0.06\cdot1300/121}<2^{-7}.
\]
The unit case is immediate. The two good conditions have
joint mass above \(2^{-6}\). Rearrange the definition
of \(T\) and sum on that event to obtain
\[
 \tau(n)^3\le2^{1306}\sum_{d\mid n,\ d\le Y}512^{\Omega(d)} .
\]

The raw \(\beta\) interval has length above \(2^{86502891}\).
At each relevant \(d\), the quadratic in \(\beta\)
has at most \(2^{\omega(d)}\) roots modulo \(d\), since
all roots at the prime factors are simple. Endpoint
rounding and conditioning on \((A,\beta)=1\) cost at
most two each by the [acceptance estimate](quadratic_single.md).
Extending the positive sum to all allowed prime powers
gives the upper bound
\[
 2^{1308}\prod_{2^{25}<p\le Y}\left(1+\frac{1024}{p-512}\right).
\]
By partial summation of
\(\pi(x)\le1.256x/\log x\), the reciprocal sum is at
most \(1.256(1/\log Y+\log(86000000/25))<19\).
Thus the base-two logarithm is below
\(1308+1024\cdot19/((1-2^{-16})\log 2)<29400\).

### A triangular minor on accepted starts

For slope one let \(I\) count canonical occurrences
whose two orthogonal-plane angles fall in the same
cell of grids of size \(2^{100000}\), reflecting the
second angle to the common coordinate convention.
The [angular incidence theorem](quadratic_arcs.md)
has total variation error below \(2^{-201000}\)
and [mean count](quadratic_reverse.md) above 0.99986.
Thus \(E[I]>2^{-100002}\). With \(I\le H_1\le\tau(n)\)
the third moment and Hölder imply
\[
 \Pr(I>0)\ge (E[I]^3/E[I^3])^{1/2}>2^{-164703}.
\]
This is a statement about actual accepted starts and
allows composite candidates. The raw acceptance fraction
exceeds \(1/32\). Consequently more than \(2^{-164709}\)
of raw \(\beta\)'s have more than \(2^{-164709}\) of
their raw \(A\)'s both accepted and good. Otherwise the
joint probability on the raw grid would be at most
\(2^{-164708}\).

Fix such a \(\beta\). In row coordinates write
\(w=\sqrt2(y_2,-y_1)\) and \(z_\pm=(x\pm w)/\sqrt2\).
Then \(|z_\pm|^2=(A\pm\sqrt2 Z)/2\).
With angle difference \(\theta\) the two row norms
and dot product satisfy
\[
 a=A/2+|z_+||z_-|\cos\theta>X/2,\qquad
 |u|=|x\cdot y|=|z_+||z_-||\sin\theta|/\sqrt2
       <8X\,2^{-100000},\qquad
 ab=\ell^2+u^2 .
\]
Here \(X/2^{27}<\ell<X/2^{25}\) and \(b>\!X/2^{54}\).
Every such entry is one. Indeed \(ab<9\ell^2\)
forces the first positive slope, and its absolute
real part is fixed. The product argument above has no
common-divisor correction at this accepted \(A\).

Greedily select good \(A\)'s spaced by \(X2^{-199929}\).
The interval discarded per step accounts for less than
\(2^{-199897}\) of the raw grid, since its whole width
is \(X2^{-30}\) and its mesh is \(h^2\).
This gives more than \(2^{35188}\) choices. For their
selected witnesses
\[
 A=a+2\ell^2/a+2u^2/a.
\]
The first two terms have derivative between zero and
one on this range. The last term lies between zero
and \(X2^{-199992}\). Thus increasing \(A\) increases
\(a\) by more than \(X2^{-199930}\) at each step.
For \(i<j\),
\[
 a_i b_j=\ell^2+u_j^2-(a_j-a_i)b_j<\ell^2 .
\]
These entries are zero before any masking by the
determinant bound. The diagonal ones and the strict
triangle give the claimed rank in both versions.

## Replays and costs

Run [quadratic_class_product.py](quadratic_class_product.py)
and [quadratic_class_bounds.py](quadratic_class_bounds.py)
separately as FILE on one low-priority Apple M4 thread.

~~~sh
/usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B FILE
~~~

* On the 252 small blocks, all 526 integer slot counts
  agreed between the single pass, divisor queries and
  direct square pairs. There were 405 representations
  and 209 odd labels. The single pass included 5,703
  norm pairs, 4,561 inside the real range, 1,394 distinct
  tiny factorizations, 305 content removals and 1,664
  final allocation checks. Two norm pairs had multiple
  allocations. The pass including recovery took 0.012791
  CPU seconds. The 9,028 in-range terms of the divisor
  queries took 0.019943 plus 0.000107 for recovery.
  Direct square pairs took 0.003632. The explicit group
  product matched all queries with 842 cached operand
  tables and 4,855 products in 0.013803 seconds.
* The Hecke identity passed 1,024 full integer products,
  72 requiring the correction on unrestricted inputs.
  The supplementary battery used 5,200 prime-power pairs,
  255 triples and 565 planted cases. There were 72,782
  full allocations. With only odd equations the solver
  reached 17,385 terminal checks in 0.056303 CPU seconds.
  Adding the dyadic equation gave 5,120 in 0.043624.
  Both agreed with all direct enumerations, including
  1,839, 18 and 565 hits in the three groups. Input
  factorization of the 1,133 distinct small norms took
  0.000774 and 0.000765 seconds in the separate passes.
  Explicit enumeration and comparison with cached prime
  data took 0.035652 and 0.034911. These timings price
  individual tests on small integers only.
* The bound replay checked 7,746 field counts, 118,098
  three-adic lifts and all 13 entries of the four small
  minor witnesses, of sizes 1, 2, 2 and 2. It also
  checked the numerical inequalities for the target.
  Two independent prime-researcher reviews supplied and
  checked the product identity, kernel and collision
  estimates, angular construction and divisor moment.

The final two runs took 0.45 and 0.14 CPU seconds,
0.56 and 0.16 wall seconds, with peaks 52,314,112
and 32,358,400 bytes. Pilots and independent reasoning
were extra. No GPU, Colab, prize-scale arithmetic or
new predictive labels. The [direct proof cost](quadratic_single.md)
and [conditional stream model](quadratic_reverse.md)
apply. Factoring even the selected large row norms,
generating them without scanning the local survivors,
and combining their parity inside the selection budget
remain open.







