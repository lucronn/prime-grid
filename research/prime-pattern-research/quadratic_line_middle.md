# Complementary generators near the norm cut

## Protocol · 2026-12-18

Follow the [last scalar cancellation](quadratic_line_rank.md).
Use the same screened sparse quartic and both signs, now
with the \(2^{27}\) wheel. Ask whether the terms close to
the square root have a further unit, trace or conjugate
pairing before looking up their individual incidences.
Measure the number of terms left after normalizing the
generators and merging all roots of one integer norm.
Require a direct scalar evaluation to claim any time gain.

1. Test a section of the relative norm over the positive
   cone of \(\mathbb Z[\sqrt2]\), followed by the
   prime-researcher linear cone section of real quartic
   generators. Check uniqueness by complete small enumeration
   of both equations, independent ideal tests and all
   unitary rational divisor pairs. Require both input gcds
   before identifying ideal and rational shells. Include
   nonprimitive inputs as a negative control. Test a literal
   multiplication projector and inverse modulo the large
   coordinate period on the short sparse line. Test whether
   raw rational parity can drop the gcds by excluding
   every proper power at target height.
2. For \(k=7,8,\ j=k-2\) use the same twelve inputs as
   the [ideal replay](quadratic_line_ideal.md). Before
   applying any new filter, enumerate all possible smaller
   base generators in the exact reduced cone. Lift by
   enumerating bounded second coordinates, taking exact
   square roots in the real quadratic ring. Check the
   complement in the quartic ring by integral division.
   Check scalar parity and shell counts even with prime
   powers, inert relative primes, and common gcds.
   Use \(k=12,14,16,18,\ j=k-4\) from the [supply
   replay](quadratic_line_supply.md) for the rational
   divisor census. Drop smaller divisors in
   \([\sqrt N/2,\sqrt N)\) as a negative control,
   also check the cutoff \(N^{1/3}\). Count false
   flags and distinguish a failed sufficient bound from
   a measured change in parity. No new predictive data.
3. For the centered inverse test use \(j=5,6,7,8\),
   \(k=4j+8\) and both signs, planting short pairs
   and using independently certified small ideal factors
   from the toy lines where feasible. Include primitive
   and repeated cases. Do not charge a formal identity as
   a cheap way of finding admissible generators.
4. Try to bound the number of **integer** norms in
   a narrow band at any cut near \(K^2\), after removing
   all wheel and \(AD\) support and even repeating prime
   factors. Start with the [four-character count](quadratic_line_ideal.md)
   on differences of intervals. Test the error uniformly
   down to width \(K^2/2^{41519000}\) and use a divisor
   second moment to charge merging every conjugate root.
   Compare with the 23-call and proof budgets. The claim
   is about a table before incidence, not all scalar
   algorithms. Check the symbolic inequalities by small
   integers and the local counts by independent root sums.
5. A size-preserving trace symmetry might still relate
   contributions across the queried labels. Try to prove
   a bound on any norm shared by two distinct raw positions
   by comparing the normalized generator with each conjugate
   at another slot. Test on \(j=9,k=13,44\), all odd
   parameters in range and both signs, including every
   cross-sign pair, using the small coordinate polynomial
   and direct integer gcd independently. Check repeated
   factors in that comparison. Look also for polynomial
   symmetries without assuming each factor transforms
   linearly. Test the restriction on the collapsed base
   equation and on all four quartic coordinates.

Use small arithmetic and a single low-priority CPU thread,
including setup and checks. No target powers, accelerator
runs, new holdouts or ranking fits.

### Refinement before measurement

Use the existing real unit domain and the newly
derived linear inequalities as independent checks.
On each of the twelve tiny labels test coprimality
of the two quartic ideals by the integer Hermite
form of their sum. Include the normalized pairs
with a shared rational factor in the comparison.
For the centered inverse construct
\((1+2^h u),(1-2^h u)(1+\sigma\theta)\)
with \(h=\lceil(k-j)/2\rceil\) and coordinates
of \(u\) in \(\{-1,0,1\}\). These planted products
satisfy the dyadic condition only. Include an
intentional wrap by adding \(X\) to the second
factor. To test actual line products at intermediate
height also take \(k=12,j=5\), both signs, using
known small divisor norms only as enumeration
indices for the reduced base cone. For the
polynomial symmetry check use signed exponents
between minus two and two and all permitted
translated permutations on four (or two)
embeddings. Include a nonlinear transformation
changing the label using both generators as a
scope control. No target powers in any check.

### After the first section replay

The twelve small and four indexed controls had
no second generator fitting the centered box.
For a positive control, scan only \(13\le k\le18\),
\(j=5,6\), both signs and all short parameters for
a known smaller unitary norm within one bit of
the cut. Lift the smallest qualifying examples
until one fits or four have been tried. Check
the trace exactly on that example. Keep every
rejected label charged. A planted inverse alone
is insufficient evidence of an actual trace hit.

The elementary divisor second moment loses about
41 million bits of support on the narrowest band.
Try to charge ideals with many prime factors by
choosing a subset of size \(\lfloor0.7r\rfloor\)
of \(r\) distinct primes. A positive fraction of
the subsets have product within the interval
width, by Markov applied to the log. Bound the
reciprocal prime mass with the even characters
modulo 16. Test thresholds \(r=100,128,160\)
by integer binomial bounds. For the polynomial
test also consider dependence on the norm of just
one factor. Scope any exclusion to the resulting
maps, and check that a transformation depending
on both factors can escape.

## One generator pair per integer divisor on the screened line

Keep \(k=83048208,\ j=256,\ K=2^k,\ L=2^j,\ X=K/L\)
and \(\sigma=\pm1\). Use
\[
 c=\sigma-K-mX,\quad A=2K^2-1,\quad
 d=K^2+(K+1)^2-c^2,\quad \xi=A+td,\quad
 \gamma=1+K\theta^2+c\theta
\]
with \(t=\sqrt2,\ \theta^2=2+t,\ \theta'=(t-1)\theta\).
Write \(G=(\gamma)\) in the [real quartic ring](quadratic_real_companion.md).
Here \({\rm N}\gamma=-N\) as an element and
\({\rm N}G=N=A^2-2d^2>0\) as an ideal. The
relative ideal norm is \((\xi)\). On the screened
line each rational prime in \(N\) splits completely,
occupies one base prime in \(\xi\) and one quartic
prime in \(G\). This follows from the two [input
gcds and the residue map](quadratic_line_start.md).
Taking norms is therefore a bijection between
divisors of \(G\), divisors of \((\xi)\) and positive
integer divisors of \(N\), preserving multiplicity,
order by absolute norm and complementary pairs.
Coprime complements correspond in all three rings.

### Direct base convolution

For the first ideal choose a generator \(r=a+bt\)
totally positive, \(2|b|<a\). Positive units are
powers of \(\epsilon^2\), with \(\epsilon=1+t\).
Multiplication shifts \(r_1/r_2\) by \(\epsilon^4\),
and the condition is
\(\epsilon^{-2}<r_1/r_2<\epsilon^2\). Equality
would make the integer \(a\) even, impossible at
odd norm. Write \(s=e+ft=\xi/r\). The two equations
and the smaller norm are
\[
 ae+2bf=A,\qquad af+be=d,\qquad q=a^2-2b^2<\sqrt N .
\]
They give the following exact screened parity:
count the pairs above with \(\gcd(q,e^2-2f^2)=1\)
and take the low bit. Indeed every unitary divisor
corresponds to one such generator, and complementary
norms have already been paired in the [ideal
identity](quadratic_line_ideal.md). With input
gcds, \(\gcd(a,2b)=1\). Fixing \(r\), the first
equation makes \((e,f)=(e_0-2bh,f_0+ah)\), so
\(d=d_0+qh\). The remaining condition is exactly
the old square congruence \(c^2=K^2+(K+1)^2-d_0\bmod q\).
Merging quartic roots by norm removes a redundant
choice on a given label. It still needs the
incidence of that integer divisor.

### Raw rational parity

In fact the rational half-count also suffices
before screening at target size. For every odd
integer \(N>1\), the number of unitary divisor
pairs is \(2^{\omega(N)-1}\). A unitary divisor
cannot equal its complement. Thus the half-count
is odd exactly on prime powers. We can rule out
**all** proper powers for this raw family.

Put \(s_2=v_2(N-1)=2(k-j)+3\) by the
[sparse expansion](quadratic_line_power.md).
If \(N=w^e\) for odd \(w>1\)
and \(e\ge3\), the two-adic lifting formula gives
\(\max(v_2(w-1),v_2(w+1))\ge s_2-v_2(e)\).
Indeed for even \(e\) one of the two neighbors has
valuation one, and for odd \(e\) the valuation is
that of \(w-1\). Since \(e<2^{29}\), this forces
\(w^3>N\). If \(N=w^2\), then
\(w=\pm1+4X^2u,\ 0<u\le L^2/2\), from the same
valuation and \(w<2K^2\). Compare the coefficient
\((N-1)/(4X^2)\bmod X\) with the
[sparse expansion](quadratic_line_power.md). It
requires \(\pm2u=-J\bmod X\), where
\(L^2<J=L^2+2(L+\sigma(L+m))^2<12L^2\).
This is impossible since \(X>13L^2\). This
prime-researcher argument covers composite bases
as well. It gives equality of the **total parity**
on raw inputs. Individual shell counts can differ
when a primitive filter fails.

## The four-dimensional representative

For \(U\mid G\) choose \(\alpha=u+\theta v\)
of relative norm \(r\). The two units \(1+\theta\)
and \(1+\theta'\) have relative norms generating
all base units, so adjustment to the selected
\(r\) is possible. Fix \(u_1>0\). Set \(z_i=v_i/u_i\)
at the two base embeddings. The prime-researcher
section for one generator per ideal is
\[
 \begin{array}{ll}
 -\epsilon/2<z_2<1/2,& -1/2<z_1<(t-1)/2,\\
 1/2<z_2<\epsilon/2,& -1/2<z_1<-(t-1)/2 .
 \end{array}
\]
These are the [old relative unit box and two
deleted strips](quadratic_real_companion.md)
before identifying conjugates. Use
\(\tanh\ell_i=\theta_i z_i\),
\(\tanh H/\theta_i=(1/2,\epsilon/2)_i\)
and \(\tanh c_{\rm box}/\theta_i=((t-1)/2,1/2)_i\).
The former odd-valuation argument excludes the
boundaries. In the enumeration \(v=i+(t-1)j'\).
Averaging the two \(u_i^2\) bounds gives
\(a+2(i^2+j'^2)<7a\), hence \(i^2+j'^2<3a\).
Check both square roots in the base field, then
the inequalities and the integral complement
\(\beta=\gamma/\alpha\).

Let \(W=\alpha\beta\). The trace requirements
on the basis \(1,\theta,t,\theta'\) are
\[
 \operatorname{Tr}(W)/4=2K+1,\quad
 \operatorname{Tr}(tW)/8=K,\quad
 \operatorname{Tr}(\theta' W)/8=0,\quad
 \operatorname{Tr}(\theta W)/8=c .
\]
Equivalently \((\theta-\theta')W=2c+(2K+1)\theta-\theta'\).
This last form projects the varying coordinate
onto the rational axis.

### Centered inverse

Since \(e^H\sqrt{\epsilon}<8\) and the relative
norm is balanced, every embedding of \(\alpha\)
has absolute value between \(q^{1/4}/8\) and
\(8q^{1/4}\). Each embedding of \(\gamma\) has
absolute value below \(6K\) by the explicit range
of \(c\). The coefficients of \(\beta\) are
bounded by the largest absolute embedding by
orthogonality of the trace basis. In particular
they are below \(48K/q^{1/4}\). At
\(q>(96 L)^4\) all four are strictly inside
\((-X/2,X/2)\). Thus the **only possible partner**
of such an \(\alpha\) is the centered coefficient
lift of
\[
         (1+\sigma\theta)\alpha^{-1}\pmod X.
\]
The inverse exists at odd norm. One must still
obtain \(\alpha\), check all trace equalities,
parameter range, query membership and primitivity.
The first 648 planted inverses all recovered the
intended short partner. Every one failed the full
trace equations. Adding \(X\) to one coordinate
showed the failure of uniqueness beyond the box.

At \(k=16,\ j=6,\ \sigma=-1,\ m=9\), the genuine
pair in the same basis was
\[
 \alpha=(-11,6,188,-50),\qquad
 \beta=(377,-175,320,-170).
\]
Its product is \((131073,-74753,65536,0)\);
\(X=1024\). The norms are \(4319054801\) and
\(-12910767409\), coprime, with \(q^2<N\le4q^2\).
The repeated prime \(241^2\) belongs to the
second norm. The short check here uses the actual
coefficient bound. The general sufficient threshold
is stronger. The prime-researcher verification used
the ordinary power basis modulo
\(\theta^4-4\theta^2+2\), multiplication determinants
and trial division. This input was found using
supplied miniature divisor norms, not by a
predictor or a target search.

## How much can transfer across the line?

Let \(\Gamma_m=1+XW_m=\gamma/(1+\sigma\theta)\)
as in the [normalized generator](quadratic_line_power.md).
For any Galois automorphism \(\rho\), a common
ideal of \(\Gamma_m\) and \(\rho\Gamma_{m'}\)
divides \(W_m-\rho W_{m'}\) since it is odd.
The signs can differ. In the trace norm,
\[
 \operatorname{Tr}(W_m^2)/4=2L^2+4T_m^2
 <89L^2/4,\qquad T_m=L+\sigma(L+m).
\]
Its absolute \(t\)-coefficient determines the sign
and \(m\). Equality after conjugation then forces
the identity since the \(t\)-coefficient excludes
odd powers of the generating automorphism and the
\(\theta\)-coefficient excludes the remaining
nonidentity power. By the triangle inequality and
arithmetic-geometric mean, every other overlap
has norm at most
\[
 |{\rm N}(W_m-\rho W_{m'})|<89^2 L^4<2^{1037}.
\]
For different slots the integer polynomials
\({\rm N}(1+zW_m)\) and \({\rm N}(1+zW_{m'})\)
have resultant equal in absolute value to the
product of the four norms of differences,
\(\prod_\rho |{\rm N}(W_m-\rho W_{m'})|\).
This follows by multiplying the individual linear
resultants. Hence **any common rational divisor
is below \(2^{4148}\)**, including powers. No
rational norm of greater size can be used twice
anywhere on either raw line. The actual small
examples include shared primes and repeated
factors. The new bound is independent of \(k\)
for the fixed short parameter width.

### Polynomial pairings

An algebraic symmetry of the product equations
might move a term without first computing its
integer norm. Consider rational polynomial maps
of the generator coordinates defined identically
on \(\alpha\beta=\gamma(c)\), with coefficients
integral away from two. First require the output
parameter to depend only on \(c\). After extending
scalars to the quartic field, write the equations
\[
 x_i y_i=P_i(c)=1+K\theta_i^2+c\theta_i
\]
in the four embeddings. The change of basis is
invertible away from two. The linear polynomials
have distinct roots in the field. The coordinate
ring has basis \(\prod_i x_i^{d_i^+}y_i^{d_i^-}\)
over the polynomial ring in \(c\), with
\(d_i^+=\max(d_i,0), d_i^-=\max(-d_i,0)\).
Reduce mixed factors by \(x_i y_i=P_i\). Independence
follows on the generic fiber by substituting
\(y_i=P_i/x_i\) and using Laurent monomials.

If the output parameter is \(f(c)\), each product
\(x'_i y'_i=P_i(f(c))\) is nonzero in the field of
rational functions. Thus both outputs are Laurent
units, each a single monomial times a coefficient.
Their exponent vectors are opposite and
\[
   a_i(c)b_i(c)\prod_j P_j(c)^{|d_{ij}|}=P_i(f(c)).
\]
Here \(a_i,b_i\) are polynomials integral away
from two by the basis argument. Evaluating at
each input root shows that a column of \(d\) can
support at most one row. Since the original map
is over the rationals, cyclic Galois action shifts
rows and columns together. Either all exponents
are zero, so the output is independent of the
generator choice, or there is a translated
permutation with one common nonzero signed exponent.
In the latter case a chosen conjugate of one
input generator divides an output generator at
every integral odd specialization.

For both input factor norms above \(2^{1037}\)
this forces the **same slot and identity
automorphism** by the preceding overlap bound.
At such a slot \(|d|=1\), since \(P_i(c)\) has
odd absolute norm greater than one. The coefficients
multiply to one and are units also above two since
the input and output norms are odd. This gives
only associates or interchange, already identified.
A constant pair for a slot does not give an
injective matching of several distinct normalized
pairs within that slot.

If the two output polynomials have common odd
denominator \(D_0\), the transferred ideal norm
can shrink by at most \(D_0^4\), from the norm
of \((D_0)\). For a screened source its quotient
is cyclic, so it can shrink by at most \(D_0\).
The same overlap test applies with that loss.
At the same slot \(|d|>1\) would require \(N\le
D_0^8\). Even at \(|d|=1\), a nonunit transfer
can use primes of \(D_0\). The original conclusion
holds, for example, when \(D_0<2^{27}\) on screened
inputs in the middle region.

### Extension and scope control

The agent's argument extends to \(f(c,z)\) with
\(z=\prod x_i={\rm N}\alpha\). Grade by the
exponent lattice modulo the all-ones vector.
In the Laurent ring over the rational functions
in \(c\), a product supported on one such degree
forces both factors homogeneous. This follows by
taking maximum and minimum degrees in a translation
invariant ordering of the free quotient lattice.
The product has lowest \(z\)-power zero since
\(P_i(f(c,0))\ne0\). Thus the factors can be
written \(x^{d_i}A_i(c,z)\) and
\(x^{-d_i}B_i(c,z)\), both with nonzero constant
coefficient in \(z\). The lowest terms again force
\(\prod_j P_j^{|d_{ij}|}\mid P_i(f(c,0))\).
After rational descent a positive permutation
exponent makes \(x_j^{|d|}\) divide the first
output. For a negative exponent it divides the
second. Multiplication by further nonnegative
powers of \(z\) preserves this divisibility.
The argument also works with the other norm
after interchange. At a fixed screened slot a
strict enlargement of a divisor requires a factor
above the wheel. In a shell of width ratio at most
two containing both members of each pair up to
a factor four, containment forces equality.
Zero exponents leave a map using only the label
and the supplied norm.

This restriction matters. For example the
integral shear
\[
 (\alpha,\beta,c)\mapsto
 (\alpha,\beta+h\theta\,{\rm adj}(\alpha),
       c+h\,{\rm N}\alpha)
\]
preserves the line equations. A shear followed
by its version with the factors interchanged
can depend on both generators. Such formulas
need not preserve the finite parameter interval.
The classification does not apply to arbitrary
maps on a finite set, nonpolynomial methods,
or a scalar identity that never transports
individual pairs.

## A lower bound on the grouped table in a very narrow interval

Write \(T=K^2\), \(H=2^{124577416}=T/2^{41519000}\).
Use **any** interval \((v,v+H]\subset[T,2T]\),
in particular just below a target square root.
Start with the [ideal count and sieve](quadratic_line_ideal.md).
For multiples of an odd ideal \(V\), subtract
the two counts at the endpoints divided by
\({\rm N}V\). This gives main term \(c_E H/{\rm N}V\)
and absolute error at most
\(2^{76}T^{3/4}/({\rm N}V)^{3/4}\), also at
arguments below one. Adding the next wheel octave
leaves reciprocal mass below 3, with each weight
at most \(1/17\). The product exceeds
\(\exp(-3\cdot17/16)>1/32\). There are still
fewer than \(2^{31}\) relevant prime ideals by
the bit bound on \(AD\). At order 63 the fewer
than \(2^{1960}\) endpoint errors total below
\(2^{124574348}\), leaving 3,068 bits of margin
against \(H\). The Bonferroni remainder is below
\(3^{64}/64!<2^{-160}\).

For \(p>2^{27}\), removing repeated rational
prime factors uses at most ten ideals of norms
at least \(p^2\) for each \(p\). Sum the new
interval bounds over them. The main loss is
at most \(10c_EH/2^{27}\), and total error at
most \(10\cdot2^{76}T^{3/4}\cdot2/\sqrt{2^{27}}\)
by the integral test. Thus there are more than
\(H/512\) squarefree cyclic ideals surviving these
static filters, using \(c_E>1/8\). Each integer
norm with \(r\) prime factors occurs \(4^r\)
times. By Cauchy and the ordinary 16-fold divisor
bound \(\sum_{q\le2T}16^{\omega(q)}
\le2T(1+\log(2T))^{15}<T2^{421}\), this alone
requires over \(2^{83057977}\) distinct integers.

### A sharper multiplicity count

For fully split primes \(p\le 2T\) the sum of
\(1/p\) is below 6. Indeed, put
\(\delta=1/(20\log(2T))\). The four degree-one
Euler factors at such a prime contribute at
least \(4p^{-1-\delta}\) to the log of the ideal
zeta function. At \(1+\delta\), this zeta value
is at most \(2(1+1/\delta)\). The even character
partial sums in the previous convolution are
bounded by one for the quadratic and \(\sqrt2\)
for the quartic, so the same bounds apply to
their Dirichlet series. This gives the upper
bound \(e^{1/20}\log(2(1+1/\delta))/4<5.848\).

For a squarefree row with \(r\ge100\) primes,
choose \(h=\lfloor7r/10\rfloor\) of them uniformly.
The expected log of their product is at most
\(0.7\log(2T)\). Since \(\log H>0.75\log(2T)\),
over \(1/15\) of the subsets have product at
most \(H\). Each such product \(d\) has at most
\(2H/d\) multiples in the interval. Sum the
reciprocal products and charge all \(4^r\) root
choices. The ratio of the high-multiplicity
count to \(H\) is at most
\[
 \sum_{r\ge100}30\cdot4^r6^h(r-h)!/r! .
\]
Within each residue class of \(r\bmod10\) the
ratio at step ten is bounded by
\(4^{10}6^7(r-h+3)^3/(r+1)^{10}<1/2\),
decreasing from the initial term. Twice the
first ten terms give less than \(2.184\cdot10^{-9}\).
The bounds starting at 128 and 160 are below
\(8.43\cdot10^{-22}\) and \(1.19\cdot10^{-38}\).
Hence more than \(H/1024\) ideals have at most
99 prime factors. Merging all root choices
leaves **over \(2^{124577208}\) distinct integer
norms** in this band alone. The agent independently
reproduced the mass and the three tail bounds.

This is a lower bound on a universal list **before**
checking whether any label is incident. Above
4,148 bits, each of these norms can match at most
one slot across the entire input family. A direct
method that only visits actual incidences or
cancels a scalar sum implicitly escapes this count.

## Measurements and decision

The [replay](quadratic_line_middle.py) used
533,508 direct base trials, 8,934 indexed trials
and 69,858 relative-coordinate trials on 16
inputs. All 127 cone tests matched the square
criteria. There were 42 base pairs, 37 quartic
pairs and 37 unitary quartic pairs. Each of the
three inputs failing a primitive guard changed
the quartic divisor list relative to the rational
list. Total unitary parity matched throughout.
The centered positive control used 41 more
inputs with four eligible lifts, 752,695 indexed
trials and 1,239,906 relative trials.

Among the earlier 2,720 raw labels there were
464 with a repeated factor. On 1,406 survivors,
including all 222 primes, there were 5,198
smaller unitary divisors. Dropping the final
factor-two strip removed 122 terms at 108
labels, changing parity at **100 composites**.
The cube-root cutoff removed 1,478 terms at
728 labels and changed parity at **500 composites**.
These are direct failures on the declared small
population, not projected target error rates.

All 4,032 pair resultants matched, including
375 shared norms and 46 with repeated common
factors. The 384 nontrivial conjugates were
distinct. The replay checked 10,100 exponent
supports by Hermite interpolation in two and
four split coordinates and 102 integral shears.
There were 153 squarefree small norm counts.
The [independent visible-divisor study](quadratic_line_visible.md)
prices the assumptions needed to omit a larger
part of the sum.

Use the [one-core command](quadratic_line_supply.md)
with this replay's filename. The complete M4 check
used 2.39 CPU seconds, 2.62 wall seconds and
61,095,936 bytes peak. The previous replay used
2.21 CPU seconds, plus 4.01 CPU seconds for the
first replay and positive-control pilot.
The agent's arithmetic rechecks used under 0.01
CPU seconds. A single bit per distinct pre-incidence
norm in the narrow band already exceeds the
roughly \(2^{66}\)-bit traffic allowance at
320 GB/s over 237.78 days. There is no timing credit
for the one-partner formula. The target input
generation, 23 calls and recovery must still fit
the same budget with 1 ms per raw position, 75
reserve days and two 25.721604-day proof paths.
