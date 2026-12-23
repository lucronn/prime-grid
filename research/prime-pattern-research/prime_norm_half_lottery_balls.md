# Can rational traces locate the integer sites?

## Protocol · 2026-12-20

Start from the [signed orbit and divided trace](prime_norm_half_lottery_trace.md).
The earlier polynomial trace is cheap once its input
is given, but encoding a singleton needs high degree.
Test whether poles can isolate the right address at
low degree and whether the resulting scalar can select
a prime. Keep the [unguarded packet](prime_norm_half_lottery_runs.md)
and price the [optional screen](prime_norm_half_lottery_sharing.md).
No production labels, accelerator, network compute
or fitted prime model. Seed 172.

1. For a rational function integral on the dyadic
   integers, identify every subtree whose entire
   contribution vanishes modulo \(2^\beta\). Locate
   remaining balls from the denominator coefficients
   alone, with no root list supplied. Test whether the
   count of exceptional balls at any depth is bounded
   by half the denominator degree. Compare unit steps
   with a derivative-based jump over a cluster, including
   multiple nearby pairs of extension roots, roots in
   the same residue, lost degree, common powers of two,
   a root-free nonconstant reduction and both signs.
   Test the numerator degree, actual valuation cost
   and a resultant bound. A guarantee requires exact
   agreement on all tested inputs and a proof.
2. Use full sums at depths 1 through 10 with
   \(\beta=1,2,4,8\), including centered singletons,
   a linear numerator with three odd classes in
   four, sums of translated kernels, a constant,
   regular denominators and integer-valued fractional
   polynomials. Compare to a separate direct residue
   sum. Include planted long paths at depths 32,
   127, 511 and 2,048 with algebraically known answers,
   measuring the number of ordinary levels bypassed
   and Newton steps. Charge all terminal evaluations.
   Test that changing representatives can matter
   when a rational function is only known to be
   integral and no constancy on a terminal ball
   is guaranteed.
3. Try the full label as a source of a pole. On
   signed sites \(a_e(v)+g(t)=T\) impose the competing
   curves \(t=0,\ 2v,\ 2v^2,\ T-2v,\ v\). Use
   \(Q=(a_e(v)+g(t_{\rm curve})-T)^2+2^{2h-1}\)
   with numerator \(2^{2h-1}\). For each branch and
   \(h=5,7,9\) take 64 different targets from
   \([2^{2h-2},2^{2h-1})\), varying only by the
   seeded draw. Count every modular prediction, its
   exact integer survivors and true sites missed.
   Check the predicted one root per branch for the
   four curves with even slope modulo two. Compare
   the exact parity with an independent positive
   norm count. Also use explicitly supplied addresses
   as a recovery control. No small-label success
   rate is to be extrapolated to large primes.
4. Independently bound the fraction of physical
   hits close to a moving pole of a fixed algebraic
   family in the full anchor. Allow a whole menu
   and arbitrary coefficient heights. Check a
   multiplicity count on all pairs of small residue
   classes and compare the maximum rectangle
   occupancy to the complete harmonic estimate.
   Test degenerate polynomials, repeated roots,
   full reductions divisible by two, and specializations
   that vanish identically. Verify both proof depths.
5. Separately test **scalar** selection when no
   pointwise match is required. Permit an arbitrary
   common division after summing, and account for
   the unit bits of the answer. Try a singleton
   extracting the first anchor digit outside the
   address range. Check all low classes through
   eight bits. Bound the residual prime probability
   using the actual random anchor length, slopes,
   two packets and all the disclosed auxiliary
   information. Include full-label polynomial
   coefficients and cancellations, charge any menu
   growth and identify the limits of the argument.

### Refinements before the first run

For small rectangles use both branches, low
precisions 1 through 4, anchor stride exponents
3 through 6 and coordinate intervals from half
through twice that stride. Check every primitive
frequency autocorrelation condition using exact
dyadic differences and reversal of signs. For the
scalar check include two choices of fixed representative
sets, complete cancellations and a nonconstant unit.
For a shared center use \(h\le83048210\), a menu
of total input degree at most \(2^{128}\), and
one million low unit bits. Give the selector 90
million low and 20 million high anchor bits, the
full slopes and both starts modulo all screening
primes through \(2^{22}+1\). For adaptive policies
specify which operations may be selected within
the menu and how additional rounds are charged.

### Additional tests before the scalar and rectangle replay

Check the stronger rectangle estimate obtained
by restricting the first frequency to a progression.
For each stride and depth use the inverse at one
fixed residue pair on each branch, all shifts, both
signs of the mixed displacement, and every nonzero
binary conductor. Compare exact integer frequency
power via autocorrelation. Also compare all low
rectangles for the stated signed intervals directly.
Check the bivariate multiplicity proof by exact
Taylor expansion through depth five, including
a vertical factor and a repeated diagonal.

Allow a separate square-root center for every
ordinary first-coordinate representative, followed
by arbitrary common cancellation and division.
Check the normalized coefficient recurrence at
one to three centers, common degrees 0 through 3,
and scaled stride exponents 3 and 6. Include
maximal cancellation through one less than the
candidate dimension and an identically zero sum.
Use the exact signed square-root expansion at
dyadic precision. For the physical bound take
\(2^{83048174}\) summands per sum, individual degree
through \(2^{24}\) and \(2^{40}\) sums. Compare the
short and long proof depths, including how much
auxiliary information can be exposed.

### Further constructive test before the window replay

The first exterior-digit example suggests an
invertible trace. Use the fixed quadratic rational
kernel \(G(w)=w/(1+2w^2)\) and
\(F_h(a)=\sum_{0\le z<2^h}G((a-z)/2^h)\).
Test whether, with \(a=L+2^h u\) and low address
\(L\) fixed, \(u\mapsto F_h(a)\) is a dyadic
isometry. Predict that only \(p=\max(1,\lfloor
\beta/2\rfloor)\) digits immediately below the cut
are needed to recover \(u\bmod2^\beta\) when
\(h>p\). Check sharpness by changing one address
across the first omitted boundary. Compare exact
full sums, compressed traces and Newton inversion.
For \(1\le h\le8\) take all low words and eight
successive signed high words, through 12 output
bits. For 16, 32, 64 and 128 bits take signed
words from seed 172 and the high half-word of
the low address, comparing at depths \(p,p+9\)
and 2,048. Use only the window theorem to project
to 83,048,174 levels. Reject any lost bit,
including at the final carry. Account for the
observations already supplied by the input.

## Result

There is a fast way to sum a supplied rational
function on a very deep binary tree. On three
planted cases at depth 2,048 the algorithm used
30 terminal evaluations altogether. A quadratic
denominator can even return a full word of the
anchor starting at an arbitrarily deep address.
It matters which representatives are used.

The five proposed curves, which receive the full
target but no address, found only one of 53 sites
on the nine-bit panel. There are two separate
limits on generalizing the positive examples.

* A low-degree algebraic law for the poles almost
  surely misses every genuine site in the two
  physical packets. This rules out recovering
  the pointwise indicator by such a law.
* Even if only a scalar output has to be correct,
  the valuation and low unit bits of a fixed menu
  of these sums can usually be simulated with
  partial anchor information. This gives an upper
  bound on the prime probability of a selection
  made using those observations. The range depends
  on whether the terms share a center.

Neither result gives an exclusion rule for
individual prime candidates.

## A local sum with its representatives specified

Use the [two signed charts](prime_norm_half_lottery_trace.md)
with \(e=0,1\),
\[
\begin{aligned}
 a_e(v)&=6v^2+(6e-1)v+e,\qquad g(t)=8t^2+3t,\\
 a_e(v)+g(t)&=T=E+iF,\qquad \ell=96T+31,\\
 X&=24v+12e-2,\qquad Y=16t+3,\qquad
 U=X+\omega Y,\quad \omega^2=-3,\quad U\bar U=\ell .
\end{aligned}
\]
Both unary difference quotients are odd. Each
map permutes all finite dyadic rings. On a parent
fixing \(v\bmod 2^s\), one can use the ordinary
rescaled coordinate or the rational order
\[
 U(z)=U_*\,\frac{1+2^{s+2}\omega z}{1-2^{s+2}\omega z},
 \qquad z\in\mathbb Z_2 .
\]
The denominator is a unit. Subtraction gives
\(\nu(U(z)-U(z'))=s+3+\nu(z-z')\) for \(\nu=\nu_2\).
In the real component of the difference the
leading factor after division by \(2^{s+3}(z-z')\)
is odd, since \(Y_*\) is odd. The other component
has one extra factor of two. Thus the branch is
preserved and \(\nu(v(z)-v(z'))=s+\nu(z-z')\).
This is a bijection on the address tree. A ratio
of angular Laurent polynomials supported in
\([-n,n]\) becomes a rational function in \(z\)
of numerator and denominator degrees at most
\(2n\), by multiplying by the two linear factors
to power \(n\). Use scalar coefficients over
\(\mathbb Q_2\) after taking components.

For \(R=P/Q\) sum over the **additive** representatives
\(0,\ldots,2^h-1\) of this coordinate. A change
of representatives is automatically valid if
each term is constant to the requested precision
on its entire terminal class. Mere integrality
does not suffice. Assume \(R\) is integral on
\(\mathbb Z_2\), cancel common factors and scale
\(Q\) to be primitive integral. It has no root
in \(\mathbb Z_2\). Handle the zero numerator
separately. Write
\[
 D=\deg P,\quad q=\deg Q,\quad
 a_0=\lfloor\log_2(D+1)\rfloor .
\]

### Discarding a regular subtree

At depth \(j\) substitute \(z=c+2^j y\) and
divide the transformed denominator by its common
power of two. Call the degree of its reduction
\(m\). Factoring over the algebraic closure and
using multiplicativity of the Gauss norm counts
exactly \(m\) roots in that closed ball with
multiplicity. Each root outside contributes a
constant after normalization, each inside a
linear factor. At any depth the sum of the
degrees is at most \(q\). Each nonempty cluster
contains at least two roots because a rational
ball contains whole Galois orbits and there is
no rational root there. Thus there are at most
\(\lfloor q/2\rfloor\) active balls at a depth.

Split on the two possible next digits. A root
of the normalized reduction can lead to a
child of reduced degree at most its multiplicity,
as seen by Taylor expansion at the digit. In
a nonroot child the denominator divided by its
content \(2^w\) has odd constant and coefficient
of order \(i\) divisible by \(2^i\). Its reciprocal
has the same property. The transformed numerator
divided by \(2^w\) is integer-valued. Its monomial
coefficients have valuation at least \(-\nu(D!)\)
by interpolation in the binomial basis.

Let \(\alpha_k=\Delta^k R_{\rm child}(0)\).
These differences are integral. For \(k>D\),
\[
 \nu\alpha_k\ge k-D+\nu(k!)-\nu(D!).
\]
Indeed, in each term of order at least \(k\) the
reciprocal contributes at least \(k-D\) bits,
and the \(k\)-th difference of a monomial at
zero is a multiple of \(k!\). At remaining height
\(H\), sum by Pascal's identity to obtain
\[
 \sum_{k<2^H}\alpha_k\binom{2^H}{k+1}\pmod {2^\beta}.
\]
Only the first \(\min(2^H,D+\beta)\) samples are
needed. Each summand has valuation at least
\(H-a_0\), using
\(\nu\binom{2^H}{k+1}=H-\nu(k+1)\) and
\(\nu(k+1)\le a_0+k-D\) for \(k>D\). Drop the
entire child when \(H\ge a_0+\beta\).

For parity take \(J=h-a_0-1\ge0\). On a depth-\(J\)
ball with **no binary root** of the normalized
denominator reduction, the denominator after
scaling is odd at every integral input. Modulo
two it drops out. Pascal summation of the scaled
integer-valued numerator over \(2^{a_0+1}\)
arguments gives zero. Thus only balls with a
binary root can have odd local sum. In particular,
if a branch has just one true site and the
formula is pointwise exact, its address must be
in such a ball. An odd scalar over a whole branch
alone does not imply that its support is in the
right ball.

### Jumping to a cluster from its coefficients

On a normalized node write \(Q^{[i]}\) for the
Taylor coefficient of order \(i\) at a variable
center. For \(m>0\) all \(m\) roots stay in one
descendant through \(L\) bits at center \(c\) iff
\[
 \nu Q^{[i]}(c)\ge(m-i)L\qquad (i<m).
\]
The coefficient \(Q^{[m]}(c)\) is always odd and
higher coefficients are even. Put \(t=\nu m\),
\(A=Q^{[m-1]}\). Then \(A'=mQ^{[m]}\) has
valuation \(t\) everywhere. Follow at most \(t+1\)
ordinary digits preserving the full degree.
There is at most one such child. Its digit is
the constant coefficient modulo two since the
entire reduction would be \((y-c)^m\).

If all roots stay together beyond \(2t\) levels,
\(A\) at that prefix must vanish modulo \(2^{2t+1}\)
by Taylor expansion about the putative deeper
center. If this test fails there are only \(O(t+1)\)
ordinary levels to consider. Otherwise Newton
lifting gives a zero \(c_*\) of \(A\) in the
prefix. Increase precision \(p\) to \(2p-t\)
until the limit, never jumping beyond global
depth \(h-a_0-\beta\). The derivative term
dominates all higher terms within the prefix.
Any center retaining all the roots for \(L>2t\)
levels agrees with \(c_*\) through at least
\(L-t\) bits. Jump by the largest certified depth
\[
 \min\left(\mathrm{limit},
      \min_{i<m}\left\lfloor\frac{\nu Q^{[i]}(c_*)}{m-i}\right\rfloor\right)
\]
with zero coefficients ignored. At most \(t\)
more ordinary levels can remain on that full
cluster before a split, degree loss or the limit.
All skipped siblings are nonroot children high
enough to vanish. Continue by ordinary splitting
near the leaves.

The degree budget gives \(O(q)\) successive
clusters before the final band. Including that
band takes \(O((1+q)(1+\log(q+1)+\log(h+1)+a_0+\beta))\)
polynomial operations and
\(O((1+q)(a_0+\beta+1)(D+\beta))\) terminal
evaluations. These count operations on polynomials
and samples, excluding bit costs and the work of
forming the differences. The implementation uses
exact integer shifts. Reversing the substitution
bounds the content exponent at depth \(j\) by
\(jq\). Evaluation may need more precision.

### A sharp cost in the resultant

Write \(A=2^{\nu(D!)}P\), integral since \(P\)
is integer-valued, and
\(\Lambda=\nu\operatorname{Res}(Q,A)\).
The integral Bézout identity gives
\(\nu Q(x)\le\Lambda\) on \(\mathbb Z_2\), since
\(\nu A(x)\ge\nu Q(x)\). At a terminal input
of denominator valuation \(w\), division needs
the values through \(w+\beta\) bits.

Each depth-\(J\) ball with a binary root as above
charges at least \(4J+1\) disjointly to \(\Lambda\).
Choose an extension root \(\xi\) in that residue
direction and an integral lift \(x'\) with
\(\nu(\xi-x')=J+\delta>J\). All \(g\ge2\)
conjugates have the same distance. Primitivity
and Gauss normalization show that throughout
the ball \(\nu Q(x)\ge gJ\), and at \(x'\) this
improves to \(g(J+\delta)\). Therefore
\(P(x'+2^J y)/2^{gJ}\) is integer-valued.
After multiplication by \(2^{\nu(D!)}\) it has
integral coefficients and constant term of
valuation at least \(g\delta\). Substituting
\(y=(\xi-x')/2^J\) gives
\(\nu A(\xi)\ge gJ+\delta\). The orbit contributes
at least \(g^2J+g\delta\ge4J+1\), since \(g\delta\)
is a positive integer by taking the norm. In the
resultant product, the leading coefficient of
primitive \(Q\) to power \(D\) covers any negative
contributions of roots outside the unit ball.
Different balls use disjoint orbits. Repeated
roots cause no problem after cancellation.

For \(Q=(x-c)^2+2^{2J+1}\) and \(P=2^J(x-c)\),
the four classes inside the depth-\(J\) ball
at height \(h=J+2\) have parities \(0,1,1,1\)
in relative order and the charge is \(4J+1\).
For the same denominator and \(P=2^{2J+1}\),
height \(h=J+1\) selects just \(c\bmod2^h\)
and the charge is \(4J+2\). At \(h=83048174\)
this singleton uses \(2^{166096347}\) in its
coefficients. The small number of evaluations
does not price their construction or arithmetic.

### Additional protocol after the first full replay

The scalar analysis below assumes a fixed set of
representatives. Test whether using a real angular
cut to change that set evades the bound. Use two
comparisons. For arbitrary fixed rotations and a
shared center, count all real polynomial crossings
one term at a time. For the ordered Cayley grid
try to bound crossings per angular boundary
independently of the number of terms. Use the
physical depth \(h=83048174\) and small \(h=1\)
through 8, \(k=2h+72\), both branches, both real
signs, all consecutive rotations and three radii
strictly between \(2^{k-17}\) and \(2^{k-16}\).
Check the exact angle-gap inequality by rational
arithmetic and count collisions with planted
fixed directions. Compare to a raw integer
endpoint with many repeated wraps. Charge the
real advice on the same random anchor as the
dyadic observation.

## A quadratic trace that returns an entire word

Let \(G(w)=w/(1+2w^2)\) and
\[
 F_h(a)=\sum_{0\le x<2^h} G((a-x)/2^h),
 \qquad a=L+2^h u,\quad 0\le L<2^h,\quad h\ge1 .
\]
For a fixed \(L\), the map from \(u\) to the
sum is an isometry on the dyadic integers. Use
\[
 \frac{G(w+\eta)-G(w)}{\eta}
  =\frac{1-2w(w+\eta)}{(1+2w^2)(1+2(w+\eta)^2)} .
\]
For an integral nonzero change \(\eta\), the
quotient is odd at \(x=L\). At every other
term with \(\nu w=-j<0\) the quotient has
valuation \(2j-1\). Of these other terms just
one, at \(j=1\), is itself odd. Thus the parity
of the sum is \(u+1\bmod2\).

Only \(p=\min(h,\max(1,\lfloor\beta/2\rfloor))\)
address bits immediately below the cut are needed.
In fact
\[
 F_h(a)\equiv F_p\left(\left\lfloor
          a/2^{h-p}\right\rfloor\right)\pmod{2^\beta}.
\]
Here take ordinary signed integer inputs, or use
the dyadic quotient after removing the low digits.
Keep \(x=a\bmod 2^{h-p}\), which gives exactly
the shorter sum. The omitted shell at \(j>p\)
is
\[
 2^{j-1}\sum_{r\ {\rm odd}} \frac r{r^2+2^{2j-1}},
\]
where \(r\) runs through one representative of
each odd class modulo \(2^j\). Pairing classes
\(r,-r\) for \(j\ge2\) gives valuation at least
\(2j-1\) for the shell. This suffices even at odd
\(\beta\). Conversely, for \(L>0\) telescoping
the difference of consecutive sums leaves
\(G(a/2^h)-G(a/2^h-1)\). Its valuation is
\(2(h-\nu L)-1\). At \(j=p\) that bit can be
visible, proving sharpness for \(\beta\ge2\).
At one bit the partner must be included but the
address need not be supplied.

The Taylor increments in \(u\) have integral
coefficients at every center. For the nonintegral
arguments this follows on writing
\(w=2^{-j}r\) with \(r\) odd and expanding in
\(r+2^j\eta\). A secant at step \(2^i\) is odd
and agrees with the derivative modulo \(2^i\).
This doubles the precision of a known inverse
by Newton correction, starting with parity.

A simpler representative check uses
\(2^{2h+1}/(2^{2h+1}+(x-a)^2)\). Its sum modulo
two indicates that bit \(h\) of \(a\) is zero
on the first period of \(2^h\) representatives.
The next period gives the complementary result.
The positive word experiment recovers digits
already in the supplied coefficient. It gives
no independent evidence of primality.

## Can a moving pole find a genuine site?

### Degree cost of a family of balls

For a fixed position, row, slope and branch let
\(T=T_0+Ba\), where \(a\) is the random start
of the [packet](prime_norm_half_lottery_runs.md).
Allow any fixed menu of nonzero denominator
polynomials in the full \(a\) and the address
\(v\) over \(\mathbb Q_2\), with arbitrary
coefficient heights. Charge the sum \(D_*\)
of their total degrees after clearing. A
degree-\(n\) denominator on the conic in
\(a,v,t\) reduces to \(C+tD'\) by
\(8t^2+3t+a_e(v)-T_0-Ba=0\). Its norm
\[
 C^2-3CD'/8+(a_e(v)-T_0-Ba)(D')^2/8
\]
has degree at most \(2n\). The conic ring is a
domain by eliminating \(a\), so a nonzero element
has nonzero norm. Identically singular expressions
are excluded. For the Cayley coordinate with
\(v_*=0\), let
\[
 t_0(a)=g^{-1}(T_0+Ba-e),\qquad
 w=(t_0(a)-t_0(0))/B,\qquad
 a=(16t_0(0)+3)w+8Bw^2 .
\]
This is an isometry between \(a,w\). The angular
substitution is rational in \(w,z\). Charge the
cleared degree in those two variables. At low
precision the pair \(w,z\) fixes \(a,v\) to
the same precision, by the unit denominators
and the factor \(B\) in the center displacement.

A bivariate polynomial of degree \(n\) can
have zeros over the algebraic closure in at
most \(n2^r\) of the residue squares at depth
\(r\) with rational centers. Normalize after each
substitution by the smallest coefficient valuation.
The reduced degree of each child is at most
the multiplicity at the corresponding binary
point of the parent's reduction, by Taylor
scaling. The sum of these four multiplicities
is at most twice the parent degree. To see
this, remove the vertical factors at both
binary abscissas. A vertical factor contributes
one at each ordinate. The remaining polynomial
specializes to a nonzero polynomial on each of
the two lines, and there the sum is at most
its degree. Induct down the tree. A constant
nonzero reduction excludes all roots in the
closed square. This counts repeated roots,
vertical fibers and cancellations without any
smoothness assumption.

Thus at a depth \(r\le J\) any possible location
of a singleton recovered pointwise belongs to
at most \(D_*2^r\) squares. A pole found only
over an extension still counts. If summing
several pointwise masks, at least one must have
odd local sum on the relevant ball. For physical
\(h=83048174\) and numerator degrees through
\(2^{128}\), \(J\) is safely above the \(r\)
used below. This argument applies to an occupied
branch containing a unique site, as occurs for
a prime by the signed count formula. It also
bounds the event that any true site at all is
near a proposed pole, regardless of primality.

### Counting the real integer pairs inside one square

Put \(k=166096420,\ r=55365404,\ S=2^r\).
Use \(b=d-4\) equal to 110730997 or 166096015,
\(B=2^b,\ K=2^{2k-63-b}\), and the centered
interval of length \(2^{k-19}\) for each signed
coordinate from the [real bound](prime_norm_half_lottery_grades.md).
Fix \(a=A\bmod S,\ v=c\bmod S\). Then
\(v=c+Sj,\ t=t_0+SH(j)\bmod BS\), where
\[
 t_0=g^{-1}(T_0+BA-a_e(c)),\qquad
 H(j)=\frac{g^{-1}(T_0+BA-a_e(c+Sj))-t_0}{S}
        \pmod B .
\]
The \(t\) residue modulo \(S\) is forced.
The intervals in \(j,H(j)\) have length
\(L=2^{k-19-r}\). Each valid pair determines
at most one anchor. In the shallow case \(L=B\)
so the count before the precise real and anchor
cuts is exactly \(B\).

For the deep case put \(\Delta=k-19-b=386\).
The count is at most
\[
         L^2/B + 2^{64+\Delta+(b-r)/2}.                   \tag{1}
\]
Here is a derivation with the frequency restriction
needed at this depth. Work on the integral lift
of \(H\), which has odd difference quotients.
It satisfies
\[
 (16t_0+3)H+8SH^2=-(12c+6e-1)j-6Sj^2.
\]
Set \(\delta=\Delta_u\Delta_w H(j)\). Taking
mixed differences gives
\[
 (16t_0+3+16SH(j+u+w)-8S\delta)\delta
      =-12Suw-16S\Delta_u H(j)\Delta_w H(j).
\]
The left multiplier is odd and the first term
on the right has strictly smaller valuation than
the second. Hence
\(\nu\delta=r+2+\nu u+\nu w\).

For a primitive pair \(P,Q\) at conductor
\(2^\ell\) consider the normalized complete
sum with phase \((Pj+QH(j))/2^\ell\). If \(Q\)
is even, the half-period shift cancels the sum.
For odd \(Q\), set \(c'=\min(\ell,r+2)\) and
\(j_0=2^{\ell-c'}\). In the squared magnitude,
autocorrelation at shift \(u\) vanishes whenever
\(j_0\nmid u\), by translating the base argument
by \(2^{\ell-r-3-\nu u}\). The mixed difference
changes the phase by half a period. On the other
shifts the increment of \(H\) is constant modulo
\(2^\ell\), hence additive on that subgroup.
Summing there forces
\[
 P\equiv-QH(j_0)/j_0\pmod{2^{c'}},
 \qquad |\text{normalized sum}|=2^{(c'-\ell)/2}
\]
on the allowed frequencies. Use the direction
at **each** conductor, including \(\ell=r+2\).

The normalized Fourier coefficient of an interval
has magnitude at most \(\min(L/B,1/(2|f|))\)
at a nonzero least-absolute frequency \(f\).
At conductor \(2^\ell\), summing over odd \(Q\)
gives at most \((b+1)2^{\ell-b}\) by the harmonic
sum. On the permitted progression in \(P\), take
the nearest term on either side separately and
sum the rest at spacing \(2^{b-\ell+c'}\).
The bound is
\[
 2L/B+(b+1)2^{\ell-b-c'}\le4(b+1)2^{\Delta-r}.
\]
Multiply by \(B\), the complete-sum bound and
the \(Q\) bound, and sum the geometric series
over \(\ell\). The constant is at most
\(32(b+1)^2<2^{64}\), giving (1). The main
and error base-two logarithms are 55,365,979
and 55,365,755.5.

### Consequence for identification

At either depth \(2^r L^2/(BK)=2^{25-r}\).
Across two packets, 1,024 rows, 32,767 slots,
two branches and the small discrepancy, the
probability of **any** hit near these poles
is less than
\[
        D_*2^{53-r}\le 2^{-55365223}
        \qquad (D_*\le2^{128}).
\]
This uses no independence among slots. One may
condition on the slopes and the other packet.
Even selecting the menu with 20 million low
and 20 million high bits of its own anchor,
and all its residues through the screen below,
gives less than \(2^{-6976592}\) by a union
over that advice. These are bounds on the random
draw. They cannot justify omitting one of the
balls from a guaranteed computation.

## What if only the sum is required?

### Partial information for a shared center

Consider a menu of sums, each depending on
one anchor. Allow the slopes, independent coins,
the top 20 million bits of each anchor and both
residues modulo
\(W=\prod_{5\le p\le X,\ p\ \mathrm{prime}}p\),
\(X=2^{22}+1\), as initial information. The
[central binomial estimate](prime_norm_half_lottery_trace.md)
gives \(\log_2 W<8388631\). The fixed menu may
depend on this information. Allow arbitrary
adaptive choice **within** it and arbitrary
postprocessing of its answers. Each answer
includes zero or singular status, valuation and
\(\beta\) low bits of the unit after any common
exact division by a specified power of two.
A variable divisor must itself be covered by
the observation model. Count all singular factors
needed by the definition of the sum.

Suppose all terms of one sum use a common
conic center, with fixed rotations, including
the geometric order of the [previous trace](prime_norm_half_lottery_trace.md)
and the Cayley representatives above. Each term
is rational in the common \(w\). For \(2^h\)
terms of individual degree at most \(d_0\)
in the center and anchor coordinates, the
summed rational function has degrees at most
\(2\cdot2^h d_0\) after clearing. The factor
two allows replacing \(a\) by its quadratic
in \(w\). This bound is algebraic and charges
no cost to the selector for actually evaluating
the sum. Allow \(h\le83048210\) and total input
degree \(\sum\max(1,d_0)\le2^{128}\) across
the menu, counting one maximum per sum.
The summed numerator, denominator and singular
degrees are together below \(2^{83048210+132}\).

For a nonzero univariate polynomial or restricted
power series, normalize by its least coefficient
valuation and call the degree of its reduction
\(n\). There are at most \(n\) cells at depth
\(j=R-\beta+1\) with positive reduced degree
after restriction and renormalization. This
follows by the same Taylor multiplicity argument
as for the denominator tree. Off those cells the
constant is a unit and all other coefficients
are even after scaling. Hence any change by a
multiple of \(2^R\) preserves the valuation and
\(\beta\) low unit bits. Identically zero series
are known separately. Taking the ratio preserves
this conclusion for the entire sum even with
large cancellations. The coordinate \(w\)
preserves the prefix partitions exactly.

Give the selector \(R=90000000\) low bits of
both anchors. Conditional on the initial information,
each depth-\(j\) prefix has probability at most
\(2^{-j}(1+2^{-L})\) when at least \(2^L\)
choices remain per \(R\)-prefix, by counting
one progression of odd stride \(W\). Thus at
\(\beta=1000000\) the probability that some
answer needs further information is less than
\(2^{-5951650}\), including both packets.
Simulate using the prefix on **all** inputs,
and charge the exceptional event once. Do not
condition the prime bound on absence of errors.

This step requires the formula menu to be fixed
before the low bits used in its simulation are
inspected. One can also run fresh rounds. Given
the simulated prefixes so far, restrict to the
current balls, then fix the next menu. If its
aggregate reduced degree is bounded by \(D_i\ge1\),
charge \(\lceil\log_2 D_i\rceil+\beta_i+\lambda_i\)
**additional** bits per anchor. The conditional
error is at most \(2^{-\lambda_i}\) by the same
count with one bit of slack, while sufficient
progression length remains. Sum over rounds
on the simulated path. This avoids a union over
every possible history. A low-bit-dependent
choice from an uncharged family is outside the
fixed menu assertion.

### A prime bound after selection

For an anchor of \(A\) bits, after giving the
initial information and \(R\) low bits the
remaining length is at least \(2^L\), where
\[
 L=A-R-20000000-8388631-1 .
\]
For each chosen position the step of its
label progression is \(6\cdot 2^{d+R}W\).
A nonunit class cannot be prime at this size.
Apply the [interval Brun–Titchmarsh bound](https://doi.org/10.1112/S0025579300004708)
to the progression and the [Rosser–Schoenfeld
product estimate](https://doi.org/10.1215/ijm/1255631807)
to its prime divisors, as in the [earlier
selection calculation](prime_norm_half_lottery_turns.md)
and [constant enclosure](quadratic_line_radius_strip_square_budget.md).
For a single proposal selected across **both**
packets the ceiling, allowing \(2^{-60}\)
for simulation failure here, is
\[
 \frac{2\cdot1.782\log X(1+1/(2\log^2 X))}{L\log 2}
       +2^{-60}.                                         \tag{2}
\]
Both positions and the choice of packet can
depend on the entire simulated transcript. After
conditioning on that information one progression
is selected. No independence of prime indicators
is used. For binary final feedback follow the
all-failure path up to the first success. A union
bound over its distinct proposals applies, even
granting perfect tests. Additional feedback such
as progress data from evaluating the input itself
is outside this model.

| Geometry | \(A\) | \(R\) | \(L\) | Upper chance per proposal | Minimum proposals for 50% |
|---|---:|---:|---:|---:|---:|
| Common, shallow | 221,461,780 | 90,000,000 | 103,073,148 | \(7.623382\cdot10^{-7}\) | 655,877 |
| Common, deep | 166,096,762 | 90,000,000 | 47,708,130 | \(1.647028\cdot10^{-6}\) | 303,578 |
| Separate, shallow | 221,461,780 | 168,000,000 | 25,073,148 | \(3.133895\cdot10^{-6}\) | 159,546 |

The counts use the unrounded upper values.
They bound this observation model even if the
whole menu and the prescreen were free.

### A different square root at each ordinary address

For fixed ordinary \(v_j\) the centers are
\[
 w_j=16t_j+3=\sqrt{u_j+\lambda a},\qquad
 u_j=9+32(T_0-a_e(v_j)),\qquad \lambda=2^{b+5}
\]
with the dyadic root fixed by the branch.
Each \(u_j\) is odd. Rationalize the individual
terms, each of degree \(\le d_0=2^{24}\)
in \(a,w_j\). For \(M=2^{83048174}\) summands
the common denominator and the coefficients
of the numerator
\[
    F=P_0+\sum_{j=1}^M P_j w_j
\]
all have degrees at most \(D=2d_0 M\).
Use the polynomial bound on the denominator.
For the numerator a separate argument is necessary
since the radicals are different.

For \(k>D\) put \(c_k=[a^k]F\) and
\[
 V_k=\frac{c_k\prod_{i=0}^{D-1}(3-2k+2i)}
                 {\lambda^k\binom{1/2}k}.
\]
Expanding each square root, the ratio between
the shifted and unshifted binomial coefficients
at shift \(i\) is
\(2^i(k)_i/\prod_{l<i}(3-2k+2l)\), where
\((k)_i\) is the falling factorial. This leaves
\[
   V_k=\sum_j u_j^{-k}Q_j(k),\qquad \deg Q_j\le D.
\]
The monic recurrence with shift operator \(E\)
and polynomial \(\prod_j(E-u_j^{-1})^{D+1}\)
has integral coefficients. The minimum valuation
of \(V_k\) on the tail is therefore attained in
the first \(M(D+1)\) terms unless the tail is
identically zero. On the other hand
\[
   \nu c_k=(b+3)k+\operatorname{popcount}(k)+\nu V_k
\]
by the factorial valuation. Let \(N=D+M(D+1)\).
Here \(N<2^{166096374}\) and
\(2(b+3)>166096374\). The extra linear growth
beyond \(N+2\) dominates even the entire possible
population count of the minimizing index through
\(N\). Hence the normalized reduced degree of
\(F\) is at most \(N+2\), with **no** restriction
on preceding cancellation. Exact zero is a
separate case. The analysis uses only the degree
of this recurrence.

Across \(2^{40}\) such sums the total reduced
degree including denominators is below
\(2^{166096414}\). For the shallow law,
\(R=168000000,\ \beta=1000000\) give error
below \(2^{-903580}\) and the third row of (2).
For the deep law drop the high bits and \(W\),
and use \(R=166096414+\beta+64\). The remaining
exponent is exactly \(284-\beta\). For these
dyadic prefixes the simulation error including
two packets is less than \(2^{-64}\) with total
degree counted across the menu. The ceiling is
now \(6/((284-\beta)\log 2)+2^{-60}\).

| Deep separate centers, unit bits | Remaining exponent | Upper chance |
|---:|---:|---:|
| 64 | 220 | .03935 |
| 128 | 156 | .05549 |
| 256 | 28 | .30915 |
| 266 | 18 | .48090 |

This argument leaves a million output bits at
the deep separate centers undecided.

## Real cuts on a rotating grid

For the common center \(v_*=0\), each fixed
rotation has real coordinates affine in a single
signed real root \(\sqrt{9+32(T_0+Ba-e)}\),
while \(a\) is quadratic in it. A real sign
test of degree \(d_0\) in the anchor and the
coordinates has at most \(2d_0\) crossings,
unless identically zero. Count cleared denominator
signs and keep exact equality points separately.
With \(M=2^h,\ h=83048174\) and total test degree
through \(2^{64}\) per sample across the menu,
at most \(2^{h+67}\) intervals of anchors suffice
to freeze every inclusion decision.

Take a fixed grid of \(h+132\) **high** bits,
discarding blocks meeting any crossing. The
exceptional fraction is at most \(2^{-65}\)
per packet, with endpoint choices charged in
the crossing count. On the rest, use the same
number of **low** bits for a scalar menu of
total input degree \(\le2^{64}\) with one unit
bit. Its numerator, denominator and singular
degrees sum to less than \(2^{h+68}\). The
two simulation errors together fit \(2^{-60}\).
Even the deep anchor leaves 150 hidden bits.
With no extra screen the proposal ceiling is
\(6/(150\log2)+2^{-60}<.0578\). The real tests
must be fixed before the high block is given.

For fixed angular boundaries on the ordered
Cayley grid there is a stronger result. With
\(s=0,\ z=0,\ldots,M-1\) the argument added to
the center is \(2\arctan(4\sqrt3\,z)\). Successive
gaps are at least
\[
 \frac{8\sqrt3}{1+48M^2}>\frac1{4M^2}=2^{-k+70}.
\]
The entire center arc at either real sign has
width less than \(2^{-k+23}\), since
\(|X_*|\le10\) and \(\sqrt{\ell}>2^{k-17}\).
It moves monotonically. Thus each fixed angular
boundary can meet at most **one** sample over
the entire range of anchors for that grid.
This includes fixed normalized coordinate
thresholds after splitting them into directions.
Allow \(2^{64}\) boundary and grid pairs over
the menus. At most \(2^{66}\) blocks of the
20-million-bit high grid can be affected per
packet, including equality conventions. Charge
the affected fraction to the \(2^{-60}\) slack
in (2). Both common-center bounds with one
million unit bits and the full \(W\) screen
still apply. The boundaries here are fixed
independently of the varying anchor.

The raw integer endpoint is different. At
\[
       \left\lfloor(\sqrt\ell+2-12e)/24\right\rfloor
\]
the label span is \(6\cdot2^{2k-59}(1-1/K)\).
Using \(2^{k-17}<\sqrt\ell<2^{k-16}\) and
rationalizing the difference, the endpoint
moves more than \(2^{k-47}\) integer steps.
Each individual increment before rounding is
less than one at both proof depths. Taking the
endpoint modulo \(2^h\) therefore wraps repeatedly.
Counting crossings of a fixed-angle cut does
not cover the effect of those lifts.

### Follow-up protocol on the wrapped endpoint

Give away every raw first-coordinate upper
endpoint above on both branches and both packets,
including its quotient and residue at every
address depth. An alternative to paying for all
the wraps in the scalar proof is to count the
remaining consecutive anchors in each common
interval of this vector. Test whether selection
can be bounded even with these extra observations.
Give 20 million high bits in both cases. In the
shallow case include 20 million low bits and the
screen residues, in the deep case 128 low bits
and no odd screen. Charge all small intervals
to a single exceptional event. Require the
one-proposal ceilings to be below .000004 and
.06 respectively. This separate control omits
the previous scalar menu.

Check every anchor for scaled cases \(k=14,16,18\),
\(d=k-5\), three rows, four slots, both branches,
both a three-bit high partition and no high
partition. Use \(\ell=(2^{k-1}+1)^2+6\cdot
2^d(a+3r+17i)\) and \(K=2^{k-5}\).
At each constant-vector interval compare full
enumeration with prefix counts for low widths
one and three and odd moduli one and five,
including incomplete end intervals. Check the
span bound using the lower radius for each
panel.

### The complete vector of raw upper endpoints

Each of the fewer than \(2^{26}\) endpoint
functions per packet is nondecreasing and has
span at most \(2^{k-45}\), by the lower bound
on \(\sqrt{\ell}\) and the step of the label.
Indeed, the change before rounding is less than
\(6\cdot2^{2k-59}/(48\cdot2^{k-17})\), and the
upper bound is an integer. Taking their common
refinement and the high-bit partition cuts the
anchor interval into fewer than
\(2^{k-19}+2^{20000000}<2^{k-18}\) intervals.
A vector of these observations never recurs
after it has changed. The stride and position
offsets are fixed when conditioning on the slopes.

With \(A\) random bits, discard intervals of
length less than \(2^{A-(k-18)-66}\). This costs
at most \(2^{-66}\) per packet under the initial
law. On each other interval giving \(R\) low
bits and an odd modulus of at most \(2^w\)
leaves at least \(2^{A-(k-18)-66-R-w}\) terms
of a single progression, by rounding the length
down after division. Use the same selection
argument as (2), with \(2^{-65}\) total interval
loss. Even with all the endpoints, their
arbitrary deterministic transforms and free
postprocessing, the resulting bounds are

| Proof | \(R\) | \(w\) | Remaining exponent | Upper chance | Minimum proposals for 50% |
|---|---:|---:|---:|---:|---:|
| Shallow | 20,000,000 | 8,388,631 | 26,976,681 | .000002912760 | 171,659 |
| Deep | 128 | 0 | 166 | .052146 | 10 |

Here \(w=0\) uses only the factors two and
three in the label step. These are ceilings
for proposals based on the **endpoint vector**
and the specified extra information. They do
not apply to simultaneous access to every
scalar sum from the earlier menu. In particular,
combining the exact endpoints with millions
more low bits can exhaust the remaining interval
in the deep case. The proof also gives no
estimate of actual prime enrichment.

## Reproduction and checks

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_lottery_balls.py
~~~

The [seed-172 replay](prime_norm_half_lottery_balls.py)
uses exact arithmetic for the small trees, intervals,
phase supports and radical recurrences. The last
probability evaluations use 128-bit Arb intervals.

* All 560 short sums agreed with exhaustive
  enumeration and unit-level traversal. Both
  traversals made 5,825 terminal evaluations.
  The jumps reduced visited nodes from 2,780
  to 2,264. Enumeration sums the same rational
  residue primitive directly. In ten controls
  translating the entire representative set
  changed the parity.
* The three planted cases at each of 32, 127,
  511 and 2,048 levels used a combined 25 visited
  nodes and 30 terminal evaluations per depth.
  At 2,048 the longest jump was 2,047 levels,
  with 9,194 intermediate levels bypassed across
  the examples and 64 Newton steps. Both exact
  resultant valuations agreed at every depth.
* All 1,020 exterior-digit controls, 48,960
  shorter windows, 566 compressed versus full
  sums, 14,280 isometry pairs and 502 sharp
  boundary tests passed. The four inversions
  used 22 secants through 128 output bits. All
  eight padded windows agreed, including the
  four at 2,048 levels.
* Exact signed enumeration and an independent
  positive norm count agreed on all 192 labels.
  Supplying the true addresses recovered all
  168 sites. The curve test lifted each
  polynomial by its low digits, checked all
  possible residues separately and then applied
  the centered integer equation. The following
  table gives exact sites over predictions.
  Rows within one width reuse the same targets.

| Address bits | Sites | Odd labels of 64 | \(0\) | \(2v\) | \(2v^2\) | \(T-2v\) | \(v\) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 | 48 | 22 | 1/128 | 1/128 | 2/128 | 2/128 | 2/124 |
| 7 | 67 | 17 | 1/128 | 0/128 | 0/128 | 1/128 | 1/172 |
| 9 | 53 | 13 | 0/128 | 0/128 | 1/128 | 0/128 | 0/124 |

The first four curves have exactly one modular
root per branch because the difference quotient
is odd. Across the nine-bit curves only one
site was recovered, missing 52. These are
small exact-site controls with no screened
prime labels or fitted ranking model.

* The first bivariate harness passed a zero
  coefficient to the finite valuation function.
  Ignoring zero coefficients when taking the
  minimum fixed it. All 3,751 multiplicity
  checks, 29,472 mixed differences, 1,856
  autocorrelations, 43,488 primitive frequency
  support tests and 8,160 rectangle checks
  passed. The phase test records the signed
  counts of opposite roots of unity, an exact
  zero criterion for powers of two.
* The scalar controls passed on 93,392 prefix
  observations, 24 maximal cancellations, 348
  recurrence checks and 528 identically canceling
  coefficients. The angular checks passed on
  502 gaps, 2,040 planted boundary directions
  and 16 repeated endpoint controls. The raw
  endpoint vector gave 4,031 intervals over
  the two partitions of 10,752 anchors and
  16,124 exact prefix partition checks.
* Two prime-researchers contributed the local
  jump, pole and scalar bounds, and checked
  the deeper Fourier estimate and real cuts.
  Ten timed local invocations including the
  failed check and two EFF page reads used
  **14.81 M4 CPU seconds**, 16.02 summed wall
  seconds and 76,103,680 bytes peak RSS. The
  last complete replay took 2.98 CPU and 3.09
  wall seconds. No GPU or cloud computation.

## Discovery model and decision

Keep the [unguarded two-packet law](prime_norm_half_lottery_runs.md)
with independent uniform starts and slopes,
1,024 rows of 32,767 distinct slots per packet,
no prior exclusions, and the [charged optional
screen](prime_norm_half_lottery_sharing.md).
The screen needs prime generation through
\(2^{22}+1\), reductions, 2,048 row starts
per prime and all strikes. Neither a fixed
angular boundary nor a projection endpoint
supplies the integer parity bitmap. There is
no speedup to multiply into the direct estimate.

Under Dirichlet GRH the eligible prime anchor
counts at a position of fixed slope exceed
\(2^{221461753}\) and \(2^{166096735}\) for
\(d=110731001,166096019\). With exact acquisition
in budget and no added work-cap failure the
[conditional floors](prime_norm_half_lottery_trace.md)
are .52667404 and .52470821. Charge 110,730,897
or 83,048,388 input bytes at 16–80 seconds per
41,524,201 bytes rounded up, 10,800 seconds
setup, four .001-second actions per position,
the reusable 4,194,176-byte bitmap, selection
and output, 75 reserve days, primary proof and
independent signed replay. Each proof path uses
553,654,609 or 498,289,591 squares and 996,578,221
or 830,483,167 linear steps respectively, at
.0066899224 and 0–.001 T4 seconds. The remaining
15,375,589–17,368,916 or 16,448,608–18,109,703
seconds must cover all acquisition, precision,
screening, construction, memory traffic, residual
checks, retries and handoffs. No method here
produces those bitmaps within that budget.

The [direct projection](prime_near_precision.md)
therefore stays at **139,017–159,354 years for
50%** on one M4 thread and one T4, using pilot
operation prices and independent prime flags
on the final list. The endpoints reflect price
sensitivity. No qualifying prime was found.

The [EFF award listing](https://www.eff.org/awards/coop)
and [official rules](https://www.eff.org/awards/coop/rules)
both returned HTTP 200 on December 20, 2026.
The listing still includes the $150,000 tier
for at least 100 million decimal digits. Priority
uses the earliest verifiable UTC proof of one
distinct integer. A claim requires a constructive,
definitive, reproducible deterministic proof,
open methods and code, hardware and timing details,
unrestricted redistribution, independent checking
and a citation to the paper already published in
a refereed journal with EFF-approved peer review.

**Next experiment.** Work with the actual
integer lift at a proposed first coordinate.
Once the low address and its unique companion
residue are fixed, substitute both centered
representatives plus their unknown multiples
of \(2^h\). Test simultaneous real rounding and
the first surviving dyadic carry of the residual.
Determine whether many such addresses share
one exact quotient computation, or whether the
wrap count alone loses the savings. Require
exact agreement with signed counts on full small
trees and price every surviving correction.
