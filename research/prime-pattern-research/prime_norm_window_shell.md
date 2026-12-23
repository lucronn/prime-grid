# Nonlinear reads of guarded binary squares

## Protocol · 2026-12-20

Keep the [guarded three-row draw](prime_norm_window_binary.md)
with zero prior exclusions. Compare the exact binary square to
nonlinear real filters, and the cost of constructing either
input to the filters. Target the flags and address bits directly.
At each slot write \(M\) for the label and \(d=x^2+y^2-M\)
for a signed two-square displacement. The coefficients vanish
for all nonzero displacements from \(-6032\) through \(6528\).
Require the [original probability and proof budget](prime_norm_window_turns.md)
after charging all new arithmetic and any loss in recovering the
correct bits. Tiny arithmetic controls, no predictive training or
production labels. Use one low-priority offline CPU, no GPU or cloud.

* For the oriented positive odd coordinates \(x, y\) with
  \(x^2+4y^2=M\), try counting by one sign at the endpoints
  of a guarded interval. Use Euler's cosine product to eliminate
  the entire second axis. Test the normalized ratio
  \((d^2-\epsilon^2)/(d^2+\epsilon^2)\) at each point, with
  \(d=x^2+4y^2-M\) here and \(\epsilon=2^{-128}\). Include
  all odd arguments, negative radicands, repeated requests,
  endpoint zeros, missed guards and actual binary carries.
  Try summing the corresponding rational trace by a complex
  logarithmic derivative. Account for simultaneous error on
  every subset of positions by a single expectation of the total
  loss. Test signs and numerical decisions by certified arithmetic.
  Price axis visits after allowing exact periodicity, reflection,
  arbitrary integer offsets inside the guards and cross-row reuse.
* Collapse both axes together by radial Poisson summation.
  Seek an explicit real constant term and a Bessel expansion for
  the Lorentzian filter. Check against independent summation and
  the local sign. Test whether any affordable list of frequencies
  suffices even if the full draw selects them, after combining
  every slot and summing every equal-radius shell for free.
  Compare the best possible importance sampling variance with
  the actual answer. Include a common annulus with signed weights,
  with zero mean, and cancellation between arbitrary labels.
* For compact radial profiles, test whether smooth, signed,
  input-dependent changes inside the gaps can remove the large
  frequencies. Target a lower bound for **one combined scalar**
  after all labels and vectors at equal lengths are grouped.
  Use a band where some one-dimensional Fourier coefficient
  is large, expand the angular integral uniformly into its
  two phases, and test near-orthogonality on a positive lattice
  box at the physical separations. Require a result for arbitrary
  profiles with \(f(0)=1\) and
  \(\|f\|_1,\|f''\|_1\le2^{80}\) per distinct label,
  and explain any limitations to a termwise method. Check
  the transform normalization, cancellation controls and costs.
* Separately test whether repeated blocks of the first carry
  allow jumping over the implicit two-square permutation at
  powers of two and three. Rotate to a sum of two squares
  \(2M\) and use four signed classes. Measure low collisions,
  the first high digit with lifted wrap, aligned repeated
  blocks and arbitrary low-prefix splits. Seek bounds uniform
  in the target. Separate the cost of explicitly representing
  these words from computing a single bit by a different method.
* Charge the full proof and replay, consider all three rows,
  and compare with the direct-search medians. Do not infer a
  search speedup from a shorter identity or a small test.

### Refinement before the first main run

Use the full lattice for the radial Poisson calculation and
divide its central count by eight. Use positive odd \(x,y\)
for the determinant and logarithmic derivative. The latter
requires no orientation division. For every \(x\), truncate
at \(x^2\le M\), sum all \(y\) and include the effect of
the omitted part on the decision. Test both sign and trace
on exact finite squares with the same inputs. For a reduced
low-width packet compare the rounded sum of real shifts,
the inferred bits, the raw positive counts, parity of the
product and proof selection. Try a second irrationality
test suggested by the cosine construction. Remove variable
factors up to sign, reflection and angle addition and then
arbitrary rational operations on a short set of mixed phase
inputs. Count the surviving independent formal directions
and distinguish this task from computing the sign.

For the Lorentzian transform test the coefficient at zero
and at nonzero radii by periodization on small integer sites,
including the decay estimate after the cutoff. Check arbitrary
signs, omitted multiplicities and the factor from the two
complex poles. For signed compact smoothing try an independent
small numerical integral. Bound the aggregate absolute mass
even on an adaptively chosen band, after all phase cancellation.
Require a separate check of the scalar zero frequency and
the largest individual nonzero shell. A statement only about
unbiased variance cannot give a fixed success probability.

### Carry test before the main replay

In the rotated branch put \(F_c(x)=12x^2+cx\),
\(c=1,7,\ d=5,11\), with constants translated when clipping.
Check that each pair is counted once. For the implied
map \(\pi\) from the first low coordinate to the second
at \(p=2,3\), test the exact mixed-difference valuation
\(v_p(h)+v_p(t)+\lambda\), \(\lambda=4,1\) respectively.
Compare the emitted high digit with the true quotient and
check uniform bounds for shifts on the lifted period.
For aligned blocks test the Fourier-completion argument
and the failure of ignoring near resonances. Also test the
actual **zero** condition on the quotient modulo arbitrary
products of powers of two and three. Seek a cost floor for
covering even one boundary arc by adaptive rectangles,
allowing each rectangle to choose its own such modulus up to
\(2^{200000000}\). Include long intervals, mixed powers,
translated and signed endpoints and singleton output cost.
Require an exact comparison of the completed and direct counts
and a separate upper bound on any completed character.

### Extending the rectangle calculation

After the smooth-modulus replay, allow any individual test
modulus \(N\le2^{200000000}\) coprime to the current label.
This is automatic at a prime slot. Use the complete quadratic
sum at other odd primes, including prime powers. Check all
frequencies at small mixed moduli against independent counts,
the square-root bound with the nonprimitive multiplier, and
the two axis frequencies which cease to vanish. Test a direct
geometric cover of the clipped arc, including centers with no
exact integer point. Seek at least \(2^{10496380}\) terminal
boxes or emitted modular sites for a pointwise cover. Restrict
the statement to the specified rectangle and enumeration rules.

## Outcome

One cosine quotient or one tangent per first coordinate
eliminates the second list **including its infinite tail**.
One product gives a requested bit directly by its sign. This
works on the actual shifted inputs and permits every subset
of labels simultaneously. The remaining literal list has
more than \(2^{166096403}\) entries at a single position.

Poisson summation eliminates both original lists. The new
terms are so small that even retaining \(2^{67}\) arbitrary
nonzero frequency shells, combining all positions and equal
radii first, contributes less than \(2^{-83000000}\). The
sum of absolute values, in contrast, exceeds
\(2^{166091420}\) per unit of maximum weight. The estimates
below cover signed smoothing inside the gap, even with a
different smoothing function chosen from the draw at every
distinct position. There is also a direct obstruction to
compressing the carries into repeated aligned blocks. The
remaining open problem is a collective calculation of the
scalar using the known arithmetic input.

### Shared assumptions and notation

Use \(H=332192840,\ X=2^H,\ D=\sqrt X\) here, with
\(2^{H-30}<Y,\ Y\le M<2Y<X\). Distinct labels are
separated by at least the common wheel step \(m>2^{158730940}\).
Every label is 13 modulo 24. The [binary construction](prime_norm_window_binary.md)
ensures \(r_2(M+d)=0\) for nonzero
\(-6032\le d\le6528\), where \(r_2\) counts signed ordered
integer pairs of squares. Its bit at fractional position
\(M-3\) in \((1+2\sum_{r\ge1}2^{-r^2})^2\) is the parity
of \(r_2(M)/8\), subject to the stated carry bound. The
following sign calculation uses the gaps directly and can
bypass binary carry propagation altogether.

## A continuous filter with an exact sign

At \(M=5\bmod8\), each set of eight representations gives
one pair of positive odd \(x,y\) solving \(x^2+4y^2=M\).
Write \(C(z)=\cos(\pi\sqrt z/4)\), entire in \(z\) and
positive for negative real arguments. Its simple zeros are
exactly \(4y^2\) for positive odd \(y\). With
\(1\le g\le6032\), the sign of
\[
  \prod_{x>0\ {\rm odd},\ x^2\le M+g}
           C(M-g-x^2)C(M+g-x^2)
\]
is \((-1)^{r_2(M)/8}\). A change of sign requires a zero
between the endpoints. The guard excludes all zeros there
except those at \(M\) and also excludes both endpoints.
Repeated labels cancel in pairs for a requested parity.
Apply this to the odd-position flag and the individual
one-based address bits of each row.

### A bounded product and a real count

Let \(\epsilon=2^{-128},\ a=M-x^2,\ d=4y^2-a\).
Euler's product \(C(z)=\prod_{y>0\ {\rm odd}}(1-z/(4y^2))\)
and its logarithmic derivative give
\[
 \begin{aligned}
 P_x&=\frac{C(a-\epsilon)C(a+\epsilon)}
              {|C(a+i\epsilon)|^2}
       =\prod_{y>0\ {\rm odd}}\frac{d^2-\epsilon^2}{d^2+\epsilon^2},\\
 T_x&=\epsilon\operatorname{Im}\left[
     \frac{\pi\tan(\pi\sqrt{a+i\epsilon}/4)}
          {8\sqrt{a+i\epsilon}}\right]
       =\sum_{y>0\ {\rm odd}}\frac{\epsilon^2}{d^2+\epsilon^2}.
 \end{aligned}
\]
The second identity uses \(-C'/C\). Both converge absolutely
after separating the finitely many hits. At a hit the first
factor is \(-1\) and the second contribution is one. Take
only \(x^2\le M\), since the omitted first coordinates have
no hits. Every other product factor is in \((0,1)\). Exact
sign recovery is deterministic. The next estimate additionally
bounds its distance from a unit and the error of the trace.

For \(0<|d|<Y,\ d\ne-1\), the start average satisfies
\[
     \mathbb E r_2(M+d)\le 2^{31}\tau(|1+d|)
                              \le 2^{33}\sqrt{|d|}.
\]
In the [divisor argument](prime_norm_window_binary.md)
one can restrict the divisors to primes one modulo four,
since \(r_2(l)\) is at most four times the divisor count
of the split part of \(l>0\). Pair divisors of that part
through \(\sqrt l\). For any such divisor the common part
with the wheel divides \(1+d\). Every split prime in the
wheel still has label residue one. The harmonic bound and
the endpoint error are unchanged. For \(|d|\ge Y\) the
trivial bound \(r_2(M+d)\le16\sqrt{|d|}\) suffices, also
at the origin with value one.

For all slots together, even using the full lattice as a
majorant, the expected sum of the noncentral product losses
is at most
\[
  2^{23+33+2}\epsilon^2\sum_{d\ge6033}d^{-3/2}
       \le 2^{59}\epsilon^2/\sqrt{6032}<2^{-203}.
\]
A product of positive factors at most one loses at most
the sum of their losses. The noncentral trace costs half
as much. Thus with probability greater than \(1-2^{-200}\)
**all** subset products are within \(1/8\) of their true
signs, and every subset trace is within \(1/16\) of its
integer count. The probability is for the inputs. Evaluation
errors still have to be certified. For example, the argument
distance at a hit is
\((\pi/4)\epsilon/(\sqrt{4y^2\pm\epsilon}+2y)\).
For the single integer with positional weights below
\(2^{6030}\) the same bound works with \(\epsilon=2^{-3143}\)
instead. The small packed replays use smaller weights.

### Exact reflection and formal phase reuse

One endpoint \(L=M\pm g\) gives more than \(2^{166096403}\)
positive odd \(x\) with \(x^2<L\). Endpoint radicands
\(A=L-x^2>0\) are nonsquares by the guard. Distinct such
radicands cannot give equal cosines up to sign. That would
require \(\sqrt A\pm\sqrt B\in4\mathbb Z\), forcing equal
radicands or rational square roots. For differing endpoints,
an equal radicand gives \(x^2-x'^2=L-L'\), with at most
\(\tau(|L-L'|)\) pairs. For \(0<n<X\),
\[
                 \tau(n)\le (H+1)^6 n^{1/4}<2^{H/4+174}
\]
by treating the six primes below 16 separately. The same
bound works for \(n\le X+13056\) with one bit of slack.
After reducing equal labels modulo two, all endpoints are
distinct if every label uses the same \(g\), or independent
positive integer widths \(g_M\le6032\), by their spacing.
Even allowing arbitrary nonzero integer endpoint offsets
within the guards **per coordinate**, oriented to opposite
sides, collisions with other labels cost fewer than
\(2^{H/4+174+1+24+15}\) at a given label. On that label,
restrict to \(x>13056\) to separate different squares
despite possible changes in the offsets. This proves an
exponential cost for listing all remaining cosine factors.

There is a stronger statement about formal identities at a
fixed width per label. Write \(A=s t^2\) with squarefree
\(s>1\). For a fixed \(s,L\) the number of pairs is at
most \(2\tau(L)\). Divide \(x,t\) by their gcd \(h\) and
put \(n=L/h^2\). The primitive \(t'\) is invertible modulo
\(n\). Its ratio \(x'/t'\) is a root of \(z^2=-s\bmod n\).
Two primitive solutions with the same ratio have determinant
divisible by \(n\) and of size at most \(n/\sqrt s<n\),
so coincide. There are at most two roots per odd prime
power and four at two, using squarefreeness also at primes
dividing \(s\). Finally
\(\sum_{h^2\mid L}2^{\omega(L/h^2)}=\tau(L)\) by prime powers.
Even one endpoint after collisions thus contributes over
\(2^{83048000}\) distinct surviving classes \(s\).

Treat the exponentials of the independent radical directions
as **formal** Laurent variables \(Z_s\). Clear a common
denominator \(B\) for rational angles, so each surviving
cosine is proportional to
\(Z_s^{-Bt}(Z_s^{2Bt}+1)\). After removing even multiplicities,
the largest \(t\) for a class supplies an odd divisor
\(Z_s-\zeta\) at a primitive \(4Bt\)-th root. No smaller
positive \(t\) gives it. Suppose an identity builds this
product, up to a rational-function square and monomial,
from \(k\) mixed monomial phases by rational operations.
All numerator and denominator exponent differences lie in
the span of their \(k\) directions. A polynomial divisible by
\(Z_s-\zeta\) needs two terms differing only at \(s\), by
specialization. Thus the span contains each such coordinate
axis, forcing \(k>2^{83048000}\). This counts formal phase
inputs. Numerical identities at special angles and direct
sign algorithms are outside its scope.

## Summing both axes in the frequency domain

Use the **full** lattice here. Coalesce equal labels and give
each a real weight \(w_j\) (possibly negative). For each
distinct \(M_j\) allow either of the following profiles.

* A real \(C^2\) function supported in \([-6032,6528]\),
  with \(f_j(0)=1\) and
  \(\|f_j\|_1,\|f_j''\|_1\le2^{80}\). It may be signed
  and chosen from all labels.
* The Lorentzian \(f_j(s)=\epsilon^2/(s^2+\epsilon^2)\),
  \(\epsilon=2^{-128}\).

Set \(R_j=\sqrt{M_j}\), \(e(t)=\exp(2\pi i t)\) and
\(F(x)=\sum_jw_j f_j(|x|^2-M_j)\) in the plane. Its lattice
sum is the weighted sum of the \(r_2(M_j)\) for compact
profiles. For the Lorentzian include the preceding tail
allowance, per unit of maximum weight. Divide by eight for
the intended answer. Write \(A_j(\rho)\) for the transform
of one summand without its weight at radius \(\rho\).
Polar coordinates give
\[
 A_j(\rho)=\pi\int_{-M_j}^{\infty}
       f_j(s)J_0(2\pi\rho\sqrt{M_j+s})\,ds.
\]
For compact \(C^2\) functions Poisson summation follows by
periodization and absolute Fourier convergence. For example
apply Cauchy with two square-integrable derivatives on the
torus. The same applies to the smooth, summably decaying
Lorentzian. Its exact formula, for \(z=\sqrt{-M_j-i\epsilon}\)
with positive real part, is
\[
 \begin{aligned}
 A_j(0)&=\pi\epsilon(\pi/2+\arctan(M_j/\epsilon)),\\
 A_j(\rho)&=2\pi\epsilon\,\operatorname{Im}K_0(2\pi\rho z)
                    \quad(\rho>0).
 \end{aligned}
\]
Indeed take the imaginary part of \(\epsilon/(|x|^2+z^2)\).
For real \(z>0\) the radial transform of the reciprocal
is \(2\pi K_0(2\pi\rho z)\) by the Gaussian integral with
a Laplace parameter. Continue to \(\operatorname{Re}z>0\)
at fixed positive frequency, using the convergent radial
integral and \(J_0(t)=O(t^{-1/2})\) at infinity.
The resulting complete expansion is
\[
       \sum_{x\in\mathbb Z^2}F(x)
             =\sum_{k\ge0}r_2(k)\sum_j w_j A_j(\sqrt k).
 \tag{2}
\]

### Each nonzero shell is extremely small

For \(\operatorname{Re}z\ge0,\ z\ne0\), use
\[
 K_0(z)=\sqrt{\frac{\pi}{2z}}e^{-z}
   \frac1{\sqrt{\pi}}\int_0^\infty e^{-u}u^{-1/2}
                  (1+u/(2z))^{-1/2}\,du .
\]
This follows by substitution from the cosh integral on the
positive axis and continuation. The integral factor has
modulus at most one and differs from one by at most
\(1/(8|z|)\), by the derivative on the segment. Since
\(J_0(t)=(2/\pi)\operatorname{Im}K_0(-it)\), both types
of profile satisfy for \(\rho\ge1\)
\[
             |A_j(\rho)|\le2^{90}(\rho D)^{-1/2}.
\]
Here \(R_j>D2^{-15}\). Also
\(r_2(k)\le4\tau(k)\le2^{1026} k^{1/8}\) for \(k>0\).
For primes below 256 use \(a+1\le 8\cdot 2^{a/8}\)
per exponent, and for larger ones \(a+1\le p^{a/8}\).
The absolute contribution of any collection of at most
\(2^{67}\) nonzero shells in (2), even chosen from the whole
input and after combining all positions, is bounded by
\[
       2^{67+6030+2000-H/4}<2^{-83000000}
\]
for \(\max|w_j|\le2^{6030}\). The frequency zero is explicit.
Thus a literal subseries of this size cannot correct a
constant-term error of \(1/4\). Evaluating entire groups
analytically remains open.
For example the Lorentzian constant term on the whole
unweighted panel is below \(2^{-100}\), whereas even one
prime contributes eight.

### Absolute mass after summing all labels at each radius

For any nonzero weights in these classes the following lower
bound holds even after all the cancellations in each shell:
\[
 \sum_{k\ge1}r_2(k)\left|\sum_j w_j A_j(\sqrt k)\right|
                      >2^{166091420}\max_j|w_j|.          \tag{3}
\]
Normalize the maximum weight to one. Write
\(\phi_j(t)=\int f_j(s)e(ts)\,ds\) with **positive** sign.
For the Lorentzian this is \(\pi\epsilon e^{-2\pi\epsilon|t|}\).
At a maximum-weight label \(j_*\) there is
\(2^{-200}\le t_0\le2^{200}\) with
\(|\phi_{j_*}(t_0)|\ge2^{-202}\).
For compact profiles this follows from Fourier inversion at
zero. The omitted parts cost at most
\(2^{1-200+80}\) near zero and
\(2^{1-200+80}/(2\pi)^2\) at infinity by two integrations
by parts. The two retained intervals would otherwise give
at most one half. For the Lorentzian take \(t_0=1\).

Put \(\rho_0=2R_{j_*}t_0\). Take the lattice square of
side \(L=D2^{-1800}\) with bottom left coordinate in each
dimension \(\lceil\rho_0/\sqrt2\rceil\). Thus
\(D2^{-214}\le\rho_0\le D2^{201}\) and
\(|\rho-\rho_0|<3L\). On this square
\[
 \begin{aligned}
 \sqrt{\rho D}\sum_j w_jA_j(\rho)
 &=\operatorname{Re}\sum_j b_j e(\rho R_j-1/8)+E,\\
 b_j&=w_j\sqrt{D/R_j}\,\phi_j(\rho_0/(2R_j)),\qquad
 |E|<2^{-800}.
 \end{aligned}
\]
For compact profiles expand
\(\sqrt{M+s}=R+s/(2R)+O(s^2/R^3)\) with error at most
\(s^2/R^3\), use the \(K_0\) estimate above at imaginary
argument and replace the amplitude by its value at \(R\).
Before the factor \(\sqrt{D/R}\|f\|_1\) the error is at most
\(10(1/(\rho R)+6528/R^2+\rho\,6528^2/R^3)\).
For the Lorentzian
\(\sqrt{-M-i\epsilon}=-iR+\epsilon/(2R)+O(\epsilon^2/R^3)\)
with absolute remainder at most \(\epsilon^2/R^3\).
The same estimates applied to \(K_0\) give the phase and
the stated exponential envelope. Finally
\(|\phi_j'|\le 2^{96}\) at positive arguments, so freezing
the frequency changes an individual envelope by less than
\(2^{-1680}\). All bounds include room for \(2^{23}\)
summands. For asymmetric profiles the sign of the transform
in this formula matters.

For clarity, each nonconstant phase in the square of the
real part has mean of modulus below \(2^{-1200}\). Indeed
the frequencies are the nonzero \(R_i\pm R_j\), including
\(2R_j\). Their absolute values \(\delta\) lie in
\([2^{-8000000},2D]\), by the common step and distinctness.
Freeze the second coordinate \(v\), and put
\(g(u)=\delta\sqrt{u^2+v^2}\). Throughout the box and the
tiny extra shifts below, \(u,v\) are between
\(\rho_0/2\) and \(\rho_0\). The derivatives
\[
 g''(u)=\frac{\delta v^2}{(u^2+v^2)^{3/2}},\qquad
 g'''(u)=\frac{-3\delta u v^2}{(u^2+v^2)^{5/2}}
\]
give absolute comparisons within factors 64 of
\(\delta/\rho_0,\delta/\rho_0^2\) respectively.

* If \(\delta<D2^{-10000}\), apply the second derivative
  estimate directly with \(\lambda=\delta/\rho_0\).
  The normalized bound is at most
  \(2^{20}(\sqrt\lambda+1/(L\sqrt\lambda))\).
  One elementary derivation discards intervals where the
  monotone derivative is within \(\sqrt\lambda\) of an
  integer. There are at most \(64L\lambda+3\) such intervals
  of length at most \(128/\sqrt\lambda\). On each remaining
  interval the monotone first-difference bound gives
  \(O(1/\sqrt\lambda)\) by geometric summation by parts.
  Here \(\lambda<2^{-9786}\) and \(L^2\lambda>2^{100000000}\).
* Otherwise difference by \(1\le h\le2^{4096}\).
  The new second derivative has size comparable to
  \(\lambda=h\delta/\rho_0^2\) by the third derivative.
  Now \(\lambda<2^{-2000000}\) and again
  \(L^2\lambda>2^{100000000}\). The same estimate holds
  on the shortened interval. The elementary van der Corput
  shift inequality bounds the squared normalized original
  sum by \(2/2^{4096}\) plus four times the largest
  normalized differenced sum. This suffices.

The diagonal contribution to the mean square is
\(\sum|b_j|^2/2\ge2^{-405}\), and \(\sum |b_j|<2^{112}\).
The cross terms therefore cost less than \(2^{-976}\).
Including \(E\) gives mean square above \(2^{-406}\) and
supremum below \(2^{113}\). The mean absolute value is
above \(2^{-519}\). Multiply by \(L^2\) and divide by
\(\sqrt{\rho D}<D2^{103}\) to obtain (3). Each vector of
the same radius has the same combined coefficient. Passing
from the square of vectors to the full shells can only
increase this absolute sum.

For an unbiased sample of a single nonzero shell with any
positive proposal law, even with the constant term given
for free, Cauchy gives second moment at least the square
of (3). The true sum at unit maximum weight is below
\(2^{23000000}\) by the [divisor bound](prime_norm_window_heat.md)
for the compact case. For the Lorentzian use the same
bound through \(2X\) with one additional bit in the label
length and the elementary \(r_2(l)\le 8\sqrt l\) tail
thereafter. The mean remains negligible even if the zero
frequency is removed. Thus the sample variance exceeds
\(2^{332182838}\) at unit maximum weight. A variance bound
alone does not imply a fixed probability of error.

## What the low and high square digits retain

Rotate to \(u^2+v^2=2M\). There are no axes or diagonals
since \(M=13\bmod24\). Both coordinates are odd and prime
to three. Orient by \(u^2=1,\ v^2=25\bmod48\) and take
the unique signs giving
\(u=24x+c,\ v=24y+d,\ c=1,7,\ d=5,11\).
Indeed the odd square classes modulo 16 have to be 1 and 9
and the residue modulo three is one on both axes. Rotation
\((a,b)\mapsto(a+b,a-b)\) bijects ordered signed pairs
on the original and rotated circles. The four branches
therefore count exactly \(r_2(M)/8\). In each solve
\[
   F_c(x)+F_d(y)=T,\qquad F_c(x)=12x^2+cx,\qquad
   T=(2M-c^2-d^2)/48.                                  \tag{4}
\]
Translations of the origin replace \(c,d\) by \(c+24x_0\)
and \(d+24y_0\) and subtract the corresponding constants.

At \(p=2,3\) both functions permute all residues modulo every
power of \(p\). Their divided differences are units. Denote
the compatible permutation solving (4) by \(\pi\), meaning
\(y=\pi(x)\) in the \(p\)-adic integers. For \(Q=p^k\),
write \(y_x=[\pi(x)]_Q\) for the least nonnegative residue and
\[
 H_x=(F_c(x)+F_d(y_x)-T)/Q,\qquad
 \delta_x=\lfloor[\pi(x)]_{pQ}/Q\rfloor .
\]
Then \(H_x=-d\delta_x\bmod p\). This actual first high carry
has period \(pQ\), with a nonzero digit change at shift \(Q\).
Cyclic wrapping at length \(Q\) can give an incorrect comparison.

### Mixed differences and prefix splits

Put \(\alpha=v_p(24),\ \lambda=4\) at two and \(\lambda=1\)
at three. For nonzero \(u,v\), the exact mixed difference
satisfies
\[
    v_p(\Delta_u\Delta_v\pi(x))=v_p(u)+v_p(v)+\lambda .
 \tag{5}
\]
To see this, let \(S_u(x)=\Delta_u\pi(x)/u\). The equation
gives
\[
 S_u(x)=-\frac{c+12(2x+u)}
                {d+12(\pi(x)+\pi(x+u))}.
\]
This is \(-c/d\) modulo eight at two, since \(2x+u\) and
\(\pi(x)+\pi(x+u)\) have the same parity, and modulo three
at three. Subtract the secants:
\[
 \frac{\Delta_v S_u(x)}{v}
 =-12\frac{2+S_u(x)(S_v(x)+S_v(x+u))}
             {d+12(\pi(x+v)+\pi(x+u+v))}.
\]
The bracket is four modulo eight or one modulo three,
proving (5). Translating this normalized mixed difference
by \(h\) changes it by a multiple of
\(p^{\lambda+\alpha+v_p(h)}\). Indeed the secants change
by multiples of \(p^{\lambda+v_p(h)}\), and the denominator
by a multiple of \(p^{\alpha+v_p(h)}\) since the sum of the two
relevant secants is even at two.

Every nonperiod shift \(h\) changes at least \(1/8\) of the
binary digits and at least \(1/3\) of the ternary digits on
the lifted period. Here is a proof including low-prefix scans.
Let \(t=v_p(h)<k\). If \(2t+\lambda\le k\), restrict to
\(x=x_0+p^t j\) and choose \(u\) by
\(\Delta_u\pi(x_0)=Q/p^{t+\lambda}\bmod pQ\).
Then \(v_p(u)=k-t-\lambda\ge t\). By (5) on this fiber
\[
 \Delta_u\pi(x)=Q/p^{t+\lambda}+Q\tau j\bmod pQ
\]
for a unit \(\tau\bmod p\), since a permutation of two or
three symbols fixing zero is linear. Passing to the high
digit adds a wrap indicator of density \(p^{-t-\lambda}\):
the low residue is uniform in one class modulo \(p^t\).
Thus \(z_x=\delta_{x+h}-\delta_x\bmod p\) changes under
translation by \(u\) by a nonzero constant plus the difference
of two such indicators. At two, the fraction with unequal
digits is \(1/2\pm 2^{-t-4}\) by pairing with the translate
and allowing the two exceptions. At three only one direction
of an indicator change can cancel the constant. At least
\((1-3^{-t-1})/2\) have unequal digits. These estimates hold
separately on every low prefix at the specified depth.

If \(2t+\lambda>k\), \(\Delta_h\pi(x)\bmod pQ\) is uniform
on a class modulo \(p^{\min(k+1,t+\lambda)}\) by (5).
For \(j=\max(0,k+1-t-\lambda)\le t\) each increment fixes
one \(x\) class modulo \(p^j\). Conditional on the increment,
the low \(y_x\) is uniform in one such class. The wrap
probability is exactly the low part of the increment divided
by \(Q\), since that part is divisible by \(p^j\).
For \(j>0\) the upper digit of the increment is independent
of its low part and uniform, giving mismatch \(1-1/p\).
For \(j=0\) the mismatch is at least \(p^{t-k}\), at least
\(1/8\) in the only remaining cases at two. At \(t=k\)
all digits change. At \(t>k\) the shift is a period.

### Repeated blocks on the natural list

There is also an obstruction to a dictionary of aligned
blocks. Put \(N=pQ,\ J=1+\log N\), and take \(L\) the first
power of \(p\) at least \(4096\sqrt Q J^3\). At physical
size \(L<Q\). For any two different aligned blocks in one
period, their high digits disagree on **over 10 percent**
of their entries. The following argument accounts for
off-diagonal correlations in the digit function.

For \(e(t)=\exp(2\pi i t)\), write
\(e(\lfloor z/Q\rfloor/p)=\sum_m a_m e(mz/N)\).
Use centered indices. Summing the geometric series gives
support only at \(m=1\bmod p\) and
\[
 |a_m|=\frac{\sin(\pi/p)}{Q|\sin(\pi m/N)|}
       \le B_p/|m|,\qquad B_p=p\sin(\pi/p)/2.
\]
Compare the block correlation of this function at
\(\pi(x+h),\pi(x)\) with its full-period mean, where \(L\mid h\)
and \(N\nmid h\). Write \(t=v_p(h)\). Diagonal terms have
exactly the full average on the block, since (5) gives
period dividing \(p^{\max(0,k+1-t-\lambda)}\) for the
increment modulo \(N\), and this divides \(L\).

For \(m\ne n,\ b=v_p(m-n)<t+\alpha\), the phase
\(m\pi(x+h)-n\pi(x)\) satisfies (5) with \(\lambda+b\)
by the translation estimate. Any complete sum of its
exponential, including a linear twist, has modulus at most
\(\sqrt{Np^{\lambda+b}}\). Square and sum over differences
\(u\). Unless \(N\mid u p^{\lambda+b}\), the phase increment
is uniform in a nontrivial residue class by its exact secant
valuation. This makes the inner sum zero. Completing the
block by its geometric series costs a factor at most \(J\)
for the nonzero frequencies. For any positive integer \(d\),
\[
 \sum_{m\ne n,\ d\mid m-n}|a_ma_n|\le8B_p^2J^2/d .
\]
Indeed at fixed difference \(s\) use
\(1/|mn|\le(1/|m|+1/|n|)/|s|\) and two harmonic sums.
Sum the complete estimates over \(b\), using the trivial
bound for the exceptional pairs. The absolute correlation
error is at most
\[
 B_p^2\left(\frac{8J^3\sqrt{Np^\lambda}}{(1-p^{-1/2})L}
             +\frac{16J^2}{p^{t+\alpha}}\right)<.04 .
\]
Here the first terms are below .03773 and .02340, and
\(p^t\ge L\) makes the second negligible. Divide the real
correlation loss by \(1-\cos(2\pi/p)\) to get mismatch
density. The full-period bounds give the claimed separation.
Taking the largest \(Q\le 2^{166096390}\) of each type gives
more than \(2^{83048098}\) distinct blocks already over \(Q\)
consecutive arguments. No two can share a dictionary entry
with less than five percent error each. This concerns the
carry word before taking just the final parity.

### Direct pruning at the zero residual

One alternative is to test \(H_x=0\) modulo a large number
of extra digits in a rectangle before searching it.
For \(p=2,3\) the test with \(r\) extra digits is just
\([\pi(x)]_{p^r Q}=y_x\). More generally test (4) modulo
a rectangle-dependent \(N\), and discard the rectangle if
the congruence has no solution there. The next bound charges
terminal rectangles discarded by this test, singletons, or
leaves enumerating every remaining modular site. It allows
all compatible congruences whose **combined** modulus satisfies
the bound. Incompatible extra tests or symbolic summation of
all the survivors require other arguments.

For the full solution set modulo \(N\), denote by \(S_N(a,b)\)
its additive sum with phase \((ax+by)/N\). Assume \((N,M)=1\)
and write \(g=(a,b,N)\). At two and three the complete sum
bound above gives
\[
   |S_N(a,b)|\le\sqrt{48Ng}
      \quad\text{when }N=2^i3^j .
\]
Indeed reduce the common power at each prime by uniform lifting.
For a primitive pair with the second coefficient a unit use
(5). Otherwise exchange axes. The two axis sums with exactly
one nonzero frequency vanish by permutation. There are exactly
\(N\) solutions. For two intervals of \(w,h\) consecutive
integers, including wraps and multiple periods, Fourier
completion therefore gives count
\[
           wh/N+E,\qquad |E|\le100\sqrt N (1+\log N)^2 .
 \tag{5a}
\]
At nonzero centered frequency \(a\), each normalized interval
coefficient has modulus at most \(1/(2|a|)\). The sum over
nonzero multiples of \(d\mid N\) is at most
\((1+\log N)/d\). Bound \(\sqrt g\) by
\(\sum_{d\mid g}\sqrt d\) and sum \(d^{-3/2}\).
This proves (5a), with a smaller constant sufficient.

For arbitrary \(N\) with the same unit condition,
\[
 \begin{aligned}
 S_N(0,0)&=N\prod_{p\ge5,\ p\mid N}(1-\chi_{-4}(p)/p),\\
 |S_N(a,b)|&\le 2^{\omega(N)}\sqrt{48Ng}.
 \end{aligned}
\]
At \(p^k,\ p\ge5\) use the invertible coordinate change to
\(u^2+v^2=2M\). A nonzero norm has \(p-\chi_{-4}(p)\)
solutions at \(p\), and each has \(p\) lifts per extra digit.
After removing common powers from the frequencies, insert the
additive orthogonality relation for the equation. Nonunit
multipliers give zero because a frequency is a unit.
Completing both squares gives a unit phase times the
Kloosterman sum with arguments \(-2M,-(a'^2+b'^2)/4\) at
the reduced prime power, where the primed frequencies are
in the new coordinates. The two quadratic Gauss factors
after normalization are a constant sign. Use the classical
Weil bound at a prime and the corresponding odd-prime-power
bound \(2\sqrt{p^k}\) when the first argument is a unit.
For the latter, at even exponent \(2l\) sum first over lifts
modulo \(p^l\). This leaves at most two stationary classes,
each of weight \(p^l\). At \(2l+1\ge3\) the extra digit in
each stationary class gives a nondegenerate quadratic Gauss
sum of size \(\sqrt p\). The multiplicative bounds follow
by CRT. No computational evaluation of these sums is required.

For \(w,h\le N\) the axis frequencies now add at most
\[
 2^{\omega(N)}\sqrt{48N}\,2(1+\log N)
                         \prod_{p\mid N}(1-p^{-1/2})^{-1}
\]
to the error bound, with the two-nonzero-frequency error
bounded as in (5a) times \(2^{\omega(N)}\).
For \(N\le2^{200000000}\),
\(\omega(N)\le2^{20}+200000000/20<11050000\).
The product has natural logarithm at most
\(\sum_{j=2}^{\omega(N)+1}1/(\sqrt j-1)
 \le5\sqrt{\omega(N)+1}\), by comparison with the integral,
so costs fewer than 30,000 bits. Also \(S_N(0,0)/N\)
is at least \(1/(\omega(N)+1)>2^{-24}\) by comparison
with consecutive integers. Thus every square of side
\(A=2^{155600000}\) contains a solution. For \(N>A\) the
main term exceeds \(2^{111199976}\) and the absolute error
is below \(2^{111080070}\). For \(N\le A\) take a full
period. In the two-prime case (5a) gives the same conclusion
for \(A=2^{150000040}\).

Consider just one branch, and all integer \(x\) with
\(\sqrt{2M}/3\le24x+c\le\sqrt{2M}/2\). Take the companion
\[
         y=\left\lfloor(\sqrt{2M-(24x+c)^2}-d)/24\right\rfloor .
\]
Every exact site on this arc must occur at such a center.
There are more than \(2^{166096390}\) centers and the absolute
slope before flooring lies between \(1/\sqrt8\) and \(1/\sqrt3\).
A rectangle of width \(w\) and height \(h\) thus covers at
most \(\min(w,3h+1)\) centers. If either side is below \(A\),
charge at most \(4A\) centers to the rectangle. Otherwise
there are at least \(\lfloor w/A\rfloor\) modular hits by
disjoint squares, so charge at most \(2A\) centers per emitted
site. Any such pointwise cover of the centers therefore takes
over **\(2^{10496380}\)** leaves or emissions, and over
**\(2^{16096340}\)** with the two-prime restriction. At a
prime slot the unit condition holds for every allowed modulus.
This test charges the specified cover even if the arc is
actually empty. A direct parity computation can avoid producing
a cover.

## Replays, costs and decision

Run from the project directory on a single low-priority
offline M4 thread.

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_shell.py
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_radial.py
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_shell_carry.py
~~~

* [Cosines and exact binary comparison](prime_norm_window_shell.py).
  All 186 nonboundary signs matched the oriented interval
  counts. There were 66 endpoint zeros and 34 wrong answers
  when widening past the guarantee. The product and tangent
  agreed with 158 finite rational calculations and rigorously
  bounded tails, including 32 central hits and 50 negative
  radicands. For \(y>L>2\sqrt M\) each summand is below
  \(\epsilon^2/(9y^4)\), so the trace tail is below
  \(\epsilon^2/(27L^3)\) and the product error below twice
  that. All 48 packed comparisons at 66 sites matched direct
  binary squaring, using 19,070 first-coordinate evaluations
  and 336 combined products. Dropping the orientation carry
  space changed 39 answers. Of 96 further panels (31 with
  repeated labels), the three branches received 55, 18 and
  23, with 59 small proofs confirmed by trial division, 19
  rejects and 18 empty outputs.
* Independent controls checked 5,536 guarded signs, 500
  subset products, 38 normalized products and the ten fixed
  miniatures from the previous test. The 23 represented
  factors gave certified signs in 0, 3 and 23 cases at
  136, 144 and 152 bits respectively at \(\epsilon=2^{-128}\).
  The primitive-ratio test checked 467,718 pairs and 450,915
  nonempty classes. Among 7,258 endpoint pairs after removing
  366 duplicates, 421,920 surviving classes passed 1,687,680
  primitive-root multiplicity checks. Replacing each \(t\)
  by one gave 3,532 incorrect endpoint signs.
* [Frequency checks](prime_norm_window_radial.py).
  On five small panels the modified Bessel expansion matched
  direct lattice summation and a separate full-axis cotangent
  formula. The latter sums over all integer \(y\) by
  \(\pi\coth(\pi z)/z\) at \(z^2=x^2-M-i\epsilon\), then takes
  the imaginary part times \(\epsilon\). Beyond a square of
  half-width \(L>\sqrt{2M}\), at most \(8j\) sites of max
  norm \(j\) each cost at most \(4\epsilon^2/j^4\). On the
  frequency side the envelope follows from the \(K_0\)
  integral and at most \(25(j+1)^2\) sites per unit annulus.
  All 5,315 shells (56,440 vectors) included multiplicities.
  Dropping them, reversing the sign or omitting a pole
  failed on all five panels. These small comparisons used
  widths from two to six for rapid dual convergence.
* The compact check integrated 16 profiles independently of
  the polynomial Bessel primitive. On each endpoint use
  \(\int_0^B(B-t)^j J_0(2\pi\rho\sqrt t)\,dt
  =j!(\sqrt B/(\pi\rho))^{j+1}J_{j+1}(2\pi\rho\sqrt B)\),
  obtained by the power series. Six signed nonzero-frequency
  results remained visible at zero integral. The 36 leading
  compact and 36 smooth comparisons used radii near powers
  \(2^{20},2^{28},2^{40}\). The asymmetric controls detected
  six conjugation errors after adding two offset classes.
  The initial class placed the test phase too close to a
  multiple of \(\pi\). All 3,072 Gram expansion points
  matched. Equal labels canceled in three controls and
  insufficient separation broke all three close controls.
  The numerical diagnostics also required multiplying a
  ball containing zero by itself explicitly, and correcting
  the power of the radius in the differenced derivative
  inequality to two.
* [Carry and rectangle tests](prime_norm_window_shell_carry.py).
  All 500 rotated labels matched positive counts (521
  solutions, 377 with negative indices). Tests covered
  3,472 emitted digits, 3,428 shifts, 3,552 prefixes, 10,284
  valuation checks and 10,000 nonresonant phase differences.
  Wrapping at the short length gave 1,288 wrong counts.
  Dropping nonresonance broke 4,606 comparisons.
  Independent controls included 259,840 mixed differences,
  18,088 multi-digit equality counts and 6,776 distinct
  block pairs at reduced sizes. At deliberately shorter
  lengths, 46 binary pairs missed the ten percent threshold.
* The two-prime rectangle test covered 4,477,200 frequencies,
  384 completed counts, 330 multiple-period cases and 224
  direct box counts. The mixed replay covered 1,142,925
  frequencies and 10,714,935 translated squares. The needed
  corrections included 1,766 nonzero axis coefficients
  and 2,781 failures of a primitive-only bound. FFT checks
  are numerical formula controls. The exact arc traversal
  visited 7,354 centers via 4,705 leaves and 770 emitted
  sites. Three initial empty panels were supplemented with
  four planted branches, recovering all four sites.
* Final main CPU seconds were .84, .56 and .71. Nine timed
  main invocations including a library check and diagnostics
  took **5.13 CPU seconds**, 5.69 summed wall seconds and
  176,144,384 bytes peak RSS. Independent tests added 2.64
  CPU seconds and 2.92 measured wall seconds, peak RSS
  27,181,056 bytes. No accelerator, cloud, predictive
  holdouts or prize-size search.

Under Dirichlet GRH the [binary draw](prime_norm_window_binary.md)
has more than \(2^{171999973}\) prime starts per slot and
spacing with zero prior exclusions. Gross success exceeds
.51574895. Subtract \(3.367\cdot10^{-8}\) for composite marks,
\(.002002+2^{-60}\) for the execution allowance and at most
another \(2^{-60}\) for the sign or trace estimates. The net
floor exceeds **.5137469 only if the answers arrive on time**.
At 128,999,976 input bytes, 120 input seconds, .001 second
per slot, 75 reserve days, three setup hours and .0066899224
seconds per T4 square equivalent, the 652,514,127-equivalent
primary and 664,385,680-equivalent independent replay leave
16,226,733 seconds. At 320 decimal GB/s, even one bit per
remaining coordinate at a single slot would take more than
\(2^{166096336}\) years. The direct estimates remain
[138,830–159,129](prime_near_stream_order.md) and
[150,971–173,427](prime_near_affine_trials.md) T4-years
under the respective independent and clustering assumptions.

### Next calculation

Group infinitely many frequencies before any numerical
evaluation by twisting each shell \(k\) by \(e(ak/b)\).
The inverse transform uses rational translations of the
original radial profile. Test which translations can be
eliminated by the known zero coefficients, including all
integer offsets of the rescaled squared radii and the exact
CRT period. Compare combining twists with changing the
profile width. Require an actual way to read the surviving
groups without a list of their terms or the unknown answer
at a dilated label.
