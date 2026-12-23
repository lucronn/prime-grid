# Changing the norm on the TF24 square step

## Protocol · 2026-12-18

Use the [cubic square step](quadratic_line_radius_strip_square_budget.md)
with \(a=69863443,\ D=3^a,\ X=D^3/3,\ W=3^{(a+1)/2}P\),
where \(P\) is the product of primes from 5 through \(Y=2^{24}\).
Keep every \(N=C\bmod m,\ m=8W^2,\ X/2<N<X\), with
\(C=5\bmod8,\ C=1\bmod W^2/49,\ C=2\bmod49\).

* Replace the positive Gaussian marker by \(x^2+12y^2\).
  Require identical parities on every label. Compare the
  numbers of low residue pairs on the two norm planes.
* Try \(x^2+3^{2t}y^2\), then arbitrary primitive forms of
  discriminant \(-4\cdot3^{2t}\). Bound prime loss before
  crediting a smaller lattice. Test whether **any** prescribed
  subset of norm residues modulo \(W\) can keep half odds
  on either schedule with a vanishing fraction of low seeds.
  Use a Selberg level \(2^{22000000}\) and sum the lattice
  errors over all seeds. Seek a strict rejection at \(t=4\)
  on the axes and \(t=5\) for one arbitrary class.
* Check both markers, all prime hits and the first three
  powers of three on every toy label at \((a,P)=(5,7),(7,35)\).
  Compare direct divisor pairs and trial primality. Check
  the low norm counts, lifts and perpendicular-vector bound
  for both planes at \(W=3,9,21,27,63,105\). Verify the
  ideal harmonic compression on all cutoffs through 256.
  Include a nonprincipal form and test the danger of retaining
  a single line without its conjugates. Reject any failure
  of an asserted identity. Use one low-priority local thread.

After deriving both alternative parities, extend the conductor
test to the Eisenstein plane and the signed unit orbits of
slope three. Also check a half-integral weight compression
by direct multiplication of the Euler product to power 13,
through degree 4,095. Compare every coefficient with both
positive representations.

## Two full markers and a shorter series

Every label is \(13\bmod24\). Write
\(\Delta_j=\sum_{u>0,\ u\ {\rm odd}}q^{ju^2}\) over
\(\mathbb F_2\), and \(E(t)=\prod_{d\ge1}(1-t^d)\).
The following projection keeps the coefficients at indices
congruent to one modulo three.
\[
 {\cal P}_{1(3)}\Delta_1^5
 =\Delta_1\Delta_{36}+\Delta_4\Delta_9
 =(\Delta_1+\Delta_9)\Delta_{12}
 =q^{13} E(q^{24})^{13}.
\]

For the first equality, the two squares in the Gaussian
norm have exactly one coordinate divisible by three when
their sum is 1 modulo 3. Contributions with both divisible
cancel in pairs. For the second, use the [Eisenstein ideal
count](quadratic_line_radius_strip_riesel.md). Each ideal of
odd norm has two generators congruent to one modulo two.
These are \(x+y\sqrt{-3}\) with opposite coordinate parities.
At \(N=5\bmod8\) the squares force \(x\) odd and \(y\)
twice an odd integer. There are four signed generators per
positive pair. Thus the count of \(N=x^2+12v^2\), \(x,v>0\),
is half the number of ideals of norm \(N\).

Since \(N=1\bmod3\), any inert primes occurring to odd
exponents occur at least twice as distinct primes. Then
there are no ideals and \(4\mid\tau(N)\). Otherwise the
ideal count is \(\tau(N)\) divided by an odd factor.
The positive count has the same parity as \(\tau(N)/2\)
and hence the [Gaussian marker](quadratic_line_radius_strip_ternary_line.md).
Removing \(3\mid x\) restricts the series to precisely
the desired index class. This includes all imprimitive
points. Every prime and exactly the same composite
exceptions survive.

For the last equality use Euler's pentagonal theorem on
\((6k-1)^2=1+24k(3k-1)/2,\ k\in\mathbb Z\), to obtain
\(\Delta_1+\Delta_9=qE(q^{24})\). Jacobi's triangular
identity gives \(\Delta_{12}=q^{12}E(q^{96})^3\).
Frobenius now gives the power 13. For a window with last
label \(N_*\), length \(n\) and stride \(b\), the reply is
\[
   [t^{(N_*-13)/24}] E(t)^{13}G_n(t^{mb/24}),
   \qquad G_n(z)=1+z+\cdots+z^{n-1}.
\]
Here \(24\mid m\) and the fixed schedule has \(b=1\).
All endpoints and both descendants keep this form.
The factor 24 in the degree removes fewer than five bits.
An explicit truncation still needs more than \(2^{332192803}\)
coefficients. The new expression allows a check of other
identities without expanding the series at full size.

## A finite prime bound for fixed residue restrictions

Consider either \(F(x,y)=x^2+y^2\) or \(x^2-xy+y^2\),
in the Gaussian or Eisenstein integer lattice, respectively.
Write \(\delta=1,\sqrt3/2\) for the fundamental area,
\(w=4,6\) for the unit count and \(\chi=\chi_{-4},\chi_{-3}\)
for the quadratic character. Set \(R=\sqrt X,\ V=\varphi(m)/m\)
and \(A_m=\prod_{p\mid m}(1-\chi(p)/p)\).
The [square-step bounds](quadratic_line_radius_strip_square_budget.md)
give
\[
 \begin{gathered}
 1/V<30,\quad 2^{78965863}<W<2^{80043733},\quad
 \omega(W)=1077870,\quad R/W^{3/2}>2^{46030805},\\
 |H-X/(2m)|\le1,\qquad H>2^{172105339}
 \end{gathered}
\]
for the population size \(H\).

A seed is a vector \(s\bmod W\) with \(F(s)=C\bmod W\).
Fix any subset **before drawing the start**. Close it under
units and conjugation, and let \(r\) be its fraction of all
seeds. Weighting or cancelling terms on that support can
only reduce the set of represented primes. For either plane
the number of prime labels having such a representation is
at most
\[
 \boxed{\displaystyle
  \frac{rX}{2mV(\log z-4)}+2^{-900000}\frac Xm,\qquad
  z=2^{22000000}.}
\]
This upper bound uses no hypothesis on prime density.
It concerns prime recovery through an actual representation
in the chosen support. A sum evaluated collectively across
all residue classes, or a support selected from the actual
start digits, requires a separate cost analysis.

### Local factors

For an unramified prime \(p\) a unit norm has \(p-\chi(p)\)
solutions modulo \(p\), by the split product or the norm
map on the quadratic field. Smooth lifting multiplies
the count by \(p\) per further digit. At three in the
Eisenstein case the form is \((x+y)^2\bmod3\). A unit
square right side gives six solutions and smooth lifting.
At two the Gaussian norm class 5 has 16 solutions modulo
eight, the Eisenstein norm has 12. Thus
\[
 S_W=\#\{s\bmod W:F(s)=C\}=
 \begin{cases}
 W\prod_{p\mid W}(1-\chi(p)/p)&\text{Gaussian},\\
 2W\prod_{p\mid W}(1-\chi(p)/p)&\text{Eisenstein},
 \end{cases}
 \qquad S_m=2mA_m.
\]
Here \(W/15<S_W<20W\) by the same product bound on \(V\).
Each seed has exactly \(W\) lifts modulo \(W^2\) and the
same number \(S_8\) of allowed pairs modulo eight.
These facts hold at seven too, since 2 is a unit there.

### A summed lattice discrepancy

Let \(B\) be the polar form of \(F\) and set
\[
 L_s=\{u\in\mathbb Z^2:B(s,u)=0\bmod W\},\qquad
 \lambda_s=\min_{0\ne u\in L_s}\sqrt{F(u)} .
\]
The map \(u\mapsto B(s,u)\) is onto modulo \(W\)
because \(B(s,s)=2C\bmod W\). The norm condition modulo
\(W^2\) on \(s+Wu\) is a single affine translate of
\(L_s\) in \(u\). Each allowed class modulo eight thus
gives a translate of \(8W L_s\), of area \(64\delta W^3\)
and shortest length \(8W\lambda_s\).

For a fixed \(u\ne0\), at most
\[
              3\cdot2^{\omega(W)}\gcd(u_1,u_2,W)
\]
seeds satisfy \(u\in L_s\). To see this work at \(p^j\Vert W\).
Remove \(p^d=\gcd(u_1,u_2,p^j)\). If \(d=j\) there are
at most \(2p^j\) seeds. Otherwise the remaining vector is
primitive. Its polar coefficients are primitive except
possibly for one factor of three in the Eisenstein case,
by the determinant of the polar matrix. After removing
that factor as well, a primitive linear equation puts
the vector \(s\) on a single line. Its scalar satisfies
a square equation with unit right side, hence has at most
two choices at odd prime powers. Lifting the norm alone
through the omitted digits costs \(p^d\) and at most
one extra factor three. A vacuous final equation obeys
the same upper bound by the full local count.

For either lattice the number of nonzero vectors of length
at most \(T\ge1\) is at most \(9T^2\) by packing disjoint
radius-\(1/2\) disks. Partial summation bounds their sum
of reciprocal lengths by \(18T\). Split the seeds at
\(\lambda_s=\sqrt W\), overcount the short ones by all
eligible vectors and expand the gcd as a divisor sum.
This gives
\[
 \sum_s\lambda_s^{-1}
 \le\frac{S_W}{\sqrt W}
 +54\cdot2^{\omega(W)}\sqrt W
       \sum_{d\mid W}\frac{\varphi(d)}{d^2}
 <2^{11+\omega(W)}\sqrt W .
\]
The divisor sum is at most \(1/V\). This average supplies
more sieve depth than bounding every shortest length by one.

### Sieving the two coordinates

For primes \(p>Y\) the fraction \(h(p)\) of vectors with
\(p\mid F\) satisfies
\[
 1-h(p)=(1-1/p)(1-\chi(p)/p).
\]
The zero set has \(2p-1\) elements when split and one
when inert. On squarefree products of these primes apply
the [Selberg square majorant](quadratic_line_cells.md)
with weights of absolute value at most one, level \(z\)
and complete mean \(1/G\), where
\[
          G=\sum_{d\le z}\prod_{p\mid d}\frac{h(p)}{1-h(p)}.
\]
All candidate primes exceed \(z\). Group ideals of norm
at most \(z\) by the product of their distinct rational
prime divisors above \(Y\). Extending exponents freely
gives exactly \(h(p)/(1-h(p))\) for each active factor,
and \(1/(VA_m)\) from the small primes. Consequently
\[
 G\ \ge VA_m\sum_{N(I)\le z}\frac1{N(I)}
    \ \ge VA_m\frac{\pi}{w\delta}(\log z-4).
\]
For the last step both rings are Euclidean, so each ideal
has \(w\) generators. Fundamental cells have radius at most
one. A disk of radius \(\sqrt t\) contains at least
\(\pi(\sqrt t-1)^2/\delta-1\) nonzero points for \(t\ge1\).
Integrating the weaker \(\pi(t-2\sqrt t)/\delta\) against
\(dt/t^2\) proves the bound.

To check finite errors, a translated planar lattice of
shortest length \(l\) counts the open annulus with area
error in point units at most \(16(1+R/l)\). Indeed slice
either endpoint disk parallel to a shortest vector.
Adjacent lines are at least \(\sqrt3\,l/2\) apart by
reducing the second basis vector. Rounding costs at most
one point per line. The chord length has total variation
at most \(4R\), so replacing the line sum by the area
integral costs at most another \(4R/l\) points per disk.
The same bound covers either treatment of the circle.

For a pair of sieve weights indexed by \(d,e\), let
\(\ell=[d,e]\le z^2\). At most \(2^{\omega(\ell)}\ell\)
classes modulo \(\ell\) hit the forbidden zeros. CRT
scales the shortest length on each by \(\ell\).
Sum the errors over all seeds and at most 16 classes
modulo eight. Since \(\sum_{d\le z}2^{\omega(d)}
\le z(1+\log z)\), the total discrepancy is at most
\[
 256 z^2(1+\log z)^2
 \left(z^2 S_W+\frac R{8W}\sum_s\lambda_s^{-1}\right)
 \le 2^{70}\left(Wz^4+\frac{Rz^2 2^{\omega(W)}}{\sqrt W}\right)
 <2^{-900000}X/m .
\]
The last comparison uses \(R/W^{3/2}>2^{46030805}\).
The main term in signed points is at most
\(r S_m\pi X/(2\delta m^2G)\) by the annulus area.
Each represented prime has exactly \(2w\) points by
splitting, and all occur in the closed support. Division
by \(2w\) and substitution of \(S_m,G\) prove the box.

## How much can a different form save?

For a fixed scheduled position, uniform starts increase the
population rate by a factor of at most \(1+2^{-120}\), even conditional
on an allowed random stride. Indeed fewer than
\(2^{22+166096600}\) starts are lost. The [rational replay](quadratic_line_radius_strip_other_forms.py)
gives a probability below
\[
                16.51r+2^{-120}
\]
of hitting even one supported prime in \(2^{23}\) planned
slots, by a union bound. This grants free evaluation and
perfect recognition. Under the [Dirichlet GRH lower
bound](quadratic_line_radius_strip_square_budget.md) on
all primes in the population, the retained fraction of
primes is at most \(15.1r+2^{-120}\). The latter uses
\(\log X/(\log z-4)<15.1\) with the endpoint allowance.

For a half chance the orbit closure must have \(r>1/34\).
Even if each retained seed generates up to 12 signed and
conjugate copies for free, literal enumeration on one plane
therefore exceeds \(W/(15\cdot34\cdot12)>2^{78965850}\)
seeds. For a sum over both planes the union bound uses
the sum of the two fractions. The same total seed lower
bound follows. At 320 GB/s even one bit per seed exceeds
\(2^{78965782}\) years.

### Principal and nonprincipal conductor classes

Let \(d=-4,-3\) denote the base discriminant. Every primitive
positive integral form \(Q=A x^2+Bxy+C' y^2\) of discriminant
\(d f^2\) is the norm on an index-\(f\) sublattice of the
corresponding maximal order. Indeed put
\(\beta=(B+f\sqrt d)/2\), of norm \(AC'\). The ideal
\((A,\beta)\) times its conjugate is \((A)\), since
after extracting \(A\) its generators include \(A,C'\)
and their companions \(\beta,\bar\beta\), whose sum is
\(B\). Primitivity gives the unit ideal after extraction.
Choose a generator \(g\) of norm \(A\). Then
\[
       Q(x,y)=\operatorname{Norm}((Ax+\beta y)/g).
\]
The determinant in the integral lattice basis is \(f\).
The matrix entries have gcd one since otherwise a common
square divides all form coefficients. Its Smith invariants
are \(1,f\), so its image modulo \(f\) is a single
primitive line. This argument includes nonprincipal forms
of the order of conductor \(f\).

Take \(f=3^t\mid W\). Each line meets the norm-one seeds
in at most two scalars. The full seed counts modulo \(f\)
are \(4\cdot3^{t-1}\) and \(6\cdot3^{t-1}\), respectively.
Closing a line under units and conjugation produces at
most \(w\) lines, or \(w/2\) for the real axis. CRT and
smooth lifts give the same fractions modulo \(W\).
Consequently
\[
          r_{\rm axis}\le3^{1-t},\qquad
          r_{\rm one\ form}\le 2\cdot3^{1-t}.
\]
The Gaussian axis is exactly \(x^2+3^{2t}y^2\) up to
exchange of coordinates. At \(t=1\) it retains every
prime automatically. At \(t=5\) the general bound gives
at most **.407655** success for either schedule. The
same rejection holds at larger powers, by reducing the
line modulo \(3^5\). Using several such forms charges the
union of their supports.

At \(t=4\) on the axes put \(u=16.51/27\). A fixed
window of \(2^{16}\) slots has prime-hit probability at
most \(u/128\) plus the negligible error. Across its
127 independent starts the success probability is at
most \(1-(1-u/128)^{127}+2^{-120}<\mathbf{.455648}\).
For the four independent stride draws it is at most
\(1-\prod_{j=1}^4(1-u/2^j)+2^{-120}<\mathbf{.477585}\).
These upper bounds allow arbitrary within-window dependence.

## Checks and cost

Direct Euler multiplication through degree 4,095 gave
1,370 ones. Both positive forms agreed at every coefficient.
The two toy progressions had 9 and 27 candidates, each
with three primes. The integer counts differed on 12
labels. All parities agreed with divisor pairs, retaining
six primes and one composite. The Gaussian axis modulo
nine kept one of the first three primes and all three in
the second range. Modulo 27 it kept one in each range.
The prime \(3006397=1509^2+854^2\) fails the modulus-nine
axis but lies in the orbit of slope three. The displayed
orientation fails \(y=3x\bmod9\). This tests the need for
the other orientations. The lattice \(y=3x\bmod9\)
contains no Gaussian unit, so its norm form is nonprincipal.

The [replay](quadratic_line_radius_strip_other_forms.py)
verified 746 seeds, 53,130 lifts, 1,556 short-vector bounds
and 512 harmonic cutoffs. In 102 Eisenstein cases the
bound omitting the ramified factor failed. At \(W=105\)
the planes had 128 and 216 seeds. The slope-three orbit
attained the general conductor bound in both planes at
each \(t=2,\ldots,5\).

With the full marker the [existing GRH schedule](quadratic_line_radius_strip_square_budget.md)
still has floors .502434389791 for fixed windows and
.500230304995 for random multiples, conditional on affordable
exact replies. Setup and retries reserve 75 days, slot
work 1 ms each and deterministic proof plus replay
90.23–101.97 modeled T4-days. That leaves 113,550–120,642
seconds per fixed interval or 706,007–750,102 per stride
interval. Direct testing remains 664,219–747,038 projected
T4-years. No training or inference is involved. The next
test is a collective evaluation of the \(E^{13}\) section
that uses the actual start and both endpoints, including
the price of any remaining terms.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B quadratic_line_radius_strip_other_forms.py
~~~

The Gaussian conductor check, two-plane extension and Euler
replay took .25, .21 and .24 M4 CPU seconds, .29, .23 and
.26 wall seconds, peak 21,020,672 bytes RSS per process.
Total .70 CPU seconds and .78 wall seconds. No GPU or cloud.
