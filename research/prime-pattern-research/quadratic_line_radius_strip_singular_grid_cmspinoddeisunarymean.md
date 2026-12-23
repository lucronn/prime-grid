# Mean integer matches at the exact high quotient

## Protocol · 2026-12-19

Count all integer pairs contributing to the desired
carry in the [common multiplication](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryshear.md).
Use the full [wheel law](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcount.md)
before any overflow decision. Keep both signs,
all heights, both real cuts, the selector at three
and every common factor. Separate the two unary
forms. The initial expectation of identical integer
counts fails at \(N=175,\ (x,y)=(5,10)\), as
pointed out by independent prime-researcher review.
Expect equal parities and a small difference in the
two means from inert squares beyond the wheel.

Express the exact first moment by a product of
ideal counts and estimate its sum in one arithmetic
progression. Seek an explicit error below \(2^{-256}\)
by an averaged fourth moment of Dirichlet series and
a smoothed contour. Price the two actual means
and the count over 681 draws. Compare a cap losing
at most .001 of probability with the available
acquisition time. Count each integer solution, not
only surviving marks, and price an output-sensitive
hypothesis separately from obtaining the solutions.

On the three miniature laws of the common multiplication
enumerate all starts and positions. Compare direct
positive odd pairs with both ideal coefficients,
the signed real multiplicity with a separate scan
of the norm progression, both summed integer totals
and the parity at every selected position. Reproduce
the counterexample and a counterpart interchanging
the smaller count. Check the corrected local Euler
factors through degree eight for all character signs,
retaining the uncorrected denominator as a control.
Bound the analytic constants by rational or directed
integer arithmetic. Compare to an independent numerical
calculation. Reject an exact identity on one failure.
Use one short low-priority process.

## The integer first moment

Use \(K=166490646,\ d=111490646,\ D=2^d,\ q=2^{14}\),
\(B=2\) and the original [wheel](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcount.md)
\(M\) with \(\ell=47693,\ T'=M2^{K-\ell},\ X={T'}^2\).
Its accepted-pair density is \(\delta\), and the number
of equally likely grids is \(\delta X/(4DqB)\).
For each selected physical address \(n=2y^2-x^2\)
count every pair of positive odd integers \(u,v\) in
\(cu^2+c'v^2=n\). The individual truncations
in the [common multiplication](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryshear.md)
keep every such pair because \(n<X\). The off-target
values \(n+h{R'}^2,\ h\ne0\) are excluded here.

Let \(\alpha=\chi_8,\ \psi=\chi_{-3}\) and take
\(\beta=\alpha\psi=\chi_{-24}\) for \((c,c')=(1,6)\)
or \(\beta=\psi\) for \((4,3)\). Write \(\gamma=\alpha\beta\)
on units modulo \(Q=6D\). The subscript \(Q\) on an
\(L\)-function removes 2 and 3. Define
\[
 R_\beta=\frac{\pi^2\log(1+\sqrt2)}{27 L_Q(2,\gamma)}
   \prod_{p\mid M}
   \frac{(p-1)(p-\alpha(p))(p-\beta(p))(p-\gamma(p))}
        {p^2(p^2-\gamma(p))}.
\]
The expected number of integer hits per uniform grid is
\[
              \boxed{\displaystyle
  \frac{7qB}{4\delta} R_\beta + e,\qquad |e|<2^{-256}.}            \tag{1}
\]
The moment itself is unconditional. The discovery
probability still uses the original Dirichlet GRH
prime count. The estimate also holds for wheel
extensions with at most one million wheel primes,
\(\ell<10000000,\ \delta>2^{-8}\), and the same two
bands with \(q\le2^{14}\). Those changes require
separate validation of the prime pair estimate.

| Form | Integer hits per grid | Total over 681 draws | Cap at .003 loss |
|---|---:|---:|---:|
| \(u^2+6v^2\) | 15,877.84079790 | 10,812,809.58337 | 3,604,269,862 |
| \(4u^2+3v^2\) | 15,877.79384890 | 10,812,777.61110 | 3,604,259,204 |

The reduction in mean by changing forms is only
about 2.96 parts per million. A larger opportunity
is to count [distinct occupied addresses](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryoccupied.md)
and stop at a second representation.

## Exact multiplicities

Let \(a(n)=\sum_{j\mid n}\alpha(j)\) and
\(b(n)=\sum_{j\mid n}\beta(j)\). Work with
\(X/8\le n<X,\ n=D-1\bmod 2D,\ n=1\bmod3\)
and \((n,M)=1\). These conditions imply \(n=7\bmod24\).
There are exactly \(a(n)/2\) centered signed occurrences.
Indeed the [real reduction](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcount.md)
applies to every integral ideal of norm \(n\), by the
norm-Euclidean property and a unit of norm minus one.
Conjugate ideals are different since \(n\) is nonsquare
and coprime to the discriminant. The boundary
\(|x|=y\) would give a square, and exactly one of the
two signs is one modulo four. As in the prime case
the band and signed residue give unique grid indices.
All selected occurrences enter. The slots \(3\mid x\)
give zero for both forms.

For \(4u^2+3v^2\) the exact positive count is \(b(n)/2\)
by the [Eisenstein generator proof](quadratic_line_radius_strip_singular_grid_cmspinoddeisternary.md)
before parity. For \(u^2+6v^2\) the ring of integers
of discriminant \(-24\) has class number two. The
Minkowski bound \(2\sqrt{24}/\pi<4\) leaves the
identity and the primes above two and three. Each
of these is ramified, neither norm is represented
by \(u^2+6v^2\), and their product is principal
generated by \(\sqrt{-6}\). A nonprincipal ideal
of norm \(1\bmod3\) would give a principal ideal
of norm \(2\bmod3\) on multiplication by the ideal
above two. That is impossible for this form. Thus
all \(b(n)\) ideals are principal. There are two units,
both coordinates are nonzero and reduction modulo
eight forces both odd. Dividing the generator count
by four yields \(b(n)/2\).

The two counts agree on primitive real addresses
because a prime inert for \(\alpha\) dividing a real
norm must divide both \(x,y\). In general any such
prime has even exponent. Interchanging \(\psi\)
and \(\alpha\psi\) changes its factor from one to
an odd integer or conversely. Hence both **positivity**
and parity agree. At \(7\cdot5^2\) the counts in
table order are \(3,1\), and at \(7\cdot13^2\)
they are \(1,3\). This explains the need to keep
the two integer moments separate.

## Twisted sum and residue

For each character \(\xi\bmod Q\) the Dirichlet
series of \(a(n)b(n)\xi(n)[(n,M)=1]\) is
\[
 F_\xi(s)=
 \frac{\prod_{\eta\in\{1,\alpha,\psi,\alpha\psi\}}L(s,\xi\eta)}
      {L(2s,\xi^2\gamma)}
 \prod_{p\mid M}
    \frac{\prod_\eta(1-\eta(p)z_p)}
         {1-\gamma(p)z_p^2},\qquad z_p=\xi(p)p^{-s}.             \tag{2}
\]
At each good prime the series for the product of
the two geometric sums is
\((1-\alpha(p)\beta(p)z^2)/
 ((1-z)(1-\alpha(p)z)(1-\beta(p)z)(1-\gamma(p)z))\).
Replacing the numerator by \(1-z^2\) fails for
opposite signs.

There are four possible poles at one. The underlying
characters are the four \(\eta\)'s. They all equal
one on the required class, and their twists give
identical series because nonzero \(a(n)b(n)\)
forces \(\alpha(n)=\beta(n)=1\). The numerator
residue is
\[
 \frac13\left(\frac43\frac{\log(1+\sqrt2)}{\sqrt2}\right)
         \left(\frac32\frac{\pi}{3\sqrt3}\right)
         \frac{\pi}{\sqrt6}
       =\frac{\pi^2\log(1+\sqrt2)}{27}.
\]
Here the class number formula gives the three
primitive \(L(1)\)'s, with class numbers \(1,1,2\),
and \(4/3,3/2\) restore the missing Euler factors.
The denominator and the wheel give \(R_\beta\).
The interval length is \(7X/8\). Multiply by
\(4/\varphi(Q)=2/D\) for the four poles, divide
by four for the two sign reductions and divide
by the grid population to obtain (1).

## An explicit error for a long modulus

Write \(\sigma=33/64,\ s=\sigma+it\). For the uniform
average over all characters of \(Q\),
\[
         \mathbb E_\xi |L(s,\xi)|^4
                 <2^{80}(1+|t|)^4 Q^{1/3}.                       \tag{3}
\]
Here are finite bounds sufficient at this modulus.
Split at \(Y=\lfloor Q^{2/3}\rfloor\). For the
head, square the polynomial, group by residue and
use orthogonality and Cauchy. Its fourth moment
is bounded by
\[
     (1+Y^2/Q)\sum_{n\ge1}\tau(n)^2 n^{-2\sigma}
               \le (1+Y^2/Q)\zeta(2\sigma)^4
               <2^{22}Q^{1/3}.
\]
The divisor inequality follows locally from
\((e+1)^2\le\binom{e+3}{3}\).

Set the principal tail aside. For each nonprincipal
character let \(S_\xi(x)=\sum_{Y<n\le x}\xi(n)\).
Deleting complete periods and then averaging the
square gives root mean square at most \(\sqrt x\),
where the principal character is given zero weight.
The surviving interval has at most \(Q\) terms,
all distinct modulo \(Q\). Also
\[
              |S_\xi(x)|\le2\sqrt Q(1+\log Q).
\]
For a primitive character of conductor \(f>1\)
expand in its finite Fourier series. The Gauss
sum has absolute value \(\sqrt f\), and the interval
sum at frequency \(a\) has absolute value at most
\(f/(2\min(a,f-a))\). Summing gives
\(\sqrt f(1+\log f)\). At most one prime among
two and three is absent from the conductor, so
inclusion-exclusion costs a factor of at most two.

Partial summation represents the tail by
\(s\int_Y^\infty S_\xi(x)x^{-s-1}\,dx\).
Its root mean square is at most
\(64|s|Y^{1/2-\sigma}\) and its maximum at most
\(4|s|\sqrt Q(1+\log Q)Y^{-\sigma}\).
The product of the squares of these bounds is
at most \(2^{18}|s|^4(1+\log Q)^2 Q^{7/24}\),
since \(Y\ge Q^{2/3}/2\). For the principal
character, integrating the fractional part in
the zeta formula and including the two removed
Euler factors gives \(|L(s,1)|<20|s|\).
Use \(1+\log Q<2^{27}\) and
\((u+v)^4\le8(u^4+v^4)\) to get (3).
Hölder gives the same majorant for the absolute
product in (2). The reciprocal denominator costs
at most \(\zeta(2\sigma)<33\), and the wheel
correction at most \(2^{6\omega(M)}\).

For clarity, smooth both ends before taking absolute
values. With \(\epsilon=2^{-400}\), use interval
endpoints \(a_\pm=e^{\mp\epsilon}/8,\ b_\pm=e^{\pm\epsilon}\).
Multiply both endpoints by \(\exp U\), where \(U\)
is the sum of eight independent uniforms on
\([-\epsilon/8,\epsilon/8]\). The expected indicators
\(w_\pm\) enclose the sharp interval and have Mellin
transforms
\[
     \widehat w_\pm(s)=\frac{b_\pm^s-a_\pm^s}{s}
            \left(\frac{\sinh(s\epsilon/8)}{s\epsilon/8}\right)^8.
\]
At one these differ from \(7/8\) by less than
\(8\epsilon\). On the vertical line of (3) their
absolute values are bounded by
\(2^{3300}(1+|t|)^{-9}\), using
\(|\sinh(s\epsilon/8)|\le2\) and
\(|s|\ge(1+|t|)/3\). Move the line from 2 to
\(\sigma\) in the character average. For a fixed
modulus the same partial-sum formula gives at
most fourth-power growth in height throughout
this strip away from the principal pole, so the
horizontal integrals vanish. The absolute error
for each enclosing sum after the residues is below
\[
          2^{3600+6\omega(M)}Q^{1/3}X^\sigma .
\]
Relative to \(X/D\) its binary logarithm is below
\(-4000000\) even with a million wheel primes,
using \(X>2^{2K-2}\). The residue \(R_\beta\)
is positive and below two since each removed
real Euler series has nonnegative coefficients
and constant one and the reciprocal \(L_Q(2,\gamma)\)
is at most \(\zeta(2)\). The normalized smoothing
and contour errors together are below \(2^{-256}\).
No GRH hypothesis was needed in this calculation.

## Numerical controls and limits

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeisunarymean.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeisunarymean.py) bounds
\(L_Q(2,\gamma)\) by discrete summation by parts.
Start with the 24-periodic character on units,
zero elsewhere. At each step take a periodic
antiderivative \(A_j(n)-A_j(n-1)=A_{j-1}(n)\)
centered at mean zero. Its maximum absolute value
is at most \(24^j\) by bounding the range of the
partial sums. With \(f(n)=n^{-2},\ \Delta f(n)=
f(n)-f(n+1)\), the tail from \(N=4096\) is
\[
  -\sum_{j=1}^{16} A_j(N-1)\Delta^{j-1} f(N)+E,\qquad
  |E|\le24^{16}\Delta^{15} f(N)
     \le24^{16}16!/N^{17}<2^{-85}.
\]
Positivity of successive differences follows by
integrating the alternating derivatives. Round
the finite sum and local products outward in
units of \(2^{-112}\). Machin's arctangent identity
and \(2\operatorname{atanh}(\sqrt2-1)\) check
the decimal bounds for the two remaining constants.
Both mean intervals have width below \(10^{-17}\).

An independent prime-researcher used trial division
and 72-decimal-place arithmetic on the eight reduced
classes modulo 24. For each \(a\), sum through
\(a+24(n-1)\) for \(n=32,64\), then add at \(x=a+24n\)
\[
   \frac1{24x}+\frac1{2x^2}+
        \sum_{k=1}^9 B_{2k}\frac{24^{2k-1}}{x^{2k+1}}.
\]
The Euler–Maclaurin remainder per class is bounded
by the last term. The two calculations agreed within
\(10^{-28}\) on the \(L\)-values, and the resulting
prices agree to all reported places. The independent
calculation used .04 M4 CPU seconds, .05 wall,
16,826,368 bytes peak RSS.

All 36 local coefficient checks passed. Removing
the character from the correction failed eight.
On 1,344 small grids there were 6,704 selected
positions, 3,347 holes and 195 unequal integer
counts. Both parities and all 4,368 distinct
norm counts across the three tests agreed with
the respective formulas. The two totals were
6,926 and 6,790 representations. One replay
used .35 M4 CPU seconds, .36 wall and 26,394,624
bytes peak RSS.

Markov's inequality applies before rank overflow
to the total number of exact integer hits. At .003
loss the smaller cap would leave
\(.503026440-.003=.500026440\) conditional
probability. It allows at most 4.33176–4.88656
milliseconds per capped hit if every acquisition
second is spent on them. The .001 cap is
10,812,777,612 and allows 1.44392–1.62886 ms
per hit. These prices include no charge yet for
finding the first pair or proving an empty list.
Those costs and all other work must fit in the
same acquisition allowance.
