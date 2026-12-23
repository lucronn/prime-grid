# A Mellin calculation for the isolated prime-selection marks

## Protocol · 2026-12-20

Keep the second [wide residue class](prime_norm_window_wide.md)
and all its row, proof, verification and setup charges. Test
whether one integral can evaluate a whole set of marks without
visiting the frequency list. Use only small offline low-priority
single-thread CPU controls. No prize-size labels or predictive
data. Require an actual evaluated number and a bound on the
omitted part before awarding any improvement.

* Apply Mellin inversion to the square-lattice series
  \(Z(s)=4\zeta(s)L(s,\chi_4)\). Choose a compact logarithmic
  profile from eight convolved intervals. Test the exact pole,
  gamma ratio and both endpoints of a contour shift with
  interval arithmetic. Include combined labels, the unpaired
  complex integrand and a signed filter with zero integral.
  Check whether most of the correction can be obtained at
  heights much smaller than \(M/G\), where \(G=4210802\).
  Test both the continuous integral and finite trapezoids.
* On the absolutely convergent side test a complete grid
  against the exact integer sum, with bounds on the vertical
  tail, all rescaled copies and rounding. Share the expensive
  arithmetic across labels. Test cancellation at commensurate
  steps, deliberate under-resolution and a wrong tilt. Include
  nonzero values of each parity, empty intervals, repeated
  positions, unusable outputs and recovery of the selected
  position. Price the weights as well as the samples.
* On the critical line try analytic evaluation of many heights
  together by moving the contour to the left. Use the absolute
  series for the reflected factor and test the common gamma
  oscillation, including the stationary points. Require a
  uniform bound for the entire weighted packet after arbitrary
  cancellation between its labels. Keep separate the physical
  error estimates, miniature diagnostic failures and what an
  alternative quadrature might still achieve.
* Compare positive, signed and higher-order differences of the
  profile. Test a compact family with as many exact vanishing
  moments as desired and an elementary expression for each
  weight. Use the actual inverse transform to bound the
  absolute integral and the real part after pairing conjugate
  frequencies, hence the variance of single-height importance
  sampling. Measure the tradeoff in the height and width of
  the surviving bands. Include a control with the zero mode
  supplied exactly and a test of deterministic alias suppression.
  Do not infer a fixed success probability from variance alone.

## Result

One integral and one quadrature grid work on the reduced
examples. All 15 individual counts were recovered by
certified rounding, including four zero results and a
count of 16. There were 2,049 distinct nonnegative heights
for 16,271 weighted evaluations. The exact projection of
all 67 flag and address masks at one height can be expressed
using 20,474 Hurwitz zeta values. Evaluating them at the
necessary heights is unpriced.

Three tests explain the limits of this approach.

1. The entire critical-line integral through height
   \(2^{221450000}\) has magnitude below \(2^{-11600}\)
   for the full profile budget, with the pole accounted for
   separately. This bound is independent of any choice of
   quadrature within that interval.
2. A signed profile can turn off the pole and suppress even
   larger intervals of heights. Making the grid coarser instead
   creates repetitions of the central signal at other integer
   sites. The same local conditions that isolate the center
   guarantee many more isolated sites contributing to a
   short-period grid, even when the period depends on the label.
3. A large absolute integral survives combining all positions
   and deleting arbitrary lists of previously known coefficients.
   The same applies after pairing the positive and negative
   heights. This rules out an affordable variance certificate
   for literal independent single-height importance samples.

These results leave open compressing an entire high band
by other analytical means.

## Transform and normalization

Use \(H=332192840,\ X=2^H,\ 2^{H-30}<Y\le M<2Y<X\)
and \(G=4210802\). Throughout, \(r_2(n)\) counts signed
ordered square representations, including the axes.
Every selected \(M\) has \(r_2(M+j)=0\) for \(0<|j|<G\).
Let \(B\) be the convolution of eight copies of the unit
interval density on \([-1/2,1/2]\), with \(B_0=B(0)=151/315\).
Then \(B\) is supported on \([-4,4]\). For integer \(d\ge0\),
put
\[
 W_d(y)=\frac{1}{B_0}\sum_{j=-d}^d
 \frac{(-1)^j\binom{2d}{d+j}}{\binom{2d}{d}} B(y-4j),
 \qquad F_M(x)=\frac Mx W_d\left(\frac{\log(x/M)}h\right).
\]
Here \(h=G/(8(d+1)X)\) can be common across all three
rows. The choice \(X\mapsto M\) in this formula also works
per label. We use \(0\le d\le2^{28}\). Since the translated
copies vanish at their endpoints, \(W_d(0)=1\).
On the support \(|\log(x/M)|\le4(d+1)h\le G/(2M)\),
so \(|x-M|<G\). In particular
\(\sum_{n\ge1}r_2(n)F_M(n)=r_2(M)\).

For \(F=\sum_i w_i F_{M_i}\), write
\(A(s)=\int_0^\infty F(x)x^{s-1}dx\). With \(z=h(s-1)\),
the contribution for one label without its weight is
\[
 A_M(s)=\frac{hM^s}{B_0}
    \left(\frac{\sinh(z/2)}{z/2}\right)^8
    \frac{(-4\sinh^2(2z))^d}{\binom{2d}{d}} .                \tag{1}
\]
The powers follow from the eight interval transforms and
the finite binomial expansion. In particular \(d>0\) gives
a zero of order \(2d\) at one. The factor \(M/x\) is needed
to place this zero there.

For \(\operatorname{Re}s>1\) the classical square-count
identity gives
\[
 Z(s)=\sum_{n\ge1}r_2(n)n^{-s}=4\zeta(s)L(s,\chi_4).
\]
Its pole at one has residue \(\pi\). The square lattice is
self-dual, giving
\[
 Z(s)=\pi^{2s-1}\frac{\Gamma(1-s)}{\Gamma(s)}Z(1-s).
                                                               \tag{2}
\]
For example apply Poisson summation to
\(\sum_{m\in\mathbb Z^2}\exp(-\pi t|m|^2)\), subtract its
constant term and split the Mellin integral at \(t=1\).
The two rational terms of the completed integral are
\(1/(s-1)-1/s\). The rest is symmetric under \(s\mapsto1-s\).
This also verifies the simple pole and the sign in (2).

Writing
\[
 I_\sigma(x)=\frac1{2\pi}\int_{-\infty}^\infty
            Z(\sigma+it)A(\sigma+it)x^{-it}\,dt ,
\]
Mellin inversion and shifting past the pole give
\[
 I_\sigma(x)=x^\sigma\sum_{n\ge1}r_2(n)F(nx)
           -[\,\sigma<1\,]\pi x^{\sigma-1} A(1) .             \tag{3}
\]
We use \(\sigma=2,1/2\). The profile gives eighth-power
decay at fixed parameters and the vertical growth needed
for the shift is bounded below. In particular, for the
critical-line answer at \(x=1\) add the known \(\pi A(1)\).
At \(d=0\) this is \(\pi h\sum_i w_i M_i/B_0\) with common
\(h\). For \(d>0\) the whole answer comes from the integral.

### Charging the row coefficients

Use a common \(h,d\) and take out all common factors in
(1). For a row \(M_j=a+jS,\ 0\le j<2^b-1\), each
progression sum has the exact expression
\[
 \sum_{u=0}^{r-1}(A_0+uD)^s
    =D^s\big[\zeta(-s,A_0/D)-\zeta(-s,A_0/D+r)\big].
\]
This follows by telescoping and continuation. For bit
\(k\) of \(j+1\) use
\(j=2^k-1+u+2^{k+1}v\),
\(0\le u<2^k,\ 0\le v<2^{b-k-1}\).
Use the longer coordinate in the sum and traverse the shorter.
Including one flag, this costs
\(1+\sum_{0\le k<b}2^{\min(k,b-k-1)}\) progression sums.
For \(b=22,21,21\) this gives 10,237 progressions in all.
The count of special functions includes two Hurwitz calls
per progression in addition to the shared square-lattice
factor. The powers and subtractions require sufficient
precision. At large imaginary arguments a Hurwitz call
can itself be expensive. No constant-time assumption is used.

For each mask recover the integer and divide by eight.
All labels are five modulo eight, so the orientations have
multiplicity eight. The parity of the flag and the parities
of the address sums give the
[one-based selector](prime_norm_window_heat.md).
Take the first odd flag among the first two rows, otherwise
row three, and reject address zero. Only successful singletons
are credited in the probability bound. This does not require
a packed integer carry assumption.

## Evaluation on a common grid

Let \(\Delta=2\pi/P\), with heights \((k+\theta)\Delta\)
and \(-1/2\le\theta\le1/2\). Poisson summation in log space
gives the complete grid identity
\[
 Q_\theta=\frac1P\sum_{k\in\mathbb Z} (ZA)
       (\sigma+i(k+\theta)\Delta)
    =\sum_{j\in\mathbb Z}I_\sigma(e^{jP})e^{2\pi i j\theta}.
                                                               \tag{4}
\]
On the right of one the aliases are explicit ordinary
lattice counts at scaled arguments. On the critical line
the subtracted pole must be included in every alias.

The [certified replay](prime_norm_window_mellin.py) uses
\(\sigma=2,\theta=0,\ B_*=e^P=2^{14}\). The small profiles
use predetermined reciprocal integers for \(h\), listed in
the replay, with \(h\) halved at \(d=1\). The width
\(w=4(d+1)h\le1/4\) in log coordinates is checked against
every nonzero count in the relevant interval before the
calculation. At positive \(j\) the first lattice point is
already above support. For \(j=-l<0\), the sum of counts
through \(M B_*^l e^w\) is at most \(9M B_*^l e^w\) by
the enclosing square. The normalized profile has modulus
at most one before the \(M/x\) factor. For \(0\le y\le4\),
\(B(y)+B(y-4)\le B(0)\). Its period-four sum has
nonnegative Fourier coefficients from the eighth power
of sinc and is largest at zero. At most two translates
overlap and all coefficient moduli are at most one. Thus
the full alias debit is at most \(9M e^{2w}/(B_*-1)\).

With \(K\) positive grid steps, the omitted tails on both
sides have absolute bound
\[
 \frac{2hM^2}{PB_0}\,8\,
 \frac{(4\cosh^2(2h))^d}{\binom{2d}{d}}
 \left(\frac{2\cosh(h/2)}{h\Delta}\right)^8\frac1{7K^7}.
                                                               \tag{5}
\]
Here \(|Z(2+it)|\le Z(2)\le4\zeta(2)<8\). Every grid
value uses ball arithmetic, and the computed enclosure
is enlarged by both errors. Each enlarged enclosure contains
one integer. Replacing a complex height by its conjugate
when pairing is valid for real weights. The sign reversal
in a nontrivially rotated grid would change (4).

The 15 checks used ten distinct small labels from 5 through
93, including miniature primes, zero counts and even counts
after division by eight. They needed 2,049 distinct
nonnegative heights and 16,271 individual weight evaluations
through \(K=2048\) at most. Stopping at four positive steps
gave errors above \(1/2\) on 14 cases. With just these
recovered counts, 120 selection panels took the three
branches 40, 42 and 38 times. Trial division confirmed
66 small primes, ten composite proposals and 44 empty
addresses. There were 68 panels with repeated labels.
The small gaps were checked directly. The
[physical CRT construction](prime_norm_window_wide.md)
is what guarantees gaps without such a check at full size.

At full size, one possible direct choice for a single
label is \(P=(H+16)\log 2\), \(h=G/(8X)\), \(d=0\).
The alias bound is below \(1/1000\). But (5) alone is
greater than \(2^{9H-210}/K^7\) since \(M>2^{H-30}\),
\(h<2^{20-H}\) and \(P>2^{27}\). To certify even unit
error with this particular bound requires
\(K>2^{427105050}\). This is a cost of the certificate.
The next two tests work directly with integrals and aliases.

## Moving the contour to the left

Let \(T_*=2^{221450000}\). Allow the full weighted sum,
or any integrable profile on \([Y/2,3Y]\) of
\(\|F\|_1\le2^{6100}\) with sufficient regularity for (3).
This includes all the indicated stencils and weights
through \(2^{6030}\) per original slot, since
\(|F_M|\le2\) on an interval shorter than \(2G\).
For \(1\le T\le T_*\) the whole contribution satisfies
\[
 \left|\frac1{2\pi}\int_{-T}^T
      (ZA)(1/2+it)\,dt\right|<2^{-11600}.                 \tag{6}
\]
In particular, computing an exact antiderivative over
just these heights cannot supply a unit correction. This
estimate concerns the integral with its two actual endpoints.

### Reflected oscillation

Take \(\epsilon=2^{-28}\), \(s=-\epsilon+it\), and
\(b=1+\epsilon\). Expand \(Z(1-s)\) absolutely in (2),
and insert \(A(s)\) as an integral over \(x\). Reflection
gives \(\Gamma(1-s)/\Gamma(s)=\Gamma(b-it)^2\sin(\pi s)/\pi\).
For \(t>0\), take out the phase
\[
 \phi(t)=2\,\operatorname{Im}\log\Gamma(b-it)
                      +t\log(\pi^2 n x).
\]
The two nonconstant amplitude factors, apart from a
unit phase, are \(V(t)=e^{\pi t}|\Gamma(b-it)|^2/(2\pi)\)
and \(1-e^{2\pi i s}\). On \(t\ge1\),
\[
 \frac1{50t}\le -\phi''(t)
 =4\sum_{k\ge0}\frac{t(k+b)}{((k+b)^2+t^2)^2}
 \le\pi/t .
\]
For the lower bound take at least \(t/2\) indices in
\([t,3t]\) for \(k+b\). For the upper bound use twice
the sum of \(((k+b)^2+t^2)^{-1}\) and comparison with
the integral from zero. The estimate is independent of
the slope, hence also covers stationary points.

The same comparison gives
\((\log V)'=\pi-2\sum_{k\ge0}t/((k+b)^2+t^2)\ge0\).
At \(b=1\), \(V=t/(1-e^{-2\pi t})\). For
\(1\le b\le1+\epsilon\) one has
\(\operatorname{Re}\psi(b-it)\le4+\log(1+t)\).
Indeed truncate the digamma series at \(\lfloor t\rfloor\),
bounding each remaining difference above by
\((b-1)/(k+1)^2+t^2/(k+1)^3\). Thus \(V\le4t^{1+2\epsilon}\).
For \(t\le1\), \(|\Gamma(b-it)|\le\Gamma(b)\le1\)
suffices.

On any subinterval of \([U,2U]\), \(U\ge1\), the integral
of \(e^{i\phi(t)}\) has modulus at most \(100\sqrt U\).
The region where \(|\phi'|\le1/(10\sqrt U)\) has length
at most \(20\sqrt U\). On both remaining pieces integrate
by parts with monotone derivative. Restoring the increasing
amplitude and the second factor, of modulus at most two
and variation at most one, gives a bound
\(2^{14}U^{3/2+2\epsilon}\) by partial summation.
Use conjugation for negative heights before inserting
the possibly complex profile. Sum dyadic intervals and
use \(Z(1+\epsilon)\le4(1+1/\epsilon)\).
A loose bound for the entire left edge, including the
\(x^{s-1}\) and \(\pi^{2s-1}\) factors, is
\[
   2^{36}\epsilon^{-1}\|F\|_1
        (Y/2)^{-1-\epsilon}(T+1)^{3/2+2\epsilon}.           \tag{7}
\]

### Horizontal segments

For \(-\epsilon\le u\le1+\epsilon,\ T\ge1\) use
\[
 |Z(u+iT)|\le 2^{17}\epsilon^{-1}(T+3)^{1+\epsilon-u}.
\]
To see this apply the maximum principle in the strip to
\((s-1)Z(s)(T+3)^{s-1-\epsilon}\exp((s-iT)^2)/(s+2)\).
The pole is removed. On the right use absolute convergence
and on the left the reflected amplitude just proved.
On that edge the height ratio is bounded by
\((1+|t-T|)^{1+2\epsilon}\), suppressed by the Gaussian.
The upper and lower edges at infinity vanish by polynomial
growth, also immediate from two Euler–Maclaurin corrections
for the zeta and the two Hurwitz terms of \(L(s,\chi_4)\).
Restoring \((s+2)/(s-1)\) costs at most five here.
After multiplying by \(\|F\|_1(Y/2)^{u-1}\), the maximum
on the left half of the strip occurs at \(u=1/2\).
Both connecting segments are therefore negligible.
Since \(3\log_2 T_*/2-(H-30)+6100+80=-11630\),
(7) and these bounds prove (6). The interval through
height one alone can also be estimated directly.

### Finite critical-line grids

For the symmetric grid with \(T=(K+1/2)\Delta\) between
one and \(T_*\), and \(P\ge(3/2)\log Y\), the same
\(2^{-11600}\) bound holds for the finite sum. Integrate
\[
           \frac{Z(s)A(s)}{\exp(P(s-1/2))-1}
\]
over the rectangle from \(-\epsilon\) to \(1+\epsilon\)
with heights \(\pm T\). The residues are the wanted
grid terms divided by \(P\), and
\(\pi A(1)/(e^{P/2}-1)\). The kernel on each horizontal
edge has modulus \(1/(1+e^{P(u-1/2)})\). The same upper
bound is maximized at the middle after using the upper
bound \(3Y\) on \(x\) to the right of one: \(P\) exceeds
\(\log(3Y)\). On the left edge the kernel differs from
minus one by at most \(2e^{-P/2}\). On the right its
modulus is at most \(2e^{-P/2}\). The additional edge
bounds are together below
\[
 2^{18}\epsilon^{-1}\|F\|_1 e^{-P/2}
 \left[(Y/2)^{-1-\epsilon}(T+1)^{2+2\epsilon}
                       +(3Y)^\epsilon(T+1)+1\right].
\]
They fit (6) with ample slack. For arbitrary \(P\), the
mean over a uniform rotation of the finite grid equals
the ordinary truncated integral exactly, by tiling its
height interval. The bias of that mean is enough to rule
out a small mean-square error when the omitted correction
is large.

## Passing to higher bands

With \(s=1+it\), the magnitude of the stencil factor is
\(4^d\sin^{2d}(2ht)/\binom{2d}d\). Its first maximum
is at \(ht=\pi/4\) and its half-height width in \(ht\)
is \(\arccos(2^{-1/(2d)})\). The unscaled height width
therefore grows on the order of \(\sqrt d\,X/G\) for
the common \(h\). Suppressing low heights shifts the
calculation into broader high bands. At commensurate spacing
\(\Delta=\pi/(2h)\) the whole unrotated grid on this line
vanishes for \(d\ge1\), including the removable value at one.
A vanishing sampled integral can therefore be incorrect
even at a prime.

For \(d=2^{28}\) use common \(h=G/(8(d+1)X)\).
The peak factor is \(29039.8839067587\ldots\), accessible
by log gamma. On the line \(\sigma=2\), throughout
\(|t|\le X\) we have \(|z|<1/128\) and
\(|2\sinh(2z)|\le8|z|<1/16\).
Thus the stencil factor is below \(2^{-8d}\). Even with
all weights, \(|Z|\le8\), the entire integration height
and the factors in (1), the result is below \(2^{-1000000000}\).
The same holds for a centered grid of at most \(2^{67}\)
heights with \(P\ge2^{100}/X\), including rotations
within half a step. All its heights are inside that range.
The following test covers the short periods for which one
might instead try to reach the first peak with very few nodes.

## Many actual repetitions of the isolated signal

For a **single represented label** \(M\) on the new draw,
take any \(P>0\), even depending on the full input, with
\(L=MP\le2^{499000}\). In (4) on \(\sigma=2\) there
are at least \(2^{12500000}\) different nonzero alias
indices with individual coefficient of modulus above three.
This holds for every \(0\le d\le2^{28}\) in (1), including
the signed cases. For \(d=0\) the unrotated infinite grid
has a positive error at least three times this many. For
all \(d\) the variance of the infinite grid under uniform
rotation is at least nine times this many by Parseval.
The same lower bound applies after subtracting the number
of individual alias coefficients evaluated separately from
the count of repetitions. The result applies when alias
error and height truncation are charged separately. It does
not exclude deliberate cancellation between these errors,
a specially selected rotation on a signed filter, or
cancellation among different labels.

### A short recurrence for a quadratic phase

Write \(U=2^{500000}\). For arbitrary real \(\alpha,\beta\)
there is a \(1\le t\le U^{25}\) satisfying
\[
       \|\alpha t+\beta t^2\|_{\mathbb R/\mathbb Z}\le 2/U.
\]
Choose \(1\le b\le U^{13}\) with \(\|b\alpha\|\le U^{-13}\)
by Dirichlet approximation. It suffices to find
\(m\le N=U^{12}\) with \(\|\gamma m^2\|\le1/U\),
where \(\gamma=b^2\beta\), then take \(t=bm\).

Suppose no such \(m\) exists. For \(J=U^2\), average the
Fejér kernel \(J^{-1}|\sum_{0\le r<J}e(ry)|^2\),
where \(e(y)=e^{2\pi i y}\), at \(y=\gamma m^2\).
The bound \(1/(4J\|y\|^2)\) gives mean at most \(1/4\).
The constant Fourier coefficient is one. Thus some
\(1\le k<J\) gives a normalized sum of \(e(k\gamma m^2)\)
of modulus at least \(1/(4J)\). Apply the elementary shift
inequality with \(B=2^{10}J^2\) shifts. The squared modulus
is at most \(2/B\) plus four times the maximum modulus of
\[
           N^{-1}\sum_{m=1}^{N-r} e(2rk\gamma m),
                 \qquad 1\le r<B .
\]
This follows by extending the sequence by zero, averaging
the shifts and applying Cauchy. The geometric sum gives
\(\|2rk\gamma\|\le2^7 J^2/N\) for some \(r\). Hence
\(m=2rk\le 2^{11}J^3<N\) has
\(\|m^2\gamma\|\le2^{18}J^5/N<1/U\), a contradiction.
Repeating the original argument with
\((c\alpha,c^2\beta)\) for \(1\le c\le U^{50}\)
gives products \(ct\) through \(U^{75}\). At most
\(U^{25}\) choices yield any one product. Consequently
there are at least \(U^{25}\) distinct recurrences by
that length.

### Transferring the guard to a second integer

Let \(R\) retain just the congruences used in
[the scale-one gap proof](prime_norm_window_wide.md).
Use the full power of two, \(3^6\), all ordinary inert
lifts and the extra prime squares. These guarantee the
whole gap for **any** sufficiently large positive integer
in this residue. At three only valuations 1, 3 and 5 are
needed. Each ordinary or extra prime power costs at most
twice the added log-period used there, since its exponent
is at least two. Therefore \(R<2^{13000000}\), including
the small powers. This reduced period is crucial.

Take \(M=x^2+y^2\) with \(x\ge\sqrt{M/2}\). For
\(n=(x+Rt)^2+y^2\), write \(z=Rt/\sqrt M\). Then
\[
 M\log(n/M)=2xRt+(1-2x^2/M)(Rt)^2+E,\qquad
 |E|\le(Rt)^3/\sqrt M .
\]
Indeed factor \(1+2z\cos\theta+z^2\) into conjugate
linear factors with \(\cos\theta=x/\sqrt M\). The two
series tails starting with the cubic cost at most
\(2z^3/(3(1-z))\) for \(0<z\le1/3\).
For \(t\le U^{75}\), \(Rt<2^{50500000}\) and the
error is below \(2^{-14000000}\).

Apply the recurrence to the linear and quadratic
coefficients divided by \(L\). For at least \(U^{25}\)
distinct \(t\) there is a positive integer \(j\) with
\[
                 M|\log(n/M)-jP|<2^{-998}.
\]
The inequality follows from \(2L/U\) plus the cubic
remainder, even for arbitrarily small \(L\). Each \(j\)
is different since the corresponding \(n\)'s differ by
more than \(2x\). Also \(n\equiv M\bmod R\), so all the
noncentral neighbors of \(n\) through distance \(G-1\)
are absent. Since \(n/M=1+O(2^{-100000000})\), the
support of \(F_M(v e^{-jP})\) in \(v\) lies entirely
inside that gap including its center. For both bandwidth
choices \(hM>2^{-40}\). The normalized central argument
has modulus below \(2^{-958}\). Differentiating one
box in the convolution gives \(|B'|\le2\), so even
with overlapping shifts \(W_d\) differs from one by
less than \(2^{-950}\) there. Equation (3) at \(e^{-jP}\)
has just the term at \(n\), with \(r_2(n)\ge4\) and
the scale factor arbitrarily close to one at these sizes.
This proves the repetition bound. The representation
of \(M\) is used for the existence proof only.

## Absolute integral after removing known coefficients

Take real profiles as above on distinct labels, with
\(\max_i|w_i|=1\), and choose \(j\) attaining one.
We can allow signed \(C^2\) profiles on the disjoint
windows with the same central values and
\(\|F\|_1+\|F''\|_1\le2^{200}\). The stencils meet this
condition: two differentiated intervals give \(|B''|\le4\),
at most two translates overlap, \(hM>2^{-40}\), and
there are fewer than \(2^{23}\) windows of length \(2G\).
Let \(Z_*(s)\) omit an arbitrary finite set \(\mathcal D\)
of known individual Dirichlet terms, with the associated
contributions at the wanted point restored separately.
Allow both the coefficients and the deletion set to depend
on the draw.

For either row in the following table there exists \(x\ge Y/T\)
for which
\[
 \frac1{2\pi}\int_{\mathbb R}
   |\operatorname{Re}(Z_* A)(\sigma+it)|\,dt>x^\sigma,
                    \qquad \sigma=1/2,\ 2.                \tag{8}
\]

| \(T\) | Maximum number of deleted terms |
| ---: | ---: |
| \(2^{200}\) | \(2^{67}\) |
| \(2^{166080000}\) | \(2^{166079880}\) |

This grants the subtracted coefficients for free. The
real-part statement already includes conjugate pairing.

### Isolating one label

Choose \(n\le T\) with \(r_2(n)>0\) and let \(x=M_j/n\).
There are at least \(T/[16(1+\log T)^3]>T2^{-86}\)
choices before exclusions. Indeed the inscribed integer
square gives \(\sum_{1\le n\le T}r_2(n)\ge T\) here,
and \(r_2(n)^2\le16\tau(n)^2\le16d_4(n)\), where
\(d_4\) counts ordered products of four positive integers.
The last inequality holds prime by prime. Sum by fixing
the first three factors and use Cauchy.

A hit on another label \(i\) at \(kx\) requires
\(|k/n-M_i/M_j|\le G/Y\). Two distinct reduced fractions
with denominators through \(T\) differ by at least \(T^{-2}\)
and \(2GT^2<Y\). There is at most one candidate fraction
\(p/q\) per label. In fact \(q>2^{300}\). Otherwise
\(|qM_i-pM_j|\le qG,\ p\le3q\) and all labels are one
modulo \(D_3=3^{69863450}\). The small size therefore
forces \(q(M_i-1)=p(M_j-1)\). At any ordinary inert
prime of the scale-one construction all labels are
\(-4341923\) modulo that prime. Take 16 such primes
above \(2^{19}\) avoiding divisors of \(4341924\).
There are enough since there are 287,385 ordinary lifts
and fewer than 131,073 numbers three modulo four through
\(2^{19}\). Their product exceeds \(2^{304}\), and divides
\(q-p\). Thus \(p=q\), impossible at distinct labels.
Exclude the multiples of all these possible \(q\), losing
at most \(2^{23}T2^{-300}\) choices of \(n\). At label \(j\)
only \(k=n\) can contribute since \(TG<Y\).

Exclude \(n\in\mathcal D\). Also avoid every reciprocal
hit from a deleted \(k\), which requires
\(|kn-M_iM_j|\le G M_j\). For each \(i,k\) there is at
most one such \(n\le T\), because the existence of a hit
forces \(k\ge(Y-G)M_j/T>2G M_j\). These two exclusions
lose at most \((1+2^{23})|\mathcal D|\), leaving choices
in both rows of the table. The inverse transform of
\(Z_* A\) at \(x\) now has only \(x^\sigma r_2(n)w_j\)
and the possible pole term of (3). At \(1/x\) the removed
terms vanish entirely.

### Reciprocal scale and real pairing

At \(1/x\), Poisson summation of \(F(|v|^2/x)\) leaves
the possible constant \([\,\sigma>1\,]\pi x^{1-\sigma}A(1)\)
and a remainder bounded by
\[
             2^{10}\sqrt Y\,x^{-\sigma}
                     (\|F\|_1+\|F''\|_1).
\]
To see this, the term for a nonzero lattice vector \(m\)
is \(\pi x^{1-\sigma}\int F(u)J_0(2\pi |m|\sqrt{xu})\,du\).
Integrating twice replaces the integral by
\((\pi^2 |m|^2 x)^{-1}\int u F''(u)J_2(2\pi |m|\sqrt{xu})\,du\).
Use \(|J_0(t)|,|J_2(t)|\le5/\sqrt t\) here. For example,
cut the angle integral for \(J_0\) at \(t^{-1/2}\) from
both ends and integrate by parts inside, then use
\(J_2=2J_1/t-J_0,\ |J_1|\le1\).
Sum the first bound to max norm \(\lceil\sqrt{Y/x}\rceil\)
and the second above it. Each max norm \(r\) has \(8r\)
vectors, giving the displayed estimate. The pole terms
and this error together are below \(x^\sigma/2\) since
\(x\ge Y/T,\ \sqrt X T/Y<2^{-16000}\).
Testing the real integrand against \(\cos(t\log x)\)
gives half the sum of the two inverse values. This proves
(8).

For clarity \(r_2(l)\le4\tau(l)\le 2^{1026}l^{1/8}\)
by the [individual shell bound](prime_norm_window_shell.md).
The inverse value at one after deletions is thus below
\(2^{42000000}\) in magnitude, including any pole.
For an unbiased one-height integral sample with arbitrary
positive sampling density, the second moment is bounded
below by the square of (8) by Cauchy. Even on the critical
line this gives variance above \(2^{332192609}\) in the
first row and \(2^{166112809}\) in the second. This prices
an independent-sampling mean-square guarantee. Variance
alone gives no lower bound on failure probability at a
particular tolerance.

## Controls and price

Run both scripts in the project directory using a single
low-priority offline thread.

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_mellin.py
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_mellin_alias.py
~~~

* The [integral replay](prime_norm_window_mellin.py) also
  checked 160 exact spline points, 32 vanishing moments,
  15 finite stencils and 44 commensurate zeros. Thirty
  functional-equation balls agreed, and all 30 conjugation
  controls failed. Four half rectangles used 684 integrand
  evaluations. At \(M=13\), height \(7/4\), the positive
  profile gave critical and right contributions about
  \(-.07567952,-2.60041608\) and pole \(4.25987481\).
  For the signed version these were \(-.00069645,-.02117620\)
  and zero. Both needed the horizontal terms. The first
  implementation required constructing the imaginary endpoints
  explicitly as complex balls.
* The [alias and mask replay](prime_norm_window_mellin_alias.py)
  matched 5,110 small addresses and 81 analytic masks using
  258 Hurwitz calls. The physical mask lengths sum to the
  prescribed numbers of positions. Twenty band calculations,
  30 gamma amplitudes and 90 slopes included points at
  stationarity. A three-height critical grid at \(P=5\)
  gave \(-.56171032\) and an extra pole term \( .38094139\)
  in the finite rectangle. The four-edge enclosure included
  the complete residue sum. Dropping the \(M/x\) tilt changed
  the residue beyond tolerance.
* Sixteen floating controls on a finite series through 112
  matched the known log-two replicas at four rotations with
  tolerance \(10^{-6}\). All had surviving aliases. Reversing
  the phase sign broke eight. Ninety-six small quadratic
  searches tested 172,032 phases and Fejér expansions, the
  largest first hit being 241. All 48 larger translated sites
  met the cubic remainder bound and inherited their residues.
  Dropping the quadratic term failed all 48. These reduced
  examples check Taylor and modular arithmetic separately
  from the physical guarantee.
* The deletion test retained 4,392 admissible witnesses.
  The initial negative controls centered their reciprocal
  exclusions on a root already deleted. Moving them to 257
  and 325 caught all eight planted exclusions. A further
  321-height ball calculation at \(M=x=5,\sigma=2\)
  deleted terms 2, 4, 9 and 25. The cosine projection gave
  50.09973428 against a direct paired value of 50.09992356,
  with an absolute allowance below .004041 from (5) and
  the two scaled alias bounds. Restoring the deleted
  reciprocal center broke the comparison.
* Ten timed M4 invocations including probes, diagnostics
  and repetitions used **5.79 CPU seconds**, 6.23 summed
  wall seconds and 76,611,584 bytes peak RSS. The final
  two replays used 1.88 and .81 CPU seconds respectively.
  Separate analytical checks covered the contour shift,
  the recurrence and the inverse witness. No accelerator,
  Colab, predictive holdouts or full-size search was used.

The [new draw](prime_norm_window_wide.md) still has more
than \(2^{166099973}\) prime starts for each spacing and
slot under Dirichlet GRH, with zero prior exclusions.
Its modeled lower bound above .5137469 assumes that all
required arithmetic and recovery arrive on time. The
8,388,605 positions use 124,574,976 bytes of input.
The primary and independent replay charges of 652,514,127
and 664,385,680 T4 square equivalents at .0066899224
seconds each, 75 reserve days, three setup hours, 120
input seconds and .001 seconds per position leave
16,226,733 seconds. Even if each height cost just one
bit of traffic at 320 decimal GB/s, fewer than \(2^{67}\)
would fit. This budget must actually include CRT startup,
special-function evaluation, mask formation, precision
losses and retries. The [independent direct estimate](prime_near_stream_order.md)
remains 138,830–159,129 T4-years with 150,971–173,427
in the [clustered model](prime_near_affine_trials.md).

### Next test

Try combining the high bands by replacing \(Z\) with a
smoothed approximate functional equation **inside** the
integral. Integrate both moving cutoffs explicitly, keeping
the pole and the gamma phase. Check whether the stationary
terms at \(t\) near \(\pi\sqrt{nM}\) can be grouped without
reintroducing the original unknown central coefficient or
the list in the [Bessel calculation](prime_norm_window_wide.md).
Use the actual address masks and charge all nonnegligible
boundary terms. A smaller number of calls to a function with
an unpriced height dependence earns no speed credit.
