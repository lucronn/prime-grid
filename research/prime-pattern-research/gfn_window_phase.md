# Locating exceptional carries before fusing the last squares

## Protocol · December 21, 2026

The [previous bound](gfn_uncarried_windows.md#three-possible-exceptions-from-depth-23)
leaves up to three exceptional coordinates of a given
ordinary rotation. Test whether their locations can be
recovered from the input spectrum and whether they
occur at all. Use the same \(n=2^{23}\), \(2^{39}<B<2^{40}\),
\(N=B^n+1\), nonzero residue x and signed monomial target Y.
For k fused squares put \(D=2^k\). The coordinate of
interest is in the **real** quotient
\((X^D-Y)/(B-T)\) modulo \(T^n+1\), before radix carry.
The gate needs absolute value at most \(B^n\) to have
any chance of a nonvacuous absolute-radius test. For
a successful root these are the actual integral carries.

* Use the centered digit energy and a single complex
  projection to certify a first-pair gap at all rotations.
  In the one-frequency case locate the possible node by
  nearest-grid rounding with a certified phase error.
  For a two-frequency near tie try a curve on a
  determinant-\(2n\) lattice, tangent strips, exact
  counts and binary search in the surviving progression.
  Fail the locator on any lost true small coordinate.
  Include three-root, single-root and wrap controls.
* For a **uniform** nonzero input, aim to exclude every
  small coordinate simultaneously at every rotation and
  depth from 23, with exceptional probability below
  \(2^{-95}\). Include both ordinary and canonical
  encodings. Use small coefficient translations of the
  form \(T^{jn/2}(1-T)^j\), geometric spacing at the
  first root, and a volume bound. Require a deterministic
  one-pass certificate for a supplied word too. Treat
  any conclusions about the actual fixed witness powers
  separately. No ranking fit or assumed prime enrichment.
* Test the physical shift-four and shift-one bases from
  [the existing timing schedule](gfn_grid_t4.py) with
  actual small powers \(3^{(B^n)/(2n\,2^k)}\bmod N\)
  at reduced lengths 32, 64 and 128 and k in
  23, 24, 26, 27, 31, 64, 100, 200 whenever integral.
  Also take all even B through 40 prime to three,
  lengths two, four and eight, k from 1 through
  \(\min(6,v_2(B)n-\log_2(2n))\) when available.
  On those small words use literal negacyclic powering,
  exact rational carries, all rotations and positive
  controls on nodal words. Keep zeros in the count and
  report abstentions. Use no label-based exclusions.
* On one physical-size synthetic word with the shift-four
  base, use NumPy PCG64 seed 202612210527. Stream the
  digits in blocks. Enclose the first harmonic, verify
  reduced copies against direct ball arithmetic and
  measure CPU, memory and elapsed time. Check a cheaper
  sufficient criterion for high depths, where a timing
  gain could be material. Price the entire possible
  terminal benefit against the existing 50% list.
  No cloud or GPU. A position or a large-carry certificate
  alone earns no speedup credit.

### Follow-up after the first run

All 38 reduced powers from the hardware bases missed
the complete target. Add actual successful rows. For
each n=32,64,128 take the first four even B prime
to three in 2 through 512 for which \(N=B^n+1\)
is prime. Use a deterministic order certificate from
the complete prime support of B. For each such B,
take the same available depths and all rotations,
checking the oriented target and the absolute-radius
abstention count. Stop at the range boundary if supply
is smaller. No density inference from this selected list.

An independent proof suggests that just two digit
statistics guarantee a common set of ordinary rotations
where no small carry occurs at any k from 23. Verify
the analytic constants for 30th and 190th differences,
the small-harmonic fallback and the near-lattice
translation code. Use the same physical bases and
three nearly uniform constant words as phase controls.
Challenge integer weights with extrema and powers
straddling the rounding boundary. Check a directed
arithmetic run of the two-mode locator with all its
small and physical tangent controls.

### Single-statistic refinement

The proposed divided-difference argument would remove
the extreme-digit count. At centered RMS at most .295B,
test a lower bound of 66,000 rotations with no small
carry simultaneously at every depth k from 23. Use
orders 50, 55, 65, 80, 105, 140, 185, 240, 300 and
360, spans of at most \(\lceil79m/50\rceil\), and
gaps between integer rational approximants checked
with exact arithmetic. Include the small-first-harmonic
case using the algebraic norm of twice the centered
word. Test the divided differences themselves on
irregular subsets, including both endpoints and
one deliberately missing middle. Run a cheap
energy-only pass on the identical physical word.

### Joint test after the single-coordinate checks

Investigate a possible escape using integer combinations
of many large carries. Predict a deterministic separation
greater than \(B^n\) for every nonzero vector with integer
entries of magnitude below B, even when selected after
the word is known, on the dominant rotations from k=201.
Use the norm of its evaluation at an odd root and a
two-factor logarithmic bound. Check the exact-coefficient
threshold with the radix recurrence itself.

For uniform x, try to exclude all simultaneous combinations
of up to eight signed taps, with repeats, from k=23 on
**every** rotation of both encodings with total failure
probability below \(2^{-100}\). Strengthen the translation
code, bound all centered modes together and price the union
over filters once. Check the norm and phase constants by
exact inequalities, test every difference of binary
coefficient vectors on length two and four, and use small
integer inputs to show why a dominant mode, adequate depth
and the condition on the radix are needed. This theorem
would concern unrestricted integer **linear** probes
of the carries. The full modular primality test remains
the reference decision.

### Stronger classification after the radix edge

The radix recurrence gave exact zero combinations at
coefficient B. A further review suggested classifying
all such cases by reversal in the negacyclic ring.
Check all words of length two and four at B=4, including
the extra digit at the canonical leading position, and
all nonzero multipliers with entries in \([-B,B]\) up to
a bounded exhaustive or representative sweep. Compare
the algebraic cancellation identity with signed rotation
of the reversed word and integral skew reversal of the
multiplier quotient. Include zero, unity, composite
endpoints and deliberately shifted targets. Test the
larger coefficient limit N from depth 205 using the
strengthened .32B gap, and the \(nB\) norm limit from
201. Require a proof that any exact small residual in
this classification carries no modular information.

## What the location test decides

A coordinate is **small** if \(|K_i|\le B^n\), where
\(K=(X^D-Y)/(B-T)\) in the real quotient by \(T^n+1\).
A bound exceeding this radius cannot constrain a residue
modulo any window of width through n by absolute size alone.
All small positions must be retained. A location, including
an empty set, provides no primality verdict. Write
\(\theta=\pi/n,\ \xi=e^{i\theta},\ P=|X(\xi)|\).
As in the [rotation argument](gfn_uncarried_windows.md#rotation-without-arbitrary-signed-redundancy),
subtract one from the positive residue x, center its n
digits at \((B-1)/2\) to form C, and put
\[
 H=1+\frac{B-1}{2}\sum_{j=0}^{n-1}T^j,\qquad
 X_r=H+T^r C,\qquad H(\xi)=\frac{B-\xi}{1-\xi}.
\]
The canonical word \(X_r\) represents \(B^r x\bmod N\).
It is ordinary when its constant digit is below B. A
rotation changes the target by \((-1)^r\) at k=23 and
preserves it for k larger. The target bound below also
works for a wrong signed monomial.

The [one-mode implementation](gfn_window_phase.py) uses the
necessary inequality
\[
 |\cos(D\arg X(\xi)-\arg(B-\xi)-i\theta)|\le
 \frac{n|B-\xi|}{2P^D}\left(B^n+\frac1{B-1}\right)
 +\sum_{3\le j<n,\ j\ {\rm odd}}\left(\frac{|X(\xi^j)|}{P}\right)^D .
\]
This follows by inverse Fourier summation in conjugate
pairs, since \(|B-\xi|\le |B-\xi^j|\). A nonpositive
gap or inconclusive interval returns the entire grid
when needed. With an exponentially small right side
only the nearest index to
\((D\arg X(\xi)-\arg(B-\xi))/\theta-n/2\) modulo n
can qualify. The small controls enumerate all indices.

### Two large Fourier pairs

The [two-mode locator](gfn_window_locator.py) takes the
angles and ratio **after** powering and dividing by
\(B-T\). Reverse the coordinate sign or negate the phases
to write the normalized sum as
\[
 \cos\pi(u+j/n)+b\cos\pi(v+\ell j/n)
\]
with \(\ell\) odd. The three inputs use multiples of
\(2^{-120}\), each with error at most one unit,
\(0\le b\le .368\). Allow another \(2^{-120}\) for the
normalized sum of the discarded modes, target and radius.
These are sufficient conditions on the supplied data.
For the [selected ordinary rotations](gfn_uncarried_windows.md#increasing-the-gap-while-keeping-ordinary-digits)
at physical size the second ratio is at most
\((1-1/n)^D\le e^{-1}\), and after retaining the rival
the other ratios before powering are at most
\(.3179/.318\). Obtaining a certified rival and its
phase still costs work.

Choose the n consecutive representatives nearest the
first zero \(n(1/2-u)\). A shift by n negates both
cosines. For \(r=\ell j\bmod 2n\) a hit requires
\[
 |j-F(r)|<2^{-80},\qquad
 F(r)=n\left(\tfrac12-u+
       \frac{\arcsin(b\cos\pi(v+r/n))}{\pi}\right).
\]
Indeed the total perturbation of the two cosines is
below \(10\cdot2^{-120}\), and the derivative of arcsine
is below 1.1 there. This leaves room for rounding F
with error below \(2^{-90}\). For \(b<1/(4n)\) only
one j needs inspection.

Otherwise write \(w=\pi(v+r/n)\). Then
\[
 F''(r)=-\frac{\pi b(1-b^2)\cos w}
                  {n(1-b^2\cos^2 w)^{3/2}},\qquad |F''|<1.25/n.
\]
For the physical n split the r range into 256 blocks of
length \(L=65,536\). Round the midpoint tangent's
intercept to within one and its slope to within
\(2^{-16}\). Taylor's theorem allows half-width
\(W=\lceil1.25L^2/(8n)+L/2^{17}+2\rceil=83\).
The lattice \(j\equiv\ell^{-1}r\bmod 2n\) has determinant
\(2n\). Three points in the tilted rectangle have absolute
difference determinant at most \(2WL<2n\), so all points
are collinear. Convexity of the strip makes them a
contiguous lattice progression. Count each prefix by
subtracting two Euclidean floor sums with inclusive
boundaries, then binary search for its first and last
members.

Cut the progressions at the two zeros of the second
cosine. On each arc the residual \(F(r)-j\) has one
curvature sign. Three consecutive members with r-step
h have second difference in absolute value greater
than \(b/n^2\ge2^{-71}\) at physical n. Integrate
\(|F''|\) against the triangular kernel of width \(2h\).
On the central half, distance to the nearest zero is
at least \(h/2\), so \(|\cos w|\ge1/n\), and the kernel
area there is \(3h^2/4\). This margin survives the
rounding. Strict curvature also rules out **any** three
hits on the same arc, since the outer secant slopes
would differ by at most \(4\cdot2^{-80}\) per progression
step. Binary search the two monotone legs. There are
at most 516 outputs before deduplication. The strip
search is sublinear in n once the modes are supplied.

The independent implementation and local replay agreed
on 42 three-node, 42 single-node, 14 tangent, 14
maximum-curvature, 84 boundary and seven empty cases.
It also checked 14 strip endpoints. A radius of 78
would miss both physical high-curvature examples. The
58,464 direct small-grid comparisons passed. Across
7,392 blocks, 749 were occupied, the longest progression
had 21,846 members and the search evaluated 4,734
residuals, including 49 single-position tests.

## A deterministic bound for joint carry tests

For nonnegative words with digits at most B assume
\(P\ge .314nB\) and all remaining nonconjugate amplitudes
are at most \((1-1/n)P\). For every nonzero x this holds
on at least 50,332 ordinary rotations by the earlier
[gap of .32B](gfn_uncarried_windows.md#increasing-the-gap-while-keeping-ordinary-digits).
For a nonzero integral polynomial A of degree below n set
\(U=A/(B-T)\) and denote reversal \(T\mapsto T^{-1}\)
by a star. For a dot product with weights \(a_i\) take
\(A=a_0-\sum_{i=1}^{n-1}a_iT^{n-i}\). Then
\[
 |[AK]_0|>B^n
 \quad\text{if}\quad
 \begin{cases}
 \|A\|_1\le nB & k\ge201,\\
 \|A\|_\infty\le N & k\ge205,
 \end{cases}
\]
with precisely one type of exception. The occupied span
of X must be palindromic **and** U must be integral
with \(U^*=-U\). In that case \([AK]_0=-[UY]_0\)
is automatically small and integral for every Y.

To prove this, use the first embedding and put
\[
 \alpha=X(\xi)/\overline{X(\xi)},\qquad
 \gamma=-\frac{A(\xi)(B-\bar\xi)}
                  {\overline{A(\xi)}(B-\xi)} .
\]
For \(\phi=D\arg X(\xi)+\arg A(\xi)-\arg(B-\xi)\)
we have \(2|\cos\phi|=|\alpha^D\gamma-1|\).
Irreducibility of \(T^n+1\) gives \(A(\xi)\ne0\).

If this vanishes, every finite valuation of \(\gamma\)
has absolute value at most \(n\log_2(nN(B+1))<2^{52}<D\),
by the integral norms of its numerator and denominator.
Thus all finite valuations of \(\alpha\) vanish. Every
conjugate has modulus one, so Kronecker's theorem makes
\(\alpha\) a root of unity in the dyadic cyclotomic field,
hence a power of \(\xi\). The identity \(X=T^r X^*\)
requires each nonzero digit to map without a sign change.
If l and h are the first and last occupied indices then
\(r=l+h\bmod 2n\), exactly the stated palindrome condition.
Now \(\alpha^D=1\) and \(\gamma=1\) gives \(U^*=-U\).
The ideals of \(B-\xi\) and \(B-\bar\xi\) have odd norm N
and their difference has norm 4. They are coprime, so
the two representations of U force integrality in
\(\mathbb Z[\xi]\). Conversely these conditions make
\(X^D\) real and \(UX^D\) skew, with zero constant term.
The carry recurrence gives
\(\|U\|_\infty\le\|A\|_\infty/(B-1)\le N/(B-1)<B^n\).

In the nonzero case use the same [complex logarithm
bound](gfn_uncarried_windows.md#all-larger-powers).
With \(M=\|A\|_1\), heights are at most \(2\log(nB)\)
and \(2\log(M(B+1))\). Modified heights \(2^{30}\)
and \(2^h\) suffice with h=31 or 52 respectively.
The logarithmic loss
\[
 \mathcal L=2^{42}n^2\,17(k+2)2^{30+h}
\]
satisfies \(\mathcal L<.9D/n\) and
\(D/n-\mathcal L>2^{55}\) at the two stated starting
depths, improving thereafter. The norm over conjugate
pairs gives \(|A(\xi)|\ge M^{1-n/2}\). The first
pair contributes more than
\(P^D M^{1-n/2}e^{-\mathcal L}/(n(B+1))\).
All other terms including the target contribute at
most \(M(P^D e^{-D/n}+1)/(B-1)\). The loss
\((n/2)\log M+\log(4n(B+1))<2^{52}\) fits inside
the margin. The remaining first-pair contribution
exceeds \(B^n\) since \(P\ge .314nB\) and \(D\ge2^{201}\).

The [carry recurrence](gfn_uncarried_windows.md#a-local-test-and-a-checksum)
also gives the exact congruence
\[
 [AK]_0\equiv
 \frac{B^{n-1} A(B)(X(B)^D-Y(B))}{N}\pmod1 .
\]
Indeed \(K_{n-1}=(X^D-Y)(B)/N\) using the folded
polynomial, and the coefficient recurrence, or direct
multiplication by \(\sum_{j=0}^{n-1}B^{n-1-j}T^j/N\),
gives the constant term. An integral U implies
\(N\mid A(B)\), so these exceptions encode no modular
condition. With coefficients strictly below B in
magnitude, \(0<|A(B)|<N\) by radix uniqueness.
The edge B is sharp. For the constant word with every
digit \(B/2\), \(X^D\) is real when \(2n\mid D\),
so \(BK_{n/2}-K_{n/2-1}=-Y_{n/2}\).

## Simultaneous bounds for a uniform input

Suppose x is uniform on \(1,\ldots,B^n\). With failure
probability at most **\(0.207\cdot2^{-100}\)**, every
rotation in both encodings, at every k from 23, has
\(|[AK]_0|>B^n\) for **every** nonzero integral A with
\(\|A\|_1\le8\). The filter may be chosen after seeing
the word. The simpler one-coordinate proof needs just
one mode and the energy. Neither probability law has
been established for the actual base-three powers.

For each rotation the digits of x minus one are uniform
and independent. Ordinary digits use the same full box
with zero replaced by the sentinel \(B^n\), so reserve
\(2n/B^n\) for all sentinel events. The two mean
polynomials are H and \(H-1\). In either encoding the
other mean modes have magnitude at most \(.1062nB\).
Hoeffding's inequality applied to each real and imaginary
projection gives
\[
 \Pr(|C_j|>a nB)\le4e^{-2na^2}
\]
since each sum of squared sine or cosine weights is n/2.
For one coordinate require \(|C_1|\le.004nB\) and
\(\sum C_i^2\le.0855nB^2\) in the coefficient basis.
The extra energy risk is at most
\(e^{-32n(.0855-1/12)^2}\) from the squared-digit range.
Parseval then gives \(P\ge.314nB\), all other pairs
below \((.1062+\sqrt{.0855/2})nB<.313nB\).
For joint tests instead require every centered mode to
be at most \(.0025nB\). Then \(P\ge.3155nB\) and all
others are at most \(.1087nB\).

On either event the deterministic result handles
\(k\ge201\). For 23 through 200 a small value requires
\[
 {\rm dist}\big(D\arg X(\xi)+\arg A(\xi)-\arg(B-\xi),
                   \theta\mathbb Z\big)<2^{-q},
\]
where q=210 for a single tap or 550 for the joint test.
The zeros of the cosine lie on this grid. For one tap
use \(n(.313/.314)^n<2^{-38000}\). For the joint test
the norm bound gives \(|A(\xi)|\ge 8^{1-n/2}\), so the
remaining relative contributions from the powers are
at most \(n8^{n/2}(.1087/.3155)^D\). This is below
\(n2^{-.03n}\) since \(8^{50}1087^{100}\cdot8<3155^{100}\).
Even multiplying the normalized target and threshold
by \(8^{n/2}\) leaves them below \(2^{-n}\) using
\(P/B\ge .314n\). These bounds include ample room for
conversion from the cosine to its distance from zero.

### A translation argument for the phase

Fix k and A. Give every word in the bad set a message
with digits \(0\le d_j<H_j\), and translate the word by
\[
 \sum_{j=s}^{s+r-1}d_j T^{jn/2}(1-T)^j,\qquad
 s=\left\lceil(k-18)/21\right\rceil .
\]
Use r=7 and \(H_j=2^{19}\) for a single position.
For joint tests use r=22 and \(H_j=2^{\min(19,37-j)}\).
These are integer coefficient shifts in the negacyclic
ring, **without** radix carry.

The map from word and message to translated word is
injective. Indeed at \(\xi\) the j-th basis element
is \(\lambda^j e^{ij\theta/2}\) with
\(2^{-22}<\lambda=2\sin(\theta/2)<2^{-21}\).
For two messages first differing at j by a positive
integer a, the later terms have total magnitude below
\(.251\lambda^j\), by a geometric sum. All direction
angles are below .000006. Thus the real separation is
at least \(.74a\lambda^j\), the absolute imaginary
separation at most \(10^{-5}a\lambda^j\).
If the translates coincide these are also separations
of the original first modes, up to sign. Each such mode
has imaginary part at least \(.313nB\), absolute real
part at most \(.0041nB\), and modulus at most \(.324nB\).
The cross product divided by the two moduli gives the
lower bound below. Integrating the argument along the
segment gives the upper bound
\[
 2^{k-64-22j}\le D|\Delta\arg X(\xi)|
 \le \frac{1.001\,2^{k+19-21s}}{.313nB}<.8/n .
\]
Over these k the lower bound is at least \(2^{-207}\)
or \(2^{-537}\) respectively. Two bad words cannot be
this far apart near the same grid point, or this close
near different grid points. A repeated message forces
the same word.

Each shift basis has coefficient norm at most \(2^j\).
The expanded box contains at most
\(B^n\exp(\sum_j(H_j-1)2^j/B)\) integer points, by the
product of the enlarged coordinate lengths. The exponent
is below \(1/16\) or at most 3.5 respectively, and the
messages carry 133 or at least 340 bits. Divide by the
message count and union over both encodings, \(2n\)
rotations and the 178 depths. For one coordinate the
same grid accounts for **all** positions. Including
the two spectral tests and sentinel gives at most
\(0.741\cdot2^{-100}\). For joint tests also union over
at most \(\sum_{i=1}^8(2n)^i\) signed tap strings.
Summing the actual widths and bit counts at each k gives,
in units of \(2^{-100}\), .206249208 for the spectral
risk and .000055041 for the phase risk, rounded up.
No independence between rotations, depths or probes
is required.

## A single digit statistic suffices on many rotations

For **any** supplied nonzero x with centered digit RMS
\[
 \Big(n^{-1}\sum_i C_i^2\Big)^{1/2}\le .295 B,
\]
at least **550,000 ordinary rotations** have no small
coordinate simultaneously for every \(k\ge23\). This
improves the proposed 66,000 by weighting the forbidden
positions. This is a deterministic count. The energy
alone does not specify which positions to use.

Write \(t=|C(\xi)/H(\xi)|\) and
\(s=\arg(C(\xi)/H(\xi))+r\theta\). Parseval gives
\(t<.66\), and all other amplitudes are below
\((.1062+.295/\sqrt2)nB<.315nB\). Work on n consecutive
rotations with \(-\pi/2\le s\le\pi/2\), so
\(P\ge |H(\xi)|>.318nB\). Write
\[
 g(s)=\arg(1+t e^{is}),\qquad
 \beta_0=\arg(B-\xi),\qquad c=\beta_0/\theta .
\]
Call an ordinary rotation bad if **some** coordinate is
small for **some** k. Depths from 201 are excluded by
the deterministic bound. A bad rotation has phase
distance to \(\theta\mathbb Z\) bounded by
\(4n(.315/.318)^D<2^{26-D/100}\), by the one-mode
inequality and \(2(.315/.318)^{100}<1\).
It must therefore satisfy
\[
 f_r=2^{200}\arg X_r(\xi)/\theta
     =c\,2^{200-k_r}+z_r+e_r,\qquad
 z_r\in\mathbb Z,\quad |e_r|<2^{-50000},
\]
for some \(23\le k_r\le200\). Choose the continuous
argument \(\arg H(\xi)+g(s)\).

### Very small first mode

The polynomial \(2C\) has nonzero odd coefficients.
Its integral norm gives \(t>2^{-63n-1}\), since each
conjugate has modulus at most nB. If \(t<2^{-300}\),
use \(\arg H(\xi)=\beta_0+\pi/2-\theta/2\) and
\(2^{-41}<|\beta_0|/\theta<2^{-38}\) from
\(\arctan(\sin\theta/(B-\cos\theta))\). Through k=35,
\((D-1)\beta_0\) is more than \(2^{-19}\theta\) from
the grid and \(D|g|<2^{-264}\). For 36 through 200
restrict to \([-\pi/3,\pi/3]\). There
\(g'=(t\cos s+t^2)/|1+t e^{is}|^2>t/3\), while the
whole variation of Dg is below \(2^{-98}\).
Adjacent values differ by at least \(D\theta t/3\),
more than twice the allowed error since
\(2^{36}/100>63n+40\). Each k costs at most one
rotation. Even after removing 165 such points and all
nonordinary words the count exceeds 550,000, since
the latter cost at most \(.34811n\) by the RMS bound.

### Derivative arcs

Now \(2^{-300}\le t<.66\). The following proof works
even for \(t<.8\) under the same separate spectral gap.
Use orders \(m=50,55,65,80,105,140,185,240,300,360\).
Let \(W=\lceil79m/50\rceil,\ p=278+28m,\ d=m-1\) and
\(z=t e^{is}\). The function
\[
 P_m(s)=|1+z|^{2m}g^{(m)}(s)
\]
is a real trigonometric polynomial of degree at most d.
Indeed differentiation of \(\log(1+z)\) gives
\(i^m z A_{m-1}(-z)/(1+z)^m\), with the Eulerian
polynomial of coefficient sum \((m-1)!\). Take the
imaginary part after clearing the denominator.
The first Fourier coefficient of \(g^{(m)}\) on the
full circle has magnitude \(t/2\), so
\(\|P_m\|_\infty\ge(1-t)^{2m}t/2>2^{-301-5m}\).

Within the chosen half the set \(|P_m|\le2^{-p}\)
has length at most \(1/128\). Otherwise select \(2d+1\)
ordered points there spaced by at least
\(\delta=1/(128\cdot2d)\), using successive quantiles
of length. Interpolate \(e^{ids}P_m(s)\) as a polynomial
of degree \(2d\) in \(e^{is}\). The chord between the
j-th and l-th points is at least \(2|j-l|\delta/\pi\).
The Lagrange formula with numerators at most \(2^{2d}\)
bounds the full supremum by
\[
 2^{-p}(2\pi/\delta)^{2d}/(2d)!
 \le2^{-p}(256\pi e)^{2d}<2^{-301-5m},
\]
a contradiction. The complement has at most \(2m\)
components, since every interior component contains
an extremum and the derivative has at most \(2d\) zeros.
On each component the m-th derivative has fixed sign
and \(2^{-p-2m}<|g^{(m)}|\le(m-1)!\), using
\(1\le|1+z|\le2\).

### Counting ordinary rotations

Suppose fewer than 550,000 ordinary rotations on this
half are safe. For **each** m there must be \(m+1\)
bad rotations in a span at most W inside a single good
component. To see this, let E consist of the safe
ordinary and the nonordinary positions. If no such
tuple exists, each disjoint block of \(W+1\) consecutive
positions in a good component contains at least the
fraction \(\beta=1-m/(W+1)\) of E. A final block of
h positions contributes at least
\(\max(0,h-m)\ge\beta(h-m)\). The loss inside the
bracket for grid rounding and final blocks is thus at
most \(2m(m+1)\). Write \(J=n/384+2m(m+1)\) including
the discarded derivative arcs. Unweighted counting alone
gives at least \(\beta(n-J)-.34811n>66,000\) safe
ordinary positions.

For the stronger result put \(v=\cos s\),
\(u=2C^{\rm coeff}_{-r}/(B-1)\) with antiperiodic
extension. The nonordinary positions have u=1 and
\(\sum u^2<.34811n\). On this half
\[
 \sum v\ge\cot(\pi/(2n))>.636n,\quad
 \sum v^2=n/2,\quad
 \sum uv=\frac{2|C(\xi)|\Re H(\xi)}{(B-1)|H(\xi)|}<2 .
\]
The last sum follows by pairing opposite positions
in the Fourier projection. With \(w=(1+v/2)^2\)
and S the number of safe ordinary positions,
\[
 \beta\big(1.761n-\tfrac94 J-6W\big)
 \le \sum_E w
 \le \sum (u+v/2)^2+\tfrac94 S
 < (.34811+1/8)n+2+\tfrac94 S .
\]
The lower bound uses the minimum weight per block,
losing at most \(1.5\pi W<6W\) since w is
1.5-Lipschitz in s. At every specified order this
forces \(S>550,000\). Thus the required tuples exist
under the supposition.

### One rational approximation cannot fit all orders

Take one tuple \(r_0<\cdots<r_m\) per m and define
\[
 a_j=\frac{W!}{\prod_{i\ne j}(r_j-r_i)},\qquad
 Q=\frac{W!2^m}{m!},\qquad U=2^{177}Q .
\]
These coefficients are integral. The absolute denominator
divides \((r_j-r_0)!(r_m-r_j)!\), which divides W!.
It is at least \(j!(m-j)!\), so \(\sum|a_j|\le Q\).
The phase identities give
\[
 Y_m=\sum a_j f_{r_j}=cA_m+Z_m+\epsilon_m,\qquad
 A_m,Z_m\in\mathbb Z,\quad |A_m|\le U,\quad
 |\epsilon_m|\le Q2^{-50000}.
\]
By the divided-difference mean value theorem the same
sum equals \(2^{200}\theta^{m-1}(W!/m!)g^{(m)}(s_*)\)
for an interior point. Thus
\[
 L=2^{200-22(m-1)-p-2m}W!/m!<|Y_m|<
 V=2^{222-21m} W!/m .
\]
The [exact margin checks](gfn_window_phase.py) give
\(U<2^{2387},\ L>2^{-17000},\ V<2^{-445}\).
In particular \(A_m\ne0\), as an integer alone cannot
fit this interval with the allowed error. For adjacent
orders both cross products \(U_i(V_j+Q_j2^{-50000})\)
are below \(2^{-14}\). The integer
\(A_i Z_j-A_j Z_i\) must vanish. All the rationals
\(-Z_m/A_m\) agree. Yet the distance from c to this
rational is greater than \(2^{-2884}\) at m=50 and
less than \(2^{-2953}\) at m=360. This contradiction
proves the simultaneous count.

An independent review also extended the count when a
separate check bounds the other amplitudes by \(.315nB\)
on the first-positive half. With centered RMS at most
\(.347B,.350B,.355B\) one gets respectively at least
73,000, 47,000 and 5,000 safe ordinary positions.
Use \(t<.8,\ w=(3+2v)^2\). The lower bound becomes
\(\beta(18.632n-25J-80W)\) by the Lipschitz constant 20.
The upper bound is
\(9n(2\,{\rm RMS}/(B-1))^2+24+2n+25S\). The same
integer checks cover all three inequalities. These
larger RMS cutoffs alone do not supply the spectral gap.

### Removing the extra spectral check at RMS .347

At RMS at most .347B one still gets **73,000**
simultaneously safe ordinary rotations from the energy
alone. Every \(|C_j|/(nB)<.2454\), so for \(j\ge5\)
the mean contribution below .064 suffices. Only the
third mode needs attention. Put \(c_3=|C_3|/(nB)\).
For \(c_3\le.2088\) the previous proof applies directly.

Otherwise write \(y=\arg(C_3/H_3)+3r\theta\).
Discard positions where \(\cos y>\cos a\), taking
\(a=.72\) for \(c_3\le.227\) and \(a=1.02\) above it.
The bound \(c_3^2+.1062^2+2c_3(.1062)\cos a<.315^2\)
at both upper endpoints follows even with
\(1-a^2/2+a^4/24\) in place of \(\cos a\).
An interval of length \(3\pi\) intersects at most
two such lobes. For tiny t use \(|s|\le.48\pi\), where
\(g'>t/20\). Removing both lobes, nonordinary positions
and the isolated hits leaves at least
\((.96-.434-.482)n-170>73,000\).

For larger t use \(w=(1+.8\sin y)^2\). Geometric
summation gives \(|\sum\sin y|<.213n\) and
\(\sum\sin^2 y=n/2\). The Fourier identity now gives
\[
 \sum u\sin y=\frac{-2|C_3|\Im H_3}{(B-1)|H_3|}
 <-1.999c_3 n,
\]
using \(\Re H_3=(B+1)/2,\ \Im H_3/|H_3|>.9995\).
Thus \(\sum_E w\le(.48164+.32-3.1984c_3)n+3.24S\)
by completing the square as before.

The deleted weight is at most \(1.32\cdot4an/(3\pi)+16\).
Extend each lobe to its full interval. Its continuous
mean is at most 1.32 by symmetry and the mean of
\(\sin^2 y\) on \([-a,a]\). With mesh \(h=3\pi/n\)
the midpoint-cell error in the sum is at most
\(2.88(a+h/2)\) per lobe and overhang costs at most
3.24 more. Use two additional components and the
Lipschitz bound 8.64 in s. If a required tuple is
missing, the lower bound becomes
\[
 \beta\left[
 (1.32-1.6\cdot.213)n-\frac{1.32\cdot4an}{3\cdot3.14}
 -16-3.24\big(n/384+(2m+2)(m+1)\big)-36W
 \right] .
\]
The resulting S exceeds 73,000 at both lower endpoints
of the \(c_3\) ranges for all ten orders. This gives
the same contradiction by divided differences.

At the intermediate threshold .300B an easier cut
recovers **98,000**. Here \(c_3<.212133\), so delete
only \(\cos y>.953\), which costs below \(.132n\)
in continuous grid units since \(\cos(.31)<.953\).
Use the original weight \((1+v/2)^2\), replace J by
\(n/384+.132n+(2m+2)(m+1)\) and .34811 by
\((.600\cdot2^{39}/(2^{39}-1))^2\). The tiny-t branch
still has more than \((2/3-.361-.132)n-170\) positions.

## Measurements and consequences

The tiny literal panel used exact integer products and
rational carries on 142 powers, 47 on prime moduli and
47 oriented target hits. Of 10,640 positions over 1,592
rotations, the locator retained 5,223 including all 4,653
small positions. It abstained on 757 rotations and
returned an empty set on 710. All 14 monomial controls
gave all-zero carries. These repeated rotations and
depths do not count as independent labels.

At n=32, 64 and 128 the two physical bases gave 38
available powers, all missing the [oriented target](gfn_rational_axis.md#a-shorter-exact-endpoint).
Every one of the 6,144 canonical rotations had an empty
location set. For the converse, complete prime support
of \(N-1=B^n\) and a Lucas order witness for each
distinct prime divisor proved the following reduced
moduli prime. The witnesses have full corresponding
prime-power order modulo every prime divisor of N,
so each such divisor is at least N.

| n | B through the protocol cutoff |
| ---: | --- |
| 32 | 112, 332, 376, 428 |
| 64 | 274, 412 |
| 128 | 190, 506 |

All 49 available powers at these primes hit the
oriented target. All 6,592 canonical rotations again
had empty location sets. This uses the direct spectrum
at reduced n. The moduli were selected as controls,
so these counts estimate neither density nor enrichment.

For the physical synthetic word, round the magnitude
of each doubled centered digit up in units of \(2^{24}\),
square and sum in integer arithmetic, then multiply by
\(2^{46}\). The normalized upper bound was
.08335166728006108, below \(.295^2\). The centered
first-mode ratio was .00008707732395055333 and there
were zero extreme digits. The streaming calculation
used 1,024-point blocks and 448-bit root components
split into signed high and unsigned lower 12-bit limbs.
Each int64 dot is bounded by
\(1024(2^{12}-1)2^{40}<2^{63}\).
Reassemble exactly, apply the block stride in complex
ball arithmetic and include \(nB\,2^{-448}\) error per
component. All 15 direct checks up to length 4,096
passed. The two last full runs took .341–.356 CPU
seconds including generating the word, or .0385–.0399
seconds for the energy alone. Of six specified rotations
at every depth 23 through 200, the nearest phase was
.00243686 grid units away at \(r=2n-1,\ k=187\).
This physical input was synthetic.

Three constant words at 5,400-bit precision passed
the 30th and 190th difference tests. At 7,800 bits
the irregular, missing-middle sums ranged in absolute
value from \(2^{-553.378}\) at order 50 to approximately
\(2^{-3728.137}\) at order 360. An independent 9,000-bit
calculation used a different base. The [joint checks](gfn_window_linear.py)
covered 12,096 signed combinations, 6,300 small at the
tested depths, including 840 with zero power residual.
All 1,008 deep constant-word probes were large. All 72
radix-edge identities, 183,982 coefficient-box tests
and 256 small translations passed. At B=4 the exhaustive
reversal check used 338 nonzero words, 68 palindromes,
eight skew quotients across both lengths and 2,094,160
multiplier-word pairs. The 368 exact cancellations at
D=8 were precisely those predicted. The proof for
physical dimensions uses the large-depth hypotheses.

### Price at the sustained rates

At [6.313053088 ms per plain step](gfn_warp_soak.md#repricing-the-campaign),
deleting 23 or 200 such steps once on each of 1,578,477
initial jobs for free would save respectively 2.653 or
23.067 T4-days, .00000645% or .00005612% of the campaign.
The actual proof also uses an odd product tree. A
certificate about the sizes of carries by itself
eliminates zero work. Retain **112,541.954 T4-years**
at .500087958319 modeled success and **113,663.747**
at .99 density. This uses 3,271,642 measured 44-bit
survivors, conditional 79-bit admission and 83-bit
screening, 1,653,856 intended jobs, 3,144,414 retry
starts and the prior proof, audit and independent
verification costs. No physical candidates were tested
or removed in this experiment.

## Reproduction

Run each of the three scripts with the same single-thread
environment from this directory.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_window_phase.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_window_locator.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_window_linear.py
~~~

The timed M4 series, including development, replays and
two final exact margin checks, used 21.31 CPU / 22.36
wall seconds, peak RSS 70,336,512 bytes. The separate
locator development used 1.91 CPU seconds. The independent
high-precision and linear checks used .62 and .03 CPU
seconds, and the weighted refinements used .27 CPU
seconds. No cloud or GPU work on this experiment.
