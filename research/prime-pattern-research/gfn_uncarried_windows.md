# Selected coefficients before the final generalized Fermat carry

## Protocol · December 21, 2026

A [carried result](gfn_carry_precision.md) can answer the
tripling bit with few exposed bits per radix digit. Can a
partial uncarried product certify failure of a known endpoint?
Use the [oriented target](gfn_rational_axis.md#a-shorter-exact-endpoint)
\(3^{(N-1)/(2L)}=B^{-e}\bmod N\) at a prime \(N=1+B^L\).
Also test the final product of the original order proof and
arbitrary proposed output words. A failed necessary condition
on a faithfully computed power may reject a composite.
A match still needs the complete order proof.

* Bound the outgoing carry from two or three adjacent
  coefficients. Test a modular checksum of the whole
  uncarried polynomial with its quotient predicted by the
  top two coefficients. Verify a shorter square recurrence,
  exact equivalence to a wrapped window when using a radix
  power for the checksum, and the rank and determinant
  constraints on an auxiliary prime field. Require a
  uniform-input pass bound covering screened composites.
  Compare to a checksum with its modulus chosen only after
  fixing the inputs. Keep the dependence on a real powering
  chain explicit.
* Test the limits of merging many consecutive squarings.
  For k at least 23 the proposed unconditional carry
  envelope is vacuous even with one radius per position.
  Try a stronger statement for any given input residue,
  including a genuine root of the endpoint, allowing
  arbitrary equivalent signed words of magnitude at most
  B+1. Check the square-wave spectrum on dyadic grids and
  try to dislodge all nearly zero projection coordinates
  by changing a few equivalent digits. Check continuous
  angular bounds and choose the number of flips by integer
  comparisons. Cover at least k=23 through 2,000. Distinguish
  a guarantee over equivalent encodings from a forced
  canonical representation.
* Use every nonnegative word at L two, B even from 8 to 40
  coprime to three, and at L four, B=8,10. Check both
  genuine and deliberately changed output words, multipliers
  one and three, and a signed monomial. Verify the top test
  at every applicable row, literal negacyclic folding,
  direct multiplication, the two independent checksum
  recurrences, a wrong wrap and dropped middle term.
  Check all even lengths 2 through 16 over the odd primes
  through 43 at B=8,10,14. Separately use the true
  base-three endpoints on L=8 through B=128, L=16 through
  B=64, and L=32 through B=32, even B coprime to three.
  Use FLINT primality, no sieve or ranking, keep repeated
  N as arithmetic controls. Price the upside of the
  terminal test against the whole physical job. Use
  a low-priority M4 thread, no GPU or cloud work.

### Strengthening before replay

Use the independent reviewer's square-wave alignment with
two forced end choices for digits in \([-B,B]\). Check
dyadic lengths 64 to 1,024 at fixed B and the analytic
margins at physical size. Try 32 simultaneous flips and
a mixed difference through k=200, then a bound for a
product of two algebraic numbers to cover **all** larger
k. Also check small exact successful roots with signed
redundancy, and include a canonical input showing why the
quantifier over representations matters. For the auxiliary
prime checksum, test both split and nonsplit quadratic
forms against exact elimination and both square formulas.

### Additional rotation control after the first panel

The 25 small spectra passed and signed redundancy can
change even an accepted carry from zero to very large.
For k above 200 try to restrict to the \(2L\) canonical
rotation words \(1+\operatorname{digits}(B^r x-1)\),
using the positive representative before subtracting
one. Predict that one of these has an isolated first
conjugate pair. Compare each other odd harmonic to the
first using the exact semicircle amplitude and a bound
on the sum of two centered harmonics. Test the low-mode
moments including the 2-to-1 resonance, all words at
length eight and B two and four, and the 25 earlier
spectra. Count exceptions to a uniform large-grid claim
at small B. Treat these canonical words separately from
ordinary carried digits of x.

### Ordinary-digit follow-up

After the canonical test, count rotations on which the
same word has all digits strictly below B. For these
rotations take the two largest **nonconjugate** amplitudes
and compare their gap to .02B on the two length-eight
panels, including powers of B. The proposed asymptotic
claim is much weaker, a relative gap of .05 divided by
the fifth power of the length for at least one compatible
rotation. Check the finite constants for the argument
using four differences and k at least 300. Distinguish
the best first mode from the best arbitrary pair.

## A local test and a checksum

Write \(n=L=2^{23},\,2^{39}<B<2^{40},\,N=B^n+1\).
B is even and prime to three. Put \(M=N-1,\ A=2n\).
All polynomial operations below are in the quotient by
\(T^n+1\). Use signed representatives of degree below n.
Let \(C=aX^2-Y\), or \(aXZ-Y\) for a general product,
with a equal to one or three. At the last oriented
square the putative input is \(3^{M/(2A)}\) and Y is
the signed monomial for \(B^{-e}\). All real carry
coordinates are well-defined, even on an incorrect result.

Evaluation at B modulo N has kernel the ideal generated
by \(B-T\), by integer polynomial division and \(B^n=-1\)
in that quotient. Hence equality holds exactly when
\(K=C/(B-T)\) is integral. Over the reals multiplication
by \(B-T\) is invertible. Extend coordinates by
\(K_{i+n}=-K_i\), and likewise for C. Then
\[
 C_i=BK_i-K_{i-1},\qquad
 K_{n-1}=C(B)/N,\qquad
 \max|K_i|\le K_*=\max |C_i|/(B-1).
\]
Any larger a priori bound also works. For example take
\(K_*=(anB^2+\max |Y_i|)/(B-1)\) for input magnitudes
at most B. At the largest carry the preceding carry
has no greater magnitude, proving the bound.

For a width t the selected coefficients give
\[
 U=\sum_{h=0}^{t-1}B^{t-1-h}C_{i-h}=B^tK_i-K_{i-t}.
\]
On an equality the absolute centered residue of U
modulo \(B^t\) is at most \(K_*\). The top pair
\(U_0=BC_{n-1}+C_{n-2}\) gives
\[
 \left|C(B)/N-U_0/B^2\right|\le K_*/B^2 .
\]
Here \(2K_*<B^2\) on the physical grid for digit-sized Y.
Set \(k_0=\operatorname{round}(U_0/B^2)\). Require
\(|U_0-B^2 k_0|\le K_*\), then check
\(C(B)-k_0N=0\bmod q\). Taking \(q=B^r,\ 1\le r\le n\)
is exactly the wrapped window of width \(r+2\) ending at
\(r-1\). Its integer is \(B^2(C(B)\bmod B^r)-U_0\)
modulo \(B^{r+2}\). Reduction modulo \(B^2\) first forces
the same unique top rounding. This identifies a redundant
combination of tests.

**Pass bound under a reference distribution.** For any
pass \(C(B)-k_0N=qj\) with
\(|j|\le 2K_*N/(qB^2)\). Use a fixed common a priori
bound \(K_*\) over all inputs. Suppose \(x=X(B)\bmod N\) is
uniform, Y fixed and q a fixed positive unit modulo N.
For a square the residue \(q^{-1}(ax^2-Y(B))\) must
land in the image of this interval of integers. Its
probability is at most
\[
 \frac{4K_*}{qB^2}+\frac1N+
 (2+\log N)\frac{\tau(N)}{\sqrt N}.
\]
The bound is immediate for an interval of length at least N.
Otherwise expand the interval indicator in additive characters.
The zero coefficient gives its length divided by N. For
\(1\le h\le(N-1)/2\), the two normalized interval coefficients
have combined magnitude at most \(1/h\), by summing a geometric
progression. The normalized quadratic sum has absolute value
\(\sqrt{\gcd(h,N)/N}\), by squaring and using the bijection
\((x,z)\mapsto(x-z,x+z)\) for odd N and \(a\) a unit.
Overcount with \(\sqrt{\gcd(h,N)}\le\sum_{d\mid(h,N)}\sqrt d\)
and sum the harmonic series on each progression. Each prime
dividing N has B of order \(2n\), so it is at least \(2^{24}+1\).
Thus \(\tau(N)\le 2^{\Omega(N)}\le N^{1/24}\), also on a
composite with prime powers. This calculation supplies no
uniformity theorem for the actual fixed powers.

Alternatively freeze the words, top rounding and feasibility
before drawing q uniformly among b-bit primes. A nonzero
residual has magnitude below N and fewer than
\(\log_2 N/(b-1)\) such prime divisors counted with
multiplicity. Divide by the number of primes in the draw
pool for the miss bound, with no distributional assumption
on x. A pass requires further work. A failure can reject
only when the antecedent power and data are correct.

### Computing the checksum

For a product, start \(f_0=Z(B)\) and use
\(f_{i+1}=Bf_i-NZ_{n-1-i}\). This evaluates \(T^iZ\)
after negacyclic folding, so the answer is
\(\sum_i X_i f_i\), all modulo q. At \(q=B\pm1\)
the shifts use only signs. For the square put \(m=n/2\),
\(h_0=0,\ h_{i+1}=Bh_i+X_{n-1-i}\). The value before
multiplication by a and subtraction of Y is
\[
 X(B)^2-N\left(h_m^2+2\sum_{i=1}^{m-1}X_i h_i\right).
\]
The high-high products all wrap, and a low digit i
wraps against exactly the highest i digits. This costs
\(m+1\) variable products. If \(r^2=N\bmod q\), the
two squares combine as \((X(B)-rh_m)(X(B)+rh_m)\).

These counts are optimal for the formal quadratic over
an odd prime field with \(q\nmid N\), allowing linear
operations for free and division-free circuits. The Gram
matrix entry in row i and column j is \(B^{i+j}\) below
the wrap and \(-B^{i+j-n}\) above it. Subtract B times
the previous row, working bottom up. Row i for \(i>0\)
has just \(-N\) in column \(n-i\). The determinant is
\((-1)^m N^{n-1}\). At each multiplication only the
product of its linear parts contributes a new quadratic,
of rank at most two. Thus m products are necessary.
At equality their \(2m\) linear forms must be independent,
giving a sum of m hyperbolic planes with determinant
\((-1)^m\) times a square. This requires N square and
the construction attains it. At a nonsquare the first
formula attains the required extra product.

For a higher power of degree D, the partial derivatives
of any single coefficient recover all coefficients of
\(X^{D-1}\) up to index signs and the scalar D. For
the checksum they give \(D f_i\) with \(Z=X^{D-1}\).
The recurrence recovers Z using also \(f_n=-f_0\) when
D and N are invertible. This is a formal polynomial
observation. It gives no running-time lower bound for
an algorithm exploiting a particular powering chain.

## When short windows lose all force

Consider fusing k squarings, \(D=2^k\). For any input
residue x, any signed unit monomial Y and **every**
\(k\ge23\) there exists a word X representing x, with
\(|X_i|\le B\), for which every coordinate of
\[
                      (X^D-Y)/(B-T)
\]
has absolute value greater than \(B^n\). The word can
depend on k. If \(x^D=Y(B)\bmod N\), these large
coordinates are actual integer carries. In particular
at a physical prime take the earlier oriented root
\(x=3^{M/(AD)}\) when \(k\le v_2(B)n-24\).

Consequently even position-specific absolute radii
covering **every** allowed lift of a given valid root
are vacuous for all windows of width at most n. The claim
is about that particular proof strategy. It leaves open
the use of fixed representatives, correlated constraints
between carries and algorithms that renormalize earlier.

### Constructing a dominant pair

Let Q be the ordinary radix word, with \(BT^{n-1}\)
for \(x=N-1\), and \(S=\sum_{j=0}^{n-1}T^j\). Center
at \(C=Q-(B-T)S/2\). In this and the following spectral
arguments C denotes the centered input. Choose an odd
root \(\xi\) of \(T^n=-1\) maximizing \(M_0=|C(\xi)|\).
The coefficient bound gives \(M_0\le .501nB\).
Choose signs \(s_j\) making
\((B-\xi)s_j\xi^j\) project nonnegatively on the
direction of \(C(\xi)\), choosing either at a tie.
Take any direction for a zero center. Use
\[
 X=Q-(B-T)\sum_j b_jT^j,\qquad b_j=(1-s_j)/2.
\]
Before forcing choices the added wave relative to C
has half the signed amplitudes. Since n is dyadic,
\(\xi\) is primitive of order \(2n\) and the n signed
points comprise consecutive roots on a semicircle.
The geometric sum gives amplitude \(\csc(\pi/(2n))\)
and projection at least \(\cot(\pi/(2n))\).
For a different root \(\xi^\ell\), odd \(\ell\ne\pm1\bmod 2n\),
the signs travel with the odd power and the amplitude
is at most \(\csc(3\pi/(2n))\).

Force \(b_0=0\) and in the special word also
\(b_{n-1}=1\). This keeps the constant \(Q_0-b_{n-1}\)
and all other digits \(Q_j-Bb_j+b_{j-1}\) in \([-B,B]\).
Force neither position to change in subsequent flips.
Each changed sign costs at most \(B+1\) at any frequency.
Allowing these two choices and 32 more flips leaves
\[
 P=|X(\xi)|\ge M_0+.317nB,\quad
 \max_{\eta\ne\xi,\bar\xi}|X(\eta)|\le M_0+.108nB<.75P .
\]

### Avoiding near cancellation for 23 through 200

Let \(X_0\) denote the word after the forced choices.
At the dominant root, a flip adds the relative term
\(v_j=-s_j(B-\xi)\xi^j/X_0(\xi)\), of common size
\(1/(2n)<\rho<4/n\). Pick 32 unforced terms with
arguments within \(1/256\) radians of \(\pi+\pi/64\).
Indeed the original half-circle is spaced by \(\pi/n\)
and its central ray differs from the direction of
\(X_0(\xi)\) by at most \(\pi/(2n)+16/n\), using the
two forced changes and the amplitude bound. The required
arc contains over 20,000 points before exclusions.

On the cube \(0\le t_j\le1\), let \(z=1+\sum t_jv_j\).
The order-32 alternating difference of \(D\arg z\) over
the vertices equals the cube integral of
\[
             -D\,31!\,\Im\left(\frac{\prod_j v_j}{z^{32}}\right).
\]
Use the continuous log near 1. The numerator angle
modulo \(2\pi\) differs from \(\pi/2\) by at most \(1/8\).
The denominator angle is at most \(2\cdot32^2\rho\)
in magnitude and its modulus lies between
\((1-32\rho)^{32}\) and \((1+32\rho)^{32}\).
The integrand keeps its sign. The difference in absolute
value lies between \(D31!\rho^{32}/2\) and
\(2D31!\rho^{32}\), strictly between \(2^{-750}\)
and \(2^{-25}\).

If every vertex had some i with
\[
 |\cos\phi_i|\le 2^{-901},\qquad
 \phi_i=D\arg X(\xi)-\arg(B-\xi)-i\arg\xi,
\]
then \(D\arg X(\xi)-\arg(B-\xi)\) at every vertex
would be within \(2^{-900}\) of \((\pi/n)\mathbb Z\),
since n is even. Its alternating difference is the
one above, as the constant phase cancels. It would
lie within \(2^{-868}\) of the same grid, impossible.
One word therefore avoids all near zeros simultaneously.
The \(2^{32}\) vertices enter only in this existence proof.

### All larger powers

The following estimate also applies to ordinary words
when a smaller spectral gap is available. Work in
\(\mathbb Q(\xi)\) of degree n. Set
\[
 \alpha=X(\xi)/\overline{X(\xi)},\qquad
 \gamma=-\xi^{-2i}(B-\bar\xi)/(B-\xi).
\]
Then \(|\alpha^D\gamma-1|=2|\cos\phi_i|\).
The ideals of \(B-\xi\) and \(B-\bar\xi\) both have
odd norm N and are coprime, since the difference has
absolute norm 4. At a prime ideal above the denominator
the valuation of \(\gamma\) has magnitude between one
and \(\log_2 N<2^{29}\). For \(k\ge201\) it cannot be
cancelled by a multiple of D. This proves nonvanishing.

Use the complex bound in [Bugeaud, Mignotte and Siksek,
Theorem 9.4](https://arxiv.org/abs/math/0403046), as in
[the norm study](tower_norm.md). The absolute logarithmic
heights are at most \(2\log(nB)\) and \(2\log(B+1)\)
by the bounds on all conjugates of the integral numerators
and denominators. Both are below 128. Use modified heights
\(128n=2^{30}\), also covering the principal logarithms,
and drop a trivial factor if necessary. A conservative
loss in the logarithm is
\[
 \mathcal L=2^{42}n^2(1+\log n)(1+\log(2D))2^{60}
 <2^{160}(k+2).
\]
Here \(12\cdot30^6\cdot3^{5.5}<2^{42}\) even with
an extra factor of four. Thus \(2|\cos\phi_i|>e^{-\mathcal L}\)
and \(\mathcal L<.01D/n\) from k=201. From k=300
also \(\mathcal L<.01D/n^5\). Both follow at the first
integer and improve thereafter.

### Returning to carries

The inverse Fourier pair at coordinate i contributes
absolute value \(2P^D|\cos\phi_i|/(n|B-\xi|)\).
If the other amplitudes are bounded by \((1-\delta)P\),
all remaining terms including the target contribute at most
\[
                  \frac{e^{-\delta D}P^D+1}{B-1}.
\]
For the signed construction use \(\delta=1/4\).
Through k=200, \(\delta D\ge2^{21}\) and the pair loses
at most 901 bits in its cosine. From 201 use the logarithmic
bound. In both cases the other terms cost less than half
the pair and the remainder exceeds \(B^n\), since
\(P>.31nB,\ D\ge n\). The same conclusion holds with
\(\delta=.06/n\) from k=201 and with \(\delta=.05/n^5\)
from k=300. Take the effective loss E equal to \(901\log 2\)
through k=200 and \(\mathcal L\) thereafter. In each case
\(\delta D-E>\log(8n)\) and \(P^D e^{-E}>4n(B+1)B^n\)
in the stated range.

## Rotation without arbitrary signed redundancy

For **every nonzero** x, at least one rotation \(B^r x\bmod N\)
has the same large-carry conclusion for its canonical
word \(1+\operatorname{digits}(B^r x\bmod N-1)\) from
\(k=201\). In this expression reduce to the positive
representative first, then subtract one. From \(k=300\)
one may insist on ordinary digits strictly below B.
Since \(2n\mid D\), every rotation preserves \(x^D\)
modulo N in both ranges. The quantifier is existential
over rotations. A fixed input convention can still
select words with small carries, as \(X=Y=1\) illustrates.

Put \(t=(B-1)/2,\ H=1+tS,\ C=\operatorname{digits}(x-1)-tS\).
The rotated words are \(H+T^r C\). Indeed one rotation
moves the last digit u of \(x-1\) to the first position
as \(B-1-u\) and shifts the other digits. Take
\(\xi=e^{\pi i/n}\) and use subscripts for evaluation
at \(\xi^\ell\) with odd \(1\le\ell<n\). Write
\[
 R=t\csc(\pi/(2n)),\qquad
 |C_\ell|\le R,\qquad
 |H_\ell|^2=B+t^2\csc^2(\ell\pi/(2n)).
\]
The first bound maximizes a real projection over the
digit box, giving the same signed semicircle as before.
The second follows from \(H_\ell=(B-\xi^\ell)/(1-\xi^\ell)\).
In particular \(.318nB<R<.319nB,\ |H_1|\ge R\).

### At most one competitor

Call \(\ell\ge3\) exceptional if
\(|C_\ell|+|H_\ell|>R-.02B\). Suppose there are two,
\(\ell<j\). The formula for H implies both centered
amplitudes exceed \(.210nB\), and the second exceeds
\(.253nB\) since \(j\ge5\). Parseval gives
\(\sum_{\ell<n}|C_\ell|^2\le n^2B^2/8\) over odd indices.
Thus both amplitudes are below \(.285nB\), forcing
\(j\le9\) by the bound for H at 11.

Project each centered sum onto its own direction.
On the grid \(\theta=r\pi/n,\ 0\le r<2n\), use the
antiperiodic extension and cosine addition. With
\(a=(j+\ell)/2,\ b=(j-\ell)/2\) and appropriate real
phases u and v,
\[
 |C_\ell|+|C_j|\le nB\,\mathbb E\sqrt{UV},\qquad
 U=\cos^2(a\theta+u),\quad V=\cos^2(b\theta+v).
\]
Here \(\mathbb E(U+V)=1,\ \mathbb E(U-V)^2=1/4\)
and \(\mathbb E (U-V)^2(U+V)\le9/32\).
Indeed each sixth moment is \(5/16\), and the two
mixed fourth-by-second moments are \(3/16\) except
for at most one 2-to-1 resonance of magnitude at most
\(1/32\). No nonzero frequency aliases on this grid.
Cauchy applied to \((\sqrt U-\sqrt V)(U-V)(\sqrt U+\sqrt V)\)
now gives \(\mathbb E(\sqrt U-\sqrt V)^2\ge1/9\),
hence \(\mathbb E\sqrt{UV}\le4/9<.210+.253\), a contradiction.

### A canonical rotation

Take n consecutive r where the first relative cosine
\(z_r=\cos(\arg C_1-\arg H_1+r\pi/n)\) is nonnegative.
All centered evaluations are nonzero because B is even
and \(T^n+1\) irreducible. The first amplitude reaches
at least R on this interval. If an exceptional frequency
exists let \(y_r=\cos(\arg C_\ell-\arg H_\ell+\ell r\pi/n)\).
Its average is at most \(1/(n\sin(3\pi/(2n)))<.213\)
by geometric summation and its second moment equals
\(1/2\). Some \(y_r\le-.36\), since otherwise
\(y_r^2\le.64y_r+.36\) contradicts that moment.

Write \(h=|H_\ell|\), so \(B/2\le h\le.334R\).
The squared amplitude is convex in \(|C_\ell|\in[0,R]\).
At the chosen r its endpoint values are bounded by
\(h^2\) and \(R^2+h^2-.72Rh\). Both give amplitude
at most \(R-.09B\). Every other competing frequency
is at most \(R-.02B\). This isolates the first pair
with relative gap at least \(.06/n\), enough from k=201.

### An ordinary rotation

The canonical representation is ordinary precisely when
\(q_r=t-C_{-r}^{\rm coeff}>0\), using antiperiodic
**coefficients** of C here. Opposite q values sum to
\(B-1\). Weight all \(2n\) indices by \(q_r/[n(B-1)]\).
For the first relative cosine, opposite pairing gives
\(\mathbb E_q|z|\ge\cot(\pi/(2n))/n\). Moreover
\[
 \mathbb E_q z=
 -\frac{2|C_1|\Re H_1}{n(B-1)|H_1|}\ge-\frac{B+1}{n(B-1)},
\]
using \(\sum_r C_{-r}^{\rm coeff}\xi^r=2\overline{C_1}\)
and \(\Re H_1=(B+1)/2\). Hence
\(\mathbb E_q\max(z,0)>.318\). Each weight is at most
\(1/n\), so the first-positive half contains a set A
of more than \(.318n\) ordinary positions. With no
exceptional frequency this suffices.

Suppose first that \(\ell\ne n-1\) is exceptional.
On A, only the first and exceptional pairs can compete.
Their squared amplitude difference
\[
 F(r)=|H_1+C_1\xi^r|^2-|H_\ell+C_\ell\xi^{\ell r}|^2
\]
uses only frequencies \(0,\pm1,\pm\ell\). Keep
frequency \(\ell\) and eliminate the other four with
differences \(f(r+h)-\xi^{jh}f(r)\) for the unwanted j.

First take the sign \(j=\pm1\) with \(4\mid\ell-j\).
The ratio character has order at least four, since the
order-two case would require \(\ell=n-1\). Among shifts
1 through 3 one leaves over \(.045n\) positions in
\(A\cap(A-h)\). Indeed sliding four consecutive
positions over the n-index interval gives
\[
 \sum_{h=1}^3(4-h)|A\cap(A-h)|\ge4|A|-(n+3)
\]
from \(\binom m2\ge m-1\) on each count. For the other
three differences the ratio orders are at least n.
Given a remaining set of size m choose \(1\le h<n\)
retaining at least \(m(m-1)/(2(n-1))\) positions by
averaging all positive gaps. The successive sizes
exceed 8,400, then four, then are at least one.

Each retained multiplier has magnitude at least \(2/n\),
and each difference at most doubles the original supremum.
Thus \(\max_A|F|\ge |C_\ell H_\ell|/n^4\).
The numerator exceeds \(.105nB^2\). Both amplitudes are
at most nB and the larger is at least R, giving relative
separation greater than \(.05/n^5\) at this position.
The remaining pairs already have absolute gap at least
\(.02B\). Either dominant root is primitive.

For \(\ell=n-1\), on the first-positive half the mean
of y is at most \(2/n\) and the second moment is \(1/2\).
The polynomial \(y^2-.64y-.36\) is nonpositive above
\(-.36\) on this range and at most 1.28 everywhere on
\([-1,1]\). Thus more than \(.10n\) positions have
\(y<-.36\). There \(v_r=\cos(\arg C_\ell+\ell r\pi/n)<-.35\)
because \(|\arg H_\ell|<.001\). The projection deficit
obeys
\[
 \sum_{r=0}^{2n-1}(t|v_r|-C_{-r}^{\rm coeff}v_r)
 \le 2R-2|C_\ell|<2(|H_\ell|+.02B)<1.1B .
\]
Each forbidden position in that set costs more than
\(.35(B-1)\) in this sum of nonnegative terms. At most
three are forbidden. A compatible suppressing position
therefore exists. This completes the ordinary-digit
argument and the large-carry conclusion from k=300.

## Measurements and value of the test

On 22,280 exhaustive small words the direct product,
individual taps and both checksum formulas agreed.
Dropping the high square changed 17,484 checks and
using ordinary wrapping changed 18,936. For each
output class 30,300 rows had unique top rounding.
At both one and two low taps all genuine outputs
passed and zero deliberately incremented outputs
passed. The signed monomial passed 1,481 and 184 times.
Another 42,780 output rows had too small a radix for
the uniqueness guarantee. Exact elimination checked
312 matrices, with 122 split, 170 nonsplit and 20
singular cases. In the nonsingular cases the predicted
determinant and available product formulas agreed.

At 76 small oriented base-three powers all five FLINT
primes passed and all 71 composite rows missed the
complete target. One through four top coefficients
rejected respectively **0, 29, 60 and 66** composite
rows. On the 48 rows with uniquely bounded top rounding,
the combined top test and \(B+1\) checksum rejected 46.
These rows include related representations. They test
arithmetic and give no estimate of prime enrichment
or a confidence interval for the target grid.

At 32 genuine small roots of unity, ordinary words
had all carries above N in magnitude 13 times and
all zero 16 times. An alternate lift gave 26 and three.
All 25 square-wave cases passed, covering 9,870 other
frequencies. All 25 selected canonical rotations passed
the .02B gap check. The six harmonic pairs over 64 phase
pairs each passed the moment bounds.

I initially used the wrong sign for the FFT twist in the
length-eight control, comparing a frequency against its
conjugate. That gave false ties on all 65,792 words.
After correcting the twist I compared every rotation to
direct complex evaluation to absolute tolerance \(10^{-10}\)
and checked exact radix reconstruction. All 256 binary
and 65,536 base-four words admit a canonical first gap
above .02B and an ordinary rotation with a largest-pair
gap above .02B. The grid proofs use analytic bounds
independent of these floating-point controls. Separate
prime-researcher reviews supplied the ordinary-digit
extension and checked the phase and moment bounds.

At the [current plain rate](gfn_warp_exchange.md#projection-at-equal-discovery-odds)
of 5.984668026 ms, removing one main-stream square on
all 1,578,477 initial jobs would save just **2.624 hours**
in aggregate, .0000002722% of 110,002.951 T4-years.
Removing all 23 orientation squares plus one would save
2.6241 T4-days. Even these comparisons assume free
extra work. The full certificate evaluates a tree with
odd W and side conditions. The last oriented square
tested here is not a separately priced main-stream
square of that tree. No gain is credited. A recurring
check has a much larger potential effect per job.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_uncarried_windows.py
~~~

The four low-priority M4 runs including the failed
rotation control used 2.92 CPU and 3.04 elapsed seconds
with peak RSS 52,527,104 bytes. The final run took .81
CPU and .84 elapsed seconds. No GPU or cloud usage.

### Further rotation test after the four-difference proof

An independent audit suggested using the two weighted
cosines jointly. Test the stronger prediction that more
than .006n ordinary rotations already give the **first**
pair a gap of .02B on the physical grid. Check the
truncation of the opposite-sign arcs at .17, including
the high-frequency alias and all possible sixth-moment
resonances, for all odd frequencies from three to n−1 at
n=64, 128, 256 with 16 pairs of phases. Repeat the
ordinary first-pair count on the length-eight words and
list small-base exceptions separately. This would bring
the ordinary threshold down to k=201.

### More than 50,331 ordinary rotations from k=201

The earlier uniqueness argument and first-positive set A
already prove this if there is no exceptional pair. Otherwise
write E for the uniform mean over all \(2n\) rotations and
retain the q weights above. Put \(u=.17,\ T=\{z\ge0,y<-u\}\),
\(p=\Pr_q(T)\). The first-cosine calculation applies to y
too, giving \(\mathbb E_q y\le0\), so
\(\mathbb E_q(z-y)\ge-2/n\). On each opposite pair
the absolute difference is constant and the total weight
equals its uniform mass. On \(zy<0,\ |y|>u\) only the
orientation in T gives the positive difference. Thus
\[
 -2/n\le\mathbb E_q(z-y)
 \le \mathbb E|z-y|-D_0+4p,\qquad
 D_0=2\mathbb E[(|z|+|y|)\,{\bf1}_{zy<0,\,|y|>u}] .
\]
At exact zeroes of z include the tied pairs with
\(|y|>u\) in \(D_0\) as well. They have the same
orientation property. Use \(\operatorname{sgn}(0)=0\)
for the lower bound below.

With \(I={\bf1}_{|y|>u},\, f=\mathbb E(1-I)\),
expanding \(1-\operatorname{sgn}(z)\operatorname{sgn}(y)\)
gives
\[
 D_0\ge\frac{2\cot(\pi/(2n))}{n}-(1+2u)f
 -|\mathbb E z\operatorname{sgn}(y)I|
 -|\mathbb E y\operatorname{sgn}(z)|.
\]
The discarded magnitudes cost at most \((1+u)f\)
and restoring the final correlation costs at most uf.
Here \(f\le2\arcsin(u)/\pi+2/n<.109\), since
\(.171-.171^3/6>.17\). For m the least absolute
positive inverse index, \(\ell m\equiv\pm1\bmod 2n\),
the two correlations are bounded respectively by
\[
         \frac{1}{n\sin(m\pi/(2n))},\qquad
         \frac{1}{n\sin(\ell\pi/(2n))}.
\]
For the first, reorder by \(\ell r\bmod 2n\) and sum
over the contiguous arc \(y>u\) and its opposite.
For the second use the first-positive arc and its
opposite. Endpoint ties can be omitted in the geometric
sum. Both indices are at least three and the larger
is at least 4096 since \(m\ell\ge2n-1\).

* If \(\min(m,\ell)\ge7\), the sum of the bounds
  is below .092. Orthogonality gives
  \(\mathbb E|z-y|\le\sqrt{\mathbb E(z-y)^2}=1\).
* Otherwise the sum is below .213. Reindexing if
  necessary gives the pair \(1,3\) or \(1,5\) up to
  signs of phases. Apply the earlier cosine moment
  bound to the half sum and difference to obtain
  \(\mathbb E|z-y|\le 8/9\). This also avoids any
  high-frequency resonance.

In either case \(4p\ge D_0-\mathbb E|z-y|-2/n>.024\)
since \(2\cot(\pi/(2n))/n>1.273\). Each point has
weight at most \(1/n\), so more than .006n ordinary
positions lie in T. At these positions the first
amplitude is at least R. The exceptional amplitude
is at most \(R-.02B\), by convexity in its centered
amplitude and
\[
 \frac{h}{2R}+\frac{.02B}{h}<.17
       \quad(B/2\le h\le.334R).
\]
The left side is convex and both endpoints satisfy
the inequality. Thus at least **50,332** ordinary
rotations work for **every k from 201**, using the
same set of rotations for all those k. They are distinct
even for a nonzero nonunit x, since every prime dividing
N sees B of exact order \(2n\), making \(B^j-1\) a unit
for \(0<j<2n\). They concern the same primality test.

The [arc controls](gfn_uncarried_windows.py) passed
192 low and 3,344 high cases including inverse indices.
Every length-eight word had at least one ordinary
first-pair winner above .02B. A prime-researcher
independently maximized the opposite-pair expectation
under the zero-count hypothesis at u=.18 for 4,720
cases at lengths 32 through 256, including tied phases.
The maximum was −.1856965492. The added M4 run of the
same command took .83 CPU and .85 wall seconds, peak
RSS 52,019,200 bytes. The five runs used 3.75 CPU /
3.89 wall seconds, with the same overall peak as before.

### Protocol for the depths where phases could cancel

The large-depth argument needs a logarithmic phase bound.
At the remaining depths try to count the exceptional carry
coordinates directly. Strengthen the isolation of all but
two frequency pairs to a loss proportional to nB. From
k=33 the single .02B gap should leave at most one
potentially small carry. From k=23 use a short integer
relation between the first and rival indices on the
negacyclic grid. Try to bound exceptional coordinates
by a constant times the square root of n for any phases
and a rival amplitude at most .95. Test the short
relation, partition, singular slopes, endpoint ties and
curvature bound on small dyadic grids. Use constructive
near-zero sums. Treat the depth-23 sign change on odd
rotations explicitly. Require the result to apply on
the existing set of ordinary rotations. This is a
bound on how many positions can still be informative
under independent absolute radii.

### Sharper test before the small-grid run

A prime-researcher found a two-point identity that
bypasses the short-relation construction. It predicts
at most two representations of any nonzero index
difference by small coordinates. A second proposed
argument uses exact four-row minors at dyadic roots.
It would reduce the exceptional set to three positions
per class modulo 128. Strengthen the isolation threshold
to .308nB and the first-mode gap to .08B by applying
the same opposite-pair test to the strongest rival.
Enumerate every four-position shape up to translation
at dyadic moduli 4, 8, 16, 32 over all odd index
multipliers, including collisions. Use exact signed
coefficient reduction and cross-check the numerical
determinants. Try deliberately near-nodal phases
and use a three-zero example to check sharpness of
the local claim. Check the phase-loss threshold for
at most one exception at k=29.

### Tightening the two-mode tail after the minor run

The exact small minors passed. Combine the bound
\(|C_p|+|C_j|\le.451nB\) for a pair of centered
harmonics with their actual offsets. The critical pairs
are 3 with 5, 7 or 9. Use the absolutely convergent
cosine expansion of the absolute cosine there. Test
a uniform sum bound .581nB on the **two shifted**
competitors, so a competitor at .3179nB leaves all
others below .265nB. The resulting target counts are
24, 12, 6, 3 at k=23 through 26, and one from k=27
using a refined .32B gap on many ordinary rotations.
Check all alias patterns in the squared-cosine moment
calculation at n=32,64,128,256 and the .32B angle
intersection at representative grid indices. Use
integer comparisons for the needed exponent ratios.

## Near cancellation at the first fused depths

For each nonzero x there is a common set of at least
**50,332 ordinary rotations** with the following
bounds on the number of coordinates satisfying
\(|K_i|\le B^n\) in the real carry vector.

| Fused squares k | 23 | 24 | 25 | 26 | 27 through 200 | 201 and up |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Possibly small coordinates, at most | 24 | 12 | 6 | 3 | 1 | 0 |

At k=23, \(D=n\), so on rotation r use the transported
target \((-1)^rY\) because \(B^n=-1\bmod N\).
For all larger k use Y. This counts the potentially
informative positions in a **single** word and permits
dependence between them. The input and target need
not be a successful root for the real-vector estimate.
For a successful root these are integer carries.
No group of rotations supplies extra primality trials.

### A uniform tail after two frequencies

Continue with the H and C of the rotation argument.
For any pair of odd indices \(3\le p<j<n\),
\[
        |C_p|+|C_j|+|H_p|+|H_j| < .581nB .
\]
To see this extend the previous moment proof to
\(a=(j+p)/2,\ b=(j-p)/2\). The integers a,b have
opposite parity. Unless \(2a=n\), none of
\(a,b,2a,2b,3a,3b,a+b,a-b\) is divisible by n.
At most one of \(2a\pm b,\ a\pm2b\) is divisible
by n. Parity removes one type, and a pair of signs
would force n to divide \(2b\) or \(2a\). This gives
the same bound \(4/9\) for the mean of the absolute
cosine product. At \(2a=n\), b is odd. Conditioning
on even and odd grid positions, the first absolute
cosine alternates between \(|\cos u|,|\sin u|\)
and the conditional mean of the other is at most
\(2/(n\sin(\pi/n))\) by geometric summation. The
product mean is then below .451, and \(j>n/2\).

In units of nB the H bounds for indices 3, 5, 7,
9, 11 and all indices above \(n/2\) are .1062,
.0637, .0455, .0354, .0290 and .000001 respectively.
This proves the result except for p=3 with j=5,7,9.
In those cases divide a,b by their gcd to obtain A,F.
With arbitrary phases the product mean is at most
\[
 \frac4{\pi^2}+
 \frac{8\pi^2}{90(4A^2-1)(4F^2-1)}
 +\frac{j\pi}{4n}.
\]
Indeed the constant Fourier term of \(|\cos|\) is
\(2/\pi\) and the absolute cosine coefficient at
frequency \(2r\) is \(4/(\pi(4r^2-1))\), by direct
integration. Only index pairs \(Fr,Ar\) contribute
to the continuous mean beyond the constant product.
Bound their absolute sum by using
\(4A^2r^2-1\ge r^2(4A^2-1)\) and
\(\sum_{r\ge1}r^{-4}=\pi^4/90\). The grid error
uses Lipschitz constant \(a+b=j\) over centered
cells of width \(\pi/n\). Adding the H bounds gives
.579827, .557577 and .566382 as upper bounds.

Thus at most one rival \(\ell\) can have the sum
of its two amplitudes above \(.3179nB\). With such
a rival, **every other competitor** is below
\(.265nB\). Without one, at a first-positive
rotation all other pairs together are exponentially
small relative to the first. Their amplitude ratio
to the first before powering is at most
\(.3179/.318=1-1/3180\).

### Increasing the gap while keeping ordinary digits

Require \(|H_1+\xi^r C_1|\ge R\) and every competitor
at most \(R-.32B\). This holds on the earlier
first-positive ordinary set if no competitor can
reach \(R-.32B\). Otherwise only the designated rival
needs attention. For \(h=|H_\ell|\ge4B\) use the
opposite-pair proof at u=.17, since
\[
 h/(2R)+.32B/h<.17\qquad(4B\le h\le.334R).
\]
Again convexity reduces the check to the endpoints.

For \(h<4B\) put \(\theta=\ell\pi/(2n)\) and
\(\psi=\arg H_\ell\in[0,\pi/2-\theta]\).
Write \(v=\arg C_\ell+\ell r\pi/n\). Seek
\[
             \cos v<-.01,\qquad
             \cos(v-\psi)<-.65\sin\theta .
\]
The second suffices to suppress the rival since
\(h\ge(B-1)/(2\sin\theta)\), \(\sin\theta>1/9\)
and \(h/(2R)+.32B/h<.65\sin\theta\).
Their common arc has length at least the minimum of
\(2\arccos(.65\sin\theta)\) and
\(\arccos(.65\sin\theta)+\arccos(.01)-\pi/2+\theta\),
both above 1.5. The second bound uses
\(\arcsin(.65\sin\theta)\le\theta\).

Take an interior arc of length 1.5 with center c.
On n successive first-positive rotations put
\(w=\cos(v-c)\). These positions contain one
member of every opposite pair of the full v grid.
Their mean w is at least \(-9/n\) by geometric
summation, and their mean \(|w|\) is at most .637.
There are at least \(1.5n/\pi-1\) points of the full
grid inside the arc, with cosine above .73. If the
chosen half contains P of them, starting with all
positive signs and accounting for the missing positives
gives
\[
 -9\le\sum w\le .637n-2(.73)(1.5n/\pi-1)+2P .
\]
A forbidden point inside costs more than \(.01(B-1)\)
of the earlier projection deficit, now at most
\(2(R-|C_\ell|)<2(4+.32)B\), since the rival can
reach \(R-.32B\). Even removing 865 such points
leaves more than .006n ordinary rotations. This gives
the required set before k or the target is selected.

### Two near-zero samples

Normalize the inverse transform by
\(2P_1^D/(n|B-\xi|)\) for the first amplitude \(P_1\ge R\).
Absorb phases and the reversal of i into constants.
A small coordinate must satisfy
\[
 |f_i|\le\epsilon,\qquad
 f_i=\cos(u+i\pi/n)+b\cos(v+\ell i\pi/n).
\]
Since \(|B-\xi|\le |B-\xi^\ell|\), the new gap gives
\(0\le b\le e^{-D/n}\). In the two-mode case take
\(\epsilon=2^{32-.26D}\). Indeed
\((.265/.318)^{50}<2^{-13}\), and summing the other
pairs costs less than n times that powered ratio.
The target and the threshold \(B^n\), divided by
the normalization, contribute less than \(2^{-D}\)
together for \(D\ge n\). With no significant rival,
take \(b=0\) and use the bound \(n e^{-D/3180}+2^{-D}\)
instead. For k at least 27 the total of b and the
tail is below \(\sin(\pi/(2n))\), since
\(n e^{-16}<.95\). Only one first-mode cosine can
be this close to zero on the grid modulo \(\pi\).
The logarithmic argument already excludes even that
one from k=201.

For two small positions separated by \(0<d<n\), put
\(X=u+i\pi/n,\ \alpha=d\pi/n,\ \beta=\ell\alpha\).
Substitute their two approximate values into the
identity for a cosine at two points separated by
\(\beta\). This gives
\[
 \left|\sin^2\alpha+(\cos\alpha-\cos\beta)
    (\cos(2X+\alpha)+\cos\alpha)-b^2\sin^2\beta\right|
 \le 10\epsilon .
\]
In particular \(\cos\alpha=\cos\beta\) is impossible,
since \(b<.8\) and \(\sin\alpha\ge 2/n\).
Otherwise the cosine difference is at least \(2/n^2\)
in magnitude by the half-angle factorization.
Thus \(\cos(2X+\alpha)\) lies within \(5n^2\epsilon\)
of a common value. On each monotone half of the circle
the grid values spaced by \(2\pi/n\) differ by at
least \(2\sin^2(\pi/n)\). There are at most two
possible starts for each nonzero difference modulo n,
using \(f_{i+n}=-f_i\). With s small positions this
would already imply \(s(s-1)\le2(n-1)\), or at most
4,096. The next step uses the exclusion of equal
cosines to obtain the smaller table.

### Four rows and the norm of a difference

For \(23\le k\le26\), split indices into progressions
modulo \(h=2^{26-k}\), writing \(i=r+hj,\ m=n/h\).
Suppose four positions in one progression were small.
Take their four evaluation rows at frequencies
\(-\ell,-1,1,\ell\). Remove the common column phases
from r. A linear combination of columns with four
coefficients bounded by one, one of modulus one,
has all entries at most \(2\epsilon\) in magnitude
by the cosine relation. Replacing that unit column
and applying Hadamard gives determinant at most
\(32\epsilon\) in magnitude.

Scale each row by \(e^{i\ell j\pi/m}\), permute the
columns and put \(\zeta=e^{2\pi i/m},\ d=(\ell-1)/2\).
Rows now have the form
\[
       (1,U_j,V_j,U_jV_j),\quad
       U_j=\zeta^{dj},\quad V_j=\zeta^{(d+1)j}.
\]
The determinant is an algebraic integer in degree \(m/2\).
Every conjugate has magnitude at most 16 by Hadamard.
Since \(32\epsilon\,16^{m/2-1}<1\) at these four depths,
the absolute norm forces the determinant to be zero.

But the four U values are distinct, and likewise the
four V values. A repeated value would give
\((\ell\pm1)(j-j')=0\bmod 2m\), precisely the excluded
equal-cosine separation. Expanding the zero determinant
then gives equality of the cross-ratios of the U and V
quadruples. This is impossible by taking absolute norms.
For two distinct powers of \(\zeta\),
\[
 \log_2\left|\operatorname{Norm}
   (\zeta^{ta}-\zeta^{tb})\right|
         =2^{v_2(t)}2^{v_2(a-b)} .
\]
Indeed the quotient of powers has order
\(m/2^{v_2(t(a-b))}\), and the dyadic cyclotomic polynomial
of this order has value two at one. The field degree
ratio accounts for the remaining power.

For four distinct indices, the three pairings have
different sums of \(2^{v_2(a-b)}\) for at least two
of the pairings. Translate and divide out all common
powers of two in the differences. In a two-and-two
parity split, pairing like parities strictly increases
the sum over opposite pairings. In a three-and-one
split one pair of the triple has strictly largest
valuation, by the first binary place distinguishing
that triple. Pair it together in the numerator and use
a different pair in the denominator. Thus the log norm
of this cross-ratio is a nonzero common difference
times \(2^{v_2(t)}\). It cannot agree for t equal
to d and \(d+1\), of opposite parity. This contradiction
proves the bound of three positions per class.

### Arithmetic and falsification

The [minor driver](gfn_window_minors.py) checked 151,404
four-row shapes up to translation. It reduced each
signed determinant modulo \(T^{m/2}+1\) and checked
against direct complex evaluation. All 80,736 cases
with distinct U and V coordinates were nonsingular.
Of 70,668 cases with collisions, 19,842 were singular.
An independent prime-researcher checked the first
half of the multiplier range over the field of 65,537
elements. All 40,368 distinct-coordinate cases there
also had nonzero determinant.

For 3,576 choices with \(|b|<.8\), choose
\(b=-\sin(d\pi/n)/\sin(\ell d\pi/n)\). Then the sum
of sines has zeros at \(0,d,n-d\). Each example and
each of 3,576 phase perturbations by \(10^{-14}\)
gave precisely those three near zeros at tolerance
\(10^{-11}\). The local ceiling of three is sharp
for unrestricted phases and amplitudes. This does
not establish such a cancellation on an actual root.
The moment check covered 10,176 ordinary pairs,
232 resonances and 116 half-grid cases. A separate
review found the two-sample identity and the norm
argument, and checked the ordinary-arc calculation.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_window_minors.py
~~~

Two low-priority M4 runs took .75 CPU / .84 wall seconds,
peak RSS 43,302,912 bytes. Independent control .05 CPU /
.07 wall seconds, 15,269,888 bytes. No GPU or cloud.
No timing credit. In particular the result leaves open
adaptive selection of the few exceptional positions and
a common constraint on several large carries.

### Final refinement to test on the same grid

A conjugate determinant is just as small as the first
one. Counting both in the norm halves the required
logarithmic separation. Further, a rival that can
still cancel at the selected first-positive rotations
must nearly maximize its centered amplitude. Use its
projection deficit to bound the distance to the
maximizing signed semicircle and hence the entire
spectrum. Aim for **three** possible small coordinates
starting at k=23 without splitting the grid. Check the
two exceptional relative harmonic pairs (3,5) and (5,3)
by rotating to a specific phase arc. Verify the arc
count with integer progressions at actual n, and the
signed phase formula against direct small evaluations.
Reuse the same definitions of ordinary eligibility,
transported targets and common sets across k. A new
choice of the common set is allowed.

### Three possible exceptions from depth 23

One can strengthen the first four entries of the table
to **3, 3, 3, 3**. Keep at least 50,332 ordinary positions,
selecting a common subset as below. All other entries
and the target sign convention still hold.

First, the absolute norm of the four-row determinant
contains both it and its complex conjugate. For the full
grid \(m=n\) it suffices that
\[
                 (32\epsilon)^2\,16^{n/2-2}<1.
\]
Thus a tail below half the leading amplitude by a
fixed margin before powering suffices already at \(D=n\).

Select the possible rival at the earlier threshold
\(.3179nB\). If \(h\ge100B\), use the weighted
opposite-pair selection \(y<-.17\) even if it was
unnecessary for the previous .32B gap. Convexity
gives a squared rival amplitude at most
\(\max(h^2,R^2-h(.34R-h))\).
On \(100B\le h\le.334R\), the concave function
\(h(.34-h/R)\) exceeds \(32B\) at both ends.
The rival falls at least \(16B\) below R. When
\(h<100B\) and \(|C_\ell|\le R-106B\), its amplitude
is at most \(R-6B\) on any first-positive rotation.
In both cases \(b\le e^{-6/.319}<.06/n\) and all
other competitors have the earlier .265nB bound.
At most one coordinate can be small.

In the remaining case \(h<100B,\ |C_\ell|>R-106B\),
use the .32B selection above except for the two
specified pairs below. In the small-h arc argument
now allow up to 21,201 forbidden points, since the
projection deficit is below 212B. The lower bound
\[
 (1.5/\pi-1/n).73-(.637+9/n)/2-21201/n>.006
\]
still applies. The following bound explains why an
almost maximal rival has a controlled spectrum.

Choose the centered digit box maximizer Q aligned with
\(C_\ell\), each coefficient equal to
\(\pm(B-1)/2\). Its projection deficit relative to C
is at most \(106B\). Thus on positions with absolute
projection cosine at least .005, the sum of absolute
coefficient differences is at most \(106B/.005\).
The remaining positions number at most
\(n\cdot2\arcsin(.005)/\pi+2\), each costing at most B.
Consequently every frequency differs from the
maximizing wave by less than \(.0058nB\) in amplitude
and in complex distance.

For a third frequency j take odd \(1\le t<n\) with
\(t\ell=\pm j\bmod2n\). The signed semicircle formula
gives
\[
 |H_j+\xi^{jr}C_j|/(nB)
 \le \frac1{\pi t}+\frac1{\pi j}+.0058+\frac2n .
\]
Here \(1/\sin x\le1/x+1\) for \(0<x\le\pi/2\),
and \(\sqrt{B+w^2}\le\sqrt B+w\) in the H formula.
Both indices are at least three. Equality of both to
three would force \(\ell=\pm1\bmod 2n\). Except for
\((t,j)=(3,5),(5,3)\), the bound is below .1574,
using \(1/3+1/7>2/5\).

For those two exceptions \(t\ell=2qn+j,\ q=(t-1)/2\)
is the only possibility on the physical grid, by
\(2n\equiv1\bmod 3,5\) and \(0<\ell<n\). Put
\(\gamma=\arg C_\ell+\ell r\pi/n\). Within the
first-positive half choose
\[
       \gamma=\pi+\pi/(2t)+v\bmod 2\pi,\qquad
       .54<v<.66 .
\]
Here \(\arg H_\ell\) differs from \(\pi/(2t)\) by
less than \(10^{-6}\), so \(y<-.78\) and
\(\cos\gamma<-.37\). Since \(B/2\le h<4B\), this
preserves the .32B gap. Split the n consecutive r
by residue modulo t. The starting angles, up to
a common shift, are the multiples \(0,\ldots,t-1\)
of \(\ell\pi/n\). In each progression the step is
\(j\pi/n\). The minimum sweep exceeds the maximum
circular starting gap by more than .12, checked
directly with the integer indices. Some progression
therefore covers the whole desired arc. It contains
at least \(.12n/(j\pi)-2\) sampled points. Fewer
than 600 can be forbidden by the 212B projection
deficit. More than .006n suitable ordinary points remain.

The maximizing wave has central angle within
\(\pi/(2n)\) of \(\gamma\) after rotation. Its
j component has angle \(t\gamma+(t-1)\pi/2\)
within \(t\pi/(2n)\), since \(\sin(t\pi/2)\) supplies
the sign in the geometric sum. Relative to \(H_j\)
this is \(tv\bmod2\pi\) within \(10^{-5}\), with
negative cosine throughout. Hence the shifted amplitude
in units nB is at most
\(\sqrt{.107^2+.064^2}+.0058<.131\).
This treats the only exceptional pair that can occur
at the given \(\ell\).

All the remaining amplitudes are now below .1574nB.
Use \((.1574/.318)^{100}<2^{-101}\), so in the
full-grid norm test take \(\epsilon=2^{32-1.01D}\).
At \(D\ge n\) this contradicts a nonzero determinant
with four small coordinates. The earlier three-zero
control illustrates the limitation of a bound using
unrestricted phases. It remains open whether the
actual coefficient phases and integral carries rule
out the last three positions.

The [extended run](gfn_window_minors.py) passed both
physical arc checks and 944 direct signed harmonics.
The additional M4 invocation took .38 CPU and .48
wall seconds, giving 1.13 CPU and 1.32 wall seconds
over all three runs, peak RSS 43,368,448 bytes.
The independent researcher supplied the concentration
and phase selection refinement. No campaign credit.
