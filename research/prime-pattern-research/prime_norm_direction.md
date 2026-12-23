# Short directions for the odd conic

Use the [curved graph](prime_norm_curved.md) in its **raw**
offsets \(0\le u<J,\ 0\le v<K=J/4\), with \(J=2^{w-q-640}\).
Write
\[
 w=111070072,\qquad h=q-2,\qquad T=2^h,\qquad
 S=Tz,\qquad D=2^{w+r-2q-1}.
\]
Here \(S\) is the modulus of the chosen linear condition,
leaving modulus \(D\) in the residual equation. The main
case is \(q=41690024,\ r=14000000\). The odd squarefree
wheel has \(2^{55025889}<z<2^{55025891}\), with 2,252,760
prime factors, all at least five, and \(z/\varphi(z)<29/3\).
See the [wheel census and conic sampler](prime_norm_wheel_sampler.md).

Fix the slope, slot and first label \(N\) of a complete block.
The odd draw is uniform on \(4x^2+3y^2=N\bmod z\), with \(N\)
a unit. For the comparison with uniform coarse classes, draw
the dyadic conic independently as in the same sampler. The
two difference lattices are
\[
 \Gamma=\{(a,b):xa+3yb=0\bmod z\},\qquad
 \Lambda=\{(a,b):xa+3yb=0\bmod S\}.
\]
Their determinants are \(z,S\) respectively. At each odd
prime at least one derivative is a unit, and both dyadic
coefficients are odd. The tile translation and forced low
offset in the second coordinate leave these coefficients
unchanged modulo \(S\), since \(S\mid 2^qW\).
Every target class changes at most the affine translate.
The estimates below hold for each prescribed class, hence for
any distribution of passing guard classes independent of the
coarse draw. No uniformity of witnesses conditional on success
is assumed.

## The odd minimum

Write \(\lambda_\infty\) for the least nonzero sup norm. For
\(X=\sqrt z\,2^{-s}\) and \(256\le s\le500\), we have
\[
 \Pr(\lambda_\infty(\Gamma)\le X)<2^{211-7s/4}.               \tag{1}
\]
In particular the failure probability is below \(2^{-660}\)
at \(s=500\) and below \(2^{-237}\) at \(s=256\).

To prove this, write a shortest vector as \(t v\), where
\(t>0\) and \(v\) has coprime integer coordinates. Necessarily
\(t\mid z\), since replacing \(t\) by \(\gcd(t,z)\) preserves
membership. For each \(t\mid z,\ t\le X\) put
\(z'=z/t,\ R=X/t\). The vector \(v\) must have sup norm at
most \(R\) and satisfy the relation modulo \(z'\).
Since \(1\le R^2<z'\), use successive prime factors of \(z'\)
in any fixed order to form a prefix \(d\) with
\(d\le R^2<dp\), where \(p\) is the next prime. Put \(l=z'/d\).

Condition on the conic point modulo \(d\). The kernel there
has determinant \(d\). Inside the centered square of radius
\(R\), it contains at most \(9R^2/d\) primitive integer
vectors. In rank one there are at most two, counting signs.
In rank two take the convex hull of the lattice points in
the square. It contains the origin in its interior by central
symmetry. Pick's theorem in kernel coordinates bounds the
number of nonzero points by twice its area divided by \(d\),
at most \(8R^2/d\).

At every remaining prime \(p'\mid l\), a primitive integer
vector gives a nonzero linear form over the residue field.
Its zero line meets the unit conic in at most two points,
including when either coordinate vanishes. The conic has
\(p'-\chi_{-3}(p')\) points. Independence across the primes
therefore bounds each conditional probability by
\((29/3)2^{\omega(l)}/l\), where \(\omega\) counts distinct
prime factors. The first prime beyond the prefix costs
only its factor of two. Indeed \(l/p<z'/R^2\), and at most
128 odd primes are below 256, so
\[
 2^{\omega(l)}\le 2^{129}(z'/R^2)^{1/8}.
\]
Multiplying by the number of vectors gives at most
\(87\cdot 2^{129}(X^2/(tz))^{7/8}\) for this \(t\).
The remaining sum costs
\[
 \sum_{t\mid z} t^{-7/8}
 \le \exp\left(\sum_{i=1}^{2252760} i^{-7/8}\right)
 <\exp(8\cdot2252760^{1/8})<2^{75}.
\]
This proves (1), including vectors with a common divisor at
any subset of the wheel primes.

## Constructing the direction

Set \(d_y=\gcd(3y,z)\). A starting basis of \(\Gamma\) is
\[
 (0,z/d_y),\qquad
 (d_y,-x(3y/d_y)^{-1}\bmod z/d_y).
\]
Use zero for the second component when the modulus is one.
Indeed the first coordinate of every kernel vector is
divisible by \(d_y\) because \(\gcd(x,d_y)=1\).
This construction also works when \(x\) vanishes at other
wheel primes.

Apply planar Gauss reduction to give \(b_1,b_2\) of increasing
Euclidean length with
\(2|\langle b_1,b_2\rangle|\le\|b_1\|_2^2\).
Subtract the nearest integer multiple of the shorter vector
from the longer one, exchanging them when the new vector is
shorter. Every exchange decreases the squared length of the
shorter vector. The final angle has sine at least
\(\sqrt3/2\). Outside the exception in (1),
\[
 \|b_2\|_2\le\frac{2z}{\sqrt3\|b_1\|_2}
                  <2^{s+1}\sqrt z.
\]
The determinant is odd. Exactly one of \(b_1,b_2,b_1+b_2\)
has both components odd. Choose it as \(H\). It is primitive
in \(\Gamma\), since its coordinates in this basis are
\((1,0),(0,1)\) or \((1,1)\). One of the two original
vectors can serve as its complement \(B\), with a sign
chosen so \(\det(H,B)=z\). We have
\[
 2^{-s}\sqrt z<\|H\|_\infty<2^{s+2}\sqrt z.                 \tag{2}
\]
Primitivity here permits a common divisor in the original
coordinate pair. It is primitivity in the lattice that
gives the row basis. Once the dyadic slope is chosen so
\(xH_1+3yH_2=0\bmod T\), the value \(xB_1+3yB_2\) is odd
by independence of the two vectors modulo two. Hence
\((H,TB)\) is a basis of \(\Lambda\).

At the main parameters and \(s=500\), (2) gives
\[
 \frac{K\|H\|_\infty}{S}>2^{175938},\qquad
 \frac{K}{D\|H\|_\infty}>2^{175935}.
\]
For \(q=41777993,\ r=14263908\), use \(s=256\). The two
ratios then exceed \(2^{244}\) and \(2^{240}\) respectively.
These are geometric margins for the deliberately aligned
draw. Check (2) directly and redraw the odd conic point on
failure. By (1) the expected number of independent draws is
at most \(1/(1-2^{211-7s/4})\).

## Uniform coarse classes require many sections

For comparison take the main parameters and an independent
uniform dyadic draw. Put \(Y=2^{-256}\sqrt S\). Then
\[
 \Pr(\lambda_\infty(\Lambda)\le Y)<2^{-506}.                \tag{3}
\]
First impose \(\lambda_\infty(\Gamma)>X\) with \(s=500\).
The odd kernel has at most \(8U^2/z+2U/X\) nonzero points
of sup norm at most \(U\). The rank-two estimate follows
from Pick's theorem as above. In rank one the spacing is
greater than \(X\).

For a nonzero difference of sup norm at most \(Y\), extract
the largest common power \(2^j\) of its coordinates. The
reduced vector remains in \(\Gamma\). Since \(Y/T<X\),
we have \(j<h\). A reduced vector with one even and one odd
coordinate cannot meet the dyadic equation. With two odd
coordinates it prescribes one odd ratio \(x/y\bmod 2^{h-j}\).
That ratio is uniform by the dyadic conic sampler. Summing
the probabilities conditional on the odd draw gives
\[
 \sum_{j=0}^{h-1}\frac{2^{j+1}}T
       \left(\frac{8Y^2}{4^jz}+\frac{2Y}{2^jX}\right)
 \le \frac{32Y^2}{S}+\frac{4hY}{TX}.
\]
The first term is \(2^{-507}\), and the second equals
\(4h\,2^{244}/\sqrt T\). Adding the odd exception proves (3).

On the event \(\lambda_\infty(\Lambda)>Y\), **every affine
translate** in the \(J\)-by-\(K\) rectangle requires more
than \(2^{21021191}\) lines to cover its lattice points.
To see this, apply the reduced-basis bound to \(\Lambda\)
with determinant \(S\). A centered fundamental parallelogram
lies in the square of radius \(\rho=2S/Y\). Translating
these cells to the points of the coset inside the rectangle
covers its interior inset by \(\rho\) on every side. Thus
the rectangle contains at least
\((J-2\rho)(K-2\rho)/S>JK/(2S)\) points. On each line
the spacing in sup norm exceeds \(Y\), so even allowing
independently chosen directions each line contains at most
\(1+J/Y<2J/Y\) points. Their ratio exceeds
\[
             \frac{KY}{4S}=\frac{K}{2^{258}\sqrt S}
                    >2^{21021191}.
\]
Conversely there is a nonzero lattice vector of sup norm
at most \(\sqrt S\), by pigeonholing the integer square
from zero through \(\lfloor\sqrt S\rfloor\) into the \(S\)
cosets. Take a primitive lattice vector in its direction.
Parallel lines through lattice points have integer row
index given by the determinant with this vector divided
by \(S\), measured from any point in the translate.
At most \(1+(J+K)/\sqrt S<2^{21021453}\) such rows meet
the rectangle.

The comparison counts sections of the whole linear
congruence before the remaining modular quadratic test.
It leaves open algorithms that aggregate many rows or
select a row directly.
