# Searching the adjacent-coordinate endpoint by short polynomials

Let \(p=2h+3\ge5\), \(N=2^p-1\), and \(R=\sqrt N\).
The [ternary path identities](../folded-ternary/proof.md) turn
\(|x+z|=1\) into
\[
 w^2+6y^2=N,\qquad w,y>0,\qquad w=|x-z|.
\]
Each positive representation retrieves one half-word. In fact both
coordinates are odd, and there is one choice of sign for \(w\) making
\((1+w)/2\) even and \((1-w)/2\) odd. The two words for the absolute
triple exchange the sum and difference. The primitive count requires
\(\gcd(w,y)=1\), and its parity is the primality bit.

We can recover all these representations in
\(O(N^{1/4}\operatorname{polylog}N)\) bit operations. This avoids
enumerating \(2^h\) words. The method uses lattice reduction to produce a
polynomial that vanishes at every integral point on a short arc. It
also supplies a checkable certificate for skipping an arc with no
integral points. The [implementation](check.py) uses degree two, with
the smaller asymptotic gain for that fixed degree described below.

## An integer certificate on a short arc

Use the two charts
\[
 a x^2+b y^2=N,\qquad ax^2\le N/2,\qquad
 (a,b)=(1,6)\ \text{or}\ (6,1).
\]
Within this section \(x,y\) denote the chart coordinates. Swapping the
second chart back gives the original \(w,y\). These charts cover the
positive quadrant. The slope has magnitude at most \(\sqrt{a/b}\), so
a block of \(H\) consecutive values of \(x\) fits inside a rectangle
of side lengths \(O(H)\). Round the vertical range inward using integer
square roots. Discard empty rectangles and check singleton columns
directly. Otherwise take an integer midpoint \(x_0,y_0\) of the box
and bounds \(d_x,d_y\) on the absolute coordinate differences.

Set
\[
 c=ax_0^2+by_0^2,\quad S=ax_0x+by_0y,\quad T=y_0x-x_0y,\quad
 I=N+c-2S.
\]
The ellipse equation gives three useful identities
\[
 I=a(x-x_0)^2+b(y-y_0)^2,\qquad
 4abT^2=4Nc-(N+c-I)^2,\qquad
 (x,y)=\frac{(x_0S+b y_0T,\ y_0S-a x_0T)}{c}.
\]
Consequently \(0\le I\le B_I=ad_x^2+bd_y^2\) and
\(|T|\le B_T=y_0d_x+x_0d_y\).
For degree \(d\ge1\) use the \(n=2d+1\) independent monomials
\[
 1,x,\ldots,x^d,\qquad y,xy,\ldots,x^{d-1}y .
\]
Express each on the conic in the ordered basis
\(1,T,I,TI,I^2,TI^2,\ldots,I^d\), replacing \(S\) and \(T^2\)
by the identities above. This is an invertible change of basis over
the rationals. The affine coordinate change is invertible and both
lists are bases of degree at most \(d\) modulo the conic equation.
Multiply each column \(T^\ell I^j\), \(\ell=0,1\), by
\(B_T^\ell B_I^j\). Call this rational matrix \(M\).

For an integer vector \(v\ne0\), let \(f(x)+yg(x)\) be the corresponding
combination of the original monomials. Whenever
\[
 \boxed{\ \|vM\|_1<1\ },
\]
the combination has absolute value less than one on the arc. It is
integer-valued at integer points, so every such point must be a zero.
All its possible abscissas are therefore roots of
\[
 b f(x)^2-(N-a x^2)g(x)^2.
\]
This polynomial has degree at most \(2d\) and cannot vanish identically.
Otherwise \(N-a x^2\) would be a square up to a constant in the rational
function field, impossible at either simple root. Recover the integer
roots and check the original chart, equation and positivity.

Clearing a common denominator makes the norm test exact. At degree
two the checker uses the row order \(1,x,y,x^2,xy\) and denominator
\(4ab(2c)^2\). It checks the integer transformation returned by FLINT,
then searches the reduced basis for an accepted row. If none is found
it bisects the interval. Correctness only requires the integer
certificate, even if a reduction heuristic misses a short vector.

## How large can a certified arc be?

The following estimate uses a standard LLL reduction with its guaranteed
first-vector bound. The constants are independent of \(d\) and \(N\).
Normalize \(x,y,x_0,y_0\) by \(R\) and \(S,T,I,c\) by \(R^2\).
We have \(1/2\le c/R^2\le 3/2\) since the midpoint stays inside its
chart rectangle. In normalized variables the linear substitutions for
\(x,y\) and the polynomial replacing \(T^2\) have bounded coefficient
sums. Expanding a degree-\(j\) monomial and applying that replacement
at most \(j/2\) times per term bounds its new coefficient sum by
\(C^j\) for an absolute constant \(C\).

Return to the original scales. A degree-\(j\) row receives a factor
\(R^j\). The normalized column weights are at most
\((C' H/R)^{2i+\ell}\) for the column \(I^i T^\ell\), since
\(B_I=O(H^2)\) and \(B_T=O(RH)\). The row degrees total \(d(d+1)\)
and the column exponents total \(dn\). The determinant expansion gives
\[
 |\det M|\le n!\,C^{dn}R^{d(d+1)}(C'H/R)^{dn}.
\]
The LLL guarantee after dividing out the common denominator is
\[
 \|vM\|_1\le \sqrt n\,2^{(n-1)/4}|\det M|^{1/n}
         \le \left(\frac{K H}{R^{d/(2d+1)}}\right)^d
\]
for an absolute \(K\). Here \(\sqrt n(n!)^{1/n}2^{(n-1)/4}\) is
bounded by an absolute constant to the power \(d\). It follows that
a block of width at most \(R^{d/(2d+1)}/(2K)\) always admits the
certificate. Balanced bisection uses
\(O(R^{(d+1)/(2d+1)})\) nodes, including unsuccessful parent nodes.

For fixed \(d=2\) this gives \(O(N^{3/10})\) nodes. For
\(d=\lceil\log_2 R\rceil\) the guaranteed width is of order
\(\sqrt R\), giving \(O(N^{1/4})\) nodes. All ingredients have polynomial
bit cost in \(\log N\) at that degree. For example
\((4ab)^d(2c)^d\) clears denominators, the matrix has dimension
\(O(\log N)\) with \(O((\log N)^2)\)-bit entries, and standard LLL
and rational polynomial factorization run in polynomial bit time.
This is a theoretical choice of degree. At the target \(p=337223773\)
the scale \(N^{1/4}\) alone is about \(2^{84305943.25}\), before
polynomial costs. It does not give a practical search time.

## Checks

The [recorded run](result.json) compared the degree-two method with an
independent scan of odd ordinates at 12 exponents through 35. It also
enumerated every half-word in the cases through \(p=27\), 8,114 words
altogether. The representation sets agreed in all cases. FLINT's
primality predicate matched the parity after the gcd filter.

At \(p=21\) six endpoint representations gave four primitive ones.
At \(p=35\) the search accepted 1,048 arcs and discarded two empty
rectangles, with 1,048 internal splits. There were no representations.
Direct word enumeration there would involve 65,536 words. An arc uses
more arithmetic than a word, so this comparison is a count of subproblems.

Run from the parent directory with Python 3.12 and python-flint.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B ternary-path/check.py
