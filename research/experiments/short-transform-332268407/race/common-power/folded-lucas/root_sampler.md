# When does changing the root challenge help?

A high-success signed-root solver using few field operations forces a
rational sampler into a special form. With bounded coefficient heights,
either **all the draws reduce to one scalar square class** away from
zeros and poles, or a polynomial in the multiplier \(k\) lists the
only places where such success is possible. The coefficient test can
eliminate a candidate only with an independent guarantee that every
prime would meet the solver's success target. The example below shows
why that guarantee matters. [Exact replay](root_sampler.py)

## Success bound at a fixed prime

Choose \(X\) uniformly from \(M\) distinct elements of \(\mathbb F_p\).
For fixed nonzero polynomials \(F,G\) of degrees at most \(D\), ask for
\(r^2=\pm F(X)/G(X)\). Count poles as failures. Allow initial registers
with a common denominator and all degrees at most \(L\). For \(X\)
and constants alone take \(L=1\). Giving both \(X\) and \(F/G\) for
free allows \(L=D+1\) using numerators \(XG,F\) over \(G\).

Grant arbitrary preprocessing independent of \(X\), free affine
combinations with fixed field coefficients, \(q\) products or inversions
per path, and \(t\) adaptive binary replies about \(X\) of any kind.
Once the replies are fixed, all coefficients and the program on that
path are fixed. Internal random coins can be conditioned on. Other
operations on the bits of \(X\) would require their own analysis.

For live registers \(N_j/H\), a product uses denominator \(H^2\),
old numerators \(HN_j\) and new numerator \(N_iN_l\).
Inverting \(N_i/H\) uses denominator \(HN_i\), old numerators
\(N_iN_j\) and new numerator \(H^2\). Inversion requires \(N_i\ne0\)
at that input. Thus every valid leaf returns \(U/V\) with both
degrees at most \(2^qL\) and \(V(X)\ne0\).

Unless \(FG\) is a scalar times a polynomial square, neither
\(GU^2-FV^2\) nor \(GU^2+FV^2\) vanishes identically. Indeed an
identity makes \(\pm FG=(GU/V)^2\), and a rational function whose
square is polynomial has constant reduced denominator. Counting roots,
both signs and at most \(2^t\) leaves gives
\[
              \Pr(\text{success})\le
              2^{t+1}(2^{q+1}L+D)/M .
\]

In the [full-width trial](root_budget.md#one-shared-full-width-challenge-without-grh)
on \(p=k2^m-1,\ m=332192808\), give away all bits of the shared word
except one contiguous window of \(w=m+30\) bits. Conditional on those
other bits, the target is affine in this window with nonzero slope.
Here \(M=2^w<p\), \(L=D=1\). Success is below \(2^{-135}\) for
\(q+t\le332192700\). Reaching 95% requires \(q+t\ge332192836\)
in this model. This counts arithmetic and information, with no
assumed conversion to runtime.

## A short list from bounded heights

Use fixed integer coefficient polynomials in \(k\), after substituting
\(2^m=k^{-1}\bmod n\) and clearing any common unit denominator in
\(F,G\). Write
\[
 FG=\sum_{j=0}^{2d}h_j(k)X^{2d-j},\qquad c=h_0\ne0,\quad
 \deg_k h_j\le e,\quad |h_j(k)|<2^B,\quad 2d(B+3)<m+30.
\]
Assume \(d\ge1\). The height bounds apply throughout the candidate
range. At most \(e\) integer multipliers have \(c(k)=0\) and need
a separate degree check. Other specializations preserve degree at
any candidate prime by the height bound. Odd degree already
precludes the scalar-square case.

Set
\[
 V_j=(4c)^j[z^j]\sqrt{1+\sum_{i=1}^{2d}(h_i/c)z^i}
\]
using constant term one. For \(1\le l\le j\), the term for each
composition \(i_1+\cdots+i_l=j\) is
\(4^j\binom{1/2}{l} c^{j-l}h_{i_1}\cdots h_{i_l}\).
It is integral since \(4^l\binom{1/2}{l}\) equals
\((-1)^{l-1}2\) times the \((l-1)\)-st Catalan number.
Each term has degree in \(k\) at most \(ej\). There are \(2^{j-1}\)
compositions and \(|\binom{1/2}{l}|\le1\), so
\[
 V_j\in\mathbb Z[k],\qquad \deg V_j\le ej,\qquad
 |V_j(k)|<2^{(B+3)j}\quad(1\le j\le 2d).
\]

At a scalar-square specialization the normalized monic polynomial
has a monic square root of degree \(d\). Its reversed coefficients
are uniquely determined by comparing squares, since 2 is invertible.
Thus \(V_{d+1},\ldots,V_{2d}\) vanish modulo the prime. By the height
bound each corresponding integer must be zero.

* If any of these polynomials is nonzero, the gcd of the nonzero
  ones gives at most \(2de\) possible multipliers besides degree drops.
* If all vanish identically, the first \(d+1\) terms give a polynomial
  \(R\) with \(FG=cR^2\) over \(\mathbb Q(k)\). Squaring agrees through
  degree \(2d\), which accounts for every coefficient. The identity
  specializes modulo composites wherever \(2c\) is a unit. At inputs
  where \(R,G\) are units, multiplying or dividing by \(R/G\) converts
  between roots of \(\pm c\) and \(\pm F/G\). A proper nonunit gcd
  itself exposes a factor.

## Exact checks

Take \(F=k[(X^2+(k-3)X+2)^2+(k-5)(k-11)X]\), \(G=1\).
The replay obtains \(V_3=32k^3(k-5)(k-11)\) and
\(V_4=-128k^4(k-3)(k-5)(k-11)\). For the prize range \(B=93\)
suffices. The deliberately chosen exceptions 5 and 11 are outside
that range. At \(m=148\), among \(k=5,11,\ldots,95\), independent
modular coefficient comparisons select exactly 5 and 11. The known
root of \(k\) is \(k2^{m/2}\), and all 256 sample roots verify there.
The first candidate is prime, the second is divisible by 5, and
\(29\cdot2^{148}-1\) is a prime missed by this rule.

A separate two-path calculation at \(p=1279\) selects \(\gamma=3\)
or \(-3\) by parity and returns \(1/(X^2/(X+1)-\gamma)\).
The common-denominator representation agrees with direct evaluation
on all 1,278 valid inputs. Exactly two square to \(\pm X\).

    nice -n 19 rtk uv run --offline --no-project --with python-flint --python 3.12 python -B root_sampler.py
