# How many trial divisors can a polynomial rule out?

The [shared lattice](proth_eta_quarter.md) needs **at least
83,048,210 seed bits** to pass its strict norm test on every prescribed
block. The sufficient bound at degree 12,885 is just 9,682 bits higher.
The lower bound applies at every degree, even with integer translations
inside the prescribed padding.

Subdividing into tight regions can defeat that test's lower bound.
A second argument below handles the actual extraction step. For one
eligible input it takes **more than \(2^{83048175}\)** distinct nonzero
polynomial restrictions of practical degree to cover even one interval
of trial divisors by this method. This counts proportional restrictions
only once and permits separate thresholds for every trial. It leaves
open calculating the combined parity without covering trial divisors.

[Exact checks](proth_eta_capacity.py) · [Related sharing bounds](proth_eta_sharing.md)

## One block that every seed visits

Use \(m=332192807,\ W=2^m,\ L=3\cdot2^{26},\ B=2^r>L,\ M=W/B\).
For an odd seed \(0<x<B\) let \(z=x^{-1}\bmod B\) and
\(k=(xz-1)/B\). The congruence comes from
\[
 a=x+Bj,\quad b=z+By,\quad ab=1+Wh,\quad
 F=k+zj+xy+Bjy=Mh.
\]
For \(r\le83048209\), take \(S=B/4\) in the dyadic schedule.
Then \(B^4\le8LW/3\), so \(S^2<LM/B\) and
\((x+BS)^2<(B+B^2/4)^2<(L-1)W\). The prescribed scales are
\[
 J=4S=B,\qquad Y=2\max(2,\lceil LM/(BS)\rceil)\ge3B .
\]
Allow centers \(|j_0|\le 2S,\ |y_0|\le Y/2\). Write the polynomial
in \(j-j_0,y-y_0\). Recenter the second variable at zero with scale
\(V=Y/2\). The binomial theorem shows the weighted coefficient 1-norm
can only decrease. With \(u=j-j_0,\ X=x+Bj_0,\ K=k+zj_0\) we have
\[
 F=K+zu+Xy+Buy,\qquad Xz-BK=1.
\]
In these coordinates define
\[
 \|P\|=\sum |P_{il}|J^iV^l,\qquad
 P^*=(X+Bu)^q P\left(u,\frac{Mh-K-zu}{X+Bu}\right),
 \quad q=\deg_y P .
\]
Write \(\nu(P)\) for the minimum 2-adic valuation of the coefficients
of \(P^*\). Integer translations preserve it by invertibility and the
binomial theorem. Cancelling an extra power of \(X+Bu\) preserves it
too, since this factor has odd constant term.

Suppose a nonzero integer \(P\) passes \(\|P\|<2^{\nu(P)}\).
First restrict to \(F=0\). The coefficients of \(P^*(u,0)\) are all
divisible by \(D=2^{\nu(P)}\). The opposite substitution solving for
\(u\) gives the same divisibility. Indeed, modulo \(D\), both
\(X+Bu\) and \(z+By\) are polynomial units by the finite geometric
series, and the substitutions are inverse. This equivalence is used
only on the restriction.

For bidegree \((p,q)\) with \(q\ge p\) and \(q>0\), evaluate at the pole.
Since \(Xz-BK=1\), the integer
\[
 B^{p+q}P^*(-X/B,0)=\sum_i(-X)^i B^{p-i}P_{iq}
\]
is divisible by \(D\). Its absolute value is at most
\(B^p\|P\|/V^q<D\), using \(|X|\le BJ,\ V\ge B\). Thus the leading
coefficient in \(y\) has the form \((X+Bu)C(u)\) over the integers
by primitivity. Subtract \(F C(u)y^{q-1}\). This reduces the degree
in \(y\), preserves the restriction, and decreases the norm because
\[
 V(BJ-|X|)>zJ+|K|.
\]
For \(p>q\) interchange the variables, using \(J\ge B\) and
\(J(BV-z)>|X|V+|K|\). Both inequalities follow from
\[
 BJV-|X|V-zJ-|K|>0.4BJV\ge1.6LM
\]
since \(|X|,|K|\le B(1+J/2)\) and \(J,V\ge64\).
When clearing degrees drop the removed factors are units modulo \(D\).
A remaining constant has to be zero. This descent proves \(P=FQ\).

Return to the full substitution. Coefficient valuations add on products
by reduction modulo two after removing the content. In particular
\(\nu(F)=\log_2 M\), and the last norm bound gives
\(\|FQ\|\ge M\|Q\|\). Now \(Q\) passes the same strict test with
lower degree. Infinite descent proves the assertion.

### Two ways to evade a weaker argument

* The area inequality \(JY\ge B^2\) alone is insufficient. For
  \(r=83048202,\ x=z=1,\ S=1\), we have \(M=B^3/2,\ J=4,\ Y=LB^2\).
  The polynomial \(y+j-Bj^2+B^2j^3\) clears to \(Mh+B^3j^4\)
  and has norm \(Y+4+16B+64B^2<M\). This unbalanced block is empty.
* In a tiny box centered at \(a_0,b_0\), a nearest label \(h_0\)
  can give \(\|F-Mh_0\|<M\) when the variation costs less than
  \(M/2\). That polynomial vanishes identically on the curve for
  \(h_0\). It cannot extract roots there. A separate nonzero
  restriction is needed on that curve.

## A bound after arbitrary subdivision

Fix just one odd \(n=1+Wh\). Put \(U=n^{1/4}\) and consider odd
integer trials \(a\) in
\[
 I=[\sqrt n/2,3\sqrt n/4],\qquad H=|I|=\sqrt n/4,\qquad b=n/a.
\]
Even a trial that does not divide \(n\) defines this rational point.
For a polynomial in the local coordinates, substitute the rational
point exactly. This gives a Laurent polynomial in \(a\) with dyadic
coefficients, since coordinate denominators are powers of two.
The same holds in \(b\). A nonzero restriction used with a real upper
bound below \(2^\nu\) and a 2-adic valuation at least \(\nu\) obeys
\[
 |f(a)|<2^{v_2(f(a))}
\]
or vanishes. The lattice certificate guarantees the valuation for all
these trials in its seed, because \(a\) is odd. The following count
even allows the best separate such comparison at every trial.

Choose \(z=a\) or \(z=b\) so the largest positive exponent \(u\) is
at least the magnitude \(v\) of the most negative one, clamping both
ends at zero. Write the restriction as \(c_0 z^{-v} g(z)\) for a
primitive integer polynomial \(g\) of degree \(d=u+v\) and dyadic
scalar \(c_0\). The coefficients in the chosen orientation give this
normalization directly. Since \(|c_0|\ge2^{v_2(c_0)}\), the union
over all proportional restrictions is contained in the set
\[
 g(z)=0\quad\text{or}\quad |g(z)|<z^v 2^{v_2(g(z))}.                 \tag{1}
\]
Here \(z\) is a 2-adic unit. Nonzero constants cannot pass.
For \(d>0\), write \(R=\lceil\log_2 H\rceil,\ K=\lceil\log_2 U\rceil\).
The number of trials in (1) is at most
\[
 \boxed{2d+(R+1)(R+K+2+8U)}.                                      \tag{2}
\]
The proof uses roots as a counting argument. It requires no root
calculations at prize size.

### Counting simultaneous real and 2-adic approximations

Set \(\rho=1\) in the forward direction and \(16/9\) in the reverse
direction. In the reverse direction
\(|b-b'|=n|a-a'|/(aa')\ge(16/9)|a-a'|\), while the valuation of the
difference stays the same. In both cases \(z^{v/d}\le\rho U\)
since \(v\le d/2\) and \(b\le2\sqrt n\).

Let \(\alpha_i\) be the complex roots and \(\beta_j\) the roots in an
algebraic closure of the 2-adics, with multiplicities. Discard trials
within real distance \(<\rho/2\) of any \(\alpha_i\), and trials with
\(v_2(z-\beta_j)>R\) for any \(j\). Each root discards at most one
trial by the two spacing properties. This also handles all zeros.

For a remaining trial put
\(t_j=\max(0,\lceil v_2(z-\beta_j)\rceil)\le R\).
Factor \(g\) over the two fields. Its integer leading coefficient \(c\)
satisfies \(\log_2|c|\ge v_2(c)\), so (1) implies
\[
 \frac1d\sum_i\log_2|z-\alpha_i| <
 \log_2(\rho U)+\frac1d\sum_j t_j .
\]
For every \(i,j\), count the integers \(s\ge0\) satisfying
\[
 |z-\alpha_i| < 2\rho U\,2^{t_j-s}.
\]
Their number is at least \(1+\log_2(\rho U)+t_j-\log_2|z-\alpha_i|\).
Summing gives more than \(d^2\) incidences per trial.

Conversely fix \(i,j,t,s\). For \(t=t_j>0\), the trials satisfy
\(v_2(z-\beta_j)>t-1\), hence all lie in one residue class modulo
\(2^t\) by the ultrametric inequality and integrality of the pairwise
valuations. At \(t=0\) this is automatic. Their real span in \(a\)
is at most \(4U\,2^{t-s}\), so there are at most \(1+4U\,2^{-s}\)
trials. The real exclusion ensures \(s<R+K+2\).
Sum over \(s,t\), cancel \(d^2\), and restore the discarded trials
to obtain (2).

### Why the logarithm appears

At \(h=2\), put \(Q=2^{(m+1)/2},\ V=\sqrt Q\), so \(n=Q^2+1\).
The integral expression \(25a-30(Q+1)+9b\), multiplied by \(a\), gives
\[
 g(a)=(5a-3(Q+1))^2-18Q .
\]
Take \(3\le k\le\log_2 V-2\) and \(0<w<V/4\) in the single odd
class modulo 10 making \(a=(3(Q+1)+2^k w)/5\) integral. Then \(a\)
is odd in \(I\), \(v_2(g(a))=2k\), and
\[
 |g(a)|/4^k\le V^2/16+18Q/64<a.
\]
Each pair gives a different trial by the oddness of \(w\). This gives
order \(U\log U\) trials satisfying the pointwise test at degree two.
The first label was already factored. These trials illustrate the size
of the necessary inequality, independently of whether they divide \(n\).

### Prize size and scope

For label 67,108,855 the multiplier is 201,326,567. It passed the
[31-bit sieve](proth_eta_band31.md). Then
\(U>(3/2)2^{83048208},\ K=83048209,\ R=166096416\).
Even allowing \(d\le U/8\), (2) is below \(9U(R+2)\), while
\(I\) contains at least \(U^2/8-1>4U^2/33\) odd integers.
The ratio is greater than \(2^{83048175}\). For every label, including
the smallest, \(U>2^{83048202}\) gives a ratio above \(2^{83048168}\).

This is a lower bound on **distinct specialized relations in a full
trial cover**. It permits arbitrary translated boxes and sharing across
seeds. It does not apply to a method that skips most trials by another
argument, counts the answer implicitly, only tests actual divisor
points for divisibility of the polynomial, or evaluates primality
directly. A polynomial identically zero after specialization requires a
different extraction step. The bound concerns its nonzero replacements.

The replay checks 672 polynomial products on balanced blocks and five
skew counterexamples. In both orientations on nine small inputs, 6,629
of 39,720 trial and polynomial combinations met (1). The incidence
counts passed in all 24,800 occupied cells. The integral example above
also passed at 2,007 distinct small test cases.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_capacity.py
~~~
