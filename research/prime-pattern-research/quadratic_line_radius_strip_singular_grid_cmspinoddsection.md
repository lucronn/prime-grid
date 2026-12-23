# Joint binary sections at one prescribed start

## Protocol · 2026-12-19

Dissect both indices of the [raw product](quadratic_line_radius_strip_singular_grid_cmspinoddraw.md)
after orienting each sign orbit by a residue at four. Predict that
one low pair determines its partner. Test whether the translated
products are all equal, cancel, or span a small binary space at
the fixed input. Keep the actual low bits of both targets, the
shifts of both indices, the physical wrap and the truncation at
the requested first index. Count distinct leading monomials of
integer series to bound rank. A count of local solutions alone
would leave this question open.

Compare the local matching with complete tuples through modulus
32, and integer sections with the positive-sign convolution through
first index 256 and then 512. Drop each carry separately as a
control. Test the dual congruences for the centered count on the
first three boxes and the leading terms in disjoint larger boxes.
Reject an identity on a discrepancy. Use one low-priority core.

The translated products at the cut below span a space of dimension
**greater than \(2^{108028788}\)** over \(\mathbb F_2\), even after
retaining the prescribed low 111,490,646 bits of the second index.
This concerns the branch polynomials with their remaining indices
free. A final coefficient of their sum is only one bit. A rank
bound on the individual polynomials cannot price a method acting
on that sum directly.

## A matching and both shifts

Write
\[
 Q=a^2+5b^2+2c^2+10d^2,\qquad H=ac+5bd .
\]
Use targets \(Q_*=4y\), \(H_*\bmod 2^k\) odd. In each term of
the raw product choose the signs giving \(a=b=1\bmod4\) in place
of \(a,b>0\). Changing a whole pair's sign preserves both indices.
For \(m=2^r,\ r\ge2\), the single-factor map
\[
 (a,c)\bmod m\longmapsto
    (a^2+2c^2\bmod 2m,\ ac\bmod m)
\]
is a bijection from \(a=1\bmod4\) onto the pairs \((j,z)\)
with \(j=1+2z^2\bmod8\). For fixed \(z\), put \(t=a^2\bmod 2m\).
Squaring is bijective here onto \(t=1\bmod8\). Indeed for two
allowed roots their sum has valuation one, so equal squares give
equal roots modulo \(m\), and the two sets have the same size.
The first index becomes \(t+2z^2/t\bmod 2m\). A difference of
these values is the difference of the inputs times an odd unit.
Thus this last map is also bijective to the indicated class.

Write \(Q_0=Q_*\bmod 2m,\ H_0=H_*\bmod m\) with least
nonnegative representatives. Given \((j,z)\) the other pair
must map to \(((Q_0-j)/5,(H_0-z)/5)\) in the same respective
moduli. The target class condition holds because \(Q_0=0\bmod8\)
and \(H_0\) is odd. Thus there are exactly \(m^2/4\) matched
quadruples and each has four children at the next cut. Indeed
the first pair has four lifts and the match reduces compatibly.

For each matched quadruple \(\rho=(a,b,c,d)\) use representatives
in \([-m/2,m/2)\). Put \(A=(Q(\rho)-Q_0)/(2m)\) and
\(B=(H(\rho)-H_0)/m\). Define
\[
 L_{a,c}(q,X)=\sum_{u,v\in\mathbb Z}
  q^{au+2cv+(m/2)(u^2+2v^2)}X^{cu+av+muv}.
\]
Centering makes every first exponent nonnegative. The exact
joint section is the sum of
\[
 \boxed{q^A X^B L_{a,c}(q,X)L_{b,d}(q^5,X^5)}                 \tag{1}
\]
over these matches. Substitute \((a+mu,c+mv)\) and the other
pair to verify both carries. Work through first index
\((Q_*-Q_0)/(2m)\) with \(X^{2^k/m}=1\). The requested index
in the second variable is \((H_*-H_0)/m\bmod 2^k/m\).
The formula holds with integer coefficients before reduction.

## Centered terms with the extra fixed bits

Use the [55M starts](quadratic_line_radius_strip_singular_grid_cmspinoddmaskprice.md)
and set
\[
 \begin{gathered}
 K=166490646,\quad h=55745323,\quad D=2^h,\qquad
 r=83245305,\quad m=2^r=DT,\quad T=2^{27499982}.
 \end{gathered}
\]
At every scheduled physical depth \(k>166490620\),
\(Q_*=4y\) is divisible by \(4D\), while
\(H_*=1+D^2/2\bmod D^2\). Indeed the multiplier of \(D^2/2\)
is \(27+90v+i2^{W-a_{\rm lag}}\), odd. In particular the
matching at \(m\) uses \(H_0=1\) and **the actual** \(Q_0\),
which can be nonzero. In each polynomial (1) now retain only
second exponents congruent to \((H_*-1)/m\bmod D^2/m\).

Count centered \(\rho\) satisfying
\[
         Q(\rho)=Q_*\bmod 2m,\qquad H(\rho)=H_*\bmod D^2 .
\]
There are
\[
              \frac{D T^3}{4}(1+\epsilon),\qquad
                |\epsilon|<2^{-26754506}.                     \tag{2}
\]
To prove this write \(\rho=z+Dt\), taking \(z\bmod D\) among
the \(D^2/4\) matches at \(D\), and giving each coordinate of
\(t\) a consecutive interval of length \(T\). With
\(z=(a,b,c,d)\), put
\[
             g=(c,5d,a,5b),\qquad f=(a,5b,2c,10d).
\]
The remaining equations are linear,
\[
   g\cdot t=(H_*-H(z))/D\bmod D,\qquad
   f\cdot t=(Q_*-Q(z))/(2D)\bmod T .
\]
The quadratic terms disappear since \(T\mid D/2\).
In finite Fourier inversion the zero frequency gives
\((D^2/4)T^4/(DT)\). To bound the rest divide each interval
sum by \(T\) and average its absolute product over \(z\).

At a nonzero frequency \((l,e)\bmod(D,T)\) write
\[
 s=\gcd(l,eD/T,D),\quad p=D/s,\quad
 j=l/s,\quad w=eD/(Ts),\quad \eta=jg+wf\bmod p.
\]
Here \(p\) is a power of two. At least one coordinate of
\(\eta\) is odd by the independence of \(g,f\) modulo two.
When \(p\le T\) a full period kills the term. Otherwise \(j\)
is odd, \(w=0\bmod L\) with \(L=p/T\ge2\), and \(\eta_3\)
is odd.

Apply the same two forms to
\(z'=(\eta_3,\eta_4/5,\eta_1,\eta_2/5)\bmod p\).
On the two components \(a+c\sqrt2,\ b+d\sqrt2\) the map is
multiplication by \(j+w\sqrt2\). Since \(Q(z)=0\bmod D\) and
\(H(z)=1\bmod D\), squaring gives
\[
        Q(z')=8jw\bmod p,\qquad H(z')=j^2+2w^2\bmod p.         \tag{3}
\]
In particular \(Q(z')=0\bmod L\). Further, each \(\eta\) at
fixed \(s\) comes from at most \(256s^2\) low tuples and
frequency pairs. To see this, (3) fixes \(v=jw\bmod p/8\).
It determines \(t=j^2\bmod p/8\) by \(t+2v^2/t=H(z')\),
using the odd-unit difference as above. At most four square
roots modulo \(p/8\) give at most 32 choices of \(j\bmod p\)
and then eight of \(w\bmod p\). These determine the original
frequency at fixed \(s\). The multiplier is invertible modulo
\(p\), so \(z\bmod p\) is fixed. Its first pair has \(s^2\)
lifts modulo \(D\), each with at most one matched partner.

The normalized interval sums have absolute values bounded by
\(J(n)=\min(1,L/(2|n|_p))\), with \(J(0)=1\) and centered
absolute value. Summing over all \(n\bmod p\) gives at most
\(L(3+\log p)\). On any one class modulo \(L\) the sum is at
most \(3+\log p\), by separating signs and grouping distances
in intervals of width \(L\). At fixed other coordinates the
condition \(Q(z')=0\bmod L\) leaves at most four classes for
the odd \(\eta_3\) by the square-root bound. The total relative
error therefore satisfies
\[
 \begin{aligned}
 |\epsilon|&\le\frac4{D^2}
     \sum_{s:\ D/s>T}256s^2\,4\left(\frac{D}{sT}\right)^3
                                      (3+\log D)^4\\
 &\le 2^{13}(3+\log D)^4 D/T^3<2^{-26754506}.
 \end{aligned}
\]
The sum is over powers of two dividing \(D\), so
\(\sum 1/s<2\). This argument preserves the phases of the
actual target in the zero term and is uniform in them for
the error.

## Independence after truncation and wrap

Each of the more than \(2^{138245266}\) centered tuples in
(2) contributes a nonzero lowest first degree in its own
restricted product. Equality in the minimum of \(Q\) requires
every coordinate to have least absolute value. Only \(c\) or
\(d\) can tie at \(-m/2\), and at most one does by parity.
The other sign changes \(H\) by \(am\) or \(5bm\), of valuation
exactly \(r<2h\), so it fails the extra restriction. Thus the
lowest first degree carries just one monomial even modulo two.
Moreover \(Q\le18m^2/4<Q_*\) and \(|H|\le6m^2/4<2^{k-1}\).
Two distinct centered pairs \((Q,H)\) giving these minima
stay distinct under truncation and the physical wrap.

Bound their possible multiplicity by writing \(Y=Q/4,\ X=H\).
When \(5\mid Y\), reduction of \(a^2+2c^2\bmod5\) forces
\(5\mid a,c\), so \(5\mid X\) as well. The injective map
\((a,b,c,d)\mapsto(b,a/5,d,c/5)\) divides both indices by
five and preserves the signs modulo four. Repeat to
\(5\nmid Y\). Now \(Y\) is even, \(X\) odd and
\(N=2Y^2-X^2>0\) by the positive norm identity. The
[integer common-content formula](quadratic_line_radius_strip_singular_grid_cmspinoddmass.md)
at multiplier one, with \(G=\gcd(X,Y)\), bounds the number
of oriented solutions by
\[
       \sum_{j\mid G} R(X/j,Y/j)\le\tau(G)\tau(N)/2 .
\]
Here the [ordinary count](quadratic_line_radius_strip_singular_grid_cmspinoddmean.md)
at each divided label is bounded by half its divisor count,
and every divided label divides \(N\). The formula for the
integer count uses only even \(Y\), odd \(X\) and \(5\nmid Y\).

For \(n<2^b\), use
\(\tau(n)\le2^{\lceil b/20\rceil+5\cdot2^{19}}\) by
\(e+1\le p^{e/20}\) at \(p\ge2^{20}\) and
\(e+1\le32p^{e/20}\) below. For \(N<2^{2K+3}\) and
\(G<2^{K+1}\) the two exponents are 19,270,505 and
10,945,973. Even discarding the factor of two, there
are more than \(2^{108028788}\) distinct leading monomials.
Selecting one product per such monomial gives independent
polynomials. In a putative relation take the least first
degree present. The monomials there are distinct and cannot
cancel.

This rules out an explicit small binary basis for these
translated products. Following all the independent branches
individually would exceed \(2^{70}\) visits even at
\(10^{15}\) per second within the
[per-answer allowance](quadratic_line_radius_strip_singular_grid_cmspinoddmaskprice.md).
The rank allows cancellations among the numerous other
branches. It gives no lower bound for a nonlinear evaluation,
for extracting the remaining target bits in a different order,
or for the number of hits at the final coefficient.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddsection.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddsection.py)
matched 680 residues against exhaustive tuples and 5,216
integer bins against a separate positive-sign convolution.
Dropping the first or second carry changed 1,991 or 874
bin parities. The dual checks covered 52,416 nontrivial
images and 17,136 complete-period cancellations. At
\(D=64,T=8\) the two low targets gave 8,129 and 8,212
centered minima, with 5,394 and 5,465 distinct monomials.
Each had 29 boundary ties removed by the extra fixed bits.
The analytic production bound uses the size inequalities
above independently of these small checks. Timed **.27 M4 CPU
seconds**, .29 wall, 41,975,808 bytes peak RSS. No production
powers, training, GPU or cloud work.
