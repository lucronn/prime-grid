# Sharp count of local linear reductions for Riesel representations

Let \(m\ge4\), \(d\equiv3,7\bmod8\) positive and
\(Q(x,y,z)=x^2+d y^2+z^2\). Consider the full set of integer points
\(v=(x,y,1)\) with \(Q(v)/2^m=k\) an odd integer. For \(d=3\) these
include the representations used by the [shifted series](../folded-lambert/proof.md).
The choice \(d=7\) also tests a case where \(-d\) is a square over the
2-adics.

A reduction consists of a linear map \(M\) and a quadratic form \(P\)
such that \(P(Mv)=2^{-m}Q(v)\) identically. It covers points where
\(Mv\) is integral. Different reductions may use different forms.
The third coordinate allows translations in the first two.
The minimum number of reductions covering this local congruence is

| Target form | \(h\) | Minimum |
| --- | ---: | ---: |
| Integer polynomial coefficients | \(m\) | \(2^{\lceil m/2\rceil-1}\) |
| Integer symmetric matrix | \(m+1\) | \(2^{\lfloor m/2\rfloor}\) |

At \(m=332192808\) the counts are \(2^{166096403}\) and \(2^{166096404}\).
The statement concerns reductions covering the entire congruence before
imposing an upper bound on \(k\). A method that finds only occupied
classes in the finite block or sums their contributions implicitly could
avoid enumeration.

## Necessity from two points

Set \(r=\lceil h/2\rceil\). If \(v_i,v_j\) share a reduction,
\(P(Mv_i-Mv_j)\) is integral. For an integer symmetric matrix the
cross term is even and \(P(Mv_i),P(Mv_j)\) are odd, giving an extra
factor of two. Hence
\[
 2^h\mid(x_i-x_j)^2+d(y_i-y_j)^2 .
\]
Modulo eight, \(y\) is odd and \(x\equiv2\bmod4\) for \(d=3\bmod8\),
or \(x\equiv0\bmod4\) for \(d=7\bmod8\). If \(y_i\ne y_j\bmod4\),
the difference norm has valuation two. Otherwise \(v_2(y_i+y_j)=1\).
Suppose \(e=v_2(x_i-x_j)<r\). The two original norms agree modulo
\(2^h\) because both multipliers are odd. Subtracting them gives
\[
 d(y_i-y_j)(y_i+y_j)
 \equiv -(x_i-x_j)(x_i+x_j)\pmod{2^h}.
\]
Since \(4\mid x_i+x_j\) and \(e+2\le h\), it follows that
\(2^{e+1}\mid y_i-y_j\). The difference norm now has valuation
\(2e<h\), again impossible.

Thus each reduction covers at most one label
\((x\bmod2^r,y\bmod4)\). Each of the \(2^{r-2}\) allowed first
coordinates admits both signs for the second. Indeed
\((2^m-1-x^2)/d\) is \(1\bmod8\) and therefore a square modulo
\(2^{m+1}\). For \(d=3\), imposing \(x^2+3y^2\equiv1\bmod3\)
as well is possible by choosing \(x\) coprime to 3 by CRT.

## A matching construction

Choose a point \((a,b,1)\) for the label. Write \(A=2^{h-r-1}\)
and \(t=-a/(db)\bmod A\). Make the substitution
\[
 x=az+2^r u,\qquad y=bz+2^r(tu+Aw).
\]
Use its inverse as \(M\), sending \((x,y,z)\) to \((u,w,z)\).
Every point of the label has \(2^r\mid x-a\), and the same
norm subtraction with \(v_2(y+b)=1\) gives \(2^r\mid y-b\).
For \(v'=(y-b)/2^r\) expansion modulo \(2^h\) then gives
\(a u+dbv'\equiv0\bmod A\). This makes \(w=(v'-tu)/A\) integral.
The transformed form is
\[
 P(u,w,z)=\frac{a^2+db^2+1}{2^m}z^2
  +2^{h-m}\left(\frac{a+dbt}{A}u+dbw\right)z
  +2^{2r-m}\left(u^2+d(tu+Aw)^2\right).
\]
All coefficients are integral, with all mixed terms even when \(h=m+1\).
This attains the bound.

## Other binary discriminants

Let \(B\) be any integral binary quadratic form of nonzero discriminant
with at least one value \(7\bmod8\). Apply the same reduction problem to
\(B(x,y)+z^2\). Write \(s\) for the valuation of its discriminant.
At least \(2^{\max(0,\lceil(h-s)/2\rceil-2)}\) reductions are needed.
In particular every fixed discriminant retains exponential cost in this
explicit local enumeration.

Choose a vector giving \(7\bmod8\) and extend it to a matrix of odd
determinant. This is an invertible change modulo every power of two
and preserves \(s\). In the new coordinates write
\(B=aX^2+bXY+cY^2\) with \(a\equiv7\bmod8\).
For \(Y=2T,\ U=aX+bT,\ D=4ac-b^2\), one has
\[
 aB=U^2+DT^2 .
\]
Choose \(T\) a multiple of four and
\(U^2\equiv a(2^m-1)-DT^2\bmod2^{m+1}\), with \(U\equiv1\bmod4\).
This is possible since the right side is \(1\bmod8\). Recover \(X\)
modulo \(2^{m+1}\) by inverting \(a\).
For two choices with \(e=v_2(T_i-T_j)<\lceil(h-s)/2\rceil\),
subtracting yields
\(v_2(U_i-U_j)\ge\min(h-1,s+e+1)\) since \(4\mid T_i+T_j\).
Thus the valuation of the difference norm is exactly \(s+2e<h\).
The distinct multiples of four modulo \(2^{\lceil(h-s)/2\rceil}\)
give the lower bound when the exponent exceeds two. Otherwise one
point suffices for the claimed lower bound.

## Checks

[check.py](check.py) enumerates the pairs of residues modulo \(2^{m+1}\)
for \(d=3,7\) and \(4\le m\le9\). It checks each inverse substitution,
the predicted number of labels and both difference tests for every
unordered pair. For integral matrices it also checks the bilinear
inner product directly. All 4,032 points and 1,395,744 pairs agreed.
[Recorded output](result.json)

    rtk proxy nice -n 19 python3 -B check.py
