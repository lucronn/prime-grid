# Deep reflected pairs at high local precision

## Protocol · 2026-12-19

Strengthen the [84-bit construction](prime_scalar_depth.md)
to \(M=2^{55535000}\) local coefficients at each
public phase on every legal physical slope with
\(l\mid s\). This \(M\) is a precision, distinct
from the dyadic part of a period in earlier notes.
Test whether a small increase in the number of root
derivatives can force recovery of the low prefix
when cells beyond \(.2499s\) can be left out.

Predict that \(42M\) actual pairs with no earlier
ordinary contribution span every bit of the two
truncated expansions for each of the three root
functions separately. Compare with taking every
other member of the same progression. Test \(M=2,4,8,16,32\)
at public order \(l=2^{21}-1\) on the same five
integer surrogates as the [two-band replay](prime_scalar_bands.py).
Require exact integral quotients, residue coverage,
constant unit prefactors, full rank and the claimed
depth bound. Construct binary Taylor vectors by
Lucas parity, separately from the residue-count
proof. The negative control should lose half the
dimensions. Check physical inequalities by exponent
arithmetic without allocating a physical array.

## Result

The construction works even at **\(M=2^{55535013}\)**
on all admissible slopes with \(l\mid s\). Fix
one of \(\Gamma/(1+X^s)\), \(\Psi_{\min}/(1+X^s)\)
or raw \(\Psi\), with the first two divisions carried
out on reflected pairs before the expansion. Take its
coefficients through order \(M-1\) at both \(X=\beta(1+z)\)
and \(X=\beta^3(1+z)\). Removing subsets of one
explicit set of pairs can produce **every vector**
in the resulting \(42M\)-dimensional binary space.
All affected pairs start after ordinary degree
\(.2499s\). The three functions separately have
this property. Their changes under a common deletion
are correlated.

This tests stability under deleting actual cells
outside the target. It allows a formula depending
on the exact complete input. It does not give two
different prime rows with equal observations, or a
general computational lower bound.

## Construction and proof

Use the two cases \(w>2d\) and \(w\le2d\) of the
[late-pair proof](prime_scalar_depth.md), with
\(d=111070071,\ w=v_2(s)\), retaining its \(h,r,e\)
and \(t_0\). In each case take
\[
 n=1+j s/h,\qquad v=A+j s/h-e s/r,\qquad
 c=(nv-A)/s .
\]
Choose \(42M\) successive indices \(j=j_*+b i\),
\(0\le i<42M\), as follows.

* For \(w>2d\) take \(b=1\) and the first \(j_*>h t_0\).
  Then \(c=(A+1)j/h+s j^2/h^2\) has odd linear
  and even quadratic coefficients, the latter
  divisible by \(l\).
* For \(w\le2d\) take \(b=r/2\) and the first
  \(j_*>h t_0\) in the root class modulo \(r/2\).
  Both lifts are roots modulo \(r\). With
  \(Q=s/2^w,\ B_0=(A+1)r/h\), the exact difference is
  \[
     c(i)-c(0)=
      \big(Qj_*+B_0/2-e s/(2h)\big)i+(Qr/4)i^2 .
  \]
  Again the linear coefficient is odd, the quadratic
  coefficient even and divisible by \(l\).

For the second case the excess \(j/h-t_0\) is at most
\(42M\cdot2^{4-\lfloor w/2\rfloor}\), bounded by
\(42\cdot 2^{-19}\) at the larger precision. The loss
in starting fraction from \(1/4\) is at most that
width plus \(2^{-18}+2/s\), below .0001. In the
first case the loss is bounded by
\(42M/2^d+1/14400+2/s\). All cells lie strictly
on the side \(n+v>s\) as required. The same proof
works with every smaller dyadic precision.

In both cases \(c(i)-c(j)\) is \(i-j\) times an odd
integer. Thus \(c\) permutes the residues modulo \(M\)
over every complete block of \(M\) indices. Also
\[
              c(i)=c(0)+i b(A+1)h^{-1}\pmod l .
\]
The step is invertible since \(b,h\) are powers
of two and \(A+1\) is coprime to \(l\).

Write \(X=T(1+z)\bmod z^M\), \(T=\beta,\beta^3\).
Both \(s/h\) and \(s/r\) are multiples of \(Ml\).
For instance \(v_2(s/h)=\lfloor w/2\rfloor-5
\ge55535031\) in the second case. Hence \(X^s=1\),
\(X^n=X,\ X^v=X^A\) at this precision. The exact
pair formulas reduce to \(X^c\) times a fixed unit
in each local ring. Indeed their constant factors
are nonzero by \((A(A+1),l)=1\). Multiplication by
these units is an invertible binary linear map.

For a fixed \(a=c\bmod M\), the \(42\) selected
indices have spacing \(M\) in \(i\). Each column
before the unit multiplication is
\[
               (1+z)^a\left(\beta^c,\beta^{3c}\right).
\]
These phase columns span the 42 binary dimensions
by the same two distinct minimal polynomial argument,
since the exponent step \(M b(A+1)h^{-1}\) is a
unit modulo \(l\). Finally the \(M\) polynomials
\((1+z)^a,\ 0\le a<M\) form a triangular basis.
This proves the entire rank. Taking every other
column instead fixes the parity of \(c\), giving
exactly \(21M\) dimensions for \(M\ge2\).

The [Taylor replay](prime_scalar_jets.py) checked
6,720 distinct pairs and 13,020 Taylor vectors over
25 panels. All ranks were \(42M\) and all negative
controls had rank \(21M\). The larger physical
precision uses only inequalities in the replay.
The three unit factors and their actual first-order
coefficients were independently checked in the
[lift replay](prime_scalar_lift.py).


