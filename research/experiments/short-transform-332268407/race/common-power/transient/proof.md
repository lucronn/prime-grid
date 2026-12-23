# A one-dimensional transient at level 28

For the [Catalan prefix](../stationary/proof.md), let \(D=2^k\),
\(M=4D\), \(m=332192808\), \(A=m/4+7\), \(n=m-2A=166096390\).
At \(k=28\) we have \(n<D\), so the earlier stabilization bound does
not apply. Here the entire deviation from stationarity lies on a
single eigenline over the ring of formal series in one variable.
The statement concerns the prefix \(V_k\) only.

## A character coordinate

Work over \(\mathbf F_2\) and set \(t=\Delta(q)\), using the
[Lambert conjugates](../stationary/conjugates.md). Let \(a_i\) represent
\(\pm5^i\bmod M\) in \([1,2D)\). Put
\(\chi(a_i)=(1+z)^i\bmod z^D\), a character of the cyclic Galois group.
For \(f\in K_k\) use the transform
\[
 \mathcal L f=\sum_{i<D}\chi(a_i)\sigma_{a_i} f .
\]
Its constant on the principal branch packages all \(D\) branch
constants. The original function is recovered as
\([z^{D-1}](1+z)^{-1}\mathcal L f\) since the weights other than \(i=0\)
become polynomials of degree below \(D-1\).
Even sections \(U\) in \(t\) act coefficientwise in \(z\) and commute
with \(\mathcal L\).

Take \(W_k^2=X_{k,1}/t\) and write
\[
 W=\mathcal L W_k=\sum_{r\ge0} z^r B_r,\qquad
 W^{[2]}=\sum_r z^r B_r^2,\qquad R=W/W^{[2]}=\sum_{j\ge0}R_j(z)t^j .
\]
These are compatible for all \(k\) modulo \(z^D\). Indeed the relative
trace of \(W_{k+1}\) is \(W_k\), and the character reduces to that
at the lower level. Only \(W_k\) among its conjugates has nonzero
constant, so \(W(z,0)=1\). The sum of all conjugates is \(1\), giving
\(B_0=1\). Both \(W\) and \(W^{[2]}\) transform by the inverse
character, since the Galois action fixes the binary coefficients.

We need the bounds
\[
 R_0=1,\qquad R_1=z+O(z^2),\qquad \nu_z(R_j)\ge j. \tag{1}
\]
Use weight 1 for \(t\) and weight \(2^{j-1}\) for \(h_j\).
Products of the [merged polynomials](../tower-rank/merged.md) \(H_s\)
have weight at most half their total index. Reduction to squarefree
products and back to \(H_s\) does not increase weight, by the
[cut calculation](../stationary/cut.md). In particular \(W_k=
\sum_{j=0}^k H_{2^j-1}\), by \(W_j+W_{j-1}=t^{2^j-1}Y_j=H_{2^j-1}\).
The conjugate formula (3) there with \(a=5\) gives, for
\(H=\sum H_s b^s\),
\[
 (\sigma_5+1)H=b H^3+b^2 H^5.
\]
Thus \(\sigma_5+1\) lowers the filtration by at least \(1/2\), and
\(\sigma_5\) preserves it. Since
\(\sum_{i<D}\binom{i}{r}X^i=X^r(1+X)^{D-1-r}\) by binary digits,
\(B_r\) has weight at most \(r/2\). The coefficient of \(z^r\)
in \(R\) therefore has weight at most \(r\), by formal division.
It is invariant under all conjugates and integral at all finite
places, so it is a polynomial in \(t\). Its degree is at most \(r\)
because the \(H_s\) with \(s<D\) form a basis over \(\mathbf F_2(t)\).
The squarefree products of the quadratic generators give such a
basis, and the change of basis is unit triangular. This proves the
valuation bound. Modulo \(z^2\), \(W=1+z h_0\), so \(R=1+zt\) there.

## The positive block has just one leading direction

Let \(\mathscr A=\mathbf F_2[[z]]\) and scale \(x=zt\). For
\(f\in\mathscr A[[x]]\) define \(\mathcal U\) by
\(U(W f)=W\mathcal U f\). Since \(W=W^{[2]}R\),
\[
 U(W t^e)=W\sum_{j\ge0,\,e+j\ {\rm even}}R_j t^{(e+j)/2} \tag{2}
\]
for any integral \(e\). In the scaled basis \(x^e\), the entry
from \(e\) to \(e'\) is \(z^{e-e'}R_{2e'-e}\), taken as zero at a
negative index. For \(e\ge0\) this has order at least \(e'\).
Row zero preserves the constant term. The positive subspace
\(x\mathscr A[[x]]\) is invariant. On it let \(T=z^{-1}\mathcal U\).
Modulo \(z\) only row 1 survives, with the entry from 1 to 1 equal
to 1 by (1). Hence \(T\bmod z\) is a rank-one idempotent.

There is an exact projection and unit
\[
 Q=\lim_{j\to\infty} T^{2^j},\qquad TQ=\beta Q,\qquad
 T^b=\beta^b Q+O(z^b)\quad(b\ge1). \tag{3}
\]
Indeed consecutive powers defining \(Q\) differ by
\((T^2+T)^{2^j}\), divisible by \(z^{2^j}\), uniformly on the
positive subspace. The limit is idempotent and commutes with \(T\).
Its image is free of rank one since \(Qx\equiv x\bmod z\), and any
image vector can be reduced by a multiple of \(Qx\) successively
modulo \(z,z^2,\ldots\). Thus \(T\) acts there by a scalar
\(\beta=1+O(z)\). On the complementary image \(T\) is zero modulo
\(z\), proving the estimate. Also there is a unique fixed
\(P\in 1+x\mathscr A[[x]]\) for \(\mathcal U\), obtained by
iterating from 1, as differences contract by \(z\).
Write \(\lambda=z\beta\) and
\[
 E(z,q)=W(z,t)\,z^{-1}Q(xP)\big|_{x=zt,\ t=\Delta(q)} .
\]
The division is integral after substitution. We have \(UE=\lambda E\)
and \(E\equiv \Delta(q)\bmod z\), since \(P\equiv1\bmod z\).

## Collapsing all shifts

Let \(C_k=[t^0]\mathcal L V_k\) and
\(C_*=[t^0]\mathcal L(V_k\sum_{a=1}^A t^{4^a})\).
The latter uses the [earlier branch constants](../stationary/proof.md).
The former has exact order \(k\). In fact
\(V_k=t^{1-2D}X_{k,2D-1}\) gives
\(\mathcal L V_k=\chi(2D-1)t^{2-2D}W^{[2]}\), since \(2D-1\) is
its own inverse modulo \(M\). Therefore
\[
 U^{k+1}\mathcal L V_k=\chi(2D-1)t^{-1}U^k(tW)
  =W\chi(2D-1) z^k (T^k x)/x . \tag{4}
\]
Modulo \(z\), \(T^k x=x\). Equivalently
\(C_k=\chi(2D-1)[q^D]tW\), since \(tW\) is regular and the constant
of \(t^{-1}U^k(tW)\) uses only its numerator's linear coefficient.

Assume \(k\ge1\), \(2A\ge k+1\), \(m-k-1\ge D\), \(n=m-2A>0\)
and \(k+2n\ge D\). The full transformed result, modulo \(z^D\), is
\[
 \boxed{\displaystyle
 \mathcal L U^m\left(V_k\sum_{a=1}^A t^{4^a}\right)
   = C_* W P + C_k\,\frac{\lambda^{n}}{1+\lambda^2}\, E .} \tag{5}
\]
Here all functions on the right are evaluated at \(x=zt,\ t=\Delta(q)\).

For \(2a<k+1\), one section gives
\(\chi(2D-1)t^{1+4^a/2-D}W\) with a nonpositive exponent. Formula
(2) shows that after \(k\) more steps all exponents are nonnegative
and each coefficient of \(t^e\) after dividing by \(W\) has order
at least \(e\). The initial order bound holds and a step to \(e'\)
raises it to at least \(2e'\). Thus \(m-k-1\) remaining iterations
give exactly the fixed part modulo \(z^D\).

For \(2a\ge k+1\), pull out \(t^{4^a}\) through \(2a\) sections to
leave one factor \(t\). By (4), after those sections the unshifted
part divided by \(W\) is \(C_k P\) up to a positive term of order
at least \(k+(2a-k-1)=2a-1\) in scaled coordinates. Multiplying
by \(t=x/z\) loses one order and the remaining \(b=m-2a\) sections
gain \(b\). Substitution \(x=zt\) gains one more, so the error
vanishes modulo \(z^D\). Using (3) for the main term gives
\(C_k\lambda^b E\) with error of order at least \(k+2b\).
Summing the surviving powers over \(a\) gives the geometric factor
in (5), since the first omitted power has exponent at least \(m-k\).

At \(k=28\), the transient has exact order \(k+n=166096418\) in
the transformed package. Its principal extraction needs
\(D-k-n=102339038\) more binary coefficients of the normalized
series. This is an exact reduction in the number of transient
directions. A dense construction at that precision is expensive,
and the prefix still omits all larger path totals. The calculation
gives no speedup estimate for the complete prime search.

[Small checks](check.py) use direct Lambert expansions for the
character coordinate and independent finite sections for the transient
in (5). All 32,512 branch coefficients agree across 22 cases at levels
3 through 6, with 237 shifts in all.
Run with Python 3 and the standard library.
