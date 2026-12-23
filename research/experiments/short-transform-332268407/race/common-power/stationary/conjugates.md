# Conjugates and residues of the Lambert tower

Work in characteristic two with \(t=\Delta(q)=\sum_{d>0\ {\rm odd}}q^{d^2}\).
For \(k\ge1\), set \(D=2^k\), \(M=4D\), \(Q=q^{2M}\). Write
\[
 f(x)=\frac{x}{(1+x)^2},\qquad
 X_{i,d}=\sum_{\ell\in\mathbb Z} f(q^{d+2^{i+2}\ell}).
\]
Take \(d\) nonzero modulo the indicated period. Since \(f(x^{-1})=f(x)\),
the series depends only on the class up to sign. For \(0<d<2^{i+1}\)
the leading term is \(q^d\).

The field \(K_i=\mathbf F_2(t,W_i)\) is the field denoted \(L_i\) in
the [tower degree proof](../tower-rank/proof.md), with
\(tW_i^2=X_{i,1}\). That proof gives separable degree \(2^i\). Thus
\(K_i=\mathbf F_2(t,X_{i,1})\) too, since the remaining extension
would be purely inseparable.

## Addition by a direct telescope

Put
\[
 X(u)=\sum_j f(uQ^j),\qquad Y(u)=\sum_j f(uQ^{2j+1}),\qquad
 T=\Delta(Q)=t^{2M}.
\]
Here \(u\) is a power of \(q\) outside \(Q^{\mathbb Z}\). In particular
\(X(q^d)=X_{k+1,d}\). Splitting the progression into two classes gives
\[
 Y(u)\big(Y(u)+X(u)\big)=T. \tag{1}
\]
For completeness, put \(\chi(u)=(1+u)^{-2}\). The rational identity
\[
 f(v)f(w)=f(v/w)(\chi(v)+\chi(w))
\]
allows grouping the mixed product of even and odd shifts by their
positive index difference \(e\), which is odd. For each \(e\), the
lower index runs over all integers \(j\). The bracket sums to 1 since
\(\chi(uQ^j)\) tends to 0 and 1 at the two ends, and the shift is odd.
Thus the product equals \(\sum_{e>0\ {\rm odd}} f(Q^e)=T\) by parity of
odd divisor counts. The same proof works with \(Q\) replaced by another
positive power of \(q\).

Now define the convergent sum
\[
 Z(u)=\sum_{j\in\mathbb Z}\big(\chi(uQ^j)+[j\ge0]\big).
\]
One has \(Z(u)^2+Z(u)=X(u)^2\) and \(Z(u^{-1})=Z(u)+1\), by
\(\chi(x)^2+\chi(x)=f(x)^2\) and \(\chi(x^{-1})=1+\chi(x)\).

Suppose \(u,v,u/v,uv\) all avoid \(Q^{\mathbb Z}\). Put \(C=X(u)X(v)\)
and \(E=Z(u)+Z(v)\). Grouping the product by the signed difference \(e\)
of the two indices gives
\[
 C=E X(u/v)+Y(u/v).
\]
In fact \(\sum_j(\chi(uQ^{j+e})+\chi(vQ^j))=E+e\bmod2\), because
the two indicator corrections differ at \(|e|\) indices. Replacing
\(v\) by \(1/v\) gives \(C=(E+1) X(uv)+Y(uv)\). All groupings
are coefficientwise finite. From (1), both \(U=X(u/v)\) and \(U=X(uv)\)
satisfy
\[
 (X(u)+X(v))^2 U^2+C U+C^2+T=0.
\]
If \(X(u)\ne X(v)\) and the roots differ, their sum gives
\[
 X(uv)+X(u/v)=\frac{X(u)X(v)}{(X(u)+X(v))^2}. \tag{2}
\]
There is also a duplication formula
\[
 X(u^2)=X(u)^2+T/X(u)^2 \tag{3}
\]
whenever \(u^2\notin Q^{\mathbb Z}\) and \(X(u)\ne0\). Its even
shifts give \(X(u)^2\), and (1) supplies the odd shifts.

## Field action

For every odd \(d\), \(X_{0,d}=t\), and applying (1) with period
\(2^{i+1}\) gives \(X_{i,d}(X_{i,d}+X_{i-1,d})=t^{2^{i+1}}\).
Starting with \(X_{k+1,d}\), repeatedly replace \(x\) by
\(x+t^{2^{i+1}}/x\) at levels \(i=k+1,\ldots,1\). The result is
\(t\). Clearing denominators gives a common polynomial over
\(\mathbf F_2(t)\) of degree at most \(2^{k+1}\). It is nonzero
since the composed rational function has a pole at infinity. Therefore
it is a scalar multiple of the minimal polynomial of \(X_{k+1,1}\).
The \(2D\) values \(X_{k+1,a}\) for odd \(1\le a<M\) give all roots,
distinct by their leading terms.

Formula (3) produces \(X(q^2)\) from \(X(q)\). Applying (2) with
\(u=q^d,v=q\) for \(2\le d\le M-2\) generates every \(X(q^{d+1})\)
inside \(K_{k+1}\). The same recursion with \(q^d,q\) replaced by
\(q^{ad},q^a\), keeping the period \(Q\) fixed, gives the action on
these values. Multiplication by odd \(a\) preserves distinct classes
up to sign modulo \(2M\) and avoids the classes \(0,M\) in these
steps. The required inequalities in (2) follow from distinct
leading orders. Thus the extension splits and is Galois, with
\[
 \sigma_a X_{i,d}=X_{i,ad}\quad(0\le i\le k+1,\ d\text{ odd}),\qquad
 {\rm Gal}(K_{k+1}/\mathbf F_2(t))
 \simeq(\mathbf Z/2M\mathbf Z)^\times/\{\pm1\}.
\]
The identities for earlier levels follow by the same downward rational
relations. In particular the group is abelian of order \(2D\).

## Residues at zero

Let \(P_a\) evaluate by first applying \(\sigma_a\) and then taking
the constant term in the principal expansion at \(t=0\), for elements
regular there. These are all branches, since the leading orders of
the conjugates of \(X_{k+1,1}\) distinguish them.

For odd \(0<b<M/2\) define
\[
 \alpha_b=\sum_{\substack{d>0\\ d\equiv\pm b\bmod M}}\frac{q^d}{1+q^d}.
\]
This notation indexes a residue class. Set \(d=M/2-b\). Then
\[
 \alpha_b=1+\sqrt{X_{k+1,d}/X_{k,d}} . \tag{4}
\]
The right side lies in \(K_{k+1}\) by conjugating \(1+W_{k+1}/W_k\).
It has zero constant term. Its square plus itself is
\(t^{M/2}/X_{k,d}=X_{k,b}\) by the tower equation and (1) for
the two residue classes at level \(k\). The Lambert sum solves the
same equation with the same constant term, proving (4).

The ratio in (4) is a unit on the branch \(P_a\) when the least
absolute residue of \(ad\) modulo \(2M\) is below \(M/2\), and
has positive order otherwise. Equality is impossible by oddness.
Its square root is therefore regular. The resulting residue is
\[
 \alpha_b(P_a)
 =\left\lfloor\frac{ad+M/2}{M}\right\rfloor\bmod2
 =\left(\frac{a-1}2+\left\lfloor\frac{ab}{M}\right\rfloor\right)\bmod2 .
\]
All these functions are regular at finite nonzero places as well, by
the unit property of the \(W_i\) there.

For \(0\le j\le k\) the [series \(h_j\)](../tower-rank/merged.md)
is the class \(b=2^{j+1}-1\) with modulus \(2^{j+2}\). Equivalently
\(h_j=1+W_{j+1}/W_j\). On \(P_a\), the least absolute residue of \(a\)
modulo \(2^{j+3}\) exceeds \(2^{j+1}\) exactly when the bits at positions
\(j+1,j+2\) differ, counting the low bit as position zero. Hence
\[
 h_j(P_a)=a_{j+1}\mathbin{\rm XOR} a_{j+2}.
\]

[Independent check](conjugates.py) uses direct truncated Lambert sums
at \(k=1,\ldots,5\) through degree 1,023. It checks 124 branches,
10,540 additions, 2,728 residue-class values and 640 adjacent-bit
formulas. Run it with Python 3 and the standard library.
