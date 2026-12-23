# A ternary pairing for the two leading terms of a one-child mask

## Question and result · 2026-12-19

Let \(J=2^a\ge2,\ P=8J,\ s=P/2=2^\ell\), so
\(\ell=a+2\ge3\). On the odd paired slopes modulo \(P\) choose
one child of every parent modulo \(s\). Write \(f\) for the binary
indicator and use the [ordinary slope series](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarymoment.md)
\(X^7R_f(Y)\), with
\[
 X=\sum_{\substack{r>0\ \mathrm{odd}\\3\nmid r}}q^{r^2},
 \qquad G=X^3=\sum_{z>0\ \mathrm{odd}}q^{3z^2},\qquad Y=X^{24}.
\]
The [degree and kernel calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarydegree.md)
forces
\[
 R_f(Y)=Y^{J^2}+Y^{J^2/2}+R_{\rm low}(Y),\qquad
 \deg R_{\rm low}<J^2/2.
\]
Here we pair the first two terms on a common ternary form,
including the sign choice needed at the second term. At a fixed
known norm class we construct the remaining weights from \(f\).
All off-diagonal triples then cancel by an explicit involution.
The answer can be read by two unary products, with no list of
conic solutions as input. The cost of obtaining their terminal
coefficient remains the main issue.

A separate obstruction concerns the leading terms alone. For
every \(J\ge128\) there is an energy \(N=7\bmod24\) at which
their sum has bit one and the original conic has **no** pair.
This rules out an unrestricted binary slope interpretation of
those terms, even allowing the binary mask to depend on \(N\).

## The two forms on a common signed domain

Use signed representatives
\(\mathcal A=\{y\in\mathbb Z:y=1\bmod4\}\),
\(\mathcal A_*=\{x\in\mathcal A:3\nmid x\}\).
There is one representative per positive odd absolute value,
with the indicated exclusion for \(x\). Work modulo two.
For \(x\in\mathcal A_*,\ y,z\in\mathcal A\) put
\[
 \mathcal N(x,y,z)=x^2+3y^2+3z^2,\qquad
 Q=G^{1+4J^2}.
\]
By Frobenius \(Q\) counts \(3u^2+3(2Jv)^2\) for positive
odd \(u,v\). The leading pair is
\[
 X^7(Y^{J^2}+Y^{J^2/2})=XQ^2+X^4Q.                          \tag{1}
\]

* \(XQ^2\) counts **unordered distinct** \(\{y,z\}\) with
  \(v_2(y-z)=\ell\), at energy \(\mathcal N\). Take
  \(u'=(y+z)/2,\ v'=(y-z)/2\). Then \(u'=1\bmod4\),
  \(v_2(v')=\ell-1\) and \(3y^2+3z^2=6u'^2+6v'^2\).
  The sign of \(v'\) exchanges \(y,z\), so each pair of
  absolute values occurs once.
* \(X^4Q\) uses **ordered** \(y,z\) with \(v_2(x-y)=\ell\)
  and an extra sign gate. Put
  \[
   r'=(x+3y)/4,\qquad v'=(x-y)/2,\qquad
   x=r'+3v'/2,\qquad y=r'-v'/2 .
  \]
  Then \(x^2+3y^2=4r'^2+3v'^2\), \(r'\) is odd and
  \(3\nmid r'\). For fixed \(|r'|\) and \(|v'|=2Jv\) with
  \(v>0\) odd, exactly one sign of \(r'\) makes both inverse
  coordinates 1 modulo four. Both signs of \(v'\) work with
  that same sign of \(r'\), since \(v'\) is divisible by four.
  Reversing \(v'\) sends
  \[
                   (x,y)\longmapsto(x-3v',y+v').             \tag{2}
  \]
  It changes \(x\) by \(s/2\bmod s\). Thus **any** binary
  \(u(x)\) of period \(s\) satisfying
  \(u(x+s/2)=u(x)+1\) counts exactly one of the two lifts.
  Giving both lifts weight one erases the entire term.

All congruence tests on signs in this argument apply to the
signed integers before replacing them by their squares.

## A pointwise involution and the full correction

Choose \(g\) on \(\mathcal A\bmod P\) with
\(g(y+s)=g(y)+1\), take \(u\) as in (2), and set
\[
 h(x)=1+g(x)+u(x),\qquad
 E(y,z)=g(y)+g(z),\qquad D(x,y)=h(x)+g(y).
\]
Sum \(E(y,z)q^{\mathcal N}\) over \(x\) and unordered distinct
\(\{y,z\}\), and \(D(x,y)q^{\mathcal N}\) over all ordered
triples. For \(y\ne z\) the three weights at each \(x,\{y,z\}\)
satisfy
\[
 E(y,z)+D(x,y)+D(x,z)=0.                                    \tag{3}
\]
There are either zero or two marked terms. Exchange the two
marked terms when present. This is an involution preserving
the integer energy, including every prescribed clip. On the
diagonal \(y=z\) only \(D(x,y)\) remains. More generally,
(3) forces a decomposition \(E=g(y)+g(z), D=h(x)+g(y)\).
Fix one \(x_0\), put \(g(y)=D(x_0,y)\) and then use (3)
to see that \(D(x,y)+g(y)\) is independent of \(y\).

Sorting the triples by equal low bits isolates exactly (1).

* For the unordered part, \(v_2(y-z)=\ell\) gives weight
  one and larger valuations give zero.
* For the ordered part, \(v_2(x-y)=\ell\) gives weight
  \(u(x)\), precisely the sign gate. At \(v_2(x-y)>\ell\)
  and \(x\ne y\), \(D(x,y)=1+u(x)\). Now (2) preserves
  \(x\bmod s\), so the two lifts cancel. The equality
  \(x=y\) contributes the binary boundary
  \[
           C_0=G\sum_{x\in\mathcal A_*}(1+u(x))q^{4x^2}.
  \]
* Write \(C_E\) for the unordered sum with
  \(v_2(y-z)<\ell\), and \(C_D\) for the ordered sum
  with \(v_2(x-y)<\ell\), using the full weights \(E,D\).

The complete formal identity is therefore
\[
 \begin{aligned}
 XQ^2+X^4Q+C_0+C_E+C_D
 &=\sum_{x\in\mathcal A_*,\,y\in\mathcal A}
        (h(x)+g(y))q^{x^2+6y^2}\\
 &=G^2\sum_{x\in\mathcal A_*} h(x)q^{x^2}
       +X\left(\sum_{y\in\mathcal A}g(y)q^{3y^2}\right)^2 .
 \end{aligned}                                               \tag{4}
\]
The smaller valuations in \(C_E,C_D\) measure agreement of
two coordinates, while their weights can still use the full
period \(P\).

## Constructing the weights for any supplied one-child mask

Fix the queried residue \(\nu=N\bmod 2P\), \(\nu=7\bmod8\).
For \(y=1\bmod4\) define \(T(y)=1\bmod4\) by
\[
 T(y)^2=\nu-6y^2\bmod 2P,\qquad
 \lambda(y)=T(y)/y\bmod P .
\]
There is a unique such \(T(y)\bmod P\), since the square
map on these representatives is bijective onto \(1\bmod8\)
modulo \(2P\). The difference of the square equations gives
\[
 v_2(T(y)-T(z))=\min\{\log_2P,\ 1+v_2(y-z)\}
\]
with valuations capped at \(\log_2P\). Indeed the sums
\(T(y)+T(z)\) and \(y+z\) have valuation one. It follows
that \(T\) contracts by one bit, and that \(\lambda\) preserves
the exact valuation of differences. In particular \(\lambda\)
is a bijection onto the paired slopes represented by their
member \(1\bmod4\). Also \(T(y+s)=T(y)\) and
\(\lambda(y+s)=\lambda(y)+s\bmod P\).

Let \(y_0\) solve \(7y_0^2=\nu\bmod2P\), with \(y_0=1\bmod4\).
It is the fixed point of \(T\). Every orbit reaches it within
\(d=\log_2P-2\) steps. Choose \(u\) toggling under \(s/2\)
as before, with \(u(y_0)=1+f(1)\). One can take the bit of
weight \(s/2\) plus the appropriate constant. Define
\[
 B(y)=f(\lambda(y))+1+u(T(y)),\qquad
 g(y)=\sum_{i=0}^{d-1}B(T^i y).
\]
Then \(B(y_0)=0\), so telescoping gives
\(g(y)+g(T(y))=B(y)\). Only the first summand of \(g\)
changes under \(y\mapsto y+s\), and it toggles by the
one-child hypothesis. Thus the weights meet (4) and
\[
                       h(T(y))+g(y)=f(\lambda(y)).           \tag{5}
\]
At the requested residue, (4) has exactly the desired bit.
In particular the coefficient of \(C_0+C_E+C_D\) there
equals the coefficient of \(X^7 R_{\rm low}\). For a collection of
addresses, sum these identities at the actual energies with
the specified weights, reusing \(T,g,h\) for a common
\((\nu,f)\). The [signed strip law](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md)
supplies a common \(\nu\) whenever \(P\mid D_{\rm strip}\).

The dependence on \(\nu\) is essential for this pointwise
construction. If \(h(x)+g(y)=f(x/y)\) on all allowed residues
independently of the norm, substituting 1 shows
\(f(ab)+f(1)=(f(a)+f(1))+(f(b)+f(1))\).
The units \(1\bmod4\) form a cyclic group generated by five.
A binary character of this group already factors modulo eight.
It cannot distinguish siblings at \(P\ge16\). Every allowed
residue of \(x\) has representatives prime to three by CRT.

## Why the two leading terms alone fail

For \(J\ge128\) take the unique odd \(1\le t\le11\)
with \(t=\pm J\bmod13\). Among \(t,26-t,26+t\) exactly two
are prime to three. For each of these two values \(v\) take
\[
                        N_v=12J^2+79v^2.
\]
Both energies are seven modulo 24. Since \(v\le37\), we have
\(79v^2<12J^2\). Thus \(XQ^2\) has no term yet, and the only
possible shift in \(X^4Q=X^7G^{4J^2}\) is \(12J^2\).
The bit at each \(N_v\) is one. Indeed \(79=5^2+6\cdot3^2\)
is prime and \(79\nmid v\). The [ideal count](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygroup.md)
at \(79v^2\) gives twice an odd number of ideals, all
principal. The prime 79 contributes two, every other split
prime contributes an odd number, and inert exponents are
even. Dividing by two counts the positive pairs.

But \(13\mid N_v\) since \(79=1\bmod13\) and \(12=-1\bmod13\).
The two squares \(v^2\) differ by a multiple of 13 of valuation
exactly one. Their sum and difference of roots are nonzero
in absolute value below 169, and only one of those two factors
can be divisible by 13. Thus at least one \(N_v\) has valuation
one at 13. The residue \(-6\) is a nonsquare modulo 13, so
\(13\mid x^2+6y^2\) forces \(13\mid x,y\). This energy has
no conic solution, proving the obstruction. This is a
counterexample for the full series. It imposes no specified
production wheel or dyadic class on the counterexample.

## Cost and controls

A value of \(g\) needs at most \(d\) evaluations of the given
mask and dyadic root and ratio operations. An entire table
uses \(P/4\) entries and can reuse every orbit suffix by
memoization. For a direct coefficient implementation the
right side of (4) needs two binary unary products. Truncating
at energy \(N\) by dense bitsets requires \(O(N)\) bits,
\(O(\sqrt N)\) square-index insertions and a scan for the
dot products. Directly scanning one coordinate and testing
the remaining square also costs \(O(\sqrt N)\) tests before
any geometric shortcuts. The [angular scaling identities](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygroup.md)
can change the target energy and weights, and each such
request must include that changed input cost.

For a finite check compare the two signed rotations separately
with positive triples, then the entire identity (4) and the
targeted identity (5) with direct conic pairs, including all
empty outputs. Omit the sign gate, omit \(C_0\) and retain
only (1) as separate controls. A mismatch rejects the
corresponding claimed identity. The construction removes
explicit ternary lists and exposes the remaining dot product.
It gives no measured improvement in acquisition, proof or
independent replay costs.
