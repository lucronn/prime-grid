# Doubling the signed Eisenstein shell

## Protocol · 2026-12-19

On the [three-selected product](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
test a binary doubling rule directly on signed pairs of Eisenstein
integers. Normalize each residue at two to one, orient the relative
sign by the requested class of \(x\) at four, then project to the
two coordinates of their product and half the difference of norms.
Require a bijection of integer multisets before any cancellation.
Try to propagate the first homogeneous term of the Laurent polynomial
of the projected count at the identity. Predict that at \(y=2^j m\),
\(m\) odd and prime to three, the shifted address sum has order at
least \(j-1\), with coefficient \([m\text{ square}]\) at that degree.
Compare to the [cubic calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeisbits.md).

Check all eligible multiples of four through 64, then through 256,
against direct Eisenstein pairs and the shifted product. Check
higher powers independently at fixed odd parts, including nonsquares
and odd squares. Compare the transfer on the first homogeneous
component with direct moments. Drop one branch, omit sign correction,
and test equality of the order for every odd part as controls.
Reject an exact rule on any discrepancy. Bound the reach at the actual
55M suffix, with explicit accounting for the low address restriction
before high-bit weighting. Use only tiny low-priority local tests.

## Cancellation at every height

For \(y=2^jm,\ j\ge2,\ \gcd(m,6)=1\), use the unstruck
[integer product](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
\[
 P_y(T)=[q^{y/2-1}]G(q,T)G(q^3,T^{-3}).
\]
The exponent of \(T\) is \((x-1)/4\). Over \(\mathbb F_2\),
\[
 \boxed{P_y(1+t)=[m\text{ square}]\,t^{j-1}+O(t^j).}           \tag{1}
\]
For every odd square \(m\) in this range the first nonzero
degree is exactly \(j-1\). For a nonsquare the order is at
least \(j\). At \(j=4\) the term \(t^3\) gives four ones
in the \(T\) basis, recovering the previous cubic law.

## An integer bijection

In \(E=\mathbb Z[\omega]\), \(\omega=(-1+\sqrt{-3})/2\),
take the Eisenstein pairs \(A,C\) of the product proof.
Choose \(A=1,\ C=\omega\bmod2\), write \(C=\omega B\), and
identify \((A,B)\) with \((-A,-B)\). Indeed units and conjugation
act transitively on the six distinct nonzero ordered residue
pairs and preserve \(x\), so each orientation modulo the
common sign gives \(P_y\). Write \(N A=A\bar A\) and set
\[
 y=N A+N B,\qquad \bar A B=p+q\sqrt{-3},\qquad
 r=(N B-N A)/2 .
\]
Here \(p,q\) are integers since \(\bar A B=1\bmod2\). Then
\[
            p^2+3q^2+r^2=(y/2)^2,\qquad x=2r-p-3q.           \tag{2}
\]
For \(4\mid y\) the two odd norms imply odd \(r\). The sphere
modulo four gives even \(p\), odd \(q\). The sign condition
\(x=1\bmod4\) gives \(p+3q=1\bmod4\). Using (2) modulo eight,
\[
 (p,q)=
 \begin{cases}
 (0,-1)\bmod4,& j=2,\\
 (2,1)\bmod4,& j\ge3.
 \end{cases}                                                  \tag{3}
\]

For \(\sigma=\pm1\) set \(F=\omega^\sigma A,\ H=\omega^{-\sigma}B\).
The two branches are
\[
 A'=F+H,\quad B'=H-F,\qquad
 \boxed{(p',q',r')=(2r,\ \sigma p-q,\ p+3\sigma q).}          \tag{4}
\]
Both entries are one modulo two. Expanding with
\(\bar F H=\omega^\sigma\bar A B\) gives (4) and the new
norm sum \(2y\). Since \(p'+3q'=2+p+q=p+3q\bmod4\),
the signed class is preserved.

Conversely \(F=(A'-B')/2,\ H=(A'+B')/2\) have residues
adding to one. Their norm sum \(y\) is even, so they must
both be nonzero modulo two. Thus their residues are
\(\omega,\omega^2\) in a unique order, determining
\(\sigma,A,B\) up to common sign. The parities of \(p,q,r\)
used only the norm sum and odd norms. The same congruence
for \(p'+3q'\) therefore gives the input sign. This proves
the bijection before projection, including all multiplicities.

## The lowest homogeneous term

Normalize coordinates by
\[
 (u,v,w)=
 \begin{cases}
 (p/4,(q+1)/4,(r-1)/2),& j=2,\\
 ((p-2)/4,(q-1)/4,(r-1)/2),& j\ge3.
 \end{cases}
\]
Let \(D_j(U,V,W)=\sum U^uV^vW^w\) over the oriented pairs
at height \(j\) and fixed \(m\). Expand at \(U=1+X,V=1+Y,W=1+Z\).
For \(j\ge3\) the two branches send \((u,v,w)\) to
\[
       (w,u-v,2+2u+6v),\qquad (w,-1-u-v,-1+2u-6v).
\]
Thus \(D_{j+1}=\mathcal T D_j\) where
\[
 \mathcal T f=
 W^2 f(VW^2,V^{-1}W^6,U)
 +V^{-1}W^{-1} f(V^{-1}W^2,V^{-1}W^{-6},U).                  \tag{5}
\]
For \(j=2\) replace the two prefactors by \(W^{-2},W\)
and keep the inner substitutions.

On input \(X^iY^lZ^k\) of degree \(n=i+l+k\), both substitutions
give \(Y^{i+l}X^k\) in degree \(n\), so it cancels. The first
arguments differ in degree two by \(Y^2\), the second differ
only from degree four onward, and the third are equal. The
prefactors in (5) differ to first order by \(Y+Z\). Thus the
degree \(n+1\) action is
\[
 \mathcal L(X^iY^lZ^k)=X^kY^{i+l}\big(Z+[i\text{ even}]Y\big).
                                                               \tag{6}
\]
At the first doubling the prefactors differ to first order
by \(Z\), changing “even” to “odd” in (6). In both cases
higher input degrees cannot contribute at \(n+1\).

After two applications of (6), \(X,Z\) have exponents
at most one. Setting \(Y=1\) to record these exponents,
the coefficients on \(1,X,Z,XZ\) transform by
\[
             (a,b,c,d)\longmapsto(a,c,a+b,c+d).
\]
Four applications return that vector. Restoring degree gives
\(\mathcal L^6=Y^4\mathcal L^2\) on homogeneous inputs.
This controls the leading map only. The substitutions in
(5) also produce terms of higher degree.

At \(j=2\), \((A,B)\mapsto(B,-A)\) sends
\((p,q,r)\mapsto(-p,q,-r)\). It respects the sign by (3),
and odd \(r\) excludes fixed points. Thus it pairs
\((u,v,w)\) with \((-u,v,-1-w)\). Each pair contributes
zero constant term and linear term \(Z\). The
[integer shell count](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
is \(2\sigma_1(m)\), so the combined linear term is
\([m\text{ square}]Z\) by pairing divisors of the odd part.
The first transfer sends \(Z\) to \(XZ\), and then (6)
sends \(XY^lZ\) to \(XY^{l+1}Z\). Consequently at \(j\ge3\)
the degree \(j-1\) term is \([m\text{ square}]XY^{j-3}Z\)
with all lower terms zero.

Finally (2) gives \((x-1)/4=w-u-3v\pm1\), with the plus
sign at \(j=2\). Substitute \(U=T^{-1},V=T^{-3},W=T\)
and multiply by \(T^{\pm1}\). At \(T=1+t\) each of
\(X,Y,Z\) has leading term \(t\), proving (1).

## Reach on a scheduled address

For a wrap modulo \(T^{2^s}-1=t^{2^s}\), (1) gives all
zero bins if \(2^s\le j-1\). The scheduled centers have
\(55745323\le j\le166490647\), enough for at least 25
shifted bits, or 27 physical bits. At the
[lag-24 weighted address](quadratic_line_radius_strip_singular_grid_cmspinoddeisread.md)
the lower \(L=166490619\) shifted bits are fixed to
\[
           v_0=2^{111490643}(27+90v_{\rm start})<2^L .
\]
Write a wrapped polynomial as \(\sum d_r t^r\). In the
\(T\) basis the coefficient at any index \(v_0+2^L i\),
using its nonnegative wrapped representative, can use
\(d_r\) only if the set bits of the index are a subset of
the set bits of \(r\). This is Lucas' criterion, applied
before summing with any weights on \(i\). In particular
\(r\ge v_0\ge2^{111490643}\). All degrees covered by (1)
are below \(2^{28}\), so none enter these weights.
Explicitly following (4) from height two would still
generate at least \(2^{55745321}\) paths per initial pair.
A higher-degree transfer at the prescribed address remains open.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeisdouble.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeisdouble.py)
compared 198 and 2,820 oriented integer pairs on 11 and
32 centers with the separate shifted product. Every
forward and inverse branch and every tested lowest
homogeneous component agreed. Omitting the sign
correction gave the wrong residue on all 1,576 lifted
pairs. Keeping one branch changed 504 position parities.
The predicted degree vanished at 33 centers with nonsquare
odd part. The four-step identity after two preliminary
steps passed on 220 monomials. An additional 20 centers
above 256 through 8192, with odd parts 1, 5, 7 and 25,
matched 29,512 integer contributions. Ten had exact order
\(j-1\) and ten had larger order. Timed **.08 M4 CPU
seconds**, .09 wall, 23,035,904 bytes peak RSS. No
production powers, fitting, GPU or cloud work.
