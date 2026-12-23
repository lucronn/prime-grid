# An exact degree for every coefficient in the mask transition

## Protocol · 2026-12-19

The [multiplicative transition](quadratic_line_radius_strip_singular_grid_cmdyadic.md)
uses \(F(X,z)=\sum_w [w] R_{h,w}\) and
\(C(X,z)=F(X,z)/F(X^2,z)\). Here \(X=\Delta(t)\)
and \([5]=1+z\). The known bound
\(\deg_X C_b\le4b^2/3\) allows a dense truncation
for a short interval. The first six values suggest
a precise rule for each coefficient. For the binary
digits of \(b=\sum b_i2^i\) write
\[
                      d(b)=\sum b_i4^i.
\]
A pilot confirmed degree \(d(b)\) for all 16 previously
computed \(C_b\). Prove the sharp value by examining
*variation* between conjugate branches at infinity.
In the same calculation try to bound the difference
between the coefficient at \(2^i+b\) and a product
of two earlier elements. Quantify possible savings
for an actual last-bit functional.

Use a direct triangular change of variable through
\(b=31\), then \(b=63\) if inexpensive. Check the
full coefficient support against the proven bound
by working through the original \(4b^2/3\) precision.
Compare to the existing sixteen entries. Test an exact
product guess \(C_{2^i+b}=C_{2^i}C_b\) on all dyadic
blocks including the already observed discrepancies
at six and seven. Count boundary agreement and errors
from retaining only the monic term on a five-weighted
transfer. Require agreement with actual masked sums
for the full transition on affordable small heights.
No production powers, training or accelerator.

### Refinement from the degree and parity probes

Through 31, the next coefficient below degree \(d(b)\)
was one exactly for \(b=3\bmod4\). The penultimate
weighted states at height parameter \(K=6\) started
at \(z^6(e_2+e_3)+z^7(e_3+e_5)\). Predict for
\(K=6\bmod12,\ M=2^h>K+1\) and **each** address
\(w=1\bmod8\) that the projection of the transfer
after \(2K\) steps has highest \(e_j\) index
\[
                          M^2-3d(K)-3.
\]
Prove or refute it after combining all coefficients
for that address. Check the adjacent coefficient rule
through 63, the projected degrees at depths 3–5 for
\(K=6\), and the production penultimate state via
the certified short cycle. Compare with \(w=5\bmod8\)
and with the actual degree-one output. Use the exact
proof to account for the high terms. A high degree
alone does not rule out a short way to sum the bits.

## Variation at the ramified place

Write \(p\) for pole order at infinity, normalized by
\(p(X)=1,\ p(0)=-\infty\). The [tower calculation](quadratic_line_radius_strip_singular_grid_tracewitt.md)
gives a unique totally ramified place with residue
field \(\mathbb F_2\). Use the [branch labels and
product](quadratic_line_radius_strip_singular_grid_cmdyadic.md)
\[
 u_1=0,\quad u_2=X,\quad u_{j+1}^2+u_j u_{j+1}=X^{2^j},
 \qquad s_{j+1}^2+s_{j+1}=u_j+u_{j-1},\qquad
 R_{h,w}=\prod_{i=0}^{h-1}s_{i+3}(w)^{2^i}.
\]
The coefficient \(F_b=[z^b]F\) is independent of
the width \(M=2^h>b\), since siblings add on halving
the width. Put \(A=2^i\) and
\(y_i(a)=s_{i+3}(5^{A+a})^A\). Then
\(p(u_{i+2})=A,\ p(y_i(a))=A^2/2\), and each lower
mask \(R_{i,5^a}\) has pole order \((A^2-1)/6\).

For any two conjugates of \(u_{i+2}\), their difference
has pole order at most
\[
                    A-D_i,\qquad D_i=(A+2/A)/3.
\]
Indeed \(u_2\) is fixed and \(D_0=1\). For the difference
\(v\) of the next pair of conjugates the equation gives
\(v^2=u_{i+2}v+(\delta u_{i+2})\widetilde u_{i+3}\).
Thus \(p(v)\le\max(A,(3A-D_i)/2)\), giving the bound
at \(i+1\) since \(D_{i+1}=(A+D_i)/2\).
For \(i\ge1\), the pole order of \(u_{i+1}\) is
\(A/2\le A-D_i\). Subtract the two equations for
\(s_{i+3}\) and raise to the power \(A\). This gives
\[
        p(y_i(a)+y_i(0))\le A(A-D_i)/2=(A^2-1)/3 .
\]

Use \(a\supseteq t\) to mean that every set bit of
\(t\) occurs in \(a\). At width \(2A\), Lucas' rule gives
for \(0\le t<A\)
\[
 F_{A+t}=\sum_{a<A,\ a\supseteq t}R_{i,5^a}y_i(a)
         = y_i(0)F_t+E_t,\qquad
                 p(E_t)\le (A^2-1)/2 .
\]
For \(i=0\) the error is zero. Since \(F_0=1\) and
\(d(A+t)=A^2+d(t)\), induction proves
\[
                         p(F_b)=d(b)/2 .                       \tag{1}
\]

For \(t=0,\ i\ge2\) the error bound is strict. In fact
the residue of \((y_i(a)+y_i(0))/X^{(A^2-1)/3}\)
is additive in the cyclic exponent \(a\). Write a
difference at \(a+b\) as the difference at \(a\)
plus the conjugate by \(5^a\) of the difference at
\(b\). Conjugation fixes \(X\) and the residue field.
Hence those residues are either zero throughout or
\(a\bmod2\). In either case their sum for \(0\le a<A\)
is zero as \(4\mid A\). Dividing the factors
\(R_{i,5^a}\) by a common one gives residue one
throughout, proving the strict cancellation.

From \(u_{i+2}^2+X^{2A}=u_{i+1}u_{i+2}\) we get
\(p(u_{i+2}+X^A)\le3A/4\). The equation for \(s_{i+3}\)
gives \(p(y_i(0)^2+X^{A^2})\le3A^2/4\). Thus for
\(i\ge2\)
\[
                  p(F_{A+t}^2+X^{A^2}F_t^2)<d(A+t)-1.
\]
When \(t>0\) the original bound on \(E_t\) already
suffices. For \(t=0\) use the strict cancellation.

## The two highest coefficients

Write \(O_{<r}\) for terms of pole order below \(r\).
Using \(F_b=\sum_{j=0}^b C_j F_{b-j}^2\) and the
first four entries
\(1,X,X+X^4,X+X^3+X^4+X^5\) gives
\[
 F_1^2=X+F_1,\quad F_2^2=X^4+O_{<3},\quad
 F_3^2=X^5+(F_1+1)X^4+O_{<4}.
\]
Removing the highest bit repeatedly by the preceding
bound now gives, for every \(b>0\),
\[
 F_b^2=X^{d(b)}+
 \big([b\ {\rm odd}]F_1+[b\equiv3\bmod4]\big)X^{d(b)-1}
             +O_{<d(b)-1}.                                   \tag{2}
\]

Each binary carry replaces two copies of \(4^i\) by
\(4^{i+1}\) in the spread, increasing it by at least
two. Thus \(d(j)+d(b-j)\le d(b)\), with equality
precisely for \(j\subseteq b\). Induct on \(b>0\) in
the equation for \(F_b\), solving for \(C_b\).
The proper submasks of \(b\) are odd in number and
each supplies a monic term of degree \(d(b)\) by
(2). The left side has lower pole order by (1).
Therefore \(C_b\) is monic of degree \(d(b)\).

Let \(c_b=[X^{d(b)-1}]C_b\) for \(b>0\), with
\(c_0=c_1=0\). For \(b\ge2\), \(d(b)/2<d(b)-1\).
At the next order the factors of \(F_1\) in (2)
cancel since the number of odd submasks is even.
The number of submasks congruent to three modulo
four is odd exactly at \(b=3\). It follows that
\(\sum_{j\subseteq b}c_j=[b=3]\), including the
two initial cases directly. The subset sum transform
is its own inverse in characteristic two, by counting
intermediate subsets. This proves
\[
          \boxed{\deg_X C_b=d(b),\qquad
               c_b=[b\equiv3\bmod4]\quad(b>0).}               \tag{3}
\]

For \(\mathcal T(H)=U(CH)\) where \(U\) extracts and
halves even powers, \(\deg_X[z^b]\mathcal T^n(1)\le
d(b)/2\) for \(n\ge1\), with equality for even \(b\).
A source at \(a>0\) contributes degree at most
\(d(a)/4+d(b-a)/2<d(b)/2\) by induction. The source
at zero contributes its monic term for even \(b\).
For the five-witness input take
\(X=u^5(1+u),\ u(0)=1,\ e_j=u^j(1+u)\), so that
\(e_1=\Delta(t)+\Delta(t^5)\). The rules are
\[
 Ue_j=[2\mid j]e_{j/2},\qquad
              X^\ell e_j=\sum_{v\subseteq\ell}e_{j+5\ell+v}.
\]
For odd \(b\), the highest index in
\([z^b]\mathcal T(e_1)\) is \(3d(b)\), using
\(\ell=d(b),\ v=\ell-1\).

## The entire polynomial projecting to one address

Let \(H^{(n)}=\mathcal T^n(e_1)\) and \(r=\log_5 w\)
in the signed group modulo \(4M\). The polynomial
for the requested address is
\[
          G_{K,r}=\sum_{a<M,\ a\supseteq r}[z^a]H^{(2K)}.
\]
This is the inverse change from \(z\) to \([5]=1+z\).
Since \(U^n(e_1 F)=F H^{(n)},\ F(0,z)=1\) and each
\(e_j=t+O(t^2)\), the desired bit is the sum modulo
two of the \(e_j\) coefficients of \(G_{K,r}\).
Equivalently, evaluate \(G_{K,r}/(1+u)\) at \(u=1\).

Suppose \(K\equiv6\bmod12,\ M>K+1\) and \(w=1\bmod8\).
The largest \(e_j\) index present in \(G_{K,r}\) is
\[
                       \boxed{M^2-3d(K)-3.}                    \tag{4}
\]
To prove this, use the [excess certificate](quadratic_line_radius_strip_singular_grid_cmdyadic.md).
A state \(z^a e_j\) at step \(n\) has nonnegative excess
\(2a-\lfloor\log_2 j\rfloor-n\), nondecreasing along
every path. The normalized states through excess six
at steps 3 and 27 are identical. At step 11 the first
two nonempty columns are \(z^6(e_2+e_3)+z^7(e_3+e_5)\).
Both columns need only excess through three. Hence
for every such \(K\),
\[
 H^{(2K-1)}=z^K(e_2+e_3)+z^{K+1}(e_3+e_5)+O(z^{K+2}).
\]
Put \(B=M-1-K\equiv1\bmod4\) and
\(D_*=d(B)=(M^2-1)/3-d(K)\).

* At \(a=K\) use \(e_2+e_3=e_1^2\), so that
  \(U(C_b(e_2+e_3))=e_1U(C_b)\). For \(b=B\)
  the leading exponent \(D_*\) is odd and the
  coefficient at \(D_*-1\) vanishes by (3).
  For \(b=B-1\) the degree \(D_*-1\) is even and
  monic. It gives the unique highest index
  \(3(D_*-1)+1=3D_*-2\) among these contributions.
  The column \(a+b=M-2\) is included exactly when
  \(r\) is even, equivalently \(w=1\bmod8\).
* At \(a=K+1\) both indices are odd. Only odd
  \(\ell\) survive, so \(b\le B-1\) gives
  \(\ell\le D_*-2\). The new index is at most
  \((5+6\ell-1)/2\le3D_*-4\).
* At \(a=K+s,\ s\ge2\), put \(L_s=d(K+s)-d(K)\).
  The final multiplier has degree at most
  \(d(M-1-K-s)=D_*-L_s\). It suffices to show
  \(j/2<3L_s-2\) for every index \(j\) arriving
  at this penultimate column.

For the last assertion count the previous \(z\)-increments
\(b_i\) backwards from \(i=0\), padding by zero beyond
the start. Each forward step gives index at most
half the old one plus \(3d(b_i)\). Nonnegative excess
at the start of the last \(l+1\) steps gives
\(\sum_{i=0}^l b_i\le s+1+\lfloor l/2\rfloor\).
By summation by parts and superadditivity of \(d\),
\[
 \begin{aligned}
 j/2&\le 1/2+\tfrac32\sum_{i\ge0}2^{-i}d(b_i)\\
    &\le 1/2+\tfrac34\sum_{l\ge0}2^{-l}d(s+1+\lfloor l/2\rfloor)\\
    &=1/2+\tfrac98\sum_{i\ge0}4^{-i}d(s+1+i).
 \end{aligned}
\]
Since \(K\equiv2\bmod4\), we have \(L_s\ge12\),
\(d(s+1)\le L_s+3\) and \(d(s+2)\le L_s+4\).
For the latter two bounds split \(K+s\) after \(K-1\)
or \(K-2\). The inequalities \(s^2/3\le d(s)\le s^2\)
follow by expanding the binary square and bounding
the sum of bits below \(2^i\) by \(2^i-1\). For
\(2\le s\le5\) the tail \(\sum_{i\ge2}(s+1+i)^2/4^i\)
is less than 5.825. For \(s\ge6\) divide by \(s^2\)
and use \(\sum_{i\ge2}4^{-i}(1+(i+1)/6)^2<2/9\).
Thus the tail is at most \(2L_s/3\) in both cases.
Substitution gives
\[
                      j/2\le5+69L_s/32<3L_s-2 .
\]
This finishes the proof of (4), including cancellation
between columns in the projection.

## Checks, cost and remaining functional

The [replay](quadratic_line_radius_strip_singular_grid_cmspread.py)
found 1,026 and 8,086 terms in the lists of width 32
and 64, with largest degrees 341 and 1,365. Both
coefficient predictions passed through \(b=63\).
All 57 nontrivial product predictions failed there.
The width-64 replay checked 2,079 carries, 96 even
degrees and 32 odd weighted degrees. At width 32 the
direct triangular series matched all 416 scalar bits.
Keeping only monic terms changed 86 of them.

For \(K=6\), the largest projected indices at depths
3, 4 and 5 were 1, 193 and 961 on all 28 selected
addresses. Every other address had a different index.
The full coefficient sums matched all 56 direct
bits, including 34 ones. These tests use all residues
without a sieve or training split.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspread.py
~~~

The initial probes and first two-width replay used
.65 M4 CPU seconds and .71 summed wall. The extended
replay took .74 CPU and .79 wall. Total **1.39 CPU
seconds**, 1.50 summed wall, peak RSS 23,003,136 bytes.
No production powers, accelerator or cloud.

At \(K=166096422,\ d(K)=18388318703322132\), the
lag-21 and lag-22 degrees are \(2^{2h}-55164956109966399\)
for \(h=166096398,166096397\). A dense vector at
either depth exceeds the traffic allowance for a
single answer. The proof only prices a dense
representation. The requested output is the parity
of the coefficients. Test whether this functional
can be computed directly under the transition,
including the high columns, without building the vector.
