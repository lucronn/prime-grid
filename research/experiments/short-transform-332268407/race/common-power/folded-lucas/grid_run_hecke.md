# How many weights survive in the 52-bit calculation?

For either of the two field sums, combining repeated inverse-series
positions across the nine layers leaves at least
**\(7\cdot2^{48409548}+9\) nonzero weights**. A subsequence of the
weights has binary matrix rank \(2^{48409545}\) when split at that
many rows. Any linear recurrence for the subsequence has length
greater than \(2^{145228633}\), even over the decoder field.

These are bounds on the weights. Evaluating their dot product by
exploiting the specific inverse-series inputs remains open.

## Combining the nine layers

Use the [inverse calculation](grid_run_theta.md) and its
[groups of eight](grid_run_octets.md). Let \(H=L^2=24M+1\),
\(D=W+W^4\), \(W=\sum_{s>0,\,3\nmid s}q^{s^2}\), and
\(v\) be the compositional inverse of \(W\). Set
\[
 d_k=[q^H]W^k(1+W^3),\qquad
 b_j=[q^H]D W^{24j},\qquad 1\le j\le M.
\]
The weights are \(d_1=1\) and \(d_{24j+1-3i}=b_j\) for \(0\le i<8\),
zero elsewhere. Equivalently \(d_k=[q]T_H(W^k+W^{k+3})\), using
the level-nine Hecke argument with powers padded to weight \(H+3\).
The small-weight nilpotence used to evaluate the first group therefore
faces a growing space of forms.

Put \(K=2^{22}\), \(\beta=\alpha\) or \(\alpha^3\),
\(\gamma=\beta^K\), and \(B_1=2^{186964203}\).
The corresponding moment is exactly
\[
 \beta\sum_{\ell=1}^{4^8H} e_\ell
 [w^{B_1\ell-13}]\sum_{i=0}^{K-1}\beta^i v(w)^{-(12i+5)},\qquad
 e_\ell=\sum_{s=0}^8\gamma^s d_{\ell/4^s}
\]
with nonintegral subscripts giving zero. The degree of \(\gamma\) over
\(\mathbf F_2\) is 26. Its order is at least \((2^{26}-1)/3\), larger
than the multiplicative group of any proper subfield. Hence every
nonempty subset contributes a nonzero weight.

Let \(J\) count the ones among the \(b_j\). Each active group contributes
six indices with \(4\nmid k\) and two with \(4\mid k\).
The singleton also has \(4\nmid k\). Across the nine layers
the \(9(6J+1)\) positions from \(4\nmid k\) are distinct by 2-adic
valuation. The last layer contributes \(2J\) more with valuation at
least 18. Thus at least \(56J+9\) weights survive. Also
\(e_{24j+1}=b_j\) since only the first layer contributes there.

## A full-rank split

For a power of two \(B\ge32\) with \(B^3/16\le H\), put \(C=B/8\).
Extend \(b_j\) by zero for \(j>M\). Then
\[
                  (b_{r+Cn})_{1\le r\le C,\ n\ge0}
\]
**has rank \(C\)**. In particular \(J\ge C\), and the eight indices per
active group cover every residue modulo \(B\), since \(24r+1-3i\)
runs through all residues as \(r,i\) vary. The rank also bounds the
number of terms in any decomposition as \(\sum_i f_i(r)g_i(n)\).

Write \(S_{b,B}\) for retaining exponents congruent to \(b\bmod B\)
without renumbering. We use two facts from the
[cyclic theta tower](proth_eta_field.md) and its
[pole bounds](proth_eta_window.md). Over \(k(W)\), \(k=\overline{\mathbf F}_2\),
the sections of \(D\) for \(B=2^s\), \(s\ge3\), belong to an extension of
degree \(B/8\). Its automorphisms multiply section indices by the odd
squares modulo \(B\), transitively on residues 1 modulo 8. The sections
are integral over \(k[W]\) and have pole order at most
\(4^{s-1}=B^2/4\) above infinity, normalized to give \(W\) pole order one.
Indeed each nonzero section is the sum of one level-\((s-1)\) odd-square
series for \(q\) and one for \(q^9\). The tower recursion bounds these by
\(4^{s-1}\), starting with polynomials of degree at most 12 at level two.

The same properties and pole bound hold for sections of \(W\). Expand
\(W=D+D^4+\cdots+D^{4^{u-1}}+W^{4^u}\), \(u=\lceil s/2\rceil\).
A term with residual modulus \(B/4^i\ge8\) costs at most
\(4^i(B/4^i)^2/4\) in pole order. At residual modulus two or four
the whole \(D^{4^i}\) costs at most \(2B\), as does the final term.
Here \(2B\le B^2/4\). Multiplying series convolves the sections and
preserves the simultaneous action on indices.

Take a nonzero binary combination \(F=D\sum_{r=1}^C a_r W^{24r}\).
It is nonzero by distinct leading powers and supported on 1 modulo
24. Transitivity implies \(S_{H,B}F\ne0\). To bound its pole, write
\(24r=Bt+u\) with \(t\le3\), \(0\le u<B\), \(8\mid u\). The factor
\(W^{Bt}\) costs at most \(3B\). For each set bit \(2^i\) of \(u\)
with \(B/2^i\ge8\), the sections of \(W^{2^i}\) cost at most
\(B^2/(4\cdot2^i)\). Summing from \(i=3\) costs at most \(B^2/16\).
At residual modulus four the sections of \(W\) are \(D,W^4\), still
within this estimate. At modulus two allow an additional \(2B\).
Including \(D\), the total is at most \(5B^2/16+5B\le B^2/2\).

The norm of this section is a nonzero polynomial in \(W\) of degree
at most \((B/8)(B^2/2)=B^3/16\). All conjugates are integral power
series, and \(W\) starts at \(q\). Thus the first exponent \(a\) of
the section is at most \(H\). Since \(a\equiv H\) modulo both \(B\)
and 24, \(n=(H-a)/(24C)\) is a nonnegative integer. Multiplying by
\(W^{H-a}\), a series in \(q^B\) with leading term \(q^{H-a}\), gives
\[
          \sum_{r=1}^C a_r b_{r+Cn}=[q^H]F W^{H-a}=1.
\]
This proves independence over the binary field, hence over extensions.
The [actual bit length](proth_binary_interval.md) gives
\(H\ge2^{145228640}\), allowing \(B=2^{48409548}\).

## A recurrence would require a very long state

Suppose \(0\le l<M\) and \(\sum_{i=0}^l c_i b_{j+i}=0\) for every
\(1\le j\le M-l\), with coefficients in \(k\) not all zero.
Set \(X(z)=\sum_{j=1}^M b_j z^{M-j}\), \(Q(z)=\sum c_i z^i\).
Then \(QX=P\bmod z^M\) for some \(\deg P<l\).
This covers recurrences in either direction and allows \(Q(0)=0\).

Formal change of variable in a residue, using \(qW'/W=1+W^3\), gives
\(d_k=[w^{H-k}](w/v(w))^H\). The octets imply
\[
       (w/v(w))^H=(1+w^3)^7 X(w^{24})\pmod {w^{H-1}}.
\]
Let \(a=H\bmod16\in\{1,9\}\), \(s=\operatorname{ord}_0 Q\).
Substitute \(w=W(q)\), multiply by \(W^{16-a}Q(W^{24})^2\) and put
\[
 S=W^{16-a}(1+W^3)^7 P(W^{24}) Q(W^{24})
  =D^7 G,\qquad G=W^{9-a}P(W^{24})Q(W^{24}).
\]
This agrees with \(q^{-H}W^{H+16-a}Q(W^{24})^2\) up to an error
of order at least \(H+15-a+24s\). The latter expression is supported
on \(-a\bmod16\) and starts at \(16-a+48s\), strictly earlier since
\(s<M\). Thus one of \(S_{7,16}S,S_{15,16}S\) starts at this exponent,
the other at or after the error bound. They are conjugate in the
quadratic tower, so both are nonzero. Their product has order at least
\(H+31-2a\).

Write \(D_1=S_{1,16}D\) and \(G_8=S_{8,16}G\).
All powers in \(G\) are multiples of eight in \(W\). Since
\(W^8=D^8+W^{32}\), the polynomial \(G_8\) has degree at most
\(\deg G+24\). Since \(D^6\) has support 6 modulo 16,
\[
 S_{7,16}S=D^6(D_1G+D G_8).
\]
The pole bound on \(D_1\) is 64, so the pole of either section is
at most \(24+64+\deg G\). Their product is a polynomial, and
\(\deg G\le9-a+24(2l-1)\). Comparing order with degree yields
\[
           H+31-2a\le2(88+9-a+24(2l-1)),\qquad H\le96l+115.
\]
Consequently even a constant-matrix linear generator for the combined
weights needs more than \(2^{145228633}\) coordinates. Sampling at
\(24j+1\) would otherwise yield a shorter recurrence by Cayley–Hamilton.

## Checks

The [replay](grid_run_hecke.py) tested 2,100 nonzero section combinations
at moduli 32 and 64. Their largest first exponents were 553 and 2,161.
All 30 eligible matrices had full row rank. Berlekamp–Massey checked
43 sequences and direct inversion checked five. At \(H=131^2\) the
715-bit sequence had recurrence length 359. The nine layers used
20,602 distinct inverse positions against a lower bound of 17,985.
All 511 nonempty layer subsets had nonzero weight for both field elements.
The single-thread replay took 1.47 seconds elapsed.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_run_hecke.py
~~~
