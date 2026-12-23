# Theta multiplication at every dyadic spacing

For the [remaining triangle](proth_diffusion_borrowtheta.md),
multiplication by the full theta series sums the two signs of
the inner variable exactly. The resulting series has one part
independent of the spacing and one correction indexed by residue
classes. The [unfolded calculation](proth_diffusion_unfold.md)
reduces the remaining arithmetic to a slope-four divisor sum.

After switching to the odd-square coordinate \(t=\Delta(q)\),
the corrected divisor product needs a binary section span of
dimension at least **11,864,029** even if only the coefficients
through the largest requested degree are prescribed. This concerns
a recurrence for the whole coefficient sequence. The four requested
coefficients alone could admit a separate evaluation.
[Replay](proth_diffusion_multtheta.py)

## A single coefficient pairs the two signs

Let \(0<\operatorname{ord}z<\operatorname{ord}Q\) and define
\[
 K(B)=\sum_{\substack{n>0\\B\mid n}}
       \sum_{-n<j\le n} Q^{n^2-j^2}z^j,\qquad
 \Xi_{B,m}=\sum_{j\in\mathbb Z}Q^{(m-Bj)^2},\qquad
 h_m=\frac{z^m+Q^{2m}z^{-m}}{1+Q^{2m}}.
\]
For every positive integer \(B\), over the binary field,
\[
 \boxed{\displaystyle
  \Theta(Q,z)K(B)=\sum_{m>0}h_m\big(\Xi_{B,m}+Q^{m^2}\big).}     \tag{1}
\]
Indeed for \(m>0\), the coefficient at \(z^m\) from a fixed
\(n\) is
\[
 Q^{n^2+m^2}\sum_{j=1-n}^n Q^{-2mj}
       =\frac{Q^{(m-n)^2}+Q^{(m+n)^2}}{1+Q^{2m}}.
\]
At \(z^{-m}\) this is multiplied by \(Q^{2m}\). The coefficient
at zero vanishes by the even length of the interval. Adding the
positive multiples of \(B\) gives (1), with the term \(Q^{m^2}\)
removing the central index. This directly recovers the
[even-triangle identity](proth_diffusion_trunc.md) at \(B=2\).

At \(Q=q^{16},z=q\) put
\[
 {\cal D}=\{d>0:d\equiv\pm1\bmod32\},\quad
 \psi_n=\sum_{d\in{\cal D}}q^{nd},\quad H=\sum_{n>0}\psi_n,\quad
 G_a=\sum_{n>0}q^{an^2}\psi_n.
\]
Here \(a\) denotes the slope. The term independent of \(B\) is
\(G_{16}\). For a power of two \(B\), the correction is
\[
 H^B+\sum_{0<r<B/2}\Xi_{B,r}
     \sum_{d\in{\cal D}}\frac{q^{rd}+q^{(B-r)d}}{1+q^{Bd}} .
\]
Indeed the term at residue zero is \(H^B\) and the halfway
residue has cancelling opposite pairs. All other residues
group in pairs \(r,B-r\).

In the original triangle the variables are \(Q=q^{64},z=q^4\),
so the right hand side above is raised to the fourth power.
At \(B=2\) the correction becomes \(H^8\). Write
\(X_1=X(q^{16},q)=tA_5^2\) using the [offset-one roots](proth_diffusion_highdigits.md).
The corresponding constant term is
\[
 \operatorname{CT}_t S A_3 A_4 A_5^{-2}H^8 X_1^{-7\cdot 2^{L+1}},
 \quad S=\sum_{i>0}q^{i^2},\quad L=166096401 .
\]
The [even-section calculation](proth_diffusion_trunc.md)
has preperiod 16 and period two. At \(L+1\) the coefficient
at \(t^7\) after multiplying the resulting section by \(A_5^{-14}\)
is zero. The [small scales](proth_diffusion_borrowedge.md)
already have XOR one from \(B=2\) through the exact valuation
\(4T\), where \(T=2^{83048194}\). Consequently at \(B=8T\)
the correction in (1) contributes one to the constant term.
The term from \(G_{16}^4\) then accounts for the entire
\(1+\mathcal T(8T)\).

## Exact sections of the unfolded divisor sum

Let \(C\) extract even coefficients and halve their indices.
For \(M=2^s\), \(a=2^b\) with \(b\ge1\) and
\[
 J_{a,M}=G_a+\sum_{n>0}\psi_n
                   \sum_{j\in\mathbb Z} q^{a(n-Mj)^2},
\]
the sections are
\[
 C^k J_{a,M}=
 \begin{cases}
 J_{a2^k,M/2^k},&0\le k\le s,\\
 H+G_{a2^k},&s\le k\le 2s+\nu_2(a).
 \end{cases}                                                  \tag{2}
\]
Indeed the term with index \(j=0\) has been removed. The
exponent for \(j\ne0\) equals
\(n(d+an-2aMj)+aM^2j^2\). The factor in parentheses is odd.
For the stated \(k\), divisibility by \(2^k\) therefore requires
and suffices for \(2^k\mid n\). Inserting \(n=2^k r\) gives
the first line. At \(k\ge s\) the sum including \(j=0\) is
centered on the integer \(2^{k-s}r\), and every other term
cancels with its reflection. Removing \(j=0\) gives the second
line. In particular \(C^s(J_{a,M}+G_a+H)=0\).

## The corrected product has no fixed finite section span

Use the slope-four correction in the
[unfolded calculation](proth_diffusion_unfold.md),
\[
             A=H^4+t^4X_1,\qquad F=G_4+A .
\]
Here \(H+H^2=X_1=tA_5^2\), \(S^4+S=t\). The symbolic
even sections of \(SA\) enter a period-two cycle at step ten.
At step \(L+1\), degrees \(1,3,5,7\) give bits \(1,0,1,1\),
hence XOR one. The target degrees are unchanged in the
\(t\) coordinate, since even sections commute with substitution
of \(t=\Delta(q)\) and \(t=q+O(q^9)\).

Regard all the following series as series in \(t\).
Each nonzero integer power of \(t(q)\) has exponents of the
same two-adic valuation as that power. Its inverse \(q(t)\)
is also an odd series with linear coefficient one. Substitution
therefore preserves order and commutes with the even section.
For any \(k\ge0\) one has
\[
         C^k G_4=G_{4\cdot2^k},\qquad
         \operatorname{ord}C^k G_4=4\cdot2^k+1 .
\]
This follows from \(\nu_2(n(4n+d))=\nu_2(n)\) and the unique
minimum at \(n=d=1\) in the new sum. Also \(C(X_1)=0\) and
\(C(H)=H\), so
\[
       C^k F=H+G_{4\cdot2^k}\qquad(k\ge2).
\]
The first two sections \(F,CF\) start at degrees 4 and 2.
In a linear relation, degree one forces the combined \(H\) terms
to cancel. All remaining leading degrees are distinct. Thus the
even sections are linearly independent. This argument also works
for \(G_4\) alone.

Let \(D=7\cdot2^{L+1}\) and \(k_*=83048201=(L+1)/2\).
Any extension agreeing with \(F\) through \(D\) has at least
\(k_*+1\) independent even sections. To see this, restrict all
the sections \(0\le k\le k_*\) to the same precision through
\(4\cdot2^{k_*}+1\). Every input index used is bounded by
\(4\cdot4^{k_*}+2^{k_*}<D\), so the same leading-degree
argument still applies.

It remains to account for multiplication by \(S\). Write \(C_0=C\)
and \(C_1\) for extraction of the odd coefficients with the indices
rounded down after halving. For any series \(V\) and numerator \(P\),
\[
 C_0(PV/S)=
 \frac{C_0(PS)C_0(V)+C_0(tPS)C_1(V)}{S}.
\]
This follows by writing \(V=C_0(V)^2+t C_1(V)^2\).
Starting with \(P=1\), both numerator operations remain within
the set consisting of zero and the seven monomials
\[
              1,\ S^2,\ S^3,\ t,\ tS,\ tS^2,\ tS^3 .
\]
Use \(S=S^4+t\) on odd powers. Hence if the binary section
span of \(V\) has dimension \(d\), the successive even sections
of \(V/S\) span at most \(7d\) dimensions. Here the binary
section span consists of all compositions of \(C_0,C_1\)
applied to \(V\), including the empty composition.

For any \(V\) agreeing with \(SF\) through \(D\), division by
\(S\) preserves agreement with \(F\) through \(D-1\), still
sufficient by the strict inequality above. Therefore
\[
               d\ge \left\lceil\frac{83048202}{7}\right\rceil
                    =11{,}864{,}029 .
\]
The same bound holds for the product \(SG_4\) without the
correction. Taking arbitrarily many sections shows that neither
full product has finite binary section span. By the finite-kernel
criterion for algebraicity over a finite field, both products
are transcendental over \(\mathbf F_2(t)\). This obstructs a
fixed-dimensional linear recurrence for the full series in
that coordinate. It leaves open direct identities for individual
indices and recurrences tailored to the four target heights.

## Controls

At \(B,M=1,2,\ldots,128\) in powers of two, direct enumeration
checked 8,192 coefficients of (1), 8,192 coefficients of the
unfolded sum, and 16,052 section coefficients of (2).
At 8,192 input coefficients, the first six even sections of
the corrected series had rank six through a common 256
coefficients. The low-priority single-thread M4 replay used
0.0555 internal CPU seconds, 0.25 seconds elapsed and
40,615,936 bytes peak resident memory. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_multtheta.py
~~~
