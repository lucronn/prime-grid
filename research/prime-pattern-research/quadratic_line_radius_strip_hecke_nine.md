# Order-nine screen for the target modulo 81

## Protocol · 2026-12-19

Use the [three-child construction](quadratic_line_radius_strip_hecke_children.md)
at \(A_e=p^{2e}(p+3v^2)\) and split the sign classes of
\(u\) modulo 27. Test the order-nine Fourier component of
the two simultaneous screenings. The correction alone
would give odd parity at \(N=p^{2e+1}\bmod81\), in particular
at one when \(p=1\bmod81\). Check all nine sign classes,
including the multiplication by the screen prime in each
lower row. Reject a universal operator identity on a
single nonzero Sturm vector.

First test the current valuations six at 7 and three at
31 with \(e=5\). Search increasing powers of these primes
for a uniform cancellation. If needed, inspect products
of the two operators and test whether a smaller simultaneous
screen works. Compare direct ternary coefficients and
the previous failures on small centers. Keep one low-priority
local thread, no target-sized coefficients or prime tests.

## A sufficient screen and a universal period

For a prime \(p=13\bmod24\), odd \(0<v<p\) with \(3\nmid v\)
and \(e\ge1\), put \(A=p^{2e}(p+3v^2)\). Give each
positive odd \(u\), \(3u^2<A\), the [norm mark](quadratic_line_radius_strip_other_forms.md)
\(f(N)=\tau(N)/2\bmod2\) at \(N=A-3u^2\). If
\[
                     v_{43}(p+3v^2)=9,
\]
then on \((u,3\cdot43\cdot p)=1\) the nine sign classes
modulo 27 have odd parity **only at**
\(u=\pm p^ev\bmod27\). This class is exactly
\(N=p^{2e+1}\bmod81\). In particular \(p=1\bmod81\)
selects the target one. This works uniformly in \(e\).

At \(p=1\bmod43\), choose \(v=\pm10\bmod43\), then lift
\(p+3v^2=0\bmod43^9\) by the unit derivative \(6v\) and
choose any nonlifting next digit modulo \(43^{10}\).
The local TF24 condition \(N=1\bmod43^2\) allows
\(u=\pm334\bmod1849\). More generally the local center
condition requires \((-3p/43)=1\). At \(p=1621\) it is
\(-1\), so this particular auxiliary choice is unavailable
there.

For every split prime \(r=1\bmod3\) the correctly scaled
raw screen has **period dividing 126** in its valuation
index. In particular it vanishes at every positive multiple
of 126. At \(r=1621\) period 42 suffices. Thus replacing
\(e\) by \(e+63\), or by \(e+21\) at 1621, preserves the
normalized \(p\)-screen operator. Undoing the normalization
and returning to a particular class also requires the
known scaling of the upper index and the correction class.
For \(p=1621=1\bmod81\) these local permutations are trivial.

## An order-nine Fourier component

Let \(z\) be in the upper half-plane, \(q=e^{2\pi iz}\),
\(\zeta=e^{2\pi i/9}\), and let \(\chi(4)=\zeta\) define
the even character of order nine modulo 27. The class of
4 generates the units modulo signs. In characteristic two
\(\Phi_9(X)=X^6+X^3+1\) is irreducible since 2 has order
six modulo nine. Thus one \(\mathbb F_{64}\) value recovers
the six primitive order-nine frequencies by conjugation.
The [previous three components](quadratic_line_radius_strip_hecke_children.md)
give the values at the cube roots of unity. Together these
determine all nine binary parities by \(X^9-1=(X^3-1)\Phi_9(X)\).

Write \(h(k)=k(3k-1)/2\). At \(A=8n,\ n=2\bmod3\), the
raw parity weighted by \(\chi(u)\) is the coefficient at
\(q^n\) of
\[
 H(z)=\eta(3z)^{13}q^{3/8}
 \sum_{k\in\mathbb Z}(-1)^k\chi(6k-1)q^{9h(k)} .
\]
This is the [Euler projection](quadratic_line_radius_strip_primitive_hecke.md)
with \(u=|6k-1|\). The map \(k\mapsto h(k)\) permutes
the classes modulo nine, as \(2(h(k)-h(l))\) is \(k-l\)
times a unit. Expand the periodic function
\(w(h(k))=\chi(6k-1)\) in the nine characters
\(\zeta^{jh}\). The corresponding forms are
\[
 F_j(z)=\eta(3z)^{13}q^{3/8}E(\zeta^j q^9)
       =\eta(3z)^{13}\eta(9z+j/9)\exp(-2\pi i j/216).
\]

### Level and character

On \(\Gamma_0(2187)\) take
\(\gamma=\left(\begin{smallmatrix}a&b\\c&d\end{smallmatrix}\right)\)
with \(c>0\) odd. Put \(B=9b,\ C=c/9\) and take \(j'\)
with \(j'=d^2j\bmod27,\ j'=j\bmod8\). Moving \(\gamma\)
past the translation on \(9z\) changes the entries
\(a,B,C,d\) to
\[
 a'=a+Cj/9,\quad
 B'=B+(jd-aj')/9-Cjj'/81,\quad
 C'=C,\quad d'=d-Cj'/9 .
\]
Since \(243\mid C\) and \(ad=1\bmod27\), \(B'\) is an
integer divisible by three. The square-root factors in
the eta ratio agree. In the odd-\(C\) multiplier formula
\[
 (d/C)\,\zeta_{24}^{(a+d)C+(1-C^2)Bd-3C},
\]
the symbol is unchanged because every prime divisor of
\(C\) divides \(C/9\). The trace term changes by
\(C^2(j-j')/9\), divisible by 24. The mixed term changes
by a multiple of 24 since \(C^2=1\bmod8\) and \(3\mid B,B'\).
This proves that \(F_j\) transforms by the parent character
\(\chi_{-3}\), replacement \(j\mapsto j'\), and the phase
\(\exp(2\pi i(j'-j)/216)\). Even \(c\) follows by multiplying
on the left by
\(\left(\begin{smallmatrix}1&0\\2187&1\end{smallmatrix}\right)\)
as in the previous level check. The translated eta products
are cuspidal since rational translations and dilations carry
rational cusps to rational cusps and both eta powers are
positive.

The phase and new frequency send \(\zeta^{jh}\) to
\(\zeta^{jh'}\) where \(24h'+1=d^2(24h+1)\bmod27\).
Indeed \(j'-j\) is divisible by 24 and this follows by
multiplying the exponent relation by 24. Since
\(24h(k)+1=(6k-1)^2\), multiplying a unit by \(d\)
takes the indicated square to the new one. Equal unit
squares modulo 27 determine the same sign class. Thus
\(w(h')=\chi(d)w(h)\), and
\[
 H\in S_7(\Gamma_0(2187),\chi_{-3}\chi).
\]

Put \(G=H\otimes\chi^4\), with coefficients
\(b(n)=\chi^4(n)[q^n]H\). The level stays 2187. In the
Gauss sum of the translates \(H(z+j/27)\), reindexing
by \(j'=d^2j\bmod27\) is valid since \(27^2\mid c\)
and \(d-cj'/27=d\bmod27\). It contributes
\(\chi^8(d)\) and gives the real character \(\chi_{-3}\).
Each of the six integral coefficient components in
\(1,\zeta,\ldots,\zeta^5\) is a modular form at this
same weight, level and character. Indeed replacing the
primitive character by any conjugate gives the corresponding
conjugate \(q\)-series, and one can invert the six
conjugate embeddings. The index is 2916 and the Sturm
bound is \(7\cdot2916/12=1701\). Squaring a difference
reduces the check to trivial character at weight 14 and
bound 3402.

## Binary Hecke algebra and correct scaling

Write \(T_s\) for the Hecke operator on \(G\) and \(S_s\)
for that on \(H\), \(3\nmid s\). In characteristic two
\[
 [q^m]T_sG=\sum_{\substack{d\mid(s,m)\\d\ {\rm odd}}}
 b(sm/d^2)=\chi^4(sm)[q^m]S_sH .
\]
Even terms vanish by the weight factor \(d^6\), and
\(\chi^{-8}(d)=\chi(d)\). For a split prime \(r\),
put \(t=T_r\). Define
\[
 D_0=0,\quad D_1=t,\quad
 D_j=T_{r^j}+T_{r^{j-2}}=tD_{j-1}+D_{j-2}\quad(j\ge2).
\]
The coefficient at \(m\), \(r\nmid m\), on the two rows
before the extra twist is
\[
 [q^{mr^j}]H+\chi(r)[q^{mr^{j-2}}]H .
\]
Indeed the common multiplier of this expression is
\(\chi^4(mr^j)\). The lower weight \(\chi(r)\) is exactly
the permutation \(u=rw\). Products at distinct primes
give the same simultaneous comparison by commutativity.
At \(j=1\) only the upper term enters.

By the [joint Sturm-duality argument](quadratic_line_radius_strip_hecke_children.md),
all \(T_sG\) with \(s=1\bmod3\) lie in the **binary** span
of \(T_nG,\ n=1,4,\ldots,1699\). Apply the argument on
the joint binary span of the \(T_m\) applied to each of
the six components of \(G\), \(m=2,5,\ldots,1700\).
It is supported on indices \(1\bmod3\). The functional
at \(s\) is a single binary combination of the 567
indicated coefficient functionals, so symmetry in the
two Hecke indices gives the claim simultaneously on all
six components. Equality on the cyclic generator
persists under every commuting operator.

The [finite computation](quadratic_line_radius_strip_hecke_nine.py)
first uses the full \(567\times567\) table of field entries
and binary row reduction. It finds rank 39. The independent
indices are the 35 numbers \(1,4,\ldots,103\) and
\(109,112,124,199\). The pivot bits occupy only the seven
coefficient positions \(2,5,\ldots,20\). This allows every
later product to use only those positions and
\[
 T_i T_jG=\sum_{\substack{d\mid(i,j)\\d\text{ odd}}}
 T_{ij/d^2}G .
\]
The highest product index needed for the basis is
\(199^2\cdot20<1701^2\). Projecting to pivots is sufficient
because the preceding span assertion applies to every
\(T_{ij/d^2}G\).

Each of the 39 basis operators satisfies \(t^{16}G=t^2G\).
The check uses repeated binary squaring of the product-table
diagonal. The same identity holds on every binary sum since
the operators commute. Reducing the discrepancy recurrence
modulo \(t^{16}+t^2\) gives
\[
 (D_{126},D_{127})=(0,t).
\]
Equivalently \(D_{63}(t)\) vanishes on \(\mathbb F_8\)
since \(t=\lambda+\lambda^{-1}\) there with
\(\lambda\in\mathbb F_{64}^{\times}\), and
\(D_{63}(t)=\lambda^{63}+\lambda^{-63}\).
The explicit two-term reduction proves periodicity including
nilpotent contributions. The lower components have \(t^4=t^2\)
and the corresponding period six. This proves the claimed
universal period. Index-specific order-nine checks give

\[
\begin{array}{c|rrrr}
 r&7&31&43&1621\\ \hline
 \text{first positive }j\text{ with }D_j=0&63&126&9&42\\
 \text{verified period}&126&126&18&42
\end{array}
\]
The two notions differ for odd first zeros. At 43 the
ordinary \(T_{43}\) vector is zero and the cubic mask is
35 in the previous basis, with \(D_9=0\). Hence **all**
frequencies vanish at that valuation.

## Screening and the surviving correction

For \(r\ne13\bmod24\) dividing \(A\), the terms \(r\mid u\)
are unmarked at exact valuation one of \(A\), since
\(v_r(N)=1\) cannot occur in a mark. At valuation at least
two they contribute precisely the scaled lower row by
\(f(r^2M)=f(M)\). Thus the comparison \(D_j\) removes
these terms. With \(r=43,\ j=9\), both the row at \(A\)
and that at \(A/p^2\) vanish after removing \(43\mid u\),
separately in every sign class.

The comparison at \(p\) has the extra term
\([M=py^2]\) from \(f(p^2M)+f(M)\). Dividing the
resulting equation by \(p^2\) repeatedly leaves
\(3w^2+py^2=p+3v^2\). It gives \(w\le v\) and
\(w=\pm v\bmod 2p\) by oddness. Since \(v<p\), exactly
\(w=v,\ y=1\) survives. The correction is at \(u=p^ev\),
prime to 43. In particular the answer after both screens
is a singleton **of parity classes**. The correction
parameter itself was excluded by the \(p\)-screen.

## Old mixed screens and a bounded search

At the prime \(p=70309\), \(p=325\bmod1296\) and
\(p=1\bmod(7\cdot31)\), both previous uniform operator
products fail. At \(e=5\) the masks of
\(D_{10}(T_p)D_k(T_r)G\) for \((r,k)=(7,6),(31,3)\)
are respectively 0x24284e6156 and 0x54d8a88c6c, with
the first basis operator as the low bit.
At \(m=23,\ n=mp^{10}r^k\) they leave odd parity in
the actual \(8n-3u^2=1\bmod81\) class, respectively
\(\pm1,\pm8\bmod27\). These are raw operator witnesses.
They impose no extra equation \(8mr^k=p+3v^2\), so a
relation confined to such centers is still possible.

To recover these classes, undo the upper \(\chi^4(n)\)
twist on the coefficient at \(m\). The lower frequencies
already vanish by the previous results. For the resulting
degree-below-six representative \(P\) modulo \(\Phi_9\),
the unique class polynomial of degree below nine is
\[
            P+(P\bmod(X^3+1))\Phi_9(X).
\]
It is zero modulo \(X^3+1\) as required. Its bit at \(i\)
is the parity on \(u=\pm4^i\bmod27\). The same recovery
matched direct unscaled norm counts with \(r\nmid u\)
for the earlier failures at \(A=40r^k\).
The Euler table also matched two direct positive-square
markers at all 567 possible Sturm indices.

As a bounded comparison, take all split primes \(r\le4096\)
other than \(13\bmod24\), charging the full modulus
\(r^{k+1}\) to specify exact valuation \(k\). Search every
single or distinct-prime pair costing at most \(43^{10}\)
in product of moduli, with no extra restriction on \(p\)
beyond local feasibility. Of 794 singles and 60,420 pairs,
six pass the primitive order-nine check and four pass
every component. In increasing full-modulus order these are
\[
 (7^3,1321^3),\quad (1321^1,2203^2),\quad
 (1321^1,2251^2),\quad 43^9 .
\]
The least product here is \(7^4\cdot1321^4=7\,311\,448\,588\,126\,081\).
The one-prime choice needs \(43^{10}=21\,611\,482\,313\,284\,249\).
Both are below 55 bits. These minima concern complete raw
annihilation in this finite list. Overlap with a pre-existing
CRT modulus changes the marginal cost.

## Reproduction and scope

Run `/usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_hecke_nine.py`.
One low-priority Apple M4 thread on Python 3.14.6 used
1.47 CPU seconds, 12.15 wall seconds and 24,756,224 bytes
peak RSS in the complete replay. Including preliminary
checks used 6.23 CPU seconds, 93.83 wall seconds including
an interactive exploration lasting 78.93 seconds,
and 32,669,696 bytes peak RSS. No cloud, GPU or fitting.

This is an exact identity on complete progressions with
supplied center data. An odd class still contains composite
marks and labels outside the digit band. No individual
primality test, proof or verification cost is saved yet.
In particular, a sole correction at \(p^{2e+1}\) cannot
give the full cubic target \(N=1\bmod D\) when
\(D=3^a,\ A<D^3\). For \(h=2e+1\), lifting the exponent
and \(4\mid p-1\) give
\[
 3^{v_3(p^h-1)}\le h(p-1)/4<p^{h/3}<D .
\]
The strict middle bound holds at \(h=3\) and the ratio
of left to right decreases by \((h+2)/(hp^{2/3})<1\)
at each step. A further result must account for another
source of parity, the size cut or the proof family.
