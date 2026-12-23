# Twelve square parities give a sparse cost table

For \(m=332192807,\ L=166096401,\ R=2^L,\ M=2R^2=2^{m-4}\),
let \(J_b(h)\) count positive odd/even square representations of
\(b^2+h2^m\) modulo two. The bit \(J_1(29)\) is still open.
The following formula changes the intermediate calculation.

* At depth \(k\ge4\) the projected table has **\(k+6\)** nonzero
  cost positions and the full 342-state table has **\(33k+31\)**.
  At \(k=L-2\) these counts are **166,096,405** and **5,481,181,198**.
  The [147-band table](proth_diffusion_wide.md) at the same depth
  has about \(9.69\cdot10^{54}\) and \(3.20\cdot10^{56}\).
  Each choice has its own low-weight contributions.
* At \(0<x<2R\), legality leaves at most **18 positions** of width
  \(R/8\) across two intervals. Every position occurs at a smaller
  scale. The path count within one position can still be large.
* Across **all** weights, one path response is the XOR of six
  evaluations of a common function, one sum over dyadic shifts
  and at most 14 further evaluations of the common function.
  Each can be computed by a binary scan, including the entire
  dyadic sum. Combining the responses over all legal paths
  remains the expensive step.

[Replay](proth_diffusion_strips.py) · [Generating functions and eight poles](proth_diffusion_stripkernel.md)

## Selecting the twelve terms

Let \(\mathcal A=\{1,7,9,15\}\) and \(\mathcal B=\{3,5,11,13\}\).
At this exponent,
\[
 J_1(29)=
 \bigoplus_{b\in\mathcal A}\big(J_b(29)+J_b(21)\big)
 \ \oplus\ \bigoplus_{b\in\mathcal B}J_b(13).
\]
The other eleven terms individually vanish by the
[saved arithmetic certificates](proth_diffusion_shiftfree.md)
using the same list of 383 primes. All twelve heights are odd,
so the empty term \([h=2n^2]\) vanishes.

To see the choice of heights, use \(T=\Delta(z)=z+z^9+z^{25}+\cdots\).
For integer \(n\ge0\), the following sets give all \(n\) with
\([z^h]\Delta^n=1\), by multiplication through degree 29.

| \(h\) | \(n\) |
|---:|---|
| 29 | 5, 21, 29 |
| 21 | 13, 21 |
| 13 | 5, 13 |

Thus all three rows together select only 29. The first two
select 5, 13 and 29. After changing coordinates, 5 and 13 use
all eight offsets and 29 uses exactly \(\mathcal A\).

A legal remaining digit path has nonnegative digits \(d_i\)
eventually zero, \(x_i=d_i+2x_{i+1}\), and \(d_i\subseteq 2x_i+1\).
The symbol denotes inclusion of set bits. Write \(x=x_0\),
\(A=\sum_i4^id_i\), and \(D_x(z)\) for their generating polynomial
by cost \(A\) modulo two. The [two-digit truncation](proth_diffusion_highdigits.md)
gives \(29M>64A-60x-11s_0-14s_1\) with removed digits \(0\le s_i<M\).
Consequently \(x\le A<13.5M\). The original computation on this
range is the [raw two-digit response](proth_diffusion_shiftfree.md)
with the twelve terms above.

## Why the table has linear support

Set \(K=2^k\). Write \(S=W+D\) for the nonnegative cost position
\(W\) plus the state index \(0\le D\le18\). The other state
coordinates are \(q,\ell\in\{0,1,2\}\), \(\epsilon\in\{0,1\}\).
By [decimation](proth_diffusion_shiftfree.md), the row is the sum
over the twelve pairs of
\[
 [z^{Kh}]\,T^S A_{3,b}^{-\epsilon}A_{4,b}^{-\ell}A_{5,b}^{-2q}.
\]
Use the [conjugate pairs](proth_diffusion_nullrow.md) with
\(\alpha=A_{3,b}=[b\in\mathcal A]+\sum_{i\ge0}T^{2^i}\).
At fixed height, \(q=0\) cancels in pairs. For \(q=1,2\) the
level-five trace is \(T^{-14q}A_{4,b}^{2q}\). The next trace,
of \(A_{4,b}^{2q-\ell}\), uses the following values in order
of powers zero through four,
\[
             0,\quad\alpha,\quad\alpha^2,\quad
             \alpha^3+T^3\alpha,\quad\alpha^4 .
\]
Multiply by \(\alpha^{-\epsilon}\) and use \(\alpha^2=\alpha+T\).
After the height sum a term \(T^n\) gives \(J(n)\) and a term
\(T^n\alpha\) gives \(C(n)\), where
\[
 \begin{aligned}
 J(n)&=[n=29K],\\
 C(n)&=J(n)+[n=5K]+[n=13K]+[29K-n\text{ is a positive power of two}].
 \end{aligned}
\]
Indeed dyadic section first requires divisibility of the power
by \(K\), then the height table applies. Negative powers cause
no extra terms for \(k\ge4\). The lowest possible exponent is
\(-28\), so the only possible negative exponent after section is
\(-1\), supported on \(7\bmod8\), while all heights are \(5\bmod8\).

For example, row \((1,1,0)\) gives \(C(S-14)\), and \((1,1,1)\)
gives \(J(S-14)\). The replay lists all ten nonzero rows.
Applying the [eight selectors](proth_diffusion_recode.py) to the
two shift polynomials gives \(C(W)\) at the four offsets in
\(\mathcal A\), and \(C(W)+J(W)\) at the other four. The replay
verifies these as polynomial identities in the shift, independent
of \(k\). Hence the projected byte is 0x99 at \(29K\) and 0xff at
\[
             5K,\qquad 29K-2^i,\quad 0\le i\le k+3 .
\]
The putative \(13K\) cancels against the next power of two.
These are the \(k+6\) centers.

For every center \(c\), the full support includes \(c-4\) through
\(c+14\) from row \((1,1,0)\). Row \((2,2,1)\) isolates \(C(S-28)\)
and the XOR of \((2,1,0)\) and \((2,0,1)\) isolates \(C(S-25)\).
Together they cover the rest through \(c+28\). All row shifts lie
between 13 and 28. The only shift 13 is for \(J\) at the center
\(29K\), where the extra position \(29K-5\) is already covered
by the next center. Thus the union is exact. The center \(29K\)
and the seven differences from 1 to 64 give a single interval
of 97 positions. Each of the remaining \(k-2\) centers adds 33.

## The two removed digits at low weight

Define a triple \((t,w,r)\) at any nonnegative \(x\) by
\[
 \begin{aligned}
 1\le t\le 2x+1,\qquad &2t-2\subseteq 2x+t-1,\\
 1\le w\le 2t,\qquad &(2t-w)\mathbin{\&}(2w-2)=0,\\
 \sigma=\operatorname{lowbit}(w)&\in\{1,4,16,\ldots\},\\
 r\ge0,\qquad &r\subseteq 2w-r-1 .
 \end{aligned}
\]
Put \(E=32x+8t+3w-\sigma-r\). Write \(P(x,n)\) for the parity of
these triples with \(E=n\), zero for \(x<0\). Let \(B_M(x,n)\)
count them with \(E-\lambda=n\), summed over powers of two
\(2w-r\le\lambda<M\). For \(0<x<M/8\) the raw response is
\[
 f_0(x,A)=
 \bigoplus_{h\in\{5,21,25,27,28,29\}}P(x,64A-hM)
 \ \oplus\ B_M(x,64A-29M).                                    \tag{1}
\]

To prove this directly, set \(U_1=s_1+2x,\ U=s_0+2U_1\),
\(V=s_0+4s_1+16A\), \(q=\lfloor2U_1/M\rfloor\),
\(p=\lfloor2U/M\rfloor\), \(\ell=p-2q\).
The \(q=0\) trace vanishes. The subset test gives
\(s_1\le2s_1+4x+1-qM\), which rules out \(q\ge2\).
At \(q=1\) write \(s_1=M-2x-t\). The subset test becomes the
first triple condition by complementing the low bits.
The [internal carry bound](proth_diffusion_highdigits.md) gives
\(0\le\ell\le2\), and the row \(\ell=2\) vanishes.
With \(w=2t-s_0\) we now have
\(1\le w\le2t<M/2\), \(U=2M-w\), \(p=3\), \(\ell=1\).
The other subset test gives the second condition. These steps
reverse because the displayed bounds keep both digits in range.

The required low bit of \(U\) is \(\sigma\). The first residue is
\[
 R'=(32x+8t+3w-\sigma-64A)\bmod M
\]
and the second is \(R'-2w\bmod M\). The row index is
\(D=\lceil(4V-U+\sigma)/M\rceil\) with
\(\epsilon=D-\lceil(4V-3U+\sigma)/M\rceil-p\).
If \(R'<2w\), put \(r=R'\), \(\lambda=0\). The wrap gives
\(\epsilon=0\) and disjointness needs \(r\subseteq 2w-r-1\).
Otherwise separate the leading bit \(R'=\lambda+r\). Disjointness
requires \(r<2w\), since otherwise the leading bit would repeat.
We get \(\epsilon=1,\ \lambda\ge2w-r\), and the same submask
condition on \(r\). Conversely the submask gives \(r<w\), so
\(\lambda>r\) in this case. In either case
\(64A=(D-14)M-\lambda+E\).

The sharp bounds are
\[
                  32x+10\le E\le60x+10 .                      \tag{2}
\]
The low \(\log_2(2\sigma)\) bits force \(2\sigma\mid r\), since
there the right operand is the complement of \(r\).
Hence \(r\le w-\sigma\). The minimum occurs at \(t=w=1,r=0\).
At \(t=2x+1\) the choice \(w=2t\) has low bit two and is excluded.
Taking \(w=4x+1,r=0\) gives the maximum, and smaller \(t\)
give less even with \(w=2t\). Since \(A\ge x\) and \(M>10\)
we have \(D-14\ge0\). Now use the two \(q=\ell=1\) rows at
\(K=1\), where the trace argument applies for nonnegative
\(D-14\). The supports of \(C,J\) there are the six heights
in (1) and the singleton 29. This proves (1).

## Extending the strips to every weight

Use the rational functions and pole identity (4) in the
[companion proof](proth_diffusion_stripkernel.md). With
\(\gamma_a=A_{5,a}\), \(\beta_a=A_{4,a}\), \(\alpha_a=A_{3,a}\),
define
\[
 Q_a(x)=T^{14x}\gamma_a^{-4x}
      \left(T^2/\gamma_a+[\nu_2(x)\text{ even}]T^{2\operatorname{lowbit}(x)}\right)
 \qquad(x>0).
\]
For \(a=1,3,\ldots,15\) use the index set
\(I_a=\{5,13\}\cup\{29:a\in\mathcal A\}\). The exact response
for any legal positive-weight path is
\[
              \bigoplus_a\bigoplus_{h\in I_a}
              [T^{hM/2}]\,T^{32A-16x}Q_a(x).                 \tag{3}
\]

To prove (3) without a cutoff on \(x\), take the
[theta expansion before reducing either digit](proth_diffusion_highdigits.md).
With \(S_0(T)=\sum_{i\ge0} T^{4^i}\), its contribution in the
\(T\) coordinate is
\[
 S_0(T)\frac{\alpha_a\beta_a}{\gamma_a^2}
 T^{64A-4x}\gamma_a^{-8x}.
\]
Its order is at least \(64A-60x-13\), so negative powers after
the \(M\)-section are impossible. The height table therefore gives
the indices \(I_a\). The empty upper path \(x=A=0\) has zero
combined contribution, also seen directly from the two-digit
calculation above at \(x=0\), where \(E=10\) and no height works.

Take the even section, halving the retained exponents. Since
\(\alpha_a\beta_a=\beta_a^2+T^3\) and \(S_0=T+S_0^4\), the first
factor becomes \(T^2/\gamma_a+S_0^2\beta_a/\gamma_a\).
Use \(\beta_a/\gamma_a=1+T^7/\gamma_a^2\). The second summand of
this ratio produces only odd degrees and drops out at \(hM/2\).

Let \(l=\operatorname{lowbit}(x)\). By the
[valuation bound](proth_diffusion_bands.md), \(l\mid A\) and
\(l^2\le A\), hence \(l<M/8\) for \(M\ge1024\) in the original
range. All powers in \(T^{32A-2x}\gamma_a^{-4x}\) are congruent
to \(2l\bmod4l\). Since \(4l\mid M/2\), the only possible term
of \(S_0^2\) is \(T^{2l}\), present precisely for even \(\nu_2(x)\).
This proves (3). At smaller scales the replay checks the required
low-bit condition on every path it uses.

### The upper endpoint in the dyadic sum

Use \(T=y^{-2}\), \(Z=y^{-2}L(s,y)\), where \(L(s,y)\) is the
rational function in the companion proof. In that notation
\[
 P(x,n)=[s^{4x}y^{n-32x}]K_0,\qquad
 B_M(x,n)=[s^{4x}y^{n-32x}]\mathcal Z_M .
\]
In the companion proof the upper endpoint \(Z^{M/2}\) was dropped
modulo \(s^{M/2}\). Retaining it gives, for all \(x\) with \(M/8\nmid x\),
\[
 [s^{4x}]\big(\mathcal Z_M+Z^{M/2}K_0\big)
         =\sum_a (S_1+\alpha_a+1)Q_a(x),\qquad
 S_1=\sum_{P=1,2,4,\ldots,M/4}T^P.                             \tag{4}
\]
Indeed the endpoint in the telescoping sum multiplies
\(V+\sum_{4\le\sigma\le M/4}U^\sigma\) over powers of four.
Extending this to \(K_0\) adds only degrees divisible by \(M/2\),
including after multiplication by \(Z^{M/2}\). The same degree
test permits the pole extraction for (4) because any contributing
\(\sigma=4l\) is at most \(M/4\).

At height 29, the unshifted and corrected shifted terms in (1)
thus give the multiplier
\[
 S_1+\alpha_a=[a\in\mathcal A]+\sum_{P=M/2,M,2M,\ldots}T^P.
\]
The first four powers cancel heights \(28,27,25,21\) in (1).
The next supplies height 13. All later powers would require
degree at most \(-3M/2\), below the order bound
\(32A-30x-5\ge-3\). This leaves exactly (3).
Consequently the only required correction to (1) is the
coefficient of \(Z^{M/2}K_0\) at height 29.

### Fourteen additional evaluations

Write \(s\) for the variable tracking four times the weight.
Substitution of \(S=y^4s/(1+s^2)\) gives
\[
 Z=\frac{yS}{1+S^2}
 =\sum_{\substack{1\le b\le j\\ b,j\text{ odd}}}
   \binom{(j+b)/2-1}{b-1}s^j y^{4b+1}.
\]
Lucas' theorem retains exactly the pairs with
\((b-1)\mathbin{\&}((j-b)/2)=0\). For each define
\[
 x'=x-jM/8,\qquad h'=29.5+4j+2b .
\]
Raising \(Z\) to the power \(M/2\) gives a contribution
\(P(x',64A-h'M)\). From (2), a surviving term requires
\[
 4x+64(A-x)\le(29.5+2b-3.5j)M+10 .                           \tag{5}
\]
As \(x\ge jM/8\), we need \(4j\le29.5+2b\) by half-integrality,
so \(j\le13\). This leaves 15 pairs.

For any legal \(x>0\) let \(N\) be the least power of two
strictly above \(x\). With \(d_0=x-2x_1\) the subset test says
\(d_0\mathbin{\&}(x+2x_1+1)=0\). Their sum \(2x+1\) carries
the bit \(N\) and \(d_0<N\), so
\[
 A-x\ge 2x_1\ge N-x-1,\qquad
 4x+64(A-x)\ge4N-4+60(N-x-1).
\]
For \((j,b)=(9,5)\), (5) has right side \(8M+10\).
Since \(x\ge9M/8\), only \(N=2M,\ x=A=2M-1\) can contribute.
Now \(x'=7M/8-1\) and the target excess is 14 below the maximum
in (2). Set \(u=2x'+1-t,\ v=2t-w\). The equation becomes
\(14u+3v+\sigma+r=18\). Testing \(u=0,1\) and \(0\le v\le5\)
leaves the following four \((u,v,\sigma,r)\),
\[
            (0,3,1,8),\ (0,5,1,2),\ (1,0,4,0),\ (1,1,1,0).
\]
The tests here only depend on the low bits. In particular
\(w=7M/2-2-2u-v\) and \(M\ge128\) suffices. They cancel.

The remaining set \(\mathcal C\) is given by the table.

| \(j\) | \(b\) |
|---:|---|
| 1 | 1 |
| 3 | 1, 3 |
| 5 | 1, 3, 5 |
| 7 | 1, 5, 7 |
| 9 | 7, 9 |
| 11 | 9, 11 |
| 13 | 13 |

All terms in (1) satisfy \(4x+64(A-x)\le29M+10\) and (5) is
at least as restrictive. Therefore \(N\le4M\) and the complete
screening bit is
\[
 \boxed{\displaystyle
 J_1(29)=\bigoplus_{\substack{0<x<4M,\ x\le A\\
                64A\le29M+60x+10}}
 [z^A]D_x(z)\left(
 f_0(x,A)+\bigoplus_{(j,b)\in\mathcal C}
 P(x-jM/8,64A-(29.5+4j+2b)M)\right).}                       \tag{6}
\]
This includes the region above \(M/8\), with \(A<269M/64\).
At each lower weight \(x<M/8\) all fourteen extra terms vanish.
The counts in the projected table refer to formal cost arguments
at a fixed split. Equation (6) sums many digit paths with the
same cost argument and with different binary weights.

## The 18 positions at the earlier split

Now restrict to \(0<x<2R\), as in the
[upper cost construction](proth_diffusion_windows.md) at \(k=L-2\).
Write \(F=R/8\ge16\), \(M=128F^2\), and \(W=\lfloor A/F\rfloor\).
By (2), \(0<E/64<15F<F^2\). From (1) the only possible values of
\(\lfloor A/F^2\rfloor\) are \(10,42,50,54,56,57,58\), including
the possible subtraction of \(\lambda/64\le F^2\) at height 29.

Each ordinary radix-four digit two forces an incoming carry,
since no legal digit is two modulo four. By the
[nonnegative carry rule](proth_diffusion_borrow.md), the
ordinary binary weight of each upper digit two must therefore
increase by at least one unit at that place. The resulting
minimum weights in units of \(F\) are respectively
\(9,21,15,17,18,19,21\). Since \(x<16F\), the only possibilities
are \(A=2hF^2+\delta\), \(64\delta=E\), with \(h=5,25\).
Thus these two strips use the same function \(P(x,64\delta)\).
For the second strip the borrowed-digit identity applies
throughout, with high weight 13. It also applies at height 5
for \(x<10F\), with high weight 7.

For the second strip write \(x=16F-y\), \(1\le y\le F\), and
\(u=t-1\). The first triple test says
\(2u\mathbin{\&}(2x-u)=0\). When \(u<16F\), complementing below
\(32F\) gives \(2u\subseteq2y+u-1\). Thus \(t\le2y\) and
\(E-32x<14t\le28y\), so \(\delta<8F\). For \(u\ge16F\),
\(E-32x\ge8t+2w>128F\), hence \(\delta>9F\).
Combining with (2) gives the following complete upper bound.

| \(h\) | Minimum \(x\) | Possible \(W-2hF=\lfloor\delta/F\rfloor\) |
|---:|---:|---|
| 5 | \(9F\) | 4 through 14 |
| 25 | \(15F\) | 7 and 9 through 14 |

For \(F=128\), the replay verifies an actual \((x,\delta)\) in
each of these 18 classes with \(P(x,64\delta)=1\). The path
coefficient is one at that height and zero at the opposite height,
so those equal arguments survive pairing. No assertion about
whether each class contributes an odd total at prize size follows.

## A binary scan for each response

Set \(u=t-1,\ v=w-1\). The three tests become disjointness of
the pairs
\[
 (2u,2x-u),\quad(2v,2u+1-v),\quad(r,2v+1-2r)
\]
with nonnegative operands. Track the preceding bits of \(u,v\)
and binary carries in the three right operands and in
\(32x+8u+3v+11-\sigma-r\). The first zero bit of \(v\) is the
sole one of \(\sigma=\operatorname{lowbit}(v+1)\), which must
occur at an even position. Check the emitted bits of \(E\) while
reading \(x\) from low to high. Accept with all carries zero,
both preceding bits zero and the low bit found. Any valid \(E\)
is large enough to contain all the input digits and clear those
carries because \(u\le2x,\ v\le4x+1,\ r\le v\) and (2) holds.

The replay builds 374 reachable carry states and XORs parallel
edges. After six low zero bits of \(E=64\delta\) with all
corresponding \(x\) bits allowed, close the row span under all
four bit-pair matrices. It has dimension 298. Closing the terminal
column backwards gives dimension 282. Their pairing matrix has
binary rank **272**. Thus after that prefix, 272 dimensions
suffice and are necessary for a linear representation with these
input symbols and all finite suffixes. Indeed the row space
modulo rows annihilating every suffix realizes this rank, and
every such representation factors the same pairing. This result
concerns a single function \(P\) on unrestricted bit inputs.
The [earlier 481-state obstruction](proth_diffusion_reflect.md)
concerns a different weighted sum.

For \(B_M\), choose exactly one bit of \(\lambda\) below \(M\),
subtract it in the output carry and track the additional carry
of \(\lambda-2v-2+r\). Require this last carry to finish at zero.
Sign extension permits a negative output target. Four extra bits
above \(x\) and enough to cover \(M\) and the signed target suffice.
This evaluates all dyadic shifts together. The number of digits
read for one pair is \(O(\log M)\) on the domain of (6).

## Checks

The reverse digit recursion verified the support sets at depths
4 through 64. At depths zero through three the full counts were
58, 87, 114 and 135. Direct Lambert-series expansion checked
150,840 bits at depths zero through six. Literal digit pairs
agreed with (1) in 9,822 positive-weight tests at \(M=16\) through
256, including 644 ones. The linear scan agreed with 30,144
triple calculations. The [independent pole replay](proth_diffusion_stripkernel.py)
checks all 64 Laurent rows in its smaller model.

At each of the following scales the replay generates \(D_x\)
over the entire original truncation, uses the original two-digit
recursion for each odd coefficient, and compares (6) term by term.
The last column records the XOR of all twelve square parities at
that scale. Each was also checked separately by counting positive
integer squares. The eleven auxiliary vanishings use the prize
exponent only.

| \(M\) | Positive \((x,A)\) pairs | Ones | Changed by corrections | Twelve-term XOR |
|---:|---:|---:|---:|---:|
| 128 | 1,613 | 237 | 126 | 1 |
| 256 | 5,883 | 763 | 412 | 1 |
| 512 | 23,037 | 2,570 | 1,503 | 0 |

Across **30,533 pairs** the corrections changed 2,041 answers.
All fourteen retained terms were exercised. The low-priority
single-thread replay used 9.3649 internal CPU seconds, 10.08
elapsed seconds and 107,085,824 bytes peak resident memory.
These measurements cover the reduced checks only.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B proth_diffusion_strips.py
~~~
