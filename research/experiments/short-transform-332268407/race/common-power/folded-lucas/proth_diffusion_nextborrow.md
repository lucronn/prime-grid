# A stationary recurrence for the next borrow block

Use the [borrow decomposition](proth_diffusion_borrowedge.md).
For every power of two \(T\ge32\), the next block reduces to
four functions of a dyadic scale. With \(E\) defined below, put
\[
 A(F)=E_{5,1}(F),\quad B(F)=E_{6,1}(F),\quad
 C(F)=E_{7,1}(F),\quad D(F)=E_{8,2}(F).
\]
Then, summing over powers of two in characteristic two,
\[
 \boxed{Q_{8T}=A(T)+C(T)+D(T)+A(T/2)+A(T/4)
                  +\sum_{32\le F\le T} B(F).}                 \tag{1}
\]
Each \(E\) is one scalar coefficient at tower depth
\(3+\log_2 F\). The number of requested coefficients at
\(T=2^{83048194}\) is 83,048,195. Their degrees still grow
quadratically with \(F\). The target block remains open.
[Replay](proth_diffusion_nextborrow.py)

## Splitting the high digits

Let \(W=8T\). For a path of weight \(W-e,\ e>0\), split just
above places smaller than \(F\le T\). Let its upper digits have
weight \(W/F-l\) and cost \(v\) in scaled units. Its lower
digits have weight \(lF-e\) and cost \(hF^2+b,\ 0\le b<F^2\).
Since their largest place is \(F/2\),
\[
             1\le e\le(l-2h)F,\qquad 0\le2h<l .
\]
When \(e\le F^2\), the high part of \(28N-e\) consists of
the initial 110 followed by ones down to the split in cost bits.
In the [signed machine](proth_diffusion_lowzero.md) take the
column after pairing these bits with cost prefix \(v+h\).
The remaining bit inputs are \((-e\bmod F^2,b)\).
Denote the sum for this lower problem by \(H_F(l,h,V)\) for
column \(V\), including all choices of the lower digits.

For the digit at \(F/2\), the incoming weight can be treated as
\(-l\), since the actual weight differs by \(W/F\) and the digit
is smaller than \(2l\le2W/F\). Let \(r\) be the leading base-four
digit of \(b\), and \(a\) the chosen path digit. The child has
\[
 l'=2l-a,\qquad h'=4h+r-a,\qquad
 0\le 2h'<l',\qquad a\subseteq 1-2l' .
\]
The submask uses ordinary two's complement. Feed the two bits
of \(r\) against ones in high-to-low order to obtain \(V'\).
This gives the sum of \(H_{F/2}(l',h',V')\) whenever
\(F\ge4(l-2h)\), so \(e\le F^2/4\). The transformation is
reversible since the new lower cost and \(a\) restore the
specified interval for the old cost. Equal child keys add by XOR.

At the initial split \(F=T\) the column for \((l,h)\) is the
sum over the odd coefficients \([z^v]D_{8-l}\), using \(v+h\)
in a 12-bit field after 110. This produces 18 nonzero columns
counting multiplicity. A finer classification illustrates why
the previous one-column argument needs to change. With the
20-bit cost prefix the binary weight budget is now strictly
below 128 in units of \(T/16\). The same ordinary digit charge
\(r+[r=2]\) leaves 79 prefixes and five nonzero columns.
This finer test uses \(T\ge2048\) to fit all 20 high bits
above the possible gap. The count is used only to identify a
basis, and the replay checks membership at every actual split.

Label these columns \(V_i\) by their distinct numbers of set bits
\(i=5,20,25,32,45\). They have rank four and \(V_{25}=V_5+V_{20}\).
Use the basis \(V_5,V_{20},V_5+V_{32},V_{45}\).
Extract the \(V_5\) component at each key, and call the rest
the core. The fixed-column contribution is
\[
             E_{l,s}(F)=H_F(l,s-1,V_5).
\]
The column \(V_5\) maps to itself on cost bit one and to zero
on bit zero as long as the weight bit is one. Thus its cost
is \(sF^2-d\), where \(1\le d\le2^{\lceil\log_2 e\rceil}<2e\).
For \(l\le2s\) the cost bound instead requires \(d\ge eF/2\).
Such terms vanish for \(F\ge4\).

## Six recurring keys

The replay gives the following sets of fixed pairs \((l,s)\)
after removing these zeros. At each stage only the preceding
core is expanded.
\[
\begin{aligned}
 U_0&=\{(3,1),(4,1),(5,1),(6,1),(6,2),(7,1),(7,2),(8,2),(8,3)\},\\
 U_*&=\{(3,1),(6,1),(7,3),(9,3),(9,4),(11,5)\},\\
 U_1&=U_*\cup\{(5,1),(5,2),(6,2)\}.
\end{aligned}
\]
Initially the output is \(U_0\) with a ten-key core \(K_0\).
One step from \(K_0\) gives \(U_1,K_1\). One step from either
\(K_1\) or \(K_*\) gives \(U_*,K_*\). The last two cores have
six keys each. The stationary core, written \((l,h,\text{column})\),
is
\[
 (3,0,V_{45}),\ (5,1,V_5+V_{32}),\ (5,2,V_{20}+V_{45}),\
 (6,1,V_{20}),\ (6,2,V_5+V_{32}),\ (9,4,V_{20}).
\]
Every core has \(l-2h\le4\). At \(F=16,32\) direct signed
paths give \(K_1(F)=K_*(F)=0\), where a set or core evaluated
at \(F\) means the XOR of its entries.

For the fixed column only \(r=3\) survives. Applying the child
rule and removing forced zeros gives the following list. The
right-hand entries use scale \(F/2\), and the list holds for
\(F\ge32\).

| Pair | Children |
|---|---|
| (3,1), (7,3), (11,5) | (3,1) |
| (4,1) | (5,1), (7,3) |
| (6,2) | (5,1) |
| (7,2) | (9,3), (10,4), (11,5) |
| (9,3) | (9,3), (10,4) |
| (5,2), (8,3), (9,4), (10,4) | empty |

At \(F=16\) the four entries \((3,1),(7,3),(9,3),(11,5)\)
are one. All other entries of this table except \((4,1),(6,2)\)
are zero there. The latter two give \(1+A(8)\) and \(A(8)\).
Induction now gives
\[
 U_0(F)=A(F)+B(F)+C(F)+D(F),\qquad
 U_1(F)=B(F)+A(F)+A(F/2),\qquad U_*(F)=B(F).
\]
Here \(B(16)=0\). Expanding the cores until scale 16 gives (1).

For \(B(F)\), the high-digit recurrence alone cannot stay within
a fixed finite list of signed pairs. With \(m=l-2s>0\), each
fixed child has \(s'=4s-a\ge1,\ m'=2m-s'\). Starting at
\((6,1)\) the maximum \(m\) after \(j\) steps is \(3\cdot2^j+1\).
The unique maximizing path always has \(a=3,\ s'=1\), which
passes the submask rule. This holds for each fixed \(j\) at
sufficiently large \(F\). It concerns the support of the
recurrence before any further identities among its values.

## Trace of the fixed column

Use \(A_i=A_{i,a}(t)\) for the [theta roots](proth_diffusion_highdigits.md)
and \(X_i=tA_i^2\). Let \(\operatorname{Tr}_i\) sum over all
branches through level \(i\), and write
\(S(t)=\sum_{j\ge0}t^{4^j}\). For a fixed gap let
\(\ell=\operatorname{lowbit}(e)\) and take \(B_0\) from the
[low-coordinate formula](proth_diffusion_lowzero.md).
The fixed-column response on the signed low pair \((-e,-d)\)
is exactly
\[
 [t^{16d}]\operatorname{Tr}_5
       \left((B_0+[\nu_2(e)\ \mathrm{even}]t^\ell)X_5^e\right).
                                                               \tag{2}
\]
To see this, take \(P\) a power of two at least \(e,d\).
Replacing the signed pair with the ordinary inputs \(P-e,P-d\)
requires the extra factor \(t^{-15P} A_5^{2P}\) in the constant
term. This passes through \(\log_2 P\) even sections as
\(t^{-15} A_5^2\). The resulting terminal on a monomial
\(t^u A_3^a A_4^b A_5^c\) is one precisely for \(u=15\)
and \(a+b+c\ge-1\). Indeed \(a,b\) are zero or minus one,
\(c\) is zero, minus one or minus two, and the trace of
either the first or second power of a root is the corresponding
power of its parent. A zero power has zero trace at that level.
For the delayed first bit when \(e=P\), the terminal needs
even position and degree 14. These are exactly the five bits
of \(V_5\), checked on all 298 machine states. Padding to
larger \(P\) preserves the response until a high zero cost
bit kills it. Thus (2) vanishes for \(d>2^{\lceil\log_2 e\rceil}\).

For the four functions in (1), \(l\le F\). Extend the cost sum
to all signed lower paths, putting \(d=sF^2-\text{cost}\).
Values \(d>F^2\) vanish as just shown. The Laurent expression
in (2) has strictly positive order on every branch for \(e>0\),
excluding \(d\le0\). Also \(\ell\mid8d\). Indeed a power of two
dividing the signed weight forces the first digit divisible by
twice that power when the weight is even, and inducting through
the lower positions gives \(\gcd(F,\ell)\mid\text{cost}\).
Here \(\ell\le8F\). As \(A_5^{2e}\) has exponents divisible by
\(2\ell\), we may replace the delayed term by \(S(t)\).
Undoing two even sections replaces \(B_0+S\) by
\(S A_3 A_4/A_5^2\), with the other powers and the extraction
index multiplied by four.

## Eliminating the signed paths

At incoming signed weight \(-p\) the digit \(a\) is in
\(0,\ldots,2p-1\). Its submask condition is equivalent to
\(a\mathbin{\&}(4p-2-2a)=0\), or odd \(\binom{4p-2-a}{a}\).
For \(\alpha+\beta=1,\ \alpha\beta=z\), the power-sum recurrence gives
\[
 \sum_{a=0}^{2p-1}\binom{4p-2-a}{a} z^a
             =\alpha^{4p-1}+\beta^{4p-1}.
\]
Use \(z=t^{16}/X_5=t^{15}/A_5^2\). The two roots are the
two ratios \(A_6/A_5\). Thus summing the units digit with
\(e=2p-a\) replaces \(X_5^e t^{16a}\) by the sum of
\((A_5/A_6)X_6^{2p}\) over those two choices. Each subsequent
digit repeats this identity with powers doubled and the root
index increased. The identity can be applied before or after
raising all factors to the fourth power.

Put \(b=3+\log_2 F,\ R'=2^b=8F,\ w=A_{b+2}\) and
\(C_a=\prod_{j=1}^{b} A_{j+2,a}^{2^{j-1}}\).
The accumulated theta ratio before squaring is
\[
  (A_3 A_4/A_5^2)
      \prod_{j=0}^{\log_2 F-1}(A_{5+j}/A_{6+j})^{4\cdot2^j}.
\]
Its square is \(A_3 C_a/w^{R'}\). Squaring the whole extraction
therefore gives
\[
 E_{l,s}(F)=[t^{128sF^2-8Fl}] S(t)^2 P_{b,2l}(t),\qquad
 P_{b,u}=\sum_a A_{3,a}(C_a/w^{R'})w^{uR'} .                 \tag{3}
\]
This is the [scalar tower](proth_diffusion_scalar.md) with one
extra factor \(A_3\). Equivalently the numerator of its rational
coefficient formula becomes \(U_1^3 V_1\) since \(A_3=U_1/V_1\)
on the roots and \(V_0=U_1 V_1\).
The replay computes (3) by grouping siblings. With
\(R'=2^b\) at the current level,
\[
 P_{b,u}=\sum_{\substack{0\le a<u\\a\ \&\ 2(u-a-1)=0}}
 t^{(R'/2)(R'-1)a} P_{b-1,2(u-a)} .
\]
At \(b=1\), \(P_{1,u}=L_{2u}\) for \(L_0=0,L_1=1,\quad
L_n=L_{n-1}+tL_{n-2}\). The scalar polynomial calculation
avoids enumerating the gaps, while its degrees still preclude
this implementation at the target.

## Controls

The replay checks 45 signed sums against the tower at scales
8, 16 and 32, plus four terminal core values. Independently,
the [triangle and divisor calculation](proth_diffusion_borrowtheta.md)
agrees with (1) and (3) at \(T=32,64,128\), giving 0, 1, 1.
The low-priority single-thread M4 replay took 2.8078 internal
CPU seconds, 3.02 elapsed seconds and 108,593,152 bytes maximum
resident memory. Exploratory runs and repeated checks cost extra.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_nextborrow.py
~~~
