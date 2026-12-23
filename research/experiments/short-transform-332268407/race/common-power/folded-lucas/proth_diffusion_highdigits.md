# Folding the high bits of several digits at once

At \(m=332192807\) the largest-index term \(B_{49,17}\) in the
[30-term mask](proth_diffusion_bandinverse.md) is **one**. Removing
it and matching five other bands leaves a constant one and 29
unresolved terms, all with \(d\le29\) and \(d-e\le8\).
More generally, writing \(J_a(h)\) for the parity of positive
odd/even representations of \(a^2+h2^m\), the exact identity is
\[
 \boxed{B_{3c+1,c+1}=1+J_3(1)+J_5(1)}
\]
for every power of two \(c\ge1\) with \(3c+1<3M\), where
\(M=2^{m-4}\ge32\). Sums of bits use characteristic two.
The earlier minimum concerned the original formal variables and two
rows. The new equations use more odd offsets on shared low digits.
[Replay](proth_diffusion_highdigits.py)

## One low digit and four rows

Use the notation of the [upper paths](proth_diffusion_bands.md).
Fix the initial digit \(s<M\) and the unrestricted tail, and compute
\(x=s+2x_1,\ A=s+4A_1\). For nonempty paths keep the usual low
residue tests and define
\[
 \sigma=\operatorname{lowbit}(x)=4^i,\quad
 d=\left\lceil(4A-x+\sigma)/M\right\rceil,\quad
 e=\left\lceil(4A-3x+\sigma)/M\right\rceil,\quad
 q_0=\lfloor2x/M\rfloor,\quad \epsilon=d-e-q_0\in\{0,1\}.
\]
Let \(P(d,e,q_0)\) denote the parity for this restricted first digit.
Increasing \(s\) by \(rM\) changes the pair by \((3r,r)\) and is
legal precisely when \(r\subseteq 2r+q_0\), where the relation means
binary submask. The low residues stay fixed. For the stated band
range \(A<M^2\) excludes nonzero multiples of \(M\) in \(x\).
A zero low path cannot lift to a nonzero first digit since
\(r\subseteq 2r\) forces \(r=0\).

As \(s\subseteq2x+1\) and \(s<M\), we have
\(s\le2x+1-q_0M\). Therefore \(A\ge2x-s\ge q_0M-1\), and
\(x<(q_0+1)M/2\) gives
\[
                          d\ge\lfloor7q_0/2\rfloor.             \tag{1}
\]
In \(B_{3c+1,c+1}\) put \(u=c-r\ge0\). The low pair must have
\(d=3u+1,\ e=u+1,\ q_0=2u-\epsilon\).
Equation (1) gives \(3u+1\ge7u-4\), hence \(u\le1\).
At \(u=0\) one would need \(r=c\subseteq2c\), impossible.
At \(u=1\) only \(q_0=1\) fits, and \(r=c-1\) is legal. Thus
\[
                       B_{3c+1,c+1}=P(4,2,1).                 \tag{2}
\]

Let \(T\) be the transformed variable, \(L=\sum_{j\ge0}T^{2^j}\).
For odd \(1\le a<8\), use \(A_{3,a}=1+L\) for \(a=1,7\),
and \(A_{3,a}=L\) for \(a=3,5\). Take the root
\(A_{4,a}^2+A_{3,a}A_{4,a}=T^3\) of order \((a-1)/2\).
The calculation below shows that the entire low group contributes
\[
                  T^d A_{3,a}^{-\epsilon}A_{4,a}^{-q_0}       \tag{3}
\]
before substituting \(T=\Delta(q)\). Both choices with \(A_{3,a}=L\)
use the [signed first test](proth_diffusion_lowgap.md), including
negative first operands. The negative powers in (3) are Laurent
series with the indicated root orders.

For \(a=3,5\) and \(h=1\), (1) excludes \(q_0\ge2\) since
\(d-\epsilon-2q_0\ge2\). At \(q_0=0\) both rows agree.
For \(q_0=1\), equation (1) requires \(d\ge3\). The nonzero
coefficients are as follows.

| \(P(d,e,q_0)\) | \(J_3(1)\) | \(J_5(1)\) |
|---|---:|---:|
| \((3,1,1)\) | 1 | 1 |
| \((3,2,1)\) | 0 | 1 |
| \((4,2,1)\) | 0 | 1 |

The constant-order entry at \((3,1,1)\) in the second row uses
\(T^3/(A_{3,5}A_{4,5})=A_{4,3}/A_{3,3}=1+T+O(T^2)\),
by the root product and quadratic. All other ones follow by leading
order. The empty path is common to both rows.
Finally \(P(3,2,1)=1\) by the [terminal prefix](proth_diffusion_prefix.md)
at \(c=1\), now restricted to \(M/2\le x<M\).
Indeed \(A\ge M-1\) and \(d=3\) force \(A=M-1\) and
\(x=M-1\) or \(M-3\). Only \(x=M-3\) gives \(e=2\), with
digits \(M-5,1\) and disjoint residues \(0,M-6\).
This proves (2) equals \(1+J_3(1)+J_5(1)\).

At the target, \(25+2^m\equiv3\bmod9\) and
\(9+2^m\equiv190\bmod361\). Each has a prime congruent to
three modulo four to exactly the first power, precluding any
two-square representation.

## Moving all the other large indices below 29

For each \(B_{d,e}\) write \(g=d-e\). For both values
\(\epsilon=0,1\), list every \(r\ge0\) such that
\[
  q_0=g-\epsilon-2r\ge0,\qquad
  r\subseteq g-\epsilon,\qquad d-3r\ge\lfloor7q_0/2\rfloor .
\]
The high-digit condition and (1) give exactly the sum of
\(P(d-3r,e-r,q_0)\) over this list. A formally allowed low group
can be empty. The following pairs give identical lists of triples
after removing the high digit, so their parities agree for all
\(M\ge32\).

| Original \((d,e)\) | Equivalent pair | Common low triples |
|---|---|---|
| (30,17) | (18,13) | (15,12,3), (18,13,4), (18,13,5) |
| (31,16) | (13,10) | (10,9,1), (13,10,2), (13,10,3) |
| (31,17) | (19,13) | (13,11,2), (16,12,3), (19,13,5) |
| (32,17) | (20,13) | (11,10,1), (14,11,2), (14,11,3), (17,12,5) |
| (33,17) | (21,13) | (12,10,1), (15,11,3), (18,12,5) |
| (49,17) | (4,2) | (4,2,1) |

The 29 terms are the 24 terms with \(d\le29\) from the original
30-term mask and the first five replacement pairs above. The final
row contributes the known one at the target.

## Several low digits and all conjugates

Retain only the low digits \(s_j<M\) for \(0\le j<b\) and an
unrestricted tail starting at \(b\). Write \(x_j=s_j+2x_{j+1}\)
and \(V_j=s_j+4V_{j+1}\) for the binary and radix-four weights,
so \(A=V_0,\ x=x_0\). Require \(s_j\subseteq 2x_j+1\).
For \(q_j=\lfloor 2x_j/M\rfloor\) put
\[
 k_j=q_{j-1}-2q_j\quad(1\le j<b),\qquad k_b=q_{b-1}.
\]
The internal \(k_j\) lie in \(\{0,1,2\}\). Indeed adding
\(s_{j-1}\) to \(s_{j-1}+1+4x_j\) has no carries by the
subset test, so
\(k_j=\lfloor(s_{j-1}+1+2(2x_j\bmod M))/M\rfloor\).

For every odd \(1\le a<2^{b+2}\), take the
[theta roots](proth_diffusion_scalar.md) \(A_{2,a}=1\),
\(A_{i,a}^2+A_{i-1,a}A_{i,a}=T^{2^{i-2}-1}\).
At level \(i\), with \(r=a\bmod 2^i\), choose the root of order
\((\min(r,2^i-r)-1)/2\). Each nonempty surviving low profile gives
\[
 \boxed{\displaystyle
    T^d A_{3,a}^{-\epsilon}
         \prod_{j=1}^b A_{j+3,a}^{-2^{j-1}k_j}.}               \tag{4}
\]
Add the same empty-path terms \(T^u\) for \(uM\) a power of four.
The raw answer is the coefficient at \(q^h\) after \(T=\Delta(q)\).
For the general truncation and the conditions ensuring \(x\) is not
a nonzero multiple of \(M\), see below.

### Algebraic digit reduction

For either root \(C=1+zC^2\), a nonnegative integer \(p\) and
a power of two \(M\),
\[
 C^p=\sum_{\substack{0\le s<M\\s\subseteq 2s+p}}
                 z^s C^{M\lfloor(2s+p)/M\rfloor}.             \tag{5}
\]
Indeed after selecting bits below \(2^j\) of \(s\), the remaining
exponent is \(2^j\lfloor(2s+p)/2^j\rfloor\). When the quotient
is odd replace one \(C^{2^j}\) by
\(1+z^{2^j}C^{2^{j+1}}\), allowing the next bit. An even
quotient forces that bit to zero. This proves (5) without an
assumption that \(C\) has constant one.

Write \(t=\Delta(q)\) and suppress the subscript \(a\) on the
roots. Set \(S(t)=\sum_{i\ge0}t^{4^i}=\sum_{n>0}q^{n^2}\).
The raw series before taking the \(M\)-section is
\(S(t)\Theta(q^4,q^a)\), by
\((8i+a)^2+(4n)^2=a^2+16Mh\) and the unique sign of the odd
coordinate congruent to \(a\bmod8\). The theta ratios give
\[
 \Theta(q^4,q^a)=
 \prod_{j=0}^{b-1}(A_{j+3}/A_{j+4})^{2^j}
                 \Theta(q^{2^{b+2}},q^a)^{2^b}.
\]
This follows by writing
\(Y_{i,a}=\sum_{l\in\mathbb Z}q^{(a+2^il)^2}\) and using
\(Y_{i,a}/Y_{i+1,a}=(A_i/A_{i+1})^{2^{i+1}}\).
The [bivariate expansion](proth_eta_split.md) of the last theta
factor is valid because \(a<2^{b+2}\). Its term at \(x_b,V_b\)
is
\[
        F_b=t^{4^{b+1}V_b-2^b x_b} A_{b+3}^{-2^{b+1}x_b},
\]
since \(X(q^{2^{b+2}},q^a)=tA_{b+3}^2\).
Define \(F_j\) by the same formula at level \(j\).

Descending from \(j=b-1\), combine \(F_{j+1}\) with
\((A_{j+3}/A_{j+4})^{2^j}\). After factoring out the power of
\(A_{j+3}\), apply (5) raised to \(2^j\), with
\[
 C=A_{j+3}/A_{j+4},\quad z=t^{2^{j+2}-1}A_{j+3}^{-2},
 \quad p=1+4x_{j+1}.
\]
The choices are precisely the legal \(s_j\), and each term is
\(F_j(A_{j+3}/A_{j+4})^{2^j M q_j}\). At the end the product
of the extra ratios is an \(M\)-th power. It passes through the
\(M\)-section with its exponent divided by \(M\).
The [signed response](proth_diffusion_lowgap.md) of \(S F_0\)
is \(T^d A_3^{-(d-e)}\) after the low checks. Collecting powers
of like roots now gives (4). All operations allow finite poles.
The section commutes with substitution of \(\Delta\) on Laurent
series as every nonzero integer power has exponents of the same
two-adic valuation as that power.

### Truncation

Put \(D=2^{b+2}-1,\ K=\sum_{j<b}(D2^j-4^{j+1})\).
Before taking the section the order of a term without \(S\) is
at least \(4A-Dx\). Indeed the root orders \(w_j\) at levels
\(j+3\) are nondecreasing. The loss from the extra ratios is
\(\sum_{j<b}2^j M q_j(w_{j+1}-w_j)\le2x(w_b-w_0)\).
Since \(x_b\le V_b\), any contribution through height \(H\)
therefore requires
\[
 4A-Dx<HM,\qquad 2^bV_b<HM+(M-1)K .
\]
For \(M>2^b(H+K)+(4^b-1)/3\) this implies \(A<M^2\), sufficient
to force the least bit of nonzero \(x\) below \(M\).
For \(b=1,2\) it suffices that \(M>2^bH\). If \(M\mid x\),
the subset condition and parity force \(s_0=0\) and also \(s_1=0\)
when used. Then \(M/2^b\mid x_b\), so nonempty paths have
\(V_b\ge (M/2^b)^2\) by the [valuation bound](proth_diffusion_bands.md).
This contradicts \(4A-Dx\ge2^bV_b\) together with \(4A-Dx<HM\).

## Replay

Direct square enumeration agreed on 664 outputs, including
height zero. The four-row tests used \((M,H)=(32,10),(64,20),(128,29)\)
and the eight-row tests used \((32,7),(64,13),(128,29)\).
The last case grouped 50,736 surviving low terms into 1,588
profiles shared by all eight shifts. Tail multiplicities were
already reduced at each \((x_b,V_b)\). A separate unrestricted
upper-digit calculation gave counts \(0,3,12\) at \(M=32,64,128\)
respectively for each \(c=1,2,4,8,16\), agreeing with the predicted
bits. It also verified the six pairs of identical lists and their
parities at all three sizes. The low-priority replay took 0.7398
internal CPU seconds, 1.03 seconds elapsed and 36,864,000 bytes peak
resident memory.
GPU and Colab usage was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_highdigits.py
~~~

The fold handles unbounded high digits. The count of admissible
low words still depends on \(M=2^{332192803}\) at prize size.
The formula alone provides no cost estimate for the remaining sums.
