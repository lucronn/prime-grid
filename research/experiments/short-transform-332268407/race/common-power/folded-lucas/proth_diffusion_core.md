# Eight constant terms for every upper cost in a fixed window

For the [102-band formula](proth_diffusion_jointmask.md) at \(m=332192807\),
write \(L=166096401,\ R=2^L,\ M=2R^2,\ F=R/8,\ H=M/2048\).
After two digits have been summed, split the remaining digits
at place \(F\). The upper digits have reindexed binary and
radix-four weights \(u,v\), and the lower digits have weights
\(y,b\). Thus \(x=uF+y,\ A=vF^2+b\). In this note the window is
\[
                     0\le b<H/64=M/131072 .
\]
All contributions in this window together have parity
\[
 \boxed{P(1,61)+P(1,63)+P(9,58)},\qquad
 P(a,c)=\#\{i,j>0:i\ {\rm odd},\ j\ {\rm even},\
                i^2+j^2=a^2+ac\,2^{166096404}\}\bmod 2 .
\]
The three bits and the contribution outside the window are open.
The [two earlier blocks](proth_diffusion_bridge.md) have different
cutoffs and overlap this calculation. An upper limit on \(b\)
specifies a range of digit paths. It gives no estimate of the
fraction of search time saved.
[Replay](proth_diffusion_core.py) · [Independent table calculation](proth_diffusion_corecheck.py)

## Identifying the eight coefficients

Write \(T=\Delta(z)=\sum_{i>0,\ i\ \rm odd}z^{i^2}\) and use
the [theta roots](proth_diffusion_highdigits.md) \(A_i=A_{i,a}\)
at odd offsets \(a\) from 1 through 15. The roots satisfy
\(A_i^2+A_{i-1}A_i=T^{2^{i-2}-1}\), starting at \(A_2=1\).
Use the functional
\[
       K_a(D,q,k,\epsilon)=
       \operatorname{CT}_T T^D A_3^{-\epsilon} A_4^{-k} A_5^{-2q}.
\]
Here CT takes the constant Laurent coefficient. Replacing \(T\)
by \(\Delta(z)\) preserves it, since each nonzero integer power
has exponents of its own two-adic valuation.

These eight functions satisfy the backward recurrence in the
[high response](proth_diffusion_bridge.md) for all integer \(D\)
and nonnegative \(q\). To see this, write \(p=2q+k\) and factor
the root product as
\[
       A_3^{-(p+\epsilon)}(A_3/A_4)^p(A_4/A_5)^{2q}.
\]
Use \(C=1+tC^2\) once on an odd power of each ratio, from
right to left, including \(1/A_3\). The corresponding values
of \(t\) are \(T^7/A_4^2,\ T^3/A_3^2,\ T\). The first ratio
expanded is squared, so the three branches give
\(T^{14s+3r+w}\), with
\(s\le q\bmod2,\ r\le p\bmod2,\ w\le(p+\epsilon)\bmod2\).
The other factors are squares. Retain even \(D+14s+3r+w\)
and halve the powers. This gives the next state
\[
 \begin{split}
 D'&=(D+14s+3r+w)/2,\qquad q'=\lfloor q/2\rfloor+s,\\
 k'&=(q\bmod2)+\lfloor k/2\rfloor+r,\qquad
 \epsilon'=\lfloor((p\bmod2)+\epsilon+w)/2\rfloor .
 \end{split}
\]
In particular the box \(0\le D\le18,\ 0\le q,k\le2,
\epsilon\in\{0,1\}\) closes under the recurrence. On its 342
states the eight vectors are independent. The pole order before
the factor \(T^D\) is at most \(1+2\cdot3+4\cdot7=35\).

For each \(0\le v\le80\), perform the last 11 high steps on
this box with offset \(64vF^2/H=1024v\). In reverse, put the
integer part of \(v/2\) into the terminal lookup, its low bit
into the next step and then apply ten zero steps. The resulting
vector is always a sum of some of the eight \(K_a\). Call its
unique set of offsets \(C_v\). All earlier steps with no offset
preserve that equality by the recurrence. For example
\(C_0\) is empty, \(C_{64}\) omits only 7 and \(C_{10}\)
contains all eight offsets. The replay checks every one of the
27,702 entries. The second implementation uses signed carries
and Lambert divisor sums.

## From an individual digit path to a constant term

Take \(x>0\). The bound \(A\le40M/48\) gives \(u\le v\le106\).
Write the two removed digits as \(i+2r,\ j+2s\), \(i,j\in\{0,1\}\).
Put
\[
 q=j+2x,\qquad p=i+2q,\qquad B=i+4j+16b,\qquad
 \sigma=\operatorname{lowbit}(p).
\]
The full subset tests reduce to \(s\subseteq q+2s\) and
\(r\subseteq p+2r+4s\). The first forces
\(\operatorname{lowbit}(q)\mid s\), by comparing lowest set bits.
The second then forces \(\sigma\mid r\). Hence the full first
weight \(p+2r+4s\) has lowest bit \(\sigma\). By the
[path valuation rule](proth_diffusion_bands.md) we need a power
of four for \(\sigma\), and \(\sigma\mid B\) since it divides
the full cost and \(16vF^2\). Indeed \(p\le3+4x<16F^2\).

Both low disjointness operands are even. After their first bit
the state is
\[
     D=(4B-p+\sigma)/2,\quad q=j+2x,\quad k=i,\quad\epsilon=0
\]
with common offset \(32vF^2\). Let \(N_0=H/2\).
Since \(x\le b+106F\) and \(b<H/64\),
\[
     q<N_0,\qquad -N_0<-2x\le D\le32b+10\le N_0-22 .
\]
In the next \(\log_2 N_0\) steps the common offset is divisible
by \(N_0\). If \(r_0,s_0<N_0\) are the chosen low words of
\(r,s\), the new \(D\) is
\(\lceil(D+3r_0+14s_0)/N_0\rceil\), in \([0,18]\).
The new \(q=\lfloor(q+2s_0)/N_0\rfloor\) is at most two.
The common offset has become \(1024v\), and 11 steps remain.
For \(v>80\) the first terminal band index is at least
\(\lceil v/2\rceil>40\), which eliminates those paths.
The path \(x=0\) has zero response by the low-weight cutoff.

For \(a\in C_v\), undo the first bit using
\(S(T)=\sum_{j\ge0}T^{4^j}\). In
\[
    \operatorname{CT}_T S(T)\, T^{4B-p} A_4^{-2i} A_5^{-4q}
\]
the root powers have exponents divisible by \(2\sigma\).
Since \(4B-p\) has lowest bit \(\sigma\), only the power
\(T^\sigma\) in \(S\) could contribute. When present, dividing
all powers by two gives exactly \(K_a(D,q,i,0)\).
Summing \(i,j\) gives the factors \(1+T^3/A_4^2=A_3/A_4\)
and \(1+T^{14}/A_5^4=(A_4/A_5)^2\). Thus each path contributes
the sum over \(a\in C_v\) of
\[
  \operatorname{CT}_T S(T)(A_3/A_4)(A_4/A_5)^2
                          T^{64b-4x} A_5^{-8x}.                 \tag{1}
\]

## Sum all the lower digits

In (1) the order is at least \(4b-60uF-13\) by
\(x\le b+uF\) and the root orders. This is positive for
\(b\ge H/64\), so we may extend the lower-digit sum to
infinite cost in the constant term. Use the
[theta and Lambert functions](proth_eta_split.md)
\[
 \Theta(Q,z)=\sum_{l\in\mathbb Z}Q^{l^2}z^l,\qquad
 X(Q,z)=\sum_{l\in\mathbb Z}\frac{zQ^{2l}}{(1+zQ^{2l})^2}.
\]
At lower digit \(j\), put
\[
 U_j=T^{64\cdot4^j},\quad V_j=(TA_{5+j}^2)^{-4\cdot2^j},\quad
 C_j^*=(A_{5+j}/A_{6+j})^{4\cdot2^j}.
\]
The last quantity has constant one since \(a\le15\).
It satisfies \(C_j^*=1+U_jV_j(C_j^*)^2\). Holding the next
binary weight \(x_{j+1}\) fixed, the Catalan expansion of
\((C_j^*)^{1+4x_{j+1}}\) sums the admissible digits.
The relation \(V_j^2(C_j^*)^4=V_{j+1}\) leaves a single
factor \(C_j^*\) at this step. The
[theta ratios](proth_diffusion_highdigits.md) telescope from
\(j=0\) through \(\log_2 F-1\). With \(T=\Delta(z)\) the
contribution for \(a,u,v\) becomes
\[
 \operatorname{CT}_z
 S(T)\frac{\Theta(z^4,z^a)}{\Theta(z^{16F},z^a)^{4F}}\,
                     X(z^{16F},z^a)^{-4Fu}.                    \tag{2}
\]

The numerator has order at least \(-13\). The inverse theta
factor is \(1+O(z^{4F(16F-a)})\) and the inverse Lambert power is
\[
       (z^{-a}+z^a)^{4Fu}\big(1+O(z^{8F(16F-a)})\big).
\]
These error terms cannot contribute because
\(4F(16F-a-au)>13\). The surviving binomial terms have
\(c=u-2d\) with \(d\subseteq u\). For \(u>0\), \(c=0\)
is impossible since \(u/2\) would require a set bit below the
lowest bit of \(u\). Negative \(c\) give positive order.
For \(c>0\) the coefficient at \(4Fac\) in
\(S(T)\Theta(z^4,z^a)\) counts
\[
           (8l+a)^2+(4j)^2=a^2+64Fac,\qquad j>0 .
\]
The sign of the odd coordinate giving residue \(a\bmod8\)
is unique, using the equation modulo 16. Since
\(64F=2^{166096404}\), the answer is \(P(a,c)\) as claimed.

## Arithmetic and tests

Enumerating \([z^v]D_u(z)\) through \(v=80\) gives 208 nonempty
upper pairs of odd multiplicity. Of these 163 have nonempty
\(C_v\). The resulting 4,471 terms have 414 distinct labels and
141 with odd multiplicity. For 134 of the 141, a prime factor
has valuation one and the remaining cofactor is nonsquare.
This forces even two-square parity by the divisor formula.
For \((1,26),(3,15),(9,3)\) the valuation at three is respectively
five, three and three. Each precludes any representation.
For \((1,8)\) use the [cube identity](proth_diffusion_bridge.md).
A separate factor scan through 128 million found the divisor
14,494,111 for \((9,14)\), included in the 134. The three
unresolved integers have about half the original bit length.

The scaled controls keep the actual high cost \(vM/128\) and
vary the incoming binary weight \(uF\) and the number of lower
positions together. Each synthetic input satisfies
\(4F(16F-15-15u)>13\). For each \(u\), enumerate lower digits
directly with \(b<15uF+4\), sufficient by the order bound.
Run the [two-digit machine](proth_diffusion_compose.md) on
these inputs and compare its result to direct square counts
at \(a^2+64Fac\). Use all 81 high offsets, including formal
pairs that may never occur as the weights of an upper path.

| Scale | Values of \(u\) | Lower pairs after XOR | Comparisons | Ones |
|---:|---:|---:|---:|---:|
| 4 | 1–3 | 585 | 243 | 78 |
| 8 | 1–7 | 33,305 | 567 | 146 |
| 16 | 1–11 | 783,895 | 891 | 209 |

All 1,701 comparisons agreed. The final low-priority M4 replay
used 3.1802 internal CPU seconds, 3.40 elapsed seconds and
126,976,000 bytes peak resident memory. The independent table
replay used 0.0399 internal CPU seconds, 0.21 elapsed seconds
and 40,206,336 bytes peak resident memory. Exploratory scans
and trial implementations are additional. GPU and Colab use
was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_core.py
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_corecheck.py
~~~
