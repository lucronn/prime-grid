# A 96-band formula with zero contribution in the shorter window

At \(m=332192807\), the parity \(J_1(29)\) of positive odd/even
two-square representations of \(1+29\cdot2^m\) equals an XOR of
96 bands with \(d\le42\). For this formula the entire
[small residual-cost window](proth_diffusion_core.md) contributes
zero, as does the entire range \(x\le R\). The contribution outside
both ranges is open. [Reproduce the mask and checks](proth_diffusion_recode.py)

Put \(L=166096401,\ R=2^L,\ M=2R^2,\ F=R/8,\ H=M/2048\).
Use the [two-digit response](proth_diffusion_compose.md) \(f(x,A)\)
for the new bands. Split each remaining digit path at place \(F\)
into upper weights \(u,v\) and lower weights \(y,b\), so
\(x=uF+y,\ A=vF^2+b\). The result is
\[
 \boxed{J_1(29)=
   \bigoplus_{\substack{\text{legal digit paths}\\ x>R,\ b\ge M/131072}}
             f(x,A).}
\]
The three unresolved short labels of the earlier 102-band formula
all have coefficient zero here. Their individual values remain open.

## Joint choice of raw heights and bands

At a cap \(D_{\max}\) use one binary unknown per ordinary band
\(1\le e\le d\le D_{\max},\ d\le3e\). Also allow a binary unknown
for each \(J_a(h)\) with \(a=1,3,5,7\), \(1\le h\le D_{\max}\)
that passes the prime-witness test in the replay, plus \(J_1(29)\).
The latter coefficient must be one. The prime list is the union of
the earlier [joint list](proth_diffusion_jointmask.py) and the
explicit additional primes in the replay.

Use the [four-row profile expansion](proth_diffusion_fourmask.md)
on these unknowns. Equate the coefficient of every open profile to
zero after the proven \(q=7\) identifications. Keep the constant
separate, including the empty-path term for \(h=2j^2\).
All equations below are linear over the binary field, so the solver
represents each linear form by the set of input bits it selects.
It uses the same forms for every subsequent stage.

For the selected solution, the raw heights are as follows.

| \(a\) | \(h\) |
|---|---|
| 1 | 2, 3, 4, 10, 11, 12, 14, 16, 17, 18, 21, 24, 26, 27, 29, 33, 34, 35, 37, 38 |
| 3 | 2, 3, 4, 9, 11, 13, 14, 16, 17, 20, 21, 26, 27, 28, 30, 32, 33 |
| 5 | 4, 5, 6, 8, 9, 10, 12, 16, 18, 20, 22, 24 |
| 7 | 4, 6, 8 |

The replay prints all 96 band pairs. Independently expanding the
selected two sides leaves 61 profile entries. Open terms cancel.
The three entries of value one at the prize exponent, in
\((d,\epsilon,q)\) coordinates, are \((3,0,1),(4,1,1),(57,1,16)\).
Seven selected heights count the empty path. Thus the total additive
constant is zero. For the scaled controls the middle entry has value
\(1+J_3(1)+J_5(1)\). At even exponent the empty contribution instead
counts the nine selected square heights.

## Equations for the low binary weights

Write \(G=M/256\). For \(x<R\), the leading byte \(p=\lfloor A/G\rfloor\)
belongs to the same [31-prefix set](proth_diffusion_jointmask.md)
as before. Indeed the upper path matters only through \(u,v\) and
its multiplicity modulo two, including under any restriction on
\(b\). For \(0\le u<8,\ v\in\operatorname{supp} D_u\),
the bound \(b\le Fy/2\) gives \(2v\le p<2v+8-u\).

To impose a sufficient condition on each such prefix, write the
removed digits as \(s_0+Gr,\ s_1+Gs\) with \(0\le s_i<G\), and put
\[
 U_1=s_1+2x,\quad U=s_0+2U_1,\quad B=s_0+4s_1+16(A-pG).
\]
If \(G\mid U\), parity and \(s_0\subseteq 2U+1\bmod G\) imply
\(s_0=0\). Then \(G/2\mid U_1\) likewise forces \(s_1=0\), so
\(G/4\mid x\) and \(x=0\). In this case \(A=0\) and the two
high tests force \(s=r=0\). This completely empty path contributes
only via the separate raw constant already included above.

Otherwise \(\sigma=\operatorname{lowbit}(U)<G\) is fixed.
After the low tests the [high-digit recurrence](proth_diffusion_highdigits.md)
starts at
\[
 q=\lfloor2U_1/G\rfloor,\quad k=\lfloor2U/G\rfloor-2q,\quad
 d=\lceil(4B-U+\sigma)/G\rceil,\quad
 \epsilon=d-\lceil(4B-3U+\sigma)/G\rceil-2q-k .
\]
The first two coordinates are between zero and two, and
\(\epsilon\in\{0,1\}\). Since \(4x<G\) we have \(d\ge0\).
Set \(\delta_i=G-s_i\). Since \(\sigma\mid U-3G\ne0\),
\[
 \sigma\le |4x-\delta_0-2\delta_1|
 \le4x+\delta_0+2\delta_1 .
\]
Hence \(3s_0+14s_1-4x+\sigma<17G\) and \(d\le81\).
The solver imposes zero on the response after eight steps from
every such state with \(d\) shifted by \(64p\). This includes
formal states that may never arise.

A second check uses the 414-dimensional machine for the selected
bands. Every one of the 31 prefixes yields a zero column.
The machine also checks the all-zero words and \(x=R,\ A=R^2\).
At \(x=R\) the path is unique. At every even power-of-two weight
the digit must be even, no larger than the weight and a submask
of twice the weight plus one. Thus the digit is zero until the
weight reaches one. The response on that path is zero.

## Universal projection and the residual-cost equations

Let \(T\) denote one backward step of the
[constant-term recurrence](proth_diffusion_core.md) on the 342
states \(0\le q,k\le2,\ 0\le D\le18,\ \epsilon=0,1\).
Its successive powers through ten have ranks
\[
 118,\ 59,\ 33,\ 22,\ 16,\ 13,\ 11,\ 10,\ 9,\ 8.
\]
The eight constant-term vectors \(K_a\), \(a=1,3,\ldots,15\),
are fixed. Their values at \(q=1,\ k=\epsilon=0,\ D=2i\)
give a triangular minor with unit diagonal, by the pole orders
of \(A_{5,a}^{-2}\). Hence \(T^{10}\) projects every terminal
vector onto their span. The replay recovers the eight selectors
from these rows and checks their linear combination against all
342 rows of \(T^{10}\).

The terminal linear form at state \((q,k,\epsilon,D)\) is the XOR
of the band variables at
\[
 (D+3r+14s,\ D-2q-k-\epsilon+r+10s)
\]
over \(s\subseteq q+2s,\ r\subseteq2q+k+2r+4s\).
For each \(v\), start the last step with \(D\) shifted by \(v\),
then use the projection for the previous ten steps. This implements
the offset \(1024v\) at the start of the eleven steps.

For the selected cap 42, the full-path bound is
\(A\le42M/48<M\), so \(x,A\) both have zero terminal head and
\(u\le v\le112\). In the window \(b<H/64\), the estimates of the
[core reduction](proth_diffusion_core.md) hold with 112 in place
of 106. In particular \(q<H/2\) after the initial bit and
\(-H/2<-2x\le D\le32b+10\le H/2-22\). The unshifted state reaches
the 342-state box before the final eleven steps. For \(v>84\)
the terminal first index is at least \(\lceil v/2\rceil>42\).
The replay therefore checks 85 offsets including zero.
Of these, 54 have nonempty codes. The code at \(v=0\) is empty,
which removes every path with \(u=0\) and positive lower weight.

For \(u>0\), each selected offset \(a\) in a code contributes the
short parities at \(a^2+ac\,2^{L+3}\) for \(c=u-2j>0,\ j\subseteq u\).
The same order bound \(4b-60uF-13>0\) for \(b\ge H/64\)
permits the complete lower-digit sum. Multiply by the upper
multiplicity \([z^v]D_u(z)\) and combine equal labels. The solver
requires the coefficient of every uncertified short label to vanish.
There are 145 short labels of odd multiplicity in the selected
solution. Each has either an odd valuation at a prime congruent
to three modulo four, or a prime of valuation one with nonsquare
cofactor. The first case excludes a two-square representation.
In the second the divisor count is divisible by four and the number
is nonsquare, giving even parity by the two-square formula.
The search also allows the [cube identity](proth_diffusion_bridge.md)
at \((1,8)\). This label cancels in the selected solution.

Thus the whole window sums to zero. The \(x=0\) case is included
in the low-weight proof. The low-weight cancellations hold under
the window restriction as well, so removing both ranges together
requires no additional correction.

## Obstruction for smaller caps

The following counts use the displayed prefix constraints, the
four raw branches through the same cap and the witness pool in
the replay. Each rank includes all preceding constraint families.

| Cap | Band variables | Raw variables | Profile rank | With prefixes | With unresolved short labels forced to zero |
|---|---:|---:|---:|---:|---:|
| 40 | 573 | 151 | 328 | 425 | Inconsistent with target |
| 41 | 601 | 155 | 340 | 437 | 441 |
| 42 | 630 | 158 | 352 | 449 | 454 |

At cap 40 the earlier 102-band solution satisfies the profile
and prefix equations. Reducing the sum of each of the three
coefficients \((1,61),(1,63),(9,58)\) and the target coefficient
against these equations gives zero. Each is therefore forced to
one when the target is selected. At cap 41 the unresolved labels
can all be eliminated, but the additive constant is then forced
to equal the target coefficient. At cap 42 the solver additionally
sets the constant to zero. These obstruction claims concern this
specified linear system.

## Controls

Direct enumeration at \(m=11,12\) counted 1,933 and 6,069 matching
band terms respectively. The selected raw parities were zero and
one, agreeing after the two actual boundary corrections.
With the original high offsets and the lower scale reduced to
four, the two-digit machine agreed with direct positive square
counts on all 255 comparisons, including 93 ones.
The single low-priority replay took 1.2984 internal CPU seconds,
1.51 elapsed seconds and 57,753,600 bytes peak resident memory.
Exploratory searches are additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_recode.py
~~~
