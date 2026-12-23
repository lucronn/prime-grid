# Exact support minimum using the two theta rows

At \(m=332192807\), certified zeroes reduce the 63 unresolved
pairs of the [prefix test](proth_diffusion_prefix.md) to **33**
with \(d\le29\), or **30** allowing \(d=49\). In this count each
unknown \(B[d,e]\) is a formal variable for a whole parity sum.
The 30-term choice includes six pairs at \(d>29\), one with gap 32.
Their evaluation cost is open. [Replay](proth_diffusion_bandinverse.py)

For any finite XOR of the two raw rows through heights below \(M\),
including the target with coefficient one, these are the exact minima
under the prefix classification and the known bit \(B[2,1]\).

| Largest allowed \(d\) among unresolved terms | Minimum count | Largest \(d\) needed |
|---:|---:|---:|
| 29–30 | 33 | 29 |
| 31–48 | 32 | 31 |
| 49 or above | 30 | 49 |

The minima allow every other raw bit for free. The attaining choices
use only 14 auxiliary bits in total, all zero by small factors. Further
identities among the \(B[d,e]\) can change this optimization.

## Constructing the three masks

Write \(J_h,K_h\) for the raw parities at \(1+h2^m,9+h2^m\)
and \(T_u,D_u\) for their two
[transformed rows](proth_diffusion_lowgap.md). For each pair,
the response in \(T_u\) requires \(u\ge d\), and in \(D_u\)
requires \(u\ge e\). Both require \((u-d)\,\&\,(u-e)=0\).
The raw series substitute the odd square series \(\Delta(q)\)
into the transformed one. All chosen heights are odd, so the
empty path contributes zero.

Begin with
\[
 W=J_{29}+J_{21}+J_5+K_{13}+K_5
   =T_{29}+T_{13}+D_{13}.
\]
For \(e\le13\), \(d\le29\) suffices. Indeed \(x\le13M\), and
\(x\ge8M\) would give \(A\ge16M-1\) by the first digit, forcing
\(4A-3x+\sigma>13M\). Thus \(x<8M\), and \(d-e\le16\).
At \(d\le13\) the two responses at 13 agree and both operands of
the bit test at 29 have bit 16 set. At \(14\le d\le29\),
\(D_{13}\) equals \(T_{29}\) because \(13-e<16\) and the low four
bits of \(13-d\) and \(29-d\) agree. This cancels all \(e\le13\).
Among \(14\le e\le d\le21\) the test at 29 fails at bit 8.
Consequently only \(e\ge14,d\ge22\) contribute to \(W\).

The 32-term choice is
\[
 W+K_{15}+J_{27}+K_{11}+J_{23}+J_{19}+J_{11}+K_3
 = T_{29}+T_{27}+T_{23}+\sum_{u\in\{7,11,13,15\}}(T_u+D_u).
\]
In these first two choices the only odd known summand is \(B[29,20]\).
The 30-term choice is
\[
 W+K_{17}+J_{25}+J_9
 = T_{29}+T_{25}+\sum_{u\in\{9,13,17\}}(T_u+D_u).
\]
Now \(B[29,20]=B[48,17]=1\) cancel. The raw target equals
the XOR of the following unresolved bits.

| \(d\) | \(e\) values |
|---:|---|
| 24 | 23 |
| 25 | 22, 23, 24, 25 |
| 26 | 21, 25 |
| 27 | 20, 21, 24, 25 |
| 28 | 21, 23, 25, 27 |
| 29 | 21 through 29 |
| 30 | 17 |
| 31 | 16, 17 |
| 32, 33, 49 | 17 for each |

For each auxiliary integer \(N\), the replay proves that the listed
prime \(p\) divides \(N\) exactly once and \(N/p\) is a quadratic
nonresidue modulo a small prime. The two-square formula then gives
zero. The three larger factors came from scanning the residues
\(-2^{-m}\) and \(-9\cdot2^{-m}\) modulo successive odd primes.

| Row | Heights | Corresponding factors |
|---|---|---|
| \(J\) | 5, 9, 11, 19 | 7, 74140889, 13, 3 |
| \(J\) | 21, 23, 25, 27 | 2067061, 5, 11, 32713 |
| \(K\) | 3, 5, 11 | 3, 11, 6246181 |
| \(K\) | 13, 15, 17 | 43, 3, 5 |

## Why larger heights cannot reduce the support below 30

Let \(H,L\) be the highest chosen ordinary and dual heights, with
\(L=0\) if the dual is absent. By triangular substitution the leading
coefficient at either height is one. Thus every pair with \(d=H,e>L\)
or \(e=L,d>H\) occurs exactly once. The other row cannot reach it.

The prefix classification leaves every \(d=e+g\) with \(e\ge41\)
and \(0\le g\le30\) open. For gaps 0 and 1 this is immediate.
For larger gaps choose a power \(c\le16\) with \(c\le g\le2c\).
The cases \(2c-1,2c\) use the terminal range. In all other cases
take \(r\) the largest power of two at most \(2c-g\), capped at
\(c/2\). Then \(2c-2r\le g\le2c-r\) and
\(e>c+3r,\ d>3c+r\), as required for the open range.

Suppose \(\max(H,L)\ge71\). For each \(g=0,\ldots,30\) except
possibly \(g=H-L\), choose
\[
 (d,e)=
 \begin{cases}
 (H,H-g)&g<H-L,\\
 (L+g,L)&g>H-L .
 \end{cases}
\]
Every chosen pair has \(e\ge41\) and \(d\ge\max(H,L)\).
They are distinct, giving at least 30 unresolved summands. These
heights also violate either smaller cap in the table.

## Exact finite calculation

Through height 70 there are 2,077 unresolved columns, ordered by
\((d,e)\), after including every \(1\le e\le70,\ e\le d\le3e\).
The replay builds their 140 response rows by multiplying powers of
\(\Delta\) and the two roots of \(L^2+L=\Delta\). It verifies each
column independently by the signed bit test and substitution.

Start with an attained mask, then allow every row except \(J_{29}\)
to toggle. Each column is assigned to the last toggle that can change
it. Once decided, a set column adds one irrevocably to the support.
Prune when that count reaches the known bound or a decided column
exceeds the allowed \(d\). This exhausts all potentially improving
choices using 889, 2,347 and 151,855 recursion nodes for caps 30,
48 and unrestricted respectively. The proof covers the stated formal
variables and linear masks. It gives no lower bound on computing the
parity by another representation.

At \(m=9,11\) all six complete identities agreed with direct
two-square enumeration, retaining the actual auxiliary bits for those
controls. The low-priority M4 replay used 0.2323 internal CPU seconds,
0.49 elapsed seconds and 35,635,200 bytes peak resident memory.
The three targeted C++ scans used an additional 0.50 total user CPU
seconds, excluding compilation and exploratory runs. GPU and Colab
usage was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_bandinverse.py
~~~
