# Four rows on the same restricted first digit

For the first candidate \(1+29\cdot2^{332192807}\), using the
[additional two rows](proth_diffusion_highdigits.md) gives
**one plus 33 unresolved profile parities**, through \(d=32\).
The previous [ordinary and dual mask](proth_diffusion_bandinverse.md)
uses 55 profiles in this basis. The counts concern first digits
restricted to \(s<M\). Each unrestricted band can involve several
such profiles. The cost of summing any of these choices remains open.
[Replay](proth_diffusion_fourmask.py)

Let \(J_a(h)\) be the positive odd/even two-square parity of
\(a^2+h2^m\). Use the following masks, adding the entries over
the binary field.

| \(a\) | Heights of the single-candidate mask | Heights of a three-candidate mask |
|---:|---|---|
| 1 | 3, 5, 7, 9, 15, 25, 29 | 5, 9, 11, 13, 15, 17, 23, 25, 29 |
| 3 | 9, 11, 15, 21, 25 | 5, 9, 13, 19, 21, 23, 25 |
| 5 | 1, 5, 7, 9, 11, 13, 17 | 1, 5, 13, 15, 17, 19 |
| 7 | 3 | 1, 5, 11 |

At the prize exponent the first column of heights gives \(J_1(29)\)
alone. The second gives \(J_1(29)+J_3(23)+J_7(5)\), equal to one plus
22 unresolved profiles through \(d=59\). The two extra raw bits are
open. A trial scan through \(2^{28}\) found no factors of their
integers. All other auxiliary entries vanish. For \(J_3(9)\) the
3-adic valuation is three. The replay verifies the other zeroes by
a prime divisor of valuation one and a nonsquare cofactor.

## Bounding the profiles

Write \(M=2^{m-4}\ge128\), \(C=x_1\), \(x=s+2C\),
\(A=s+4A_1\), \(0\le s<M\). Use the usual low disjointness test
with \(\sigma=\operatorname{lowbit}(x)\) a power of four.
The profile key in the replay is \((d,\epsilon,q)\), where
\[
 q=\lfloor2x/M\rfloor,\quad \epsilon=d-e-q,\quad
 d=\lceil(4A-x+\sigma)/M\rceil .
\]
This is \(P(d,d-q-\epsilon,q)\) in the four-row derivation.
Each key contributes \(T^d A_{3,a}^{-\epsilon}A_{4,a}^{-q}\)
before substitution of \(\Delta\). The valuation loss is at most
\(3q\) for \(q\ge1\), and at most one for \(q=0\).
All branches in the table have \(q\le59\), by
\(d\ge\lfloor7q/2\rfloor\). The empty path has even support at
the target and all the requested heights are odd.

The [prefix bounds](proth_diffusion_prefix.md) apply directly.
For \(q=0,1\) the known first profiles follow from the low gap,
the two terminal paths and the \(J_3(1),J_5(1)\) identity.
For \(q\ge2\) a power of two, take \(c=q,r=q/2\) in the
prefix proof. Then \(d>7q/2\), \(e\ge5q/2\), and equality in
the latter has exactly one path. Its initial digit is 9, hence
it survives the restriction. The key is \((7q/2+1,1,q)\).

For \(q\ge3\) between consecutive powers of two let \(c\) be the
next power. The submask inequality \(s\le2x+1-qM\) implies
\[
 (q-1)M/4\le C < (q+1)M/4,\qquad cM/8\le C<cM/4 .
\]
The lower endpoint uses integrality of \(C\). For any nonzero
binary weight \(C\) with next strict power \(N\), the first
remaining digit is at most \(2C+1-N\), so \(A_1\ge N-1\).
A stronger excess bound, writing \(F=A_1-C\), is
\[
 F\ge 2\,\operatorname{highbit}(N-C)-2 .
\]
Indeed \(x_2\ge\lfloor(N-C)/2\rfloor\). For \(x_2>0\) put
\(P=\operatorname{highbit}(x_2)\). Then
\(F=4A_2-2x_2\ge8P-4-2x_2\ge4P-2\). For \(x_2=0\)
the bound is immediate.

If \(q+1<c\), let \(U\) be the smallest power of two at least
\(c-q\). Since \(N-C>(c-q-1)M/4\), \(F\ge UM/4-2\). Thus
\(A=2x-s+4F\ge(q+U)M-9\), giving
\[
 d\ge \lfloor7q/2\rfloor+4U .
\]

If \(q+1=c\), use \(x=cM/2-r\), \(r>0\). The first bound on
\(A_1\) gives \(d\ge7c/2\). Equality requires
\(4s+r+\sigma\le16\) and \(A_1=cM/4-1\).
Equality in the digit bound forces
\(d_1=2C+1-cM/4\), \(A_2=x_2\). Hence \(x_2\) is zero or all
ones and the rest of its digits vanish. The residues before
wrapping are \(Y=16-r-4s-\sigma,\ Z=Y-2r\).
Only the low five bits matter for their overlap. The finite test
on \(1\le r\le15,\ 0\le s\le3\) leaves
\((r,s,x_2,Y,Z)=(3,3,1,0,-6)\), giving \(\epsilon=0\).
The subset and carry checks are uniform since \(M\ge128\).

## Identifying two groups

For \(q=7\), \(3M/2\le C<2M\). If \(d_1<M\), then
\(x_2\ge M/4\) and the preceding excess calculation gives
\(F\ge M-2\). Thus \(A\ge11M-9\) and \(d\ge40\).
For \(d<40\) subtract \(M\) from \(d_1\), changing
\(x,A\) by \(-2M,-4M\). This gives the bijection
\[
 (d,\epsilon,7)\longleftrightarrow(d-14,\epsilon,3).
\]
The low residues stay fixed. For \(q=3\), \(M/2\le C<M\), so
adding the \(M\) bit to \(d_1\) is always allowed. The first
digit stays below \(M\) and sees identical low mask bits.

## An obstruction at height 29

Among the four raw rows through height 29, the following formal
perturbation at \(q=8\) flips exactly \(J_1(29)\) and \(J_7(5)\).
Toggle these \((d,\epsilon)\) entries together.

| \(\epsilon\) | \(d\) |
|---:|---|
| 0 | 29, 30, 31, 33, 37, 45, 47, 49 |
| 1 | 30, 47, 48, 50 |

The replay checks this by expanding the four response series, including
even heights. Thus a linear combination isolating the target while
omitting \(J_7(5)\) must keep some \(q=8\) dependence under the stated
formal rules. Additional path identities could constrain this direction.

## Verification

| Raw mask | Selected profiles | Zero | One | Open before bijection | Open after bijection |
|---|---:|---:|---:|---:|---:|
| Previous two-row choice | 87 | 23 | 5 | 59 | 55 |
| Single candidate | 69 | 27 | 5 | 37 | 33 |
| Three candidates | 85 | 60 | 3 | 22 | 22 |

The replay prints all remaining keys. Enumeration at \(M=128,256\)
checked 482 selected profiles and all six whole identities against
integer square counts. This includes the actual auxiliary bits, two
exponent-dependent low profiles and the empty path at even exponent.
The masks were found by toggling raw rows and pruning branches whose
decided profile count already exceeded the incumbent.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fourmask.py
~~~

The final low-priority M4 replay used 1.1028 internal CPU seconds,
1.30 elapsed seconds and 37,683,200 bytes peak resident memory.
The separate C++ scan used 1.59 user CPU seconds. Exploratory
mask searches and compilation are excluded. GPU and Colab use was zero.
