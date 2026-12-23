# Certified masks that eliminate the entire low-\(x\) part

At the prize exponent \(m=332192807\), let \(J_a(h)\) count
positive odd/even representations of \(a^2+h2^m\) by two squares
modulo two. Put \(n=m-4,\ M=2^n,\ R=2^{(n-1)/2}\), so
\(M=2R^2\). After summing two digits, the following identities
apply to the remaining weights \(x,A\).
[Replay and complete masks](proth_diffusion_jointmask.py)

| Mask in the replay | Ordinary bands | Maximum \(d\) | Maximum raw height | Proven property |
|---|---:|---:|---:|---|
| JOINT | 85 | 35 | 35 | For \(x<R\), at most 28 high words after five leading digits |
| ZERO | 102 | 40 | 38 | Entire contribution for \(x<R\) vanishes |
| EXTENDED | 522 | 96 | 96 | Entire contribution for \(x<13R/8\) vanishes |

Writing the three corresponding XORs of the unrestricted
[band parities](proth_diffusion_bands.md) as \(B_J,B_Z,B_E\),
the target satisfies
\[
 \boxed{J_1(29)=1+B_J=B_Z=1+B_E.}
\]
Each formula uses certified auxiliary zeroes. The parity of
\(49+5\cdot2^m\), needed by the [earlier 13-word identity](proth_diffusion_minproject.md),
drops out. The contribution above the indicated threshold is open.

## Verification of the identities

The replay specifies each band by \((d,e)\) and each raw label
by \((a,h)\). It verifies the auxiliary labels by prime divisors
of valuation one with nonsquare cofactors, apart from \(J_3(9)\)
whose integer has valuation three at three. This gives 140 distinct
zeroes across the three formulas and boundary controls.

For each list of raw labels, use the [four theta branches](proth_diffusion_highdigits.md)
and substitute \(T=\Delta\). For each band remove the high part
of the first digit. Add the two expansions and apply the
[restricted profile test](proth_diffusion_fourmask.md). All
unresolved profiles cancel. In \((d,\epsilon,q)\) coordinates
these are the remaining contributions that evaluate to one at
the target.

| Mask | Profiles in the difference | Profiles of value one |
|---|---:|---|
| JOINT | 38 | \((3,0,1),(4,1,1),(28,0,7)\) |
| ZERO | 58 | \((3,0,1),(4,1,1),(29,1,8)\) |
| EXTENDED | 395 | \((2,1,0),(3,0,1),(3,1,1),(4,1,1),(56,0,15),(57,1,16),(113,1,32)\) |

The expansion through height \(H\) only needs
\(q\le2H+1,\ d\le H+\max(1,3q)\) by the orders of the two
roots and \(d\ge\lfloor7q/2\rfloor\).
The even and odd exponent controls use the actual auxiliary
parities. In particular \((2,1,0)\) has value
\(1+J_1(1)+J_3(1)\), and \((4,1,1)\) has value
\(1+J_3(1)+J_5(1)\). The empty path marks twice the positive
squares at odd exponent, or the positive squares at even exponent.
The counts of such labels in the three selections are respectively
4, 7, 8 for odd \(m\) and 8, 8, 13 for even \(m\).

## Finding and verifying the cut

The search extended the [earlier joint binary elimination](proth_diffusion_minproject.md)
to larger \(d\) and larger raw heights. It encoded each band and
raw label as a vector of open first-digit profiles. Eliminating
the profile coordinates gives a space of identities. Set the
coefficient of \(J_1(29)\) to one, exclude other unresolved raw
labels and vary the resulting linear combination. The first mask
came from suppressing long variable runs in the high word.
The zero masks came from a stronger system imposing zero on the
entire vector for every retained prefix. A shared machine packed
the possible identities into the terminal outputs. For the replay
each mask is instead built individually and checked directly.

The [two-digit machine](proth_diffusion_compose.md) uses the
following successive upper bounds on the high words of both
coordinates.

| Mask | Initial | After one digit | After two digits |
|---|---:|---:|---:|
| JOINT | 11 | 2 | 0 |
| ZERO | 13 | 3 | 0 |
| EXTENDED | 32 | 8 | 2 |

Indeed both remaining weights are at most \(d_{\max}M/(3\cdot4^j)\)
after \(j\) digits. For EXTENDED the replay reads the terminal
head with both high words zero. This suffices throughout the
claimed interval since \(x<2R\) implies
\(A\le((2R)^2-1)/3<M\) by carrying to binary. Outside that interval
a full calculation must allow the other terminal heads.

For \(x<wR/8\), take \(w=8\) or \(13\) and split off the digits
at place \(R/8\) and higher. Let their reindexed binary and radix-four
weights be \(u,v\). Then \(u<w\). For fixed \(u,v\) only their odd
multiplicity in \(D_u\) can matter, because the lower subset tests
depend on the upper digits through \(u\). The remaining binary
weight is less than \((w-u)R/8\), and its radix-four weight is at
most \(R/16\) times that. Thus the highest eight bits of \(A\)
read
\[
 p=\lfloor256 A/M\rfloor,\qquad 2v\le p<2v+w-u .
\]
The matching eight bits of \(x\) are zero. Form the union over
\(0\le u<w,\ v\in\operatorname{supp} D_u\). This leaves 31
permitted prefixes for ZERO and 71 for EXTENDED. Applying those
eight symbols backwards to the terminal vector gives the zero
vector in every case. For all other prefixes, respectively 111
and 170 have a nonzero vector. The two machines have dimensions
412 and 438. This proves the vanishing before processing any
lower continuation.

For JOINT the projected graph after five leading digits has
eight states. Its integer count vector becomes constant after
one step, giving 28 high words with eight distinct nonzero
responses spanning six dimensions.

## Controls and cost

At \(m=11,12\) the first two identities passed direct square
enumeration against independent unrestricted band sums. The
third also passed at \(m=12\), where \(M>2H\) holds for the larger
four-row expansion. The observed odd-band counts in the first two
identities were 37 and 34 at \(m=11\), and 39 and 50 at \(m=12\).
The larger identity gave 244 odd bands at \(m=12\).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_jointmask.py
~~~

The low-priority M4 replay used 4.9995 internal CPU seconds,
5.19 elapsed seconds and 57,966,592 bytes peak resident memory.
Exploratory binary elimination and mask searches are additional.
GPU and Colab use was zero.
