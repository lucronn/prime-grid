# Choosing band identities to compress the surviving high costs

At \(m=332192807\), the 59-band identity below reduces the number
of high words on the restricted part \(x<2^L\) to a quadratic
in \(t\). The [earlier two-row choice](proth_diffusion_actualrank.md)
gave a quartic before restricting the highest four digits, or a cubic
with those four digits. An identity for the XOR of two unresolved
raw labels gives just 13 words on this part. [Replay](proth_diffusion_minproject.py)

Use \(n=m-4=4t+3,\ L=\lfloor n/2\rfloor=2t+1\), so
\(t=83048200\). Here \(x,A\) are the remaining weights after summing
the first two digits. The same high word of \(A\) can require many
tail coefficients. The counts below allow arbitrary low words and
cover only \(x<2^L\). The remaining values of \(x\) and the cost of
contracting the surviving columns are open.

| Bands | Highest digits used | Distinct nonzero columns | Binary rank | Nonzero high words |
|---|---:|---:|---:|---:|
| 55 | 0 | 31 | 8 | 5,345,981,047,501,376,102,576,866 |
| 59 | 4 | 15 | 8 | 55,176,025,528,377,644 |
| 59 | 6 | 13 | 8 | 13,794,007,129,528,223 |
| 53, two labels | 4 | 5 | 4 | 13 |

## Exact identities

Write \(J_a(h)\) for the parity of positive odd/even representations
of \(a^2+h2^m\) as two squares. Use the ordinary unrestricted
bands \(B[d,e]\) from the [low disjointness test](proth_diffusion_bands.md).
The replay lists each selected band by its first index \(d\) and
the set of its second indices \(e\). Write \(C,Q,F\) for the XORs
of these bands in the 55, 59 and 53 term lists respectively.
At the prize exponent
\[
 \boxed{J_1(29)=C=1+Q,\qquad J_1(29)+J_7(5)=F.}
\]
The label \(J_7(5)\) represents \(49+5\cdot2^m\) and remains
open. A zero parity rules a candidate out. A one still requires
a separate primality test.

To verify the identities, select the following raw heights.

| \(a\) | 55 bands | 59 bands | 53 bands |
|---:|---|---|---|
| 1 | 19, 26, 27, 28, 29 | 21, 25, 27, 28, 29 | 5, 14, 17, 19, 21, 25, 26, 27, 29 |
| 3 | 4, 6, 7, 9, 12, 16, 18 | 2, 7, 10, 14, 17, 18 | 3, 6, 11, 13, 14, 19, 21 |
| 5 | 1, 5, 6, 7, 9, 10 | 1, 2, 5, 7, 9, 10, 11 | 5, 6, 9, 10, 13 |
| 7 | 1, 2, 3, 4 | 1, 2, 3 | 5 |

In each identity expand the selected raw labels by the
[four branches](proth_diffusion_highdigits.md) and the unrestricted
bands by the high part of their first digit. The replay adds the
two expansions as sets under symmetric difference. Applying the
[profile exclusions and bijection](proth_diffusion_fourmask.md)
leaves zero unresolved profiles in every difference.
In \((d,\epsilon,q)\) coordinates the surviving known terms are

| Band count | Remaining terms of value one at the prize exponent |
|---:|---|
| 55 | \((2,1,0),(3,0,1),(4,1,1),(29,1,8)\) |
| 59 | \((4,1,1),(15,1,4),(29,1,8)\) |
| 53 | \((2,1,0),(3,0,1),(3,1,1),(4,1,1)\) |

The terms at \((2,1,0)\) and \((4,1,1)\) have general values
\(1+J_1(1)+J_3(1)\) and \(1+J_3(1)+J_5(1)\) respectively.
The empty path at odd exponent contributes at heights 2, 8 and
18 through height 29 and cancels within all three selections.
At even exponent include heights 1, 4, 9, 16 and 25 instead.
The replay certifies all 40 required auxiliary zeroes and checks
all six full identities against integer enumeration at \(m=11,12\),
using the actual auxiliary bits there.

## Finding the masks

First express each ordinary band through \(d=29\) as a binary
vector indexed by the open profiles with \(s<M\). Express the
four families of raw labels through height 29 in the same basis.
Eliminating the profile coordinates by binary Gaussian elimination
gives candidate identities, including changes of ordinary bands
that leave their total fixed. Require coefficient one at \(J_1(29)\)
and zero on any other unresolved raw input, except that the
two-label search also permits \(J_7(5)\).

The [two-digit machine](proth_diffusion_compose.md) is linear in
the selected terminal columns. The exploratory search therefore
packed many output masks into each terminal vector and generated
one set of digit transitions for all of them. For high \(x=0\)
the symbols read two bits of \(A\) at a time. A useful constraint
came from long runs of symbols 00 and 11. In the joint representation
their powers stabilize after 7 and 5 steps respectively. A surviving
path with \(r\) separated such runs gives a family with
\(\Omega(t^{r-1})\) words by varying the run lengths while holding
their sum fixed. Distinct runs of the same symbol must be separated
by a different symbol.

For each candidate degree collect linear equations killing all
these families with at least two more runs than the degree. For
the first run close the low-word span under arbitrary symbols
then apply either stabilized power. To add the next run close
under arbitrary intervening symbols after first departing the
previous run. A direct transition between two different runs
is also allowed. At the high end apply the allowed prefixes
and require zero against every remaining row. This gives
linear constraints on the output mask. The replay verifies the
attained counts independently by finite graphs, without depending
on the search procedure or on a claim of global optimality.

## Highest digits and exact counts

For \(x<2^L\), after splitting off all digits at positions
\(L-k\) or higher, call their reindexed binary and radix-four
weights \(u,v\). Then \(0\le u<2^k\) and the high digits can
be restricted to the odd support of \(D_u\) since the low subset
tests depend on that block through \(u\). The remaining binary
weight is less than \((2^k-u)2^{L-k}\), so the remaining radix-four
weight is below \((2^k-u)2^{2L-2k-1}\). The first \(2k+1\)
bits after the leading zero of \(h=\lfloor A/2^L\rfloor\)
must therefore give a value in
\[
                  [2v,\ 2v+2^k-u).
\]
Use the union over allowed \(u,v\). At \(k=0\) this is a single
zero. Equality to the greatest prefix retains the comparison with
the full bound \(\lfloor2^L/3\rfloor\), whose remaining pairs
are 10 repeated.

Starting from each prefix, multiply the terminal vector backwards
and combine coincident states with their integer multiplicities.
Apply the four paired transitions for \(t-k\) steps, tracking the
upper bound while necessary. At the end pair each vector with the
exact length-\(L\) low-word span. Distinct nonzero outputs give the
class count and their binary rank gives the projected rank.

The integer vector of state multiplicities evolves by a fixed
matrix, so any backward difference vector which is zero stays zero.
The replay verifies this and equality of the reachable state sets
one step apart. If the first vanishing difference occurs after
the displayed coefficients \(b_i\) at step \(s\), the full count
equals \(\sum_i b_i\binom{t-k-s+i-1}{i}\).

| Bands, \(k\) | States | \(s\) | Backward differences \(b_i\) |
|---|---:|---:|---|
| 55, 0 | 59 | 12 | 9174, 2477, 496, 56 |
| 59, 4 | 22 | 6 | 524, 120, 16 |
| 59, 6 | 14 | 4 | 233, 39, 4 |
| 53, 4 | 6 | 2 | 13 |

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_minproject.py
~~~

The low-priority M4 replay used 2.8924 internal CPU seconds,
3.31 elapsed seconds and 46,104,576 bytes peak resident memory.
A separate auxiliary factor scan used 2.69 user CPU seconds.
Exploratory searches and compilation are excluded. GPU and Colab
usage was zero.
