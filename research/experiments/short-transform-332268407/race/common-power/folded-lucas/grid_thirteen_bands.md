# Following a strip to exponent 332,192,833

The [13-square pattern](grid_twist_thirteen.md) gives a positive count
on the full grid at every odd exponent from five on. At
\(E=332192833\) the calculation below detects **55 residue classes
modulo 243 with odd counts**. Of these, 49 are one modulo three.
The [class-number bound](grid_thirteen_certificate.md#how-large-a-prime-can-support-an-odd-hit)
then guarantees at least 49 different primes \(p>2^{51}\) in values
\(2^E-13x^2=p s^2\). Their sizes and locations are unknown. The
calculation uses the full positive range of odd \(x\).

[Replay](grid_thirteen_bands.py) · [Grid plot](<../../../../../figures/Six primes in one strip.png>) ·
[Certificate and narrower interval](grid_thirteen_certificate.md)

An [exact information bound](grid_thirteen_rank.md) applies to algorithms
that track the return maps separately. A [repeating-path search](grid_thirteen_paths.md)
tests a different way to choose a single label. The [seven-grid rotation](grid_seven_rotation.md)
gives a comparison between two exponents with power-of-two columns.

The proposed test family includes 263,350,045 labels with
\(n=1\bmod 3^{104795152}\) and \(n>2^{E-1}\). The first five
digits of the congruence are accessible to the following computation.
Finer digits and the interval cut are still needed to query that family.
An even count at any level allows both an empty class and multiple matches.

| Modulus | Norm states | Vector recurrence order | Fixed column order | Odd classes | Parity at residue 1 |
|---:|---:|---:|---:|---:|---:|
| 3 | 3 | 2 | 2 | 1 | 1 |
| 9 | 27 | 12 | 4 | 1 | 1 |
| 27 | 243 | 114 | 52 | 5 | 0 |
| 81 | 2,187 | 1,068 | 520 | 13 | 1 |
| 243 | 19,683 | 9,762 | 4,840 | 55 | 0 |

For example the class one modulo 27 splits into residues 1, 28 and
55 modulo 81 with parities 1, 0 and 1. Dropping the even parent
would lose both odd children. The first child then splits into 1,
82 and 163 modulo 243 with parities 0, 0 and 1. The odd child
has already left the progression required for the certificate.

## A smaller search with a final proof

At \(e=19\) the same transfer gives odd parity for \(n=1\bmod243\).
Solving \(13x^2=2^{19}-1\bmod243\) gives \(x=\pm103\bmod243\).
Only 103 is odd and positive within \(13x^2<2^{19}\) among these
solutions. The remaining value is
\[
              2^{19}-13\cdot103^2=\mathbf{386371}.
\]
The [cubic Lucas test](grid_thirteen_certificate.md) with \(R=5\)
proves it prime. The upper copy of the pixel in Prime Grid is at
(23217, 16371) using zero-based coordinates. This scaled example checks the connection
between the grouped calculation and the certificate. Direct trial
division at this size is cheaper.

## Transfer with two previous layers

Use the matrices and directions \(A,B,C,S\) of the
[integer recurrence](grid_twist_thirteen.md#an-exact-count-without-visiting-the-pixels).
At \(e=5+2k\) keep only direction \(B\) up to overall sign, and divide
its vectors by \(2^k\) modulo \(M=3^r\). All normalized vectors have
norm eight. The state \(F_k\) is their table of multiplicities modulo
two. Start with \(F_{-1}=0\) and \(F_0\) supported at \((1,-2,0)\).

A final move to \(B\) can come from direction \(C\), which is \(S\)
applied to \(B\). The other option comes through \(A\), reached
from either \(B\) or \(C\) two steps back. Consequently
\[
 F_{k+1}=(BS/2)_* F_k + (BA/4)_* F_{k-1}+(BAS/4)_* F_{k-1}.
\]
The star means moving each stored bit to its image under the matrix,
adding coincident bits modulo two. Each map is invertible modulo \(M\).
A vector with first normalized coordinate \(a\) contributes to the
residue \(4^k(32-13a^2)\bmod M\) of \(n\). Fix \(K=(E-5)/2=166096414\).
The fixed column in the table observes the state at every step using
the **final** weight \(4^K\). Only at index \(K\) must this readout
agree with the moving column for \(n=1\bmod M\).

The norm surface has six solutions modulo three. The determinant of
the Gram matrix is 26, so at each solution the gradient is nonzero
modulo three. Each solution lifts nine ways per extra digit.
Identifying opposite vectors gives \(3^{2r-1}\) states. The replay
checks that the orbit fills this entire set at each of the five
widths. This direct table would have \(3^{209590303}\) entries at
the proposed precision. The exponential cost in precision makes
extending this implementation impractical. The orders in the table
are measured at these five widths only.

## Jump and independent checks

Four reproducible linear projections give proposed binary recurrences
by Berlekamp–Massey. Let \(P\) be their monic least common multiple.
The replay verifies both \(\sum_i P_i F_i=0\) and
\(\sum_i P_i F_{i+1}=0\) on **every state**. The recurrence then gives
the same identity at all shifts. The finite projections supply the
matching lower bound for the vector recurrence starting at zero.
For \(w=X^K\bmod P\), the desired vector is exactly \(\sum_i w_i F_i\).

The scalar check fits the fixed column separately. Its denominator
divides the reversed vector polynomial after accounting for the
starting index. The scalar recurrence holds throughout the sampled
prefix, which exceeds the vector order plus the scalar order in each
case, so the vector recurrence propagates it forever. To read one
coefficient of a series \(U(X)/V(X)\) over the binary field, form
\(UV/V(X^2)\). Retain the numerator coefficients of the requested
parity and halve their indices. Iterating over the low-to-high bits
of \(K\) gives the independent scalar answer.

The replay checks every residue against literal tree enumeration
through exponent 31, then checks each coarse table by adding its
three finer children at the prize exponent. The packed bits in
increasing residue order starting from zero, low bit first, have
SHA-256 **07dfe2f73de57b97d1026119deb6ff035204a90060d58b143f5cac8cc7e80731**.

~~~text
4 7 10 13 16 22 25 28 34 37 38 40 43 49 52 58 61 64 65
70 76 85 88 91 92 94 97 100 103 106 118 119 121 124 127
133 145 146 160 163 169 172 173 178 181 184 190 193 196 199
205 217 220 223 232
~~~

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_thirteen_bands.py
~~~
