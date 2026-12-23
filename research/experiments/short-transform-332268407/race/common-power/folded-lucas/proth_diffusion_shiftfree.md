# A two-digit raw formula that removes all weights below \(2R\)

Take \(m=332192807,\ L=166096401,\ R=2^L,\ M=2R^2=2^{m-4}\).
For \(J_a(h)\) the positive odd/even two-square parity at
\(a^2+h2^m\), the following identity uses 224 raw coefficients.
The selected formula simultaneously removes the fifth window
and the entire region \(x<2R\), including all
[six low groups](proth_diffusion_fifthcheck.md).
[Replay](proth_diffusion_shiftfree.py)

Let \(x,A\) be the binary and radix-four weights of the remaining
digit path. Put \(F=R/32\), and write \(x=uF+y,\ A=vF^2+b\)
by splitting at place \(F\). In particular \(b\) is the cost
below this place before any carries into \(v\). Then
\[
 \boxed{\displaystyle
 J_1(29)=
 \bigoplus_{\substack{\text{legal paths}\\
  2R\le x\le A<89M/4,\quad b\ge M/2^{21}}}
             f_\alpha(x,A).}
\]
The response \(f_\alpha\) is defined below. Its upper range
comes from a Laurent-order bound specific to this formulation.
The remaining sum and its cost are open.

## Raw arithmetic and the selected coefficients

Let \(\alpha_{a,h}\) multiply \(J_a(h)\), for odd \(a=1,3,\ldots,15\)
and \(1\le h\le64\). The packed solution uses bit
\(64\lfloor a/2\rfloor+h-1\) with the least significant bit first.

~~~text
0x31409158769cc0ec31164ac901055dcff012d982085ba6301574128848fe052144269207958d1ce43824e53b77eb1bb5894fc365489ef23f087bc090d192bf08
~~~

For each \((a,h)\) divide the input by the square of the largest
\(d\mid a\) with \(d^2\mid h\). Identical reduced pairs give
the same parity. Indeed both inputs are nonsquares. A square root
of \(a^2+h2^m\) would be congruent to \(\pm a\bmod2^{m-1}\)
and lie strictly between \(a\) and \(2^{m-1}-a\).
Both inputs are one modulo eight. By the
[square-factor criterion](proth_diffusion_squares.md), odd parity
requires a unique prime of odd valuation, which must be one modulo
eight. Its valuation is unaffected by multiplying by the removed
square since \(d\le15\).

On each primitive pair use the 383 primes of the
[fifth-window search](proth_diffusion_heat.md). If a listed prime
has odd valuation, the parity vanishes when the prime differs from
one modulo eight or the valuation differs from one modulo four.
It also vanishes if the integer times that prime is a quadratic
nonresidue modulo one of the first 20 witness primes.
Require the combined coefficient of each remaining uncertified
pair to be zero, except for the target whose coefficient is one.
There are 83 independent homogeneous equations before setting
the target bit.

## The full response, including the upper range

Use the [two-digit low profiles](proth_diffusion_highdigits.md)
at modulus \(M\) directly. A remaining path has nonnegative
digits \(d_i\), eventually zero, with \(x_i=d_i+2x_{i+1}\)
and \(d_i\subseteq 2x_i+1\), where \(\subseteq\) means binary
submask. Set \(x=x_0,\ A=\sum_i4^i d_i\).
For each such path sum over \(0\le s_0,s_1<M\) and put
\[
 U_1=s_1+2x,\quad U=s_0+2U_1,\quad V=s_0+4s_1+16A.
\]
Require \(s_1\subseteq2U_1+1,\ s_0\subseteq2U+1\).
Handle the completely empty path separately. For \(U>0\)
require \(\sigma=\operatorname{lowbit}(U)\) to be a power of
four and the residues of \(U-4V-\sigma,\ 3U-4V-\sigma\)
modulo \(M\) to have disjoint set bits. Put
\[
 \begin{aligned}
 q&=\lfloor2U_1/M\rfloor,\quad p=\lfloor2U/M\rfloor,\quad k=p-2q,\\
 D&=\lceil(4V-U+\sigma)/M\rceil,\quad
 e=\lceil(4V-3U+\sigma)/M\rceil,\quad \epsilon=D-e-p.
 \end{aligned}
\]
Write \(T=\Delta(z)\), with \(A_{i,a}\) the corresponding theta
roots. The row associated with the profile has entries
\[
 F_{a,h}(q,k,\epsilon,D)=
 [z^h]T^D A_{3,a}^{-\epsilon} A_{4,a}^{-k} A_{5,a}^{-2q}.
\]
Define \(f_\alpha(x,A)\) to be the XOR of \(\alpha\cdot F\)
over the retained pairs \(s_0,s_1\). This includes every high
word of \(x,A\) in the indicated finite range. The completely
empty term is \([h=2n^2]\) for \(n>0\), since \(m\) is odd.
There are 18 such selected entries, so their parity is zero.

The two-digit truncation estimate requires
\[
 64M>4V-15U=64A-60x-11s_0-14s_1\ge4A-25(M-1).
\]
Thus \(x\le A<89M/4\) and \(V<361M<M^2\). The
[valuation bound](proth_diffusion_bands.md) excludes nonzero
multiples of \(M\) in \(U\). The bound on \(A\) applies to the
complete sum, including all paths outside the two discarded
regions. In particular \(q\) can exceed two in that remainder.

## Decimating a raw coefficient

Let \(\mathcal B\) be the [one-bit backward step](proth_diffusion_core.md)
on functions of \((q,k,\epsilon,D)\). It sums over
\(r\le k\bmod2,\ s\le q\bmod2\), both bits. Use
\(w=(D+3r+14s)\bmod2\) and require \(w\le(k+\epsilon)\bmod2\).
The child is
\[
 \left(\lfloor q/2\rfloor+s,\ (q\bmod2)+\lfloor k/2\rfloor+r,\
  \lfloor((k\bmod2)+\epsilon+w)/2\rfloor,\
  (D+3r+14s+w)/2\right).
\]
For the raw row there is an exact identity
\[
      (\mathcal B^n F_{a,h})(q,k,\epsilon,D)
             =F_{a,2^n h}(q,k,\epsilon,D).
\]
Indeed the three Catalan expansions leave squares times
\(T^{D+3r+14s+w}\). For an even coefficient only the even
powers survive, since the series \(T\) has odd exponents.
Taking the square root of the retained terms gives the stated
step. This works for Laurent series as well.

For \(q,k\le2,\ \epsilon\le1\) the pole before \(T^D\) has
order at most \(1+2\cdot3+4\cdot7=35\). In particular at any
split \(j\ge3\) using the [window construction](proth_diffusion_windows.md),
put \(k'=2j-5\). The response for projected cost \(v\) comes
from \(k'+10\) steps starting with \(D+1024v\).
If \(v>64\cdot2^{k'}\) the order is at least \(1024v-35\),
strictly above \(64\cdot2^{k'+10}\). This eliminates all such
offsets before computing any short labels. The first ten steps
project onto the eight constant terms since the common shift is
divisible by 1024. The remaining \(k'\) steps use the raw row
with the reduced shift \(v\).

## Low weights

At width \(w\) require vanishing for \(x<wR/8\).
As in the [prefix calculation](proth_diffusion_recode.md),
split at \(R/8\). For each upper binary weight \(u'<w\)
and cost \(v'\) occurring oddly in \(D_{u'}\), keep the
integer prefix \(P=\lfloor256A/M\rfloor\) in
\[
                2v'\le P<2v'+w-u'.
\]
The prefix may include a head above the first byte. The upper
weights are independent of the lower filter on \(b\), since
\(R/8>F\).

Specifically take \(G=M/256\) and split the removed digits into
low parts \(s_i'<G\) and eight high bits. Use the same profile
formulas with \(G\) in place of \(M\), the low parts for \(s_i\)
and \(A-PG\) for \(A\). Here \(4x<G\). The low quotients obey
\(q,k\le2\) and the carry satisfies \(0\le D\le81\), by the
prefix estimate. If the resulting \(U\) is a multiple of \(G\),
evenness and the subset tests successively force \(s_0'=s_1'=0\),
then \(G/4\mid x\), hence \(x=0\). Both high digits must then
vanish. This is exactly the separate empty input.

For every remaining formal low profile impose zero on
\(\alpha\cdot\mathcal B^8 F\) starting at \(D+64P\).
When \(P>256\) the order \(64P-35>256\cdot64\) already suffices.
These conditions imply low-weight cancellation even with the
additional filter on \(b\).

## The fifth window

For \(b<F^2/1024=M/2^{21}\) and \(x>0\), the first-bit
calculation in the [constant-term proof](proth_diffusion_core.md)
applies directly to the two digits restricted below \(M\).
Indeed \(u\le v<45568\) by \(A<89M/4\), so the bounds on
\(x\le b+uF\) and the lowest bit hold with room to spare.
After the low bits through \(G'=M/2^{15}\), the unshifted state
has \(q,k\le2,\ \epsilon\le1,\ 0\le D\le18\).
The common shift is \(64vF^2/G'=1024v\), with 15 steps left.
The last step now ends in \(F_{a,h}\), since both removed
digits were restricted below \(M\). This yields eight
constant-term coefficient forms for every \(0\le v\le2048\)
by the projection just proved. All eight vanish on the selected
mask at \(v=0\), covering \(u=0\) with positive lower weight.

For \(u>0\) sum the lower digits for each upper pair.
The order bound \(4b-60uF-13>0\) for \(b\ge F^2/1024\)
justifies the extension in the constant term. Also
\(4F(16F-15-15u)>13\). The same Catalan telescope therefore
gives the short questions at \(a^2+ac\,2^{L+1}\),
\(c=u-2d>0,\ d\subseteq u\), with the selected projected offsets
\(a\). XOR equal questions, normalize square factors, and require
zero on every remaining coefficient without a witness from the
383-prime list. This proves that the entire fifth window has
parity zero. The low-weight cancellation also holds inside the
window, proving the displayed restriction on their union.

## Selection and checks

The fifth projection gives 8,024 nonzero formal label coefficients.
After normalization and witness tests there are 126 constraints.
The homogeneous rank increases from 83 to 208. Requiring all
112 prefixes at width 16 increases the rank to 508, leaving
the target free. Width 17 gives rank 512 and forces every raw
variable to zero. The resulting maximum of \(2R\) applies to
these sufficient prefix conditions with this raw cap and
arithmetic pool. At width 16 the earlier window constraints
at either split three or four would already eliminate the target.
The selected solution has 3,894 odd fifth labels, all resolved
upon normalization and arithmetic checks.

The replay substitutes \(\Delta(z)\) into the unit of each theta
root and preserves all poles. An independent expansion of
\(\Delta A_i^2\) by odd divisor sums checks 921,600 coefficients
through height 64, including the entire \(D=0,\ldots,99\) range.
Direct enumeration of the two restricted digits and the
unrestricted tail agrees with integer square counts on all
120 controls.

| Exponent | Height cap | Grouped profiles | Raw comparisons | Ones |
|---|---:|---:|---:|---:|
| 9 | 3 | 194 | 24 | 8 |
| 10 | 12 | 593 | 96 | 32 |

The low-priority single-thread replay took 3.7001 internal CPU
seconds, 5.10 elapsed seconds and 108,052,480 bytes peak resident
memory. Exploration and repeated checks are additional. GPU and
Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_shiftfree.py
~~~
