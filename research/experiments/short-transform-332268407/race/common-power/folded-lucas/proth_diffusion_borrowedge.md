# An exact one after summing the legal lower paths

In the [230-term formula](proth_diffusion_mixed.md) put
\[
 L=166096401,\quad R=2^L,\quad M=2R^2,\quad
 N=R/8=1024T^2,\quad T=2^{83048194},\quad F_5=N/4 .
\]
Take the [zero-key coordinate](proth_diffusion_lowzero.md)
at scale \(G=1024R\), below total binary weight \(X=28N\)
and after the fifth window has been removed. Its contribution
is the XOR of the following terms over powers of two \(2\le w\le F_5\).
\[
 Q_w=\bigoplus_{1\le e\le w,\ \delta\ge0}
     Z(28N-e,\delta)\,[z^\delta]D_{w-e}(z).
\]
Here \(D_y\) counts legal paths of binary weight \(y\) by
radix-four cost modulo two. The argument \(\delta\) of \(Z\)
uses its scale-independent formula. At the prize exponent,
\[
 \boxed{\displaystyle
   Q_w=0\quad(2\le w<4T),\qquad Q_{4T}=1 .}
\]
Only \(e=3,\ \delta=2T^2-1\) survives in this whole range.
These are 83,048,196 dyadic terms of one coordinate. The
[larger scales](proth_diffusion_borrowtheta.md), other coordinates
and larger binary weights enter the final screening bit.
[Replay](proth_diffusion_borrowedge.py)

## How the actual paths enter

Let \(A\) be the total cost and \(\delta=A\bmod G\). At
\(X<28N\) the estimate \(12X<G\) holds. For a contribution
from the zero key, \(16\delta<X\), so \(\delta\) is below the
fifth-window threshold \(F_5^2/1024\). The
[scalar row calculation](proth_diffusion_mixedrank.md)
requires \(A=tM/64+\delta=2tN^2+\delta\) with weight \(g_t\).

Split at \(F_5\), writing \(X=uF_5+Y\) and \(A=vF_5^2+b\).
After removing the fifth window, \(b=\ell F_5^2+\delta\)
with \(\ell=32t-v\ge1\). The largest lower place \(F_5/2\)
gives \(u+2\ell\le X/F_5<112\). For fixed lower digits,
their legality depends on the upper digits only through \(u\).
The XOR over upper costs is therefore
\(\bigoplus_t g_t[z^{32t-\ell}]D_u(z)\). The only nonzero
pair in this triangle is \((109,1)\), checked directly and
also forced by the minimum in the scalar row calculation.
This use of the row includes every upper cost before any
truncation by Laurent order.

The lower digits now have weight \(3F_5-e\) for \(e=28N-X>0\)
and cost \(F_5^2+\delta\), with incoming weight 109 odd.
The [single-borrow bijection](proth_diffusion_borrow.md)
gives the sum over \(w\) above. Each \(w\) labels the scale
where the forced run of threes stops. The original weight is at
least \(111F_5\), so the low-weight cutoff of the 230-term
formula removes none of these paths. For \(\delta\) larger
than the profile range the order already forces \(Z=0\).

## Only one possible leading cost

Write \(T=2^k\) and \(p=2k+12\), so \(28N=7\cdot2^p\).
Suppose \(w\le4T\). The high bits of \(28N-e\) are the binary
word 110 followed by ones down to position \(k+2\).
The cost at weight \(y=w-e\) is at most
\(\sum_j4^j\operatorname{bit}_j(y)<16T^2/3\), by carrying
binary pairs. Thus the cost fits in the low \(p\) bits.

Use the exact signed-pair recurrence for \(Z\) backwards from its
terminal column. Read the top word 110 against zero cost, then
the next 20 ones against the top 20 cost bits in this \(p\)-bit
field. A radix-four cost digit \(r\) at a place of binary value
\(s\) forces binary weight at least
\((r+[r=2])s\) in the sum of ordinary weights and carry charges.
Indeed the nonnegative carry formula adds \(s\) per carry into
this place, and an ordinary two requires such a carry because
a legal digit cannot be two modulo four. In units of
\(2^{p/2-10}=T/16\), these ten radix-four digits together
must cost less than 64 in binary weight.

Checking both the columns and this bound leaves the unique
prefix 511, of weight 61. Its first eleven bits are zero and
its last nine are ones. The column \(C\) after those eleven
zeros has five set bits. Writing \(B_{ij}\) for the low-to-high
transition on binary bit \(i\) and cost bit \(j\), the replay
checks \(B_{10}C=0,\ B_{11}C=C\). All remaining cost bits
paired with the high ones of \(28N-e\) are therefore forced
to one. In particular \(w=4T\) by the weight lower bound, and
\[
    \delta=2T^2-d,\qquad
    1\le d\le2^j,\qquad j=\lceil\log_2 e\rceil .
\]

## Cutting the remaining gaps down to size

Let \(s=2^{\lceil j/2\rceil}\), so \(d\le s^2\). The ordinary
radix-four prefix of \(2T^2-d\) at places \(s\) and above is
a leading one followed by threes. Its binary weight is
\(4T-3s\). Comparison with \(4T-e\) forces \(e\le3s\).
For \(j=6,7\), \(3s\le2^{j-1}\), contradicting the definition
of \(j\). Increasing \(j\) by two doubles the left side and
quadruples the right side. Hence \(j\le5,\ e\le24,\ d\le32\).

With \(s=8\) the high prefix alone costs \(4T-24\).
Any carry into place 32 or higher costs at least 32 extra,
so the digits down through 32 are forced. For \(T\ge32\),
replace this entire prefix by one at 32 and zeros above.
The weight removed is \(4T-128\), a multiple of 128.
All digits below place 32 have total weight \(96-e<128\),
so their submask tests are unchanged in either direction.
The prefix itself is legal since ones and threes always pass.
Thus the remaining digit calculation is exactly
\[
       [z^{2048-d}]D_{128-e}(z).
\]
Among the permitted gaps ten pairs pass. Pairing the last
\(j\) bits of \(-e,-d\) with \(C\) leaves just \((3,1)\).
The replay also obtains these same ten pairs and the same
survivor at \(T=64\).

## Independent controls

A second computation appended digits to upper paths and used
the compatible algebraic series for \(Z\) instead of the
signed-pair recurrence. It checked 140,984 nonzero digit
coefficients at \(T=1,2,4,8,16,32\), through \(w=8T\).
All six cases agreed through \(4T\). At \(8T\) the hit counts
were 6, 21, 54, 137, 424 and 1,480. The sixth case breaks
the alternating parity pattern suggested by the first five.

The low-priority M4 replay used 0.1515 internal CPU seconds,
0.35 elapsed seconds and 43,220,992 bytes peak resident memory.
Exploration and independent replays cost extra. GPU and Colab
use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_borrowedge.py
~~~

