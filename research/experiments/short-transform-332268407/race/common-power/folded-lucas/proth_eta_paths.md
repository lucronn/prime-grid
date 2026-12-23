# A partial calculation of the prize-size 52-bit window

The contribution of the two overlapping path classes below to the
[52-bit window](proth_eta.md) is **0xb3f39cae77503**. This is a
partial XOR. Its 6,138 positions include 5,657 with known trial
factors and 481 in the proper-power exclusions. **No clean position
receives any contribution from these paths.** The complementary
paths still have to supply the entire signal at clean positions.

The [replay](proth_eta_paths.py) takes about 0.4 CPU seconds on the
Mac using the saved trial mask. It independently checks the packed
answer by evaluating at roots of both irreducible factors. The
[exponent split](proth_eta_split.md) uses the same paths to sum
a different class via smaller integers.

## A second expansion of the inverse series

Use \(t=t(q)=\sum_{x>0,\ x\ \mathrm{odd}}q^{x^2}\), its compositional
inverse \(q=q(t)\), and \(P(t)=t/q(t)\), in characteristic two.
Here \(q(t)\) has leading term \(t\). The [theta tower](proth_eta_field.md)
has \(Y_2=t\) and \(Y_j=Z_{j,1}\). Put \(A_2=1\) and for \(j\ge3\)
use the unit root
\[
 A_j^2+A_{j-1}A_j=t^{2^{j-2}-1}.
\]
These are also the \(W_{j-2}\) of the [Lambert construction](../tower-rank/proof.md).
For the direct link, set \(B_j=(Y_{j-1}/Y_j)^{1/2^j}\). The root
exists since the series quotient has support on multiples of \(2^j\).
With \(C_j=1+B_j,\ C_2=1\), the theta quadratic gives
\[
 C_j=t^{2^{j-3}} C_{j-1} B_j^2.
\]
Thus \(C_j=t^{2^{j-2}-1}(\prod_{i=3}^j B_i)^2\), and
\(A_j=1/\prod_{i=3}^j B_i\) satisfies the stated equation. Telescoping
gives
\[
 \frac{t}{Y_h}=A_h^{-2^h}\prod_{j=3}^{h-1} A_j^{2^j}.
\]
Its first difference from \(P\) is at degree \(4^h-2^{h+1}\)
since \(Y_h=q+q^{(2^h-1)^2}+\cdots\). In contrast to the previous
infinite Lambert series, this is the inverse coordinate itself.

For a finite list \(r_j\ge0\) with \(j\ge3\), put
\[
 v_j=\sum_{i\ge j}2^{i-j}r_i,\qquad
 c_j=4^{j-1}-2^j .
\]
Write \(a\subseteq b\) when all the one bits of \(a\) occur in \(b\).
Then
\[
 P(t)=\sum_{r_j\subseteq 2v_j+1\ \forall j}
           t^{\sum_{j\ge3}c_j r_j}.                                      \tag{1}
\]
Indeed \(1/A_j=(1/A_{j-1})\,C(t^{2^{j-2}-1}/A_{j-1}^2)\), where
\(C=1+z C^2\) is the Catalan series. Descending the product for
\(t/Y_h\), the incoming inverse exponent on \(A_j^{2^j}\) is
\(p_j=1+4v_{j+1}\). Choice \(r_j\) costs \(c_j r_j\), and the next
exponent is \(2(p_j+2r_j)-1=1+4v_j\). The integer Catalan coefficient
\(p_j\binom{p_j+2r_j}{r_j}/(p_j+2r_j)\) is odd exactly at the stated
subset condition by Lucas' theorem. Letting \(h\) increase proves
(1). All coefficients are locally finite. The identity
\(\sum c_j r_j/8=\sum 4^{j-3}v_j\) gives a separate small replay.
It checks 1,024 coefficients against
\(P(t(q))=t(q)/q\), then 112 raw parities by factoring.

## Where a path can contribute

Let \(S(t)=\sum_{a\ge1} t^{4^a}\). The series
\(F(q)=t(q)S(t(q))\) counts positive odd/even two-square pairs
modulo two. At the candidate indices \(n=1+2^m h\), with
\(m=332192807,\ h=2+3t_{\rm label}\), this equals the raw bit of
the 52-bit calculation. Let \(\Lambda_m\) retain exponents divisible
by \(2^m\) and divide them by \(2^m\). It commutes with substituting
\(t(q)\) since every exponent in \(t(q)^b\) for \(b>0\) has the
same 2-adic valuation as \(b\). Consequently
\[
 \Lambda_m(F(q)/q)=(\Lambda_m(P(t) S(t)))(t(q)).
\]
For a transformed degree \(1\le u<2^{28}\) a contributing choice
must solve
\[
 2^s+\sum c_j r_j=2^m u,\qquad s=2a\ge2.                              \tag{2}
\]
Substitution back to \(q\) only needs \(u\le h\).

## Two classes that reduce exactly to single digits

The first class allows arbitrarily many choices \(0\le r_j\le5\)
provided adding their shifted radix-four words to form
\(\sum4^{j-1}r_j\) produces no base-four carry. In particular this
includes all legal paths with \(r_j\le3\), with no extra condition.
There are already \(3^{166096399}\) paths from choices 0, 1, 3 at
\(3\le j\le166096401\) alone, each within the degree budget
\(2^m\). Most vanish during coefficient selection. This number
measures the formal expansion, with no implication for elapsed
primality testing time.

For the first class write
\(d_j=(r_j\bmod4)+\lfloor r_{j-1}/4\rfloor\), taking \(r_2=0\).
The Lucas condition forbids 2 and requires an odd next digit after
4 or 5. With the carry restriction that next digit is 1 or 5.
Thus the legal columns \(d_j\) are precisely radix-four digits
with 2 forbidden at the first position and immediately after 3.
For the reverse map a 2 requests a high bit at the preceding
position. Its own low digit is 1. Consecutive twos are permitted.
The two totals are
\[
 B=\sum 4^{j-1}d_j,\qquad Z=\sum 2^j w(d_j),\quad
 (w(0),w(1),w(2),w(3))=(0,1,3,3).
\]
The cost is \(B-Z\). Enumerating eight positions from both rules
gave the same multiset of 29,681 costs.

For the following split use the current \(m,u\), beginning at the
prize exponent. Write \(p=\lfloor m/2\rfloor+1\).
For every large step in the replay, the largest occupied position
\(J\) obeys \(2^{2J-3}\le2^m u\), and \(3\cdot2^{J+1}<4^{p-1}\).
If \(B-Z>0\) its valuation is the first occupied index, since
all positive \(w\)'s are odd. In particular \(s<m\) and that first
index must be \(s\). If \(s\ge p\), then \(Z-2^s\) is a multiple of
\(4^{p-1}\) of smaller absolute value, hence zero. This forces a
single digit 1 at \(s\). An empty list instead requires \(2^s=2^m u\).

If \(s<p\), the lower cost plus \(2^s\) is strictly below \(4^{p-1}\).
Each column's cost is at most \(3c_j\), whose sum below \(p\)
is \(4^{p-1}-3\cdot2^p+8\). The upper subtraction is also smaller
than \(4^{p-1}\). The high leading powers must therefore match
exactly. Reading the digits of \(2^{m\bmod 2}u\) from low to high
as \(d_p,d_{p+1},\ldots\), the remaining equation is again (2)
in column form with
\[
 m'=p,\qquad u'=\sum_{j\ge p} 2^{j-p} w(d_j).
\]
Ignoring a restriction between the two halves can only add possibilities.
If \(u'\) is a power of two, the first positive weight is odd so
it must be 1 and alone. All the high digits are then binary.
The first split gives \(u'<2^{17}\), the second \(u''<2^{11}\).
Starting from all 2,047 possible positive values there, repeated
splits leave only \(u=9\) at \(m=11\). The direct six-position
test gives no solution for that pair. No higher position can fit.
Thus all solutions terminate earlier, and reversing the splits
shows that every selected digit is 0 or 1.

The second class allows at most **40,000 occupied positions** with
arbitrary odd \(r_j<2^{32}\), including carries. For this class put
\(B=\sum4^{j-1}r_j,\ Z=\sum2^j r_j\). Throughout the proof maintain
\(u<2^{70}\). The first occupied index is again \(s\) for nonempty
solutions. If \(s\ge p\) the same argument forces a singleton.
Otherwise \(B=2^m u+(Z-2^s)\) with \(0\le Z-2^s<2^{J+33}\).

Between \(\lfloor m/4\rfloor+64\) inclusive and \(p\) exclusive
there are at least 40,548 disjoint blocks of 32 positions at every
required split. Some block is empty. At its upper end \(b\) (the
first index beyond the block), \(B_{<b}<4^{b-1}\) and
\(Z-2^s<4^{b-1}\). Taking residues thus gives \(B_{\ge b}=2^m u\).
The first high digit at \(\ell\) is odd, so
\(2\ell-2=m+\nu_2(u)\) and \(\ell\ge p\).
The remaining equation has \(m'=p,\ u'=Z_{\ge b}/2^p\).
Here \(u'<2^{33}\sqrt{2u}<2^{70}\) since
\(4^{J-p}\le 2u\). Also
\[
 m'+\nu_2(u')-2=(m+\nu_2(u)-2)/2.
\]
Initially \(m+\nu_2(u)-2\) is between 37 and 64 modulo 128.
Thus at most six splits are possible, the last bound being
needed at \(m=5190514\). The proof only uses oddness and
occupancy, so it applies to lower lists even if cut away from
the original Lucas condition. A power-of-two \(u'\) forces the
high list to consist of one digit 1. Reversing the splits again
gives only binary solutions.

## Exact partial answer

For binary choices, the least occupied position must be \(s\).
Canceling \(2^s\) against its subtraction leaves \(2^{2s-2}\).
Repeating forces the chain \(s\mapsto 2s-2\) through its endpoint.
The empty chain is allowed. Thus only \(u=2^k\) occurs, with
\[
 m+k=2+2^b(s-2),\qquad b\ge0,\quad s\ge4\text{ even}.
\]
There are \(\nu_2(m+k-2)\) choices, all legal and shorter than
40,000 positions. Both classes give exactly this same set of paths
at the selected coefficients. Their union contributes the set once.

Finally \(t(q)^{2^k}\) has exponents \(2^k b^2\) for positive odd
\(b\). The condition \(h=2\bmod3\) forces \(k\) odd and \(3\nmid b\).
This gives the 6,138 labels by small-integer enumeration. In all
of them \(n-1\) is a square. For their polynomial \(G\) and the
[decoder polynomial](proth_eta.md) \(J\), compute
\(R=q^{-N}G\bmod J\), then invert the upper triangular map
\(V\mapsto\lfloor JV/q^{52}\rfloor\) by reversed series division.
The replay checks the result by independent binary powering in
the two degree-26 fields. Label zero is present in this partial
answer, even though it cancels in the complete signal. The two-hit
decoder applies to the full window under its cap.

~~~sh
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_paths.py
~~~
