# A limit on eliminating the high weights with shifted square counts

Take \(m=332192807,\ L=166096401,\ R=2^L,\ M=2R^2\).
For each \(d\), let \(B=2^d,\ N=M/B\). The
[upper weight calculation](proth_diffusion_stripfront.md)
expresses the target parity \(J_1(29)\) using only \(x<M/8\)
and previously saved arithmetic certificates.

**Within the following scheme \(M/8\) is the smallest achievable
dyadic upper cutoff down to \(R\), even when different cutoffs
are combined.** The allowed linear combination over \(\mathbf F_2\)
has independent coefficients at every \(d\) and every raw pair
\(a=1,3,\ldots,15,\ 1\le h\le64\). Its terms are the complete
prefixes \(J_a^{<N}(h)\), with an optional constant. Expand them
into shifted positive odd/even square parities. Allow identical
integers to cancel, evaluate square labels, use the 383 saved
primes for divisibility-based zero certificates, and normalize
coordinate square multiples \((b,n)\mapsto(b/g,n/g^2)\) whenever
valid. A proof by these rules must leave the target coefficient
one and every other uncertified nonsquare coefficient zero.

The obstruction covers **all** \(4\le d\le L+1\), including
different depth choices for different terms. It concerns this
linear expansion and these arithmetic simplifications. Additional
identities between the parities, other representations of the
prefixes and a direct method for the remaining sum are open.
[Reproducible certificates](proth_diffusion_stripfrontlimit.py)

## The leading shifted label

Use \(I(b,n)=b^2+16Nn\). The
[finite prefix identity](proth_diffusion_sumhigh.md) writes the
prefix as a sum over \(s=N,3N,5N,\ldots\) and \(-s<j\le s\).
At \(v=q^4\) the shift, before multiplication by the reciprocal
unit, is \(16(s^2-j^2)+a(j-N)\). Put \(j=s-i\) when \(j\ge0\)
and \(j=-s-i\) when \(j<0\). Then \(b=|32i+a|\), and the label
after including a reciprocal shift \(\ell\ge0\) satisfies
\[
 n=hB+4a-4(s/N)b-8\ell,\qquad 8\mid n,\qquad n+4b\le hB+4a .
                                                               \tag{1}
\]
Negative \(n\) are allowed when \(I>0\). For \(|i|<N\), summing
over \(s\) gives the coefficient of
\[
 G_{a,b}(t)=\frac{t^{(b-a)/2}}{(1+t^b)H_a(t)},\qquad
 H_a(t)=\sum_{b\equiv\pm a\bmod32,\ b>0}\frac{t^{(b-a)/2}}{1+t^b}
\]
at degree \((hB-n)/8\). Its first coefficient is one. In particular,
at a fixed \(b\) the largest possible \(n=hB+4a-4b\) occurs once.

For \(|i|\ge N,\ s\ge3N\) the shift is at least
\(16(2sN-N^2)-15(s+N)\ge80N^2-60N\).
This exceeds \(64M/4+4\), allowing for the Laurent pole, since
\(N\ge R\). At \(s=N\) there is one extra endpoint \(i=N,j=0\).
It satisfies (1) and gives \(b=32N+a\). Thus \(b\le32N+15\)
throughout. Also \(b^2+16N(hB+4a-4b)>0\) is necessary. Combined
with \(b\le32N+15\) this implies \(b<32B+31\) when \(d\le L\).
Indeed \(B\le N/2\) there, and the concave function
\(b(4-b/(16N))\) exceeds \(64B+60\) at both \(32B+31\) and
\(32N+15\). At a shallower cutoff \(B'\le B/2\le N\) this
gives \(b'<32B'+31\le32N+31\).

## A unique obstruction at the deepest cutoff

Suppose the largest depth with an active coefficient is \(d\ge12\).
Pick the greatest active height \(h\) there and any active \(a\)
at that height. We will choose a nonnegative integer \(u\) with
\[
 b=hB/4-a-32u>0,\qquad n=8a+128u,\qquad  b\le32N-33.             \tag{2}
\]
The offset is congruent to \(-a\bmod32\) and comes from
\(i=-(hB/128-u)\) with \(|i|<N\). Thus (1) gives the leading
coefficient one. Choose \(u\) so that no listed prime divides
\(I\) and no odd prime \(p\) has both \(p\mid b\) and \(p^2\mid n\).
The latter condition ensures that the two coordinates are primitive.

Here are the possible collisions, including cases where signed
heights could otherwise matter.

* Every other active label, even after coordinate normalization,
  is congruent to the square of its resulting offset modulo
  \(128N\), by (1). An equal label would need that offset
  congruent to \(\pm b\bmod64N\). This follows from the valuations
  of the difference and sum of odd numbers. The offset bounds
  above and \(b\le32N-33\) force equality of the offsets.
* A shallower height, scaled to the current \(N\), is divisible
  by 16 even after dividing out an odd square. Our \(n\) is
  eight modulo sixteen. This also separates the target itself.
* At this depth any coordinate multiple has offset \(gb\) and
  height \(g^2n\). An odd \(g\ge3\) would give
  \(4gb+g^2n\ge3(hB+4a)>hB+60\), contradicting (1) and the
  maximal height. For \(g=1\) the residue class fixes \(a\)
  and no smaller height can reach the leading index.
* The label is nonsquare. Indeed its size is at most
  \(64\cdot16NB+225<(64N)^2\), by the nonnegative original
  shift or by (1). A square root below \(64N\) would have to be
  \(b\) or \(64N-b\). The first would give \(n=0\), and the
  second would give \(n+4b=256N-4b>128N+60\).

It follows that any \(u\) meeting these tests leaves an
uncertified coefficient one. Different successful choices of
\(u\) within this interval give distinct surviving labels.

### Depths 12 through 99

The replay checks all 45,056 choices of \(d,a,h\). For each it
tries \(u=0,\ldots,256\) in increasing order, stopping when
\(\gcd(b,n)=1\) and \(I\bmod p\ne0\) at all 383 saved primes.
The largest first success is 156. All offsets in this range
are much smaller than \(N\).

### Every depth from 100 through \(L+1\)

Take \(1\le u<B/512\) in (2). These choices give positive
\(b\le32N-33\) even at \(h=64,\ N=R\).
For each odd prime the forbidden congruence \(I=0\bmod p\)
has at most two residues in \(u\) since its quadratic coefficient
is \(32^2\). Let \(D\) be the product of the first fifteen saved
primes, 3 through 53. The Chinese remainder theorem leaves more
than \(0.049D\) residue classes modulo \(D\). Each has length
\(T_0\ge 2^{d-10}/D\), with \(T_0>2^{26}\) at \(d=100\).
The remaining 368 primes exclude at most
\[
                 T_0\sum_{p>53,\ \mathrm{listed}}2/p+736
                    <0.949T_0+736 .
\]
A common coordinate prime must divide \(4b+n=hB+4a\). There are
at most \(d+4\) distinct odd prime factors of this integer,
since \(3^{d+4}>64B+60\). The primes through 53 have already
been excluded. For each remaining common prime we may forbid
\(p^2\mid n\), costing at most \(T_0/p^2+1\) positions. The sum
of the reciprocals of the squares of all integers above 53 is
less than \(1/53\). Thus more than \(0.03T_0\) choices remain
in each progression. The error \((d+740)/T_0\) is bounded by
\((100+740)/2^{26}\) since the lower length bound doubles as
\(d\) increases. Altogether **more than \(2^{d-20}\)** distinct
uncertified coefficients survive for this single active row.

## Eight remaining depths in one binary system

It remains to handle arbitrary mixtures of the cutoffs
\(d=4,\ldots,11\). At these depths negative heights cannot
contribute because the possible offsets are below \(32B+31\)
and \(16N\) is much larger than their squares.
Consider labels with \(b\in\{1,31,33,63\}\), all from \(a=1\).
Represent a label by \((b,n,d)\) with \(d=4,\ 8\mid n\), or
\(5\le d\le8,\ n\equiv8\bmod16\). Retain \(8B\le n\le64B\)
and \(\gcd(b,n)=1\). These labels can only occur in depth
\(e\ge d\). A coordinate multiple with scale \(g\) would require
\(4gb+g^2n\,2^{e-d}\le64\cdot2^e+4a\) by (1).
Since \(gb\ge a\), this gives \(g^2n/2^d\le64\), impossible
for \(g\ge3\).
Ordinary equality forces identical offsets by reduction modulo
the common power of two. A square root would be congruent to
\(\pm b\bmod64N\) while lying strictly between \(b\) and
\(64N-b\). These observations apply to the target \((1,464,4)\)
as well.

Make a binary row of 512 entries, one for each \(e=4,\ldots,11\)
and height \(j=1,\ldots,64\) at offset one. All other offsets
have zero entries. For \(e\ge d\) the row entry is
\[
           [t^{\,j2^{e-3}-(n/8)2^{e-d}}]G_{1,b}(t).           \tag{3}
\]
The replay computes the entire denominator once through degree
16,384, checks its inverse, and visits the listed offsets and
depths in increasing order with \(n\) decreasing. It omits the
target and every integer divisible by any of the saved primes.
Reducing by highest pivots, it stores a combination of source
rows for each pivot. At rank 425 it recovers the **target row
as the XOR of 186 other rows**. Their counts at \(d=4,5,6,7,8\)
are 26, 16, 32, 45 and 67. A final XOR directly verifies the
dependence using (3). A separate check first sums the 187
numerators including the target at each depth, then uses binary
long division for the common denominator. All 512 output
coefficients vanish. Thus cancelling every one of these unknown
coefficients forces the target coefficient to zero.

## How much could expanding the witness list buy?

At \(d=L,L+1\) even an arbitrary pool of \(2^{1,400,000}\)
primes cannot remove the leading-label obstruction. This estimate
concerns divisibility by a shared list. It allows the list to
be chosen after the desired combination is fixed.

Add the odd primes dividing \(hB+4a\) to that pool. With
\(k=1,400,001\) the resulting odd prime count \(K\) is below
\(2^k\). Avoiding their roots also enforces \(\gcd(b,n)=1\).
Write \(r_p\le2\) for the number of forbidden residues,
\(\lambda=\sum r_p/p\) and \(X=2^{k+1}\). Then \(\lambda<32\).
Indeed for \(s=1/(2\log X)\) we have
\[
 \sum_{p\le X}\frac{\log p}{p}\le2\log X,\qquad
 \sum_{p\le X}\frac1p\le\log\zeta(1+s)+1
             \le\log(1+2\log X)+1 .
\]
The first inequality uses \(\lfloor X/p\rfloor\ge X/(2p)\)
in \(\log(X!)\). The second follows by subtracting \(p^{-1-s}\)
and using \(1-p^{-s}\le s\log p\), the Euler product and the
integral bound on the zeta series. The tail above \(X\) adds
at most \(2K/X\le1\) to \(\lambda\). All logarithms here are
natural.

The unrestricted residue density exceeds \(e^{-33}\), since
\[
 -\log(1-2/p)\le 2/p + 2/(p(p-2)),\qquad
 \sum_{j\ge3,\ j\ \mathrm{odd}}\frac2{j(j-2)}=1 .
\]
The first bound follows by summing the logarithmic series from
degree two with each denominator replaced by two. Apply the
lower Bonferroni bound through odd order 117. The lost density
is at most the next elementary symmetric sum, bounded by
\[
           \lambda^{118}/118!\le (32e/118)^{118}<(3/4)^{118}.
\]
This leaves density greater than \(2^{-49}\).
Each simultaneous residue class contributes less than one
unit of rounding error in the interval of \(2^{d-9}-1\) choices.
The total error is at most
\[
        \sum_{j=0}^{117}2^j\binom Kj
        \le (2K+1)^{117}<2^{163800351}.
\]
Consequently **more than \(2^{d-59}\)** distinct leading
coefficients remain even with that pool. The replay verifies
the numerical inequalities using rational bounds on \(e\)
and \(\log 2\). No large integers of the candidate's length
or large prime lists are constructed.
