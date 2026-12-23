# Cancelling a full group by halving the exponent

Use the [102-band identity](proth_diffusion_jointmask.md) for
\(J_1(29)\), the parity of the positive odd/even representations
of \(1+29\cdot2^m\) as a sum of two squares. Set
\[
 m=332192807,\quad L=166096401,\quad R=2^L,\quad
 n=m-4=2L+1,\quad M=2R^2,\quad Q=R^2/2048 .
\]
Let \(f(x,A)\) denote this list's [two-digit response](proth_diffusion_compose.md).
The remaining [digit paths](proth_diffusion_bands.md) satisfy
\(x=\sum 2^i d_i,\ A=\sum4^i d_i\), with \(d_i\) a submask of
\(2x_i+1\), \(x_i=d_i+2x_{i+1}\).

Write \(J^{(s)}_a(h)\) for the same representation parity at
\(a^2+h2^s\). The following identity applies **to a group of paths**,
including paths above the earlier binary-weight cutoff.
\[
 \boxed{\displaystyle
 \bigoplus_{\substack{d_L=1\\0\le A-R^2<Q-R}} f(x,A)
 =\bigoplus_{a\in\{1,3,5,9,11,13,15\}}J^{(L+4)}_a(4a)=0 .}
\]
The left side has contributions equal to one before summation.
For instance the path with \(d_L=1\) alone contributes one.
Having digit \(d_L=1\) and \(A< R^2+Q-R\) forces every higher
digit to be zero. The identity leaves open the groups with
\(d_L=0\) and with larger residual cost. The global bound
\(A\le40M/48<2R^2\) excludes any other leading digit.
[Reproducible calculation](proth_diffusion_bridge.py)

## A bound on the lower digits

Write \(x=R+y,\ A=R^2+b\) with \(0\le y\le b<Q-R\).
In this range \(x,b<Q\). For the response on these inputs,
\[
             f(x,A)=1\quad\Longrightarrow\quad b<x,\quad b<30R.       \tag{1}
\]
Here and below, statements about all very long bit strings are
verified by finite vector-space computations.

First apply the terminal matrix backwards for a high bit of one
in \(A\), then eleven zero pairs. There are \(2L-11\) positions
left. Keep a basis of the possible forward rows per comparison
of \(x,b\) and flag \(b\ge4\). The 141-dimensional space with
\(x\le b,\ b\ge4\) pairs to zero with this column. Equality at
lengths 13 and 15 proves the two-step repetition. For \(x\le b<4\)
only \((1,1),(2,2)\) pass, outside the range \(x\ge R\).

It follows that \(0<x-b\le R\), so the parts above the bottom
\(L\) bits are equal or the first exceeds the second by one.
After the eleven zeros the reverse column repeats every two
additional zeros. From either phase, read the first nonzero
symbol. Equal high words start with 11. Adjacent high words
have an equal prefix and then 10 followed by copies of 01.
After six symbols both sets of possible columns consist only of
zero. Thus \(\lfloor x/R\rfloor<32\). For \(b\ge30R\) the remaining
possible high pairs \((30,30),(31,30),(31,31)\) all give zero too.

## Removing the extra bit seen by the bottom digit

By (1), \(b-y<R\). If the lower part has first digit \(v\)
and higher reindexed weights \(c,z\), then \(y=v+2c,\ b=v+4z\).
Thus \(2c\le4z-2c<R\). At every index \(i\ge1\) below \(L\)
the digit is less than \(R/2^i\), so it cannot see the extra bit
of the mask at position \(L+1-i\). At index zero the condition is
\(v\subseteq 2v+4c+1+2R\).

For positive \(p\), the Catalan series \(C=1+zC^2\) over the
binary field satisfies
\[
 C^p=\sum_{v\subseteq 2v+p} z^v,\qquad
 C^{2R}=\sum_{i\ge0}z^{2R(2^i-1)}.
\]
The first equality follows from the usual ballot-number coefficients
and Lucas's theorem. Therefore the extra bit translates both weights
by \(2jR\) for \(j=0,1,3,7,\ldots\). All shifts from 15 on are
excluded by (1). Denoting the ordinary path polynomial by \(D_y\),
the group is exactly
\[
 \bigoplus_{0\le y\le b<32R} [z^b]D_y(z)
 \bigoplus_{j=0,1,3,7}
     f\big((1+2j)R+y,\ R^2+2jR+b\big).                         \tag{2}
\]
The window (1) applies also to every shifted argument here, since
\(46R<Q-R\). It kills any terms introduced by extending the
limits and any with \(b-y\ge R\). For the empty lower path the
four responses are \(1,0,1,0\), with XOR zero.

## The low profiles at exponent \(L+4\)

For each term in (2), return the first two removed digits with
low parts \(s_0,s_1<R\) and leave their high parts for later.
Use
\[
 u_1=s_1+2y,\quad u=s_0+2u_1,\quad B=s_0+4s_1+16b,\quad
 q=\lfloor2u_1/R\rfloor,\quad p=\lfloor2u/R\rfloor,\quad k=p-2q .
\]
Require the usual two subset tests on the low digits. Use the
[low residue test](proth_diffusion_highdigits.md) at modulus \(R\)
with \(u,B\). For nonempty profiles it gives
\[
 d=\lceil(4B-u+\sigma)/R\rceil,\quad
 e=\lceil(4B-3u+\sigma)/R\rceil,\quad
 \epsilon=d-e-p,\qquad \sigma=\operatorname{lowbit}(u).
\]
The first bit of \(u\) is below \(R\). Otherwise the valuation
bound forces \(B\ge R^2\), impossible. The case \(u=0\) requires
\(s_0=s_1=y=b=0\). Then the high digit tests below require
\(4\mid s\) and \(8\mid r\), since \(4\mid q'\) and \(8\mid p'\).
The full weight \(R(r+2s+4(1+2j))\) has two-adic valuation
\(L+2\), which is odd, and fails the required first-bit test.
This handles the empty profile separately from the calculation
with \(y=b=0\), which also sums nonempty choices of the low digits.
The bounds needed for the replay are
\[
 0\le q\le129,\quad 0\le k\le2,\quad \epsilon\in\{0,1\},\quad
 \max(1,15q-15)\le d\le2066 .
\]
Indeed \(4B-u=3s_0+14s_1+64b-4y\ge15(2s_1+4y)-16s_1\).
The upper bound uses \(b<32R\) and \(\sigma<R\).

## Exact high response at every profile

For a shift \(j\), put \(q'=q+4+8j,\ p'=2q'+k,\ D=d-4+120j\).
Write the two full removed digits as \(s_0+rR,\ s_1+sR\).
Their high subset tests are
\[
        r\subseteq p'+2r+4s,\qquad s\subseteq q'+2s .
\]
The operands of the disjointness test above the first \(L\)
positions are
\[
 -64R-D-3r-14s,\qquad -64R-D+p'+\epsilon-r-10s .
\]
Apply \(L+1\) disjointness steps, then use the negatives of their
high parts as a band pair. The common \(-64R\) contributes \(-32\)
at the end.

Specifically, at a step use bits \(r_0\le p'\bmod2,\ s_0'\le q'\bmod2\)
of the two high choices. Let \(v\) be the low bit of
\(D+3r_0+14s_0'\). The two low operands are disjoint exactly
when \(v\le(p'+\epsilon)\bmod2\). Replace the state by
\[
 \left(
 \lfloor q'/2\rfloor+s_0',\
 (q'\bmod2)+\lfloor k/2\rfloor+r_0,\
 \lfloor((p'\bmod2)+\epsilon+v)/2\rfloor,\
 (D+3r_0+14s_0'+v)/2
 \right)
\]
in order \(q',k,\epsilon,D\). The code tabulates all \(D\) at once
as a bit polynomial and applies this recursion backwards.
The bounds \(q'\le189,\ -4\le D\le3000\) shrink to
\(q'\le2,\ -4\le D\le18\) after 12 steps. At termination
\(32+D+3r+14s\le40\) leaves \(s=0,\ r\le4\). The complete
terminal tables on the small bounds agree after 10 and 12 steps
of backward propagation. This proves their repetition through
the full length.

## Comparison with seven shorter raw questions

For the same profile the [eight square offsets](proth_diffusion_highdigits.md)
give the transformed series at odd \(a<16\)
\[
           T^d A_{3,a}^{-\epsilon}A_{4,a}^{-k}A_{5,a}^{-2q}.
\]
Substitute \(T=\Delta(z)\) and take the coefficient at \(4a\).
The low-profile formula's bound \(4b<(60+25)R\) ensures that
all possible contributions lie inside \(b<32R\). The empty
profile has no contribution, since its transformed indices have
odd two-adic valuation and \(4a\) has valuation two.

The total valuation loss is at most \(1+3k+14q\le7+14q\),
so even the lowest Laurent exponent is at least \(-22\).
The replay retains the negative powers. For example
\([z^{60}]\Delta(z)^j\) is one for \(j=-4,28,60\) in this range.
The XOR of the seven series matches the high response of (2)
on **869,208 profile coefficients**. The check includes formal
profiles that may never occur. This proves the first equality.

For \(a=3,5,9,11,13,15\), respectively, the numbers
\(a^2+a2^{L+6}\) have divisors \(3,5,2179,11,3,3\) with
valuation one and nonsquare cofactors, giving even parity.
For \(a=1\), put \(U=2^{55365469}\). Then
\[
       1+2^{L+6}=9\,\frac{U+1}{3}\,\frac{U^2-U+1}{3}.
\]
The reduced factors are coprime and both are three modulo eight.
Their divisor counts are even. Thus the divisor count of the
product with nine is divisible by four, even if the first reduced
factor is divisible by three. Equivalently, each reduced factor
has a prime with odd exponent, the two primes are distinct, and
the factor nine preserves those parities. This proves the zero.

## A second group with different upper digits

The [independent first-group replay](proth_diffusion_bridgecheck.md)
keeps the high columns at prize size. All four tested low lengths
meeting its bound agreed with the seven direct counts. Length five,
outside the bound, gave different parities.

Now set \(G=R/8=2^{L-3},\ E=G/2,\ Q_9=E^2\). Keep all paths
whose upper digits at \(E\) and above have reindexed binary
weight 18 and radix-four cost 40. Their multiplicity is odd by
\([z^{40}]D_{18}=1\). These digits contribute \(9G,10G^2\).
The two groups are disjoint because the second has \(d_L=0\).
Write \(y,b\) for the lower weights. Then
\[
 \boxed{\displaystyle
 \bigoplus_{0\le y\le b<Q_9-9G} f(9G+y,10G^2+b)
 =\bigoplus_{\substack{1\le a<16,\ a\ {\rm odd}\\ c=7,9}}
 J^{(L+1)}_a(4ac)=0 ,}
\]
where the sum on the left counts the specified paths with multiplicity.
For example \(y=b=14G-1\) gives one before summation.

**Support.** The first nine bits of \(A\) are 40 and those
of \(x\) are zero. The comparison calculation now gives a
139-dimensional annihilated space for \(x\le b,\ b\ge4\).
The only small exceptions are again \((1,1),(2,2)\). Thus
\(0<x-b\le9G\). Above the \(16G\) boundary the words are equal
or adjacent. The same six-step test gives \(x<512G\). At scale
\(G\) the replay excludes every head \(160\le i<512\) with
second head in \([i-9,i]\), hence \(b<x<160G\).

**Translation.** For \(i\ge3\) a lower digit large enough
to see the extra bit would be at least \(2G/2^i\), forcing
\(b-y\ge 2(2^i-1)G\ge14G\). This contradicts \(b-y<9G\).
At the remaining positions process the digits downwards.
Start at \((X,B)=(9,0)\) for the shift \(XG,BG\) above
the fixed cost \(10G^2\). The extra factor in the Catalan
series for digit \(i\) is \(C^{2XG/2^i}\). Use Frobenius
and the ballot identity above to update
\[
       (X,B)\longmapsto(X+2w,B+2^{i+1}w),\qquad
                         w\subseteq 2w+X .
\]
Cancel duplicates in pairs. The gap \(X-B\) never increases
and \(X\) never decreases, so discard \(B\ge X\) or \(X\ge160\).
The counts after positions \(3,2,1,0\) are \(1,2,5,67\).
For each shift use the ordinary paths \(y\le b<160G\) with
arguments \(XG+y,10G^2+BG+b\). All introduced terms are
inside the comparison window since \(320G<Q_9-9G\).
The support test drops costs above the derived limit.
Ordinary paths in this range cannot reach position \(E\).

**Profiles.** Use \(G\) in place of \(R\) in the low calculation.
The bounds are now \(q\le641,\ \max(1,15q-15)\le d\le10258\).
For each shift use \(q'=q+4X,\ p'=2q'+k,\ D=d-4X+64B\).
The two high operands are
\[
       -640G-D-3r-14s,\qquad -640G-D+p'+\epsilon-r-10s.
\]
Since \(M/G=2^{L+4}=128G\), the terminal offset is 5.
The bounds \(q'\le1277,\ -36\le D\le20500\) shrink in 15
steps. Terminal choices obey \(5+D+3r+14s\le40\), with both
subset tests. Tables agree at steps two and four on the reduced
bounds. The code stores a coefficient at \(D+36\).

For the empty low profile \(4\mid s,\ 8\mid r\). The weight
\(G(r+2s+4X)\) has valuation \(L-1\), even because \(X\) is odd
and \(L\) is odd. Thus \(\sigma/G=4\). This gives the formal
profile \(d=e=4,\ q=k=\epsilon=0\). On the raw side only the
empty power \(T^4\) can contribute since \(4ac\) has valuation
two and \(G\) has even valuation. The square products at
\((a,c)=(1,9),(7,7),(9,9)\) give total parity one for this
profile, as checked on both sides.

For a list of desired heights at offset \(a\), let \(H\)
be the largest height across the lists. The replay stores
\[
 P_a(T)=\sum_{h\ {\rm in\ list}}\sum_{j=-24}^{h}
             [z^h]\Delta(z)^j\,T^{H-j}.
\]
Multiply by the inverse root units and reverse coefficients
with the valuation shift. Precision \(H+25\) suffices by
the Laurent bound above. Here \(H=540\), so
\(4b<(540+25)G\) fits the stated window. The replay verified
all **21,056,856** profile coefficients. Each integer
\(a^2+ac2^{L+3}\) has a prime divisor of valuation one with
nonsquare cofactor. In ascending order of \(a\), the pairs
for \(c=7,9\) are \((421,5),(3,61),(3,5),(17,7),(11,17),
(11,5),(13,13),(3,5)\).

The [independent replay](proth_diffusion_bridge9check.md) found
parities zero and one at low lengths 12 and 14, respectively,
matching direct counts. The [general formula](proth_diffusion_core.md)
handles many upper weights in a shorter residual-cost window.
Its totals overlap the ranges here.

## Independent check of the two shorter cutoffs

For the 102- and 522-band formulas, change coordinates to
\(x,V=16A-8x\). Split four upper digit positions at \(F=R/16\),
including any higher positions. At binary weight \(x<wF\) take
\(w=16,26\) respectively. If the reindexed upper weights are
\(u,v\), the possible prefixes \(p=\lfloor512A/R^2\rfloor\)
lie in \([2v,2v+w-u)\). Subtracting \(8x\) gives
\(\lfloor32V/R^2\rfloor\in\{p-1,p\}\).
The [aligned machines](proth_diffusion_normalize.md) of dimensions
104 and 142 kill all 123 and 279 enlarged prefixes respectively.
This independently verifies the two cutoffs \(R\) and \(13R/8\).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_bridge.py
~~~

The combined low-priority M4 replay took 1.0303 internal CPU seconds,
1.27 elapsed seconds and 64,651,264 bytes peak resident memory.
GPU and Colab use was zero.
