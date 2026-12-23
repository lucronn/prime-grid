# Summing overlapping terms in the inverse theta series

Two partial sums recover the prime \(1+29\cdot2^{93}\) missed by the
[disjoint calculation](proth_diffusion_ghost.md). Both miss the prime
\(1+671\cdot2^{253}\). In a comparison on 2,474 screened numbers,
the first sum selected 126 of 255 primes and the second selected 114.

For the first eligible prize-size multiplier the sums give opposite
answers. At least 1,510 eligible multipliers share **each** of the
four possible outputs. Selecting by these two bits alone cannot
deliver the required 110,000-fold gain in prime density.
[Coefficient calculation](proth_diffusion_overlap.py) ·
[Matched test](proth_diffusion_overlap_control.py)

## Which terms the calculation includes

Keep the first term at a multiple of eight from \(S\phi_1\) and
the two choices of constant or first positive term from each
weight-two and weight-three Artin–Hasse factor. In units of eight
this gives the binary series
\[
 x^3\prod_{i\ge1}(1+x^{1+2^i})
        \prod_{4\le i<j}(1+x^{8+2^i+2^j}).
\]
The positive terms select marked positions and edges of a simple
graph. Let \(d_i\) count the incident edges plus the mark at \(i\).
For a cap \(D\), retain every choice with \(d_i\le D\) at each
position. Arbitrarily many positions can overlap. The position
zero has no choices, and positions 1 through 3 allow only a mark.

Write \(P=m-6\), and let \(c_u\) be the restricted coefficient at
\(u2^P\). The bit for \(h\) is
\[
 [q^h]\sum_{u\ge1}c_u t(q)^u,\qquad
 t(q)=q+q^9+q^{25}+\cdots .
\]
For \(h=29\) only \(u=5,21,29\) contribute. The full raw
two-square test also uses the omitted degrees, later terms and
other factors. Its separate coprimality requirement still applies.
[Exact primitive condition](proth_diffusion_sphere.md)

## Removing repeated degrees

Give each mark cost one and each edge cost eight, counted by \(z\).
For a fixed assignment of total degrees at positions \(i\ge4\),
record just the number of occurrences of each positive degree
by a monomial in \(e_1,\ldots,e_D\), with \(e_0=1\).
Let \(F\) map this monomial to the parity polynomial of graph and
mark costs on the specified labeled vertices. Permutations within
the list of vertices preserve the count for a given histogram.
The map is linear over \(\mathbf F_2[z]\).

For a power of two \(B>D\), in any such monomial use
\[
       e_d^B=g_d(z)^B,\qquad g_d(z)=z^{4d-3}+z^{4d},
       \quad 1\le d\le D.
\]
Indeed take \(B\) vertices of total degree \(d\). Act by the
automorphisms of a complete binary tree on these leaves.
Nonfixed orbits have even size. Every outside vertex in a fixed
configuration is joined to all or none of the block and its cap
forces none. The mark on the block is constant. The internal edge
orbits correspond to the common-ancestor levels and add degrees
\(1,2,4,\ldots,B/2\). Each possible internal degree between zero
and \(B-1\) occurs once. With no marks it is \(d\), giving cost
\(4Bd\). With all marks it is \(d-1\), giving \(B(4d-3)\).
Both choices leave the remaining graph arbitrary. This proves the
relation even in the presence of other factors.

On residual histograms, delete one labeled vertex of total degree
\(d\) and choose its mark \(\epsilon\). For each other degree
class of size \(a\) choose \(b\) neighbors. Only \(b\) with
\(\binom ab\) odd contribute. Require \(\sum b=d-\epsilon\),
decrement each neighbor's degree and charge
\(8(d-\epsilon)+\epsilon\). Memoizing this deletion evaluates \(F\).

## Compressing the middle run of binary digits

Let \(p=\sum d_i\), let \(s\) be the number of marks, and include
the initial offset three. With \(r=2+4p-3s\), the required sum is
\[
        R=\sum_i d_i2^i=u2^P-1-r .
\]
For \(1\le u\le2^H\), any contributing position is below \(P+H\),
so \(r\le2+4D(P+H)\). Choose \(L\ge4\) with \(2^L\) above that
bound and \(P-L\) a nonnegative multiple \(Bn\) of \(B\). The low
\(L\) bits of \(R\) are the complement of \(r\). Then come \(Bn\)
ones and the \(H\) bits of \(u-1\).

With incoming carry \(c\), outgoing carry \(k\) and target bit
\(b\), the required degree is \(b+2k-c\). Carries range from
zero to \(D-1\). Define
\[
 T_b[c,k]=e_{b+2k-c}
\]
with zero outside the allowed degree range. Use just the permitted
marks with weight \(z\) at positions 1 through 3 and degree zero at
position zero. Both endpoint carries are zero.

Set \(M=T_1^B\). In the ring with the block relations the denominator
\[
 Q(t,z)=\det(I-tM)=\sum_{j=0}^D Q_j(z)t^j
\]
has scalar coefficients. Frobenius raises each coefficient of
\(\det(I-tT_1)\) to the power \(B\) at the same index. This follows
from \(\det((I-tT_1)^B)=\det(I-t^B M)\). Hence the replay computes
the principal minors with \(e_d\) replaced by \(g_d(z)^B\).
Cayley–Hamilton gives
\[
 M^n=[t^n]\frac{\displaystyle\sum_{i=0}^{D-1}t^i
              \sum_{k=0}^i Q_{i-k}(z)M^k}{Q(t,z)} .
\]
The numerator needs at most \(B(D-1)\) one-bit steps. At the prize
exponent and either cap 2 or 3 the run has \(L=33\), \(B=4\) and
\(n=83,048,192\). The denominator accounts for the entire run.

## Reading the cost and the low bits together

The target is the coefficient at \(z^r\) after multiplying the
graph costs by \(z^2\). Reading \(r\) from high to low, maintain
the bits
\[
 A_i(a,j)=[t^{\lfloor n/2^i\rfloor-a}z^{\lfloor r/2^i\rfloor-j}]
             \frac1{Q(t,z)},\quad 0\le a<D,\quad 0\le j<W .
\]
Negative exponents give zero. At \(i=L\) just entry \((0,0)\)
is one. Read bits \(\tau,\beta\) of \(n,r\) at position \(i-1\).
By \(1/Q=Q/Q(t^2,z^2)\), each term \(t^p z^q\) of \(Q\)
sends the old entry \((a,j)\) to
\[
       (2a+\tau-p,\ 2j+\beta-q)
\]
with XOR addition. In the reverse direction a required index
\(a<D\) has parent at most \(\lfloor(D-1+D)/2\rfloor=D-1\).
Likewise \(j<W\) has parent below \(W\) if \(W>\deg_z Q\).
The replay uses \(W=4+4D(L+H+B(D-1))+\deg_z Q\), enough for
every remaining short path, numerator coefficient and offset.
Bit dilation performs the doubling on a packed row.

In parallel traverse \(T_{1-\beta}\) backwards. Merge paths with
the same boundary carry, current carry, degree histogram and low
mark count by XOR of the arrays. After the last bit the offsets
are in ordinary units of \(z\). Multiplying a short path by a cost
polynomial \(f\) acts on the coefficient functional by XOR of
right shifts by the powers in \(f\). This operation removes full
blocks of repeated degrees and applies the \(Q_{i-k}\).
Evaluate the numerator by Horner steps in \(M\). The remaining
boundary has at most \(DB^D\) carry and histogram keys.

Finally recurse backwards over the high \(H\) digits, packing
the two branches as consecutive ranges of \(u-1\). At the
boundary, join histograms and evaluate \(F\). For substitution
write a binary polynomial \(C(x)=C_0(x^2)+x C_1(x^2)\), so
\(C(t)=C_0(t)^2+t C_1(t)^2\). Each child needs half the
precision. The replay checks the result against direct Horner
substitution.

For fixed \(D,H\) the number of low histograms grows at most as
\(\binom{L+D}{D}\) and the row width is \(O(L)\). Thus the run
can be evaluated in time polynomial in \(\log P\) for fixed caps
and output width. The dependence on the cap and the size of the
output remain material. The formulas give no small general bound
when every degree and every factor must be included.

## Controls and prize-size calculation

Literal enumeration of all edge subsets at \(u=1\), \(P=8,9,10\)
agreed for both caps. At \(P=8\) the direct computation took less
time for both. At \(P=10\) it took 0.03005 and 0.03476 CPU seconds,
compared with 0.00145 and 0.00709 for the compressed calculation.
These timings cover one partial coefficient. A separate check
against ordinary Horner evaluation passed on 72 random polynomials.

A separate bitset scan that keeps marks and edge degrees separate
agreed on 60 checks at five depths including 87. The original
disjoint method agreed on 256 cap-one coefficients.
[Independent scan and regular-degree calculation](proth_diffusion_regular.md)

| Exponent | Cap | Bits at 5, 21, 29 | Output at 29 |
|---:|---:|:---:|---:|
| 93 | 2 | 0, 0, 1 | 1 |
| 93 | 3 | 1, 1, 1 | 1 |
| 332,192,807 | 2 | 1, 1, 0 | 0 |
| 332,192,807 | 3 | 1, 0, 0 | 1 |

The two regular positive-degree families of degrees \(2^{27}\)
and \(2^{28}\) are disjoint from each other and the cap-three
terms at the prize exponent. Their outputs at 29 are one and
zero. Adding them flips the cap-three result again. Thus even
very high overlaps can affect the answer.

For \(h<2^{18}\) the archived mask contains 6,257 eligible
multipliers. The four counts by (cap two, cap three) are

| 00 | 01 | 10 | 11 |
|---:|---:|---:|---:|
| 1,556 | 1,585 | 1,510 | 1,606 |

Each total count on the full pool of 4,798,646 is at least its
observed prefix count. Let \(A\) be any nonempty selection
depending only on this pair of bits, so it includes entire cells.
Then
\[
 \operatorname{density}(A)\le
 \frac{4,798,646}{1,510}\operatorname{density}(\text{pool})
 < 3,178\,\operatorname{density}(\text{pool})
\]
when the pool has a prime. The first inequality also holds for
zero primes. The same bound applies to the expected density of
a uniform draw within a cell. The counts give no estimate of
the actual number of primes. Another independent feature could
split the cells further.

The two calculations used 1,252 and 19,464 peak low path keys,
32 and 192 final boundary keys, and 2,299 and 17,514 suffix
states. Extraction took 0.1342 and 6.819 CPU seconds, or
0.2333 and 6.9038 including substitution and a check of the
first 2,048 positions. With the independent scan and the mask
replay, before adding the six direct timing cases, one low-priority
M4 thread used 9.9432 CPU seconds inside
Python, 11.06 seconds elapsed and 120,520,704 bytes peak RSS.

## Predictive check fixed before scoring

Use odd exponents 253 through 347 and \(h=5\bmod6,\ 0<h<2048\).
The odd multiplier fixes the exponent uniquely. Remove factors
through 65,536 from both groups. Take set bits at cap two as the
primary selection and cap three as a secondary check. The
prespecified joint criterion required both one-sided permutation
tails below 0.025. Any missed prime rules out safe exclusion by
the corresponding rule. The two rules were fixed from the earlier
prime control. There was no training on the comparison inputs.

Freeze the two columns at every exponent before computing
\(3^{(n-1)/2}\bmod n\). For this family \(n=17\bmod24\) and
\(h<2^m\), so a value of \(-1\) is necessary by Euler's criterion
and sufficient by Proth's theorem. FLINT also checked a sample and
the first error of each kind. The SHA-256 over group metadata,
surviving labels and selected bits was
29e59789c09c546b5166b016d78cea077f2f5581abcd40b3f2bdb89185f3c413.

For the conditional random baseline shuffle labels within each
exponent, preserving its prime and selection counts. Convolve
the exact hypergeometric laws using floating point. Resample
the 48 whole exponents 20,000 times for percentile intervals.
The intervals assume these groups are representative.

| Cap | Picks | Primes | Random expectation | Missed primes | Lift and 95% interval | Upper tail |
|---:|---:|---:|---:|---:|:---:|---:|
| 2 | 1,190 | 126 | 122.53 | 129 | 1.0283 [0.8879, 1.1726] | 0.3453 |
| 3 | 1,227 | 114 | 127.77 | 141 | 0.8923 [0.7851, 0.9939] | 0.9721 |

Both methods miss the prime at \(m=253,h=671\). At this exponent
the first selects the composite at 23 and the second selects the
composite at 41. The cost to generate both columns was 0.6732
and 6.5893 CPU seconds respectively, while all prime labels and
spot checks took 0.0438 CPU seconds. The comparison used 7.5696
CPU seconds internally, 8.59 elapsed and 79,052,800 bytes peak RSS.
These measured costs apply to the scaled inputs. Both replays
used a single low-priority local CPU thread and zero GPU time.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_overlap.py
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --with numpy --python 3.12 python -B proth_diffusion_overlap_control.py
~~~
