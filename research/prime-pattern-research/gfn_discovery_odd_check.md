# Independent field and product check for odd terminals

## Protocol before the inventory · December 21, 2026

Challenge the [odd-terminal count](gfn_discovery_odd_price.md).
Rebuild its sixteen-word reference from operation types,
enumerate all phase maxima through odd r = 189, and check the
best phase by an integer inequality. Use a separate progression
sieve, including primes below the square-root cutoff. For
\(s\ge15\) require agreement on prime counts at all three caps
and independently recover the lowest product prices. For
\(s<15\) test every potentially cheaper split with the 31-bit
field-count floor at the narrow cap, allowing the odd transform
for free. Check the effect of replacing real half-radix endpoints
by integer floors on any price rejection. Retain the same
\(3\le r\le189\) odd search range. Treat an exact cheaper split
as a reason to price its missing work. Use no GPU or prime labels.

## Follow-up before the quadratic inventory

The full split has insufficient fields. It is necessary for r
pure squares. Does allowing unequal linear forms in the r general
products change the answer? Use the same narrow cap and product
tariffs. Test the degree-two splitting criterion, count the actual
stock for every previously admissible price, and compare reduced
quadratic components to direct expansion. Require the r-product
criterion in both directions. Grant free linear maps before and
after the products, and identify the headroom to pay for them.

## A sharp phase and a check on integer endpoints

Use \(B=332192806\) as the bit floor for \(N-1\), \(h=2^s\),
\(m=rh\) and the [signed permutation](gfn_discovery_odd_twist.md#a-sign-permutation-suffices)
with \(b=a2^{k-s}\). Write \(t=2b\bmod r\), which is nonzero
since b is a unit. At output j set \(e=e_{j+2}\). Then

\[
 R_jR_{j+1}=D^2 2^{\lfloor 2b/r\rfloor+[e\ge r-t]}.
\]

The maximum of \((2r-1-e)2^{[e\ge r-t]}\) is the larger of
\(2r-1\) and \(2(r+t-1)\). The latter wins. With all input
magnitudes at half radix, the largest aligned row therefore has
magnitude

\[
 C_{\max}=\frac{m}{2}(N-1)^{2/m}
       \left(1+\frac{t-1}{r}\right)2^{-t/r}.
\]

An odd output attaining the maximizing phase exists because r
is odd and h is even. Its disjoint pairs can be given signs
that cancel the negacyclic wrap. Concavity gives
\(\log_2(1+x)\ge x\) on \([0,1]\). Thus the minimum over t
occurs uniquely at one. All 7,278 unit phases through odd r = 189
agreed by enumerating e and by the integer inequality
\((r+t-1)^r\ge2^{t-1}r^r\).

Some small b give odd radices. Taking floors instead of real
half radices preserves at least \((1-2^{-n})^2\) of the aligned
magnitude, with \(n=\min(24,\lfloor B/m\rfloor-1)\), since
\(\min R_i\ge(N-1)^{1/m}/2\). For every potentially cheaper
rejection on the grid the missing product still fails at that
discount. The check uses a 24-bit rational enclosure of the
normalized ratio and integral powers to separate it from the
remaining fractional power of two. Counts start at
\(\lfloor 2B/(31m)\rfloor+1\). When \(m\le B/2\), even
\((m/2)2^{-1/r}(1-2^{-n})^2>1\) for \(m\ge12\), and for the
smaller m the capped \(n=24\) suffices. Larger m start at one
field. These statements concern the uniform centered guard.

## Tariff and inventory

With \(f=2u+v,\ v\in\{0,1\}\), the old dense carry charges
\(2(u+v)+(f+2)(u+1)+1+2f\) wide products and \(4f+1\)
ordinary products per digit. Count three products per butterfly,
half the plain corrections and a three-product exit per pair.
This is \((7s+3)/2\) per word round trip under the stated
alternating tariff, including odd s. A 16-word reference field
then uses 1,032 products in those layers at \(s=18\) plus
\(24+24+32+3\) terminal ordinary and 72 wide products. The
[common reference](gfn_skip_scale_split.md#product-accounting)
is **2,042,757,120 / 2,383,544,320** products per square for
a wide product costing one / two ordinary products. The odd
terminal comparisons grant two ordinary products per output
plus the wide count. They grant free linear maps, signs, data
movement and corrections outside that tariff.

Sieve \(2048i+1\) through \(2^{31}-1\). For each odd prime
\(p\le46340\) the first multiple is \(p(p^{-1}\bmod2048)\).
Preserve p itself if it lies on the progression. Subsampling
the table gave these counts for \(p\equiv1\bmod 2h\).

| Cap | s = 15 | 18 | 19 | 20 | Cheaper schoolbook counts, wide 1 / 2 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1,103,626,241 | 1,678 | 225 | 115 | 59 | 4 / 0 |
| 1,227,133,513 | 1,858 | 255 | 131 | 68 | 5 / 0 |
| 2,147,483,647 | 3,166 | 410 | 202 | 99 | 19 / 3 |

At the narrow cap the best schoolbook counts were 1,989,672,960
at \((r,s,f)=(11,17,16)\) and 2,410,283,008 at \((7,18,13)\).
No \(s<15\) schoolbook price won even at the field-count floor.
The free \(2r-1\) interpolation comparison retained 233 / 159
cheaper short rows using actual inventories, plus 121 / 125
at \(s\ge15\).

### Closing the pure-square gap

Keep the narrow cap throughout. Splitting into r scalar squares
requires \(r\mid p-1\) and \(2^{(p-1)/r}=1\bmod p\) in every
field. For \(s\ge15\) only six layouts had sufficient stock,
all more expensive. For \(s<15\) the 31-bit field-count floor
allowed 256 / 185 cheaper layouts. All had \(s\ge10\).
Even the closest was **seven fields short**. At \(r=155,s=14\)
two qualified against a floor of nine. The largest stock of ten
occurred at \(r=21,s=14\), with at least 63 needed. These
diagnostics cover \(3\le r\le189\) odd. The argument cutting
off larger r by its schoolbook price applies only to schoolbook.

## Exact criterion for r general products

Take an odd prime p not dividing r and
\(A=\mathbb F_p[z]/(z^r-2)\). Allow arbitrary linear pre- and
postprocessing over \(\mathbb F_p\). Exactly r products of pairs
of linear forms suffice to compute \(x^2\) in A **if and only if**
every irreducible factor of \(z^r-2\) has degree at most two.
Exactly r pure squares require every factor to be linear.

Indeed the space of output quadratic forms consists of
\(x\mapsto\lambda(x^2)\) for linear functionals on A.
Polarization yields \(\lambda(xy)\), which recovers \(\lambda\)
by setting y to one. Thus the space has dimension r. Any circuit
using just r such products must span this space exactly, so each
product's polarization belongs to it. Its rank is at most two,
or one for a pure square.

The algebra is a direct product of fields by separability. In
each component where \(\lambda\) is nonzero, the bilinear form
\(\lambda(xy)\) is nondegenerate since multiplication by any
nonzero x is surjective. The rank is the sum of the degrees of
the supported components. If one component has degree exceeding
the permitted rank, none of the r products can involve it, a
contradiction. Conversely a linear component needs one square.
In a quadratic component with \(\theta^2=d\) nonsquare, compute

\[
 P=uv,\qquad T=(u+v)(u+dv),\qquad
 (u+v\theta)^2=T-(d+1)P+2P\theta.
\]

This uses exactly two general products plus linear maps. It
establishes sufficiency, including mixtures of the two degrees.
The criterion for degree at most two is splitting over
\(\mathbb F_{p^2}\), equivalent to
\(r\mid p^2-1,\ 2^{(p^2-1)/r}=1\bmod p\). For the first
condition satisfied, a second check used
\(2^{(p-1)/\gcd(r,p-1)}=1\bmod p\), since r is odd. Direct
extension-field enumeration agreed on 26 small root fixtures
and 2,455 quadratic component squares.

### Small odd lengths

At the narrow cap and \(s\ge15\), the second column minimizes
field count alone. Each cost column gives the lowest arithmetic
price and the corresponding \((s,f)\). The counts use the
best phase guard and grant all linear maps for free.

| r | Fewest fields (f,s) | Wide 1 cost (s,f) | Wide 2 cost (s,f) |
| ---: | ---: | ---: | ---: |
| 3 | 2,23 | 2,058,878,976 (19,15) | 2,370,306,048 (19,15) |
| 5 | 2,22 | 2,022,440,960 (18,18) | 2,380,267,520 (18,18) |
| 7 | 2,22 | 1,953,366,016 (17,25) | 2,267,152,384 (18,13) |
| 9 | 2,21 | 1,962,934,272 (17,20) | 2,343,960,576 (17,20) |
| 11 | 2,21 | 1,975,255,040 (16,32) | 2,338,586,624 (17,17) |
| 13 | 3,20 | 1,901,166,592 (16,27) | 2,230,452,224 (17,14) |
| 15 | 2,21 | 1,871,708,160 (17,12) | 2,160,721,920 (17,12) |

The \(r=15,s=17\) stock is 75, leaving 7.25 / 9.4444
ordinary products per field-word for the two linear maps and
all omitted product costs before losing the comparison. At
\(r=7,s=18\) the stock is 51 and the margin 2.8242 / 4.8791.
The cubic at \(s=19\) has only .5611 per word at wide two.

Across the complete finite range, 127 / 140 long and 234 / 163
short rows beat the arithmetic references under these grants.
The lowest short costs were 1,538,998,272 / 1,845,559,296
at \((189,13,15)\). The corresponding headroom is 21.6910 /
23.1647 ordinary products per field-word. The candidate strip,
real phase, guard margin, linear maps and hardware cost still
need checking before extending any comparison to screening,
proof, recovery and independent verification.

## Reproduction

Run `rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_discovery_odd_check.py`.
The [standalone replay](gfn_discovery_odd_check.py) took .60 CPU /
.62 elapsed seconds, peak RSS 28,672,000 bytes on a low-priority
M4 core. Three script runs and one narrow stock query totaled
1.55 CPU / 1.60 elapsed seconds. No GPU or cloud work, candidate
labels or measured campaign gain. Credit 0%, 1× elapsed savings.
