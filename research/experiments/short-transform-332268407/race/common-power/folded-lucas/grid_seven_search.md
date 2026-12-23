# A repeating pattern across 268,435,456 columns

The [rotation theorem](grid_seven_rotation.md) compares the match
counts on two curves \(n=2^e-7x^2>0\), for odd \(x\) divisible by
three, with the sign chosen to make \(x=1\bmod4\). A match has an
odd number of positive divisor pairs. All primes match. The other
matches have the form \(p s^2\) with \(p\) prime, \(s>1\) and
\(v_p(s)\) even.

For exponents **536,870,793** and **805,306,249**, the 64 comparisons
in the bottom row of the plot repeat 4,194,304 times. The two counts
have opposite parity in **117,440,512** columns. This includes the
column containing every candidate in the power-of-two progression
defined below. Each opposite pair contains at least one match. The
comparison gives their XOR and leaves the individual labels unknown.

[Plot](<../../../../../figures/When every column flips.png>) ·
[Prime Grid](<../../../../../../Explore Prime Grid.html>) ·
[Comparison and certificate](grid_seven_search.py) ·
[Viewer and transfer](grid_seven_rotation.py) ·
[Independent comparison](grid_seven_verify.py) · [Plot source](grid_seven_picture.py)

## What the visualizer shows

For eight columns use \(x=1,5,9,13,17,21,25,29\bmod32\). The replay
runs numberAt on both halves of Prime Grid, then smallFactor once
per visible label. It compares the flags with independent FLINT
primality checks, integer triples and factorizations. Across odd
exponents 7 through 29 the grid contained 2,908 visible labels, 526
matches and 444 primes. The parity of the match count in each column
appears below, followed by the corresponding parity for primes alone.

| Exponent | Match parity | Prime parity |
|---:|:---:|:---:|
| 17 | 01101000 | 01101000 |
| 25 | 10010111 | 00101100 |
| 19 | 00000010 | 00000010 |
| 27 | 00000010 | 00001101 |

At \(m=(e-3)/2=7\) every column flips after four depth steps.
At \(m=8\) all agree. The rotation multiplier is one modulo 32 here.
Using primes alone gives two flips and four agreements, respectively.
This limits the use of the pattern for predicting primes.

At exponent 25 the column \(x=29\bmod32\) contains nine matches,
eight prime. Two matches have \(n=1\bmod512\), and their combined
parity is zero. The subgroup \(x=157\bmod512\) has odd parity, as
does its child \(x=157\bmod1024\). These two probes locate the
unique allowed \(x=-867\) in that child. The base-three check below
proves \(n=28,292,609\) prime. The other match at \(x=-99\) gives
\(33,485,825=25\cdot1,339,433\). Search the viewer for **28292609**
at (1696, 15520) and **33485825** at (18433, 15361), counting the
upper coordinates from zero.

## How the large comparisons were computed

A column is one residue \(x=1+4i\bmod4d\), \(0\le i<d\), and
\(d\) is a power of two. Compare depths \(m=d-h\) and \(m+k\).
Let \(P\) be the least power of two at least \(h\). Both examples
use \(P=64\). In the notation of the [period proof](grid_seven_period.md),
for \(k\) divisible by four,
\[
 W^{-m}(T_{m+k}+a^k T_m)
   =\sum_{0\le j< k/4}a^{k-4-4j}W^{4j}B_{m+4j}.
\]
Read this modulo \(W^h\). For multiples \(k\) of \(P\) with
\(k\ge h\), \(a^k=1\bmod W^h\) and the upper bound on \(j\)
can be replaced by \(4j<h\). Every required prefix of \(B\)
repeats after \(6P\) steps from depth \(2P+3\). Thus one may
simultaneously replace \(m\) by the small congruent depth \(m'\)
and \(k\) by a small multiple \(k'\) of \(P\). In the table
\(d'=m'+h\) is itself a power of two and \(k'=d'/2\). Since
\(v_2(\gamma-1)=3\), the rotations are identity on both full
and reduced columns for these spacings.

| Quantity | First pair | Second pair |
|:---|---:|---:|
| \(e\) | 536,870,793 | 1,073,741,721 |
| \(e+2k\) | 805,306,249 | 2,147,483,545 |
| \(d\) | 268,435,456 | 536,870,912 |
| \(h\) | 61 | 53 |
| \(m', m'+k'\) | 195, 323 | 459, 715 |
| \(d'\) | 256 | 512 |
| Opposite counts per 64 columns | 28 | 34 |
| Opposite counts in total | 117,440,512 | 285,212,672 |
| Parity difference at \(n=1\bmod8d\) | 1 | 0 |

In the original series the factor restoring the lost degrees is
\(W^{d-d'}\). In the basis \(U=1+W\) this is
\(1+U^{d'}+\cdots+U^{d-d'}\), so the reduced pattern repeats.
In fact \(W^{d-P}\) divides the difference, so only the first
\(P\) entries are needed. The logarithmic coordinate
\(\log_5(-\delta x)\bmod P\) and \(i\bmod P\) determine each
other, giving the same repeat length in the displayed column order.

For the first pair the opposite offsets \(i\bmod64\) are
\[
 1,4,6,8,11,13,16,18,20,21,27,28,30,33,34,35,36,37,39,40,
 44,45,46,49,55,57,60,61 .
\]
The target \(x=-1/\delta\bmod4d\) is 1,005,202,845, with offset
39 modulo 64. It corresponds to \(n=1\bmod2^{31}\). This label
is already divisible by three. The full signed progression for this
test is \(1,005,202,845+3,221,225,472j\).

The residue transfer stores \(u\bmod4d'\), \(t=z/4\bmod d'\)
and the twelve possible triples modulo three as packed parity flags.
Start from the integer tree when \(2^{e-2}=0\bmod4d'\). For later
steps set \(v=-4t^2/u\bmod4d'\), so \(y=u+v,\ \delta x=u-v\).
The code carries both signs of nonzero \(z\) and selects \(z=1\bmod3\)
at the end, which counts each solution once for \(3\mid x\).
At a two-step return it consumes the signed input \(z\) and emits
both signs of the new \(z\), including when the input is zero.

The replay compares each answer with a second spacing of 64 and
with the sum of the rotated four-step differences in the logarithmic
coordinate. Smaller checks use 113,736 column comparisons and 806
exact valuations of iterated differences. The independent integer
counts use factorization through exponent 35. This compression is
for the comparison of parity tables. Its ratio of column counts is
unrelated to the cost of a full primality test.

The independent implementation starts with direct integer
enumeration, identifies opposite slopes \(s=z/(4u)\), and packs
\(\log_5(-u)\) into the bit positions of a single integer per slope
and color. With the norm term gone, each \(Q\) step sends the slope
to \((1-2s)/(\gamma(1+2s))\) up to sign and rotates the bit positions
by \(\log_5(\gamma(1+2s)^2)\). It corrects the true axis separately.
All 768 reduced comparison bits agreed.

## Distinct prime factors forced by the pattern

In either pair let \(D=e-2\) for the exponent of a match. All four
values of \(D\) are prime. If \(2^e-7x^2=p s^2\), then \(p=17\bmod24\)
and \(p\ne7\). In the ring of integers of
\(\mathbf Q(\sqrt{-7p})\) the element
\[
 \alpha=(7x+s\sqrt{-7p})/2
\]
has norm \(7\cdot2^D\). The odd coordinates exclude divisibility by
two. Thus \((\alpha)=\mathfrak r\,\mathfrak q^D\), where
\(\mathfrak r\) is the ramified prime above seven and
\(\mathfrak q\) is one of the primes above two. The class of
\(\mathfrak r\) has order two. Norms 7 and 14 are both impossible
because \(a^2+7p b^2\) can equal neither 28 nor 56. Hence
\([\mathfrak q]^D=[\mathfrak r]\), and its order is \(2D\).
The order determines the exponent. Within an exponent the two
conjugate prime ideals above two and the units \(\pm1\) leave
only one absolute \(x\) for each \(p\). This proves distinctness
across all opposite columns and exponents.

The genus character for \(p\) takes the value \((p/2)=1\) on
\(\mathfrak q\). It is a nontrivial character of the class group
since the fundamental discriminant factors into the prime
discriminants \(-7,p\). Its kernel therefore has even index two
and contains the subgroup of order \(2D\). Thus \(4D\mid h(-7p)\).
For \(p\le2^b\), reduced forms have first coefficient
\(a\le X=\lfloor\sqrt{7\cdot2^b/3}\rfloor\). As in the
[thirteen-grid bound](grid_thirteen_certificate.md#how-large-a-prime-can-support-an-odd-hit),
there are at most \(2^{\omega(a)}\) possible middle coefficients.
Summing counts the positive pairs \(jt\le X\) with \(j\) squarefree.
Keep only the indicated restrictions \(q^2\nmid j\), and count by
inclusion-exclusion with the divisor hyperbola formula.

| Pair | \(b\) | \(X\) | Primes \(q\) used | Upper bound | Least \(4D\) |
|---:|---:|---:|:---|---:|---:|
| 1 | 53 | 144,971,715 | 2 | 2,110,271,066 | 2,147,483,164 |
| 2 | 55 | 289,943,430 | 2, 3, 5, 7, 11, 13, 17 | 3,693,506,317 | 4,294,966,876 |

Each upper bound contradicts divisibility. The first pair therefore
forces at least **117,440,512 distinct primes above \(2^{53}\)** as
factors, and the second forces **285,212,672 above \(2^{55}\)**.
For the second pair even the smaller exponent exceeds twice
332,192,810. With \(L=\sqrt{2^e/7}\), every absolute \(x\le L-1\)
gives \(n=7(L-|x|)(L+|x|)>10^{100000000}\). At most one positive
integer per exponent is closer to \(L\). Thus at least 285,212,670
of those products \(p s^2\) exceed the prize threshold. The square
part can still be large.

## Single-label proof and the size of the missing query

For either exponent of the first pair, take \(r=m-28\) and
\(F=2^r\). Choose the unique signed residue
\(x=-1/\delta\bmod F/2\) and require \(3\mid x\). These are
exactly the oriented labels giving \(n=1\bmod F\). Starting with
\(x=1\) at precision three, the update \(x'=x(3+7x^2)/2\)
at least doubles the number of correct bits minus two, since
\(1+7x'^2=(1+7x^2)^2(4+7x^2)/4\). The label step is \(3F/2\).
Within \(n>2^{e-1}\) the ratio of the interval length to this step is
\(2^{31}/(3\sqrt7)\), so each exponent has at least **270,557,508**
such candidates above the threshold. The computed coarse comparison
uses all positive \(n\), including the part below this interval.

For \(1<n<F^3,\ n=17\bmod24,\ n=1\bmod F\), require
\(3^{(n-1)/2}=-1\bmod n\). Every prime passes by quadratic reciprocity.
At any prime divisor the order of three contains the full two-part
of \(n-1\), so each prime divisor equals one modulo \(F\). A composite
would have exactly two prime factors, including multiplicity,
\(1+Fu,1+Fv\). Since \(uv\ge u+v-1\), \(u+v\ge F\) would give
\(n\ge F^3+1\). The remainder and quotient of \((n-1)/F\) by
\(F\) therefore give \(u+v\) and \(uv\). A positive sum and product
with nonnegative square discriminant exhibit actual factors.
The base-three test followed by this exclusion is deterministic.
It agreed with 8,747 scaled labels, including 510 primes.

For the first exponent, \(r=268435367\), while the known comparison
uses \(r=31\). There is a specific barrier even to a linear recurrence
for **one** column. At fixed width \(d=2^{r-3}\), take the XOR of
that column at depths \(m\) and \(m+d\). The rotation theorem says
its last one occurs at \(m=d-1\). From any starting depth \(s<d\)
this difference has exact binary recurrence order \(d-s\), by the
ones on the antidiagonal of its Hankel matrix and zeros beyond it.
Every recurrence for the original column is also one for the XOR.
Thus even from the requested depth the order is at least
\(2^{268435364}-268435395\) for the first exponent. This rules out
extending a short constant-coefficient predictor across all later
depths. A calculation specific to one depth could evade this bound.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_seven_rotation.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_seven_search.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_seven_verify.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --with matplotlib==3.11.2 --python 3.12 python -B -u grid_seven_picture.py
~~~
