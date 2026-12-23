# A prime grid with an exact rectangular cover

The [progression](grid_parallel_pelldisk.py) contains **71,582,789**
integers with at least 100 million digits. I chose the constant so
that the extra points in a rectangular cover of a disk have impossible
norms. This replaces the [divisor-pair sum](grid_parallel_pellmatch.md)
with a sum over two lists of squares. Neither list needs a squarefree
test, a large sieve inside the sum or a modular inverse for each entry.

Three exact 33-bit field sums would locate up to three marks, including
every prime in that case. I evaluated shorter versions on the full
geometry. The first two were inconsistent with at most three marks.
The third produced three field elements and **zero valid addresses**.
Two smaller grids below have identical shortened results but different
primality outcomes. Computing the exact sums affordably remains open.

For a supplied address the [proof experiment](grid_parallel_pelldiskproof.md)
reproduced one full-size update with six transforms and checked it
independently. The [probability estimate](grid_parallel_pelldiskodds.md)
depends on exact sums and assumptions about the number of primes.
The 53.8842% conditional estimate at 5% moment tolerance drops to
48.0533% at 7%. Neither figure includes computing time.

## Geometry and the shifted constant

Set
\[
 m=332192808,\quad q=330095656,\quad Q=2^m,\quad H=2^{30},
 \quad G=2^{166096419},\quad G^2=HQ.
\]
Take \(K=1+z2^q<Q\), with z a positive odd multiple of 15.
The numbers are
\[
 N_t=K+(1+15t)Q,\qquad 0\le t<T=71582789.
\]
They lie between \(Q\) and \(HQ\), with decimal logarithms strictly
between 99,999,999.55 and 100,000,008.59. Since four divides m,
\(N_t=17\bmod 240\). The order of three gives the exact Proth test
\(3^{(N_t-1)/2}=-1\bmod N_t\), as \(2^q>\sqrt{N_t}\) and three is
a quadratic nonresidue at any prime in the progression.

Consider \(x^2+y^2=N_t\) in positive integers with x odd. Use
\(D=4096,\ L=G/D\), and for \(0\le i<D\) take all points with
\[
 iL\le y<(i+1)L,\qquad 0<x<h_iL,\qquad
 h_i=\left\lceil\sqrt{D^2-i^2}\right\rceil .
\]
This covers the entire open quarter disk. Adjacent equal heights
combine to leave 2,399 rectangles. The largest upper corner squared,
divided by Q, is
\[
 \frac{H}{D^2}\max_i((i+1)^2+h_i^2)=1074481472.
\]
Every included point lies strictly below this bound times Q.

There are 49,310 further progression indices from T up to this
bound. In order, assign each a distinct prime \(p_t=3\bmod4\),
using the first such primes above 1,074,481,472. They range from
1,074,481,543 to 1,076,537,107. Set \(A=\prod p_t\).
Take \(z=15u\) for the least nonnegative solution modulo A of
\[
  15u=-2^{-q}-(1+15t)2^{m-q}\pmod {p_t}.
\]
A product tree reconstructed z and verified every extra \(N_t\)
by positive powers modulo \(p_t^2\). Each is divisible by its assigned
prime exactly once. Such a prime dividing a sum of two squares must
divide both coordinates since minus one is a nonsquare. Consequently
**no extra index has a point**. No assigned prime divides any target,
since each is larger than the difference of two indices here and
coprime to the step.

A and z both have 1,479,417 bits, and \(z=57\bmod64\). Setup and
verification took about 0.28 CPU seconds. The SHA-256 digest of z in
minimal little-endian unsigned bytes is
`b6f3e8a0bdb6926b4d0ccdde09b1b9cc1c31a088a69739280db7a3ffa9bff97f`.

## What the parity and the sieve tell us

Every prime has exactly one point. The [Gaussian representation
count](grid_circle_sections.md) is odd precisely at \(p u^2\) with p
prime and the exponent of p in u even. In brief, any inert prime with
odd exponent excludes all points. Otherwise the count is half the
product of one plus each split-prime exponent. Odd parity requires
exactly one odd exponent, congruent to one modulo four. Conversely
the unique odd-exponent prime in such a label is one modulo eight.
The labels are nonsquares by their residue modulo three.

I screened the full progression through T. At each prime \(5<p\le T\)
the unique index class with \(p^2\mid N_t\) is
\[
 t=\big(-1-2^{-m}-z2^{q-m}\big)/15\bmod p^2.
\]
Its reduction modulo p gives the ordinary strike. Where the square
occurs, lifting the index through successive powers gives the exact
valuation. An index modulo a prime power at or above T has no
higher lifts in the range. The sieve uses 4,205,680 primes above five.

| Quantity | Count |
|---|---:|
| Trial survivors C | 8,334,407 |
| Labels W with every small valuation even | 8,774,195 |
| Additional positions in W | 439,788 |
| Small prime squares occurring | 1,923 |
| Small square incidences with multiplicity across primes | 3,660,483 |

An independent forward-power replay used a second prime sieve and
one counter per position. Adding at odd powers and subtracting at
even powers gave the number of small primes of odd valuation. It
reproduced W and the entire trial mask. The square incidences
covered 3,587,246 distinct positions. The original construction,
screen and quadratic-residue checks took 11.14 CPU seconds.

The first and last trial survivors are at t equal to 4 and 71,582,780.
The packed mask uses bit t low first and zero padding in the last byte.
Its SHA-256 digest is
`3fabf20416a22319eb32b3cbd464428ba102696fd3186c40a244603b6d0b0838`.

For the only odd-exponent prime p in a mark to be at most T, it
must equal 17 modulo 24 and 2 or 3 modulo five. I checked all
10,889,788 incidences \(p\mid N_t\) across the 262,891 possible p.
In each case at least one prime through 107 makes \(pN_t\) a
quadratic nonresidue. Hence **every actual mark is in W**. A mark
outside C can be discarded once recovered. A mark in C could still
be composite if it has a square divisor above the screen. Every
candidate needs the independent proof.

## Three additive readings

The residues force \(x^2=1\bmod240,\ y^2=16\bmod240\).
Indeed y is a multiple of four, and modulo three and five the only
way that two squares can add to two is one plus one. Set
\[
 a=(x^2-1)/240,\qquad b=(y^2-16)/240,\qquad c=(K+Q-17)/240.
\]
Use the field of order \(2^{33}\) with primitive element \(\alpha\)
from FLINT. Its polynomial has binary coefficient word 8,589,950,281.
The replay checks the order \(P=2^{33}-1=7\cdot23\cdot89\cdot599479\).
At depth k, for \(j=1,3,5\), compute
\[
 S_j(k)=\alpha^{-jc}\sum_{i=0}^{D-1}
    \sum_{\substack{x,y\ \mathrm{in\ strip}\ i\\
          a,b\ \mathrm{integral}\\a+b=c\bmod 2^k}}
           \alpha^{ja}\alpha^{jb}.
\]
At \(k=m-4=332192804\) this selects exactly the desired labels.
In fact \(a+b-c=2^{m-4}t\), and the positive norm cannot give a
negative t because \(0<K<Q\). The outside indices are impossible.
All representations for the same t carry the same weight and cancel
in pairs. Since \(m-4=20\bmod33\), the tag is
\(\alpha^{2^{20}t}\). These tags are distinct as \(T<P\).
The [three-sum decoder](grid_parallel_pellmatch.md#an-exact-aggregate-of-90-bits)
works over this larger field as well. For at most three marks, its
roots give all tags. A fourth mark takes the input beyond this guarantee.

The [reduced replay](grid_parallel_pelldiskfold.py) used 18 grids
with distinct inputs and a checked inert prime for each overhanging
index. It matched direct counts at all 114 labels. Every one of the
20 primes was marked and two composites also had odd parity. The
histogram of grids with zero through four marks was 6, 5, 5, 1, 1.
All 17 in-capacity grids decoded exactly. The sweep used about 107
CPU ms against 0.13 ms for FLINT primality on these small numbers.
A [separate enumeration](grid_parallel_pelldiskodds.md#reduced-arithmetic-check)
on 524,288 inputs found all 68,644 primes and marked 4,449 composites.

## Reducing enormous intervals to finite sums

For the actual geometry \(L=2^{166096407}\). Let
\(E=2^{15},\ J=15PE\). Since \(166096407-15\) is a multiple
of 132, \(L-E\) is divisible by J and
\[
                 L=E+3J\bmod 4J.
\]
At depths through 12, replace every L by E. Both coordinate weights
and their residues repeat with period J. Reflection pairs every
eligible entry in a full period with its negative. Neither zero nor
the midpoint qualifies modulo 15, so the sum vanishes in the binary
field. This computes exactly the specified **shortened** congruence.

At depth 14 the y period is still J because four divides y. The x
period is \(4J\). Translating x by J preserves its weight and adds
\(4096 P x\bmod 16384\) to its bucket. A full half-period has zero
sum in every bucket. To see this, first pair x and \(-x\bmod 4J\).
One representative of each pair lies in the first half. On these
pairs apply the involution that keeps x modulo \(2^{17}\) and
negates it modulo \(15P\). Both the bucket and weight are preserved.
There are no fixed pairs because x is odd and a unit modulo 15.

For the prefix ending at \(iL\) use \(r=3i\bmod4\). Count r complete
quarters followed by the short prefix ending at \(iE\), translated
by \(rJ\). The short prefix shifts by \(4096ix\bmod 16384\), so
two lists split by x modulo four suffice. The complete quarters sum
to zero for even r. For \(r=1\) use the first quarter, and for
\(r=3\) use that table shifted by 8,192. Folding opposite buckets
gives depth 13. The replay also matched all 66 test prefixes against
literal enumeration in a smaller field.

### Computing the first quarter

The [quarter calculation](grid_parallel_pelldiskquarter.py) evaluates
a range of \(J=15(2^{33}-1)2^{15}\) coordinates. Eight residues
modulo 120 qualify, giving **281,474,976,677,888** eligible x values.
Six polynomial products in the binary field sum these weights
without visiting each x. For \(S=2^{17}\),
\(B=2^{16}\), \(w=S/4\), \(d=15S\), take signed x in
\((-J,J)\) with residues \(\epsilon=1,4\bmod15\). This selects one
sign per eligible positive x. Write
\[
 x=\epsilon+15s+dn,\qquad 0\le s<S.
\]
For fixed s the bucket is constant. Since \(SB=P+1\), reducing
modulo P gives \(x=\epsilon+dt\) with \(t=n+sB\).
Use \((s-w)B\le t<(s+w)B\), dropping the first entry if \(s<w\)
and the last if \(s\ge S-w\). These corrections follow from the
strict bounds on x.

Write the exponent \(a=C+Vt+Wt^2\bmod P\) by substituting this x.
At \(t=iB+h\), the cross term is
\[
 2WBih=WB(i^2+h^2)-WB(i-h)^2.
\]
Consequently a convolution with entries indexed by \(i-h\) gives
all length-B block sums at once. Their prefix differences give the
required intervals. The two input lengths were 65,536 and 262,142.
Three reduced quarter tables in degrees 7, 9 and 11 matched full
enumeration. The degree-33 table took 9.09 CPU seconds.

The [native sweep](grid_parallel_pelldiskfold.cpp) uses the table
with the compressed coordinates below \(DE=2^{27}\). It took
3.48 seconds excluding compilation. The field entries below include
the shift \(c=7327660829\bmod P\). Separate computations using just
8,192 buckets reproduced the first two rows.

| Congruence bits | First | Third | Fifth | Validity |
|---:|---:|---:|---:|---|
| 12 | 90,098,477 | 6,624,358,309 | 434,248,026 | Inconsistent with at most three marks |
| 13 | 4,391,956,707 | 1,806,792,518 | 1,789,715,105 | Inconsistent with at most three marks |
| 14 | 8,156,630,953 | 1,576,756,079 | 3,956,275,260 | Three roots, all outside the grid |

For the last row I checked the returned words 6,706,758,624,
6,749,810,160 and 8,518,410,681 against all T addresses. The
membership check undoes the common Frobenius by raising the tags
to \(2^{13}\) and streams the allowed powers from one onward.
A control accepted the tags for indices 0, 1 and \(T-1\).

## Why short readings can agree on different grids

At \(m=124,\ H=64,\ D=8\), use
\(K=1+15u2^{66}\) for u equal to 6,923 or 11,681,211,532,139,275.
Both have five target indices and one extra at \(h=76\), divisible
by 83 exactly once. The change in c is \(83P2^{76}\).
Every depth through 76 therefore produces identical readings.

On the second grid, primes 659, 5,981, 7, 139 and 19 divide the
respective labels once with nonsquare complementary quotients.
This rules out all marks. On the first, the same check works with
467, 653, 7 and 113 for indices 0, 1, 2 and 4. At index 3,
**978311804897705744865755333839883862017** passes both the
base-three proof and FLINT. Hence the two exact answers differ.

At prize size I also verified all 49,310 boundary conditions for
\[
 z'=z+7\cdot15 P A\,2^{617693}.
\]
This gives another legal grid with identical readings through depth
330,713,345. The first trial survivor on the original grid, \(t=4\),
is one modulo 11 there but 22 modulo 121 on the second grid. This
demonstrates a change in sieve status. The true prime counts of both
large grids are unknown.

The projection timings therefore cannot be extrapolated into a
discovery time. For example at the required depth \(m-4\), even
the first x interval contains more than \(2^{166096400}\) entries
with \(x=1\bmod120\). All have distinct a residues. For distinct
odd x and \(x'\) below L, one of \(x+x'\) and \(x-x'\) has
2-adic valuation one, and the other has magnitude below \(2L\).
Their product cannot be divisible by \(2^m\), as a collision would
require. An explicit sparse table would still be enormous.
The remaining task is to compute the required full-depth sum
without materializing its coordinate lists.

## Replay

Run the following command from this directory. Substitute
grid_parallel_pelldiskfold.py for the projections,
grid_parallel_pelldiskodds.py for the conditional model, or
grid_parallel_pelldiskproof.py for the proof controls. Its
optional flag `--full` includes the single large arithmetic step.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldisk.py
~~~
