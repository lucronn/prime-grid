# Can neighboring coefficients or carries recover a short square?

## Protocol · December 20, 2026

On the [direct line](prime_norm_window_queueprice.md)
try to evade the [one-site obstruction](prime_norm_window_wheel_unitdisc.md)
by decoding whole intervals. Grant a joint decoder
two field residues of each output coordinate, the
two exact parities, nearby input digits and boundary
carries. Measure the additional information needed
for both exact coefficient recovery and the actual
carried digits of the [native fold](prime_norm_window_wheel_nativefold.md).
Keep the original proof and replay price until a
complete improvement is demonstrated.

1. For arbitrary integral quadratic pair products
   use disjoint input sites to isolate three unordered
   pairs per output row in an interval, leaving a halo
   of identical observations. Check the prime-researcher
   agent's construction by exhaustive small sumsets,
   and price a sharp signed product count, any auxiliary
   carry states and the probability of escaping the
   discriminant condition. Do not infer a final-digit
   obstruction from raw ambiguity alone.
2. On the native fold at \(n=3\cdot2^{20},\ r=166096404\)
   use \(b=65536,\ s=n/2\). Try eight anchor digits
   with offsets \(2b,4b,6b,8b\) and those four plus
   \(n/4\) from \(n/4\), and eight runs paired about
   \(s\) with the appropriate upper-half lifts.
   Require independently specifiable \(C_j/4\) for
   all four raw columns in \([0,2^{100})\) at every
   target site, with all other products outside the
   target and both adjacent intervals of width \(b\).
   Test all endpoints, singletons and seeded random
   inputs on toy shapes with unequal radices. Include
   wrong wrap, omitted weight and shortened spacing.
3. For \(2^{1900}\le u<2^{2078}\) pack 18 active
   sites every other position in 76-site periods.
   Prove distinct aggregate carried outputs at scales
   1, 3 and 6, including exact zeroing of both incoming
   scans and any outgoing carry disclosure. Use
   a fixed record on all three intervals with the
   same adjacent inputs. Check complete miniature
   squares by a separate modular integer evaluation,
   require two explicit legal inputs with identical
   observations and different final digits, and
   check the size, bandwidth and cost assumptions.
   Separate a bound on information entering a block
   from an actual memory or latency lower bound.
4. One low-priority M4 thread, two CPU seconds intended.
   No production powers, GPU, cloud or training.
   Reject the window-only plan upon a proved ambiguity.
   Preserve the possibility of methods using other
   arithmetic or global side information.

### Strengthening before execution

Double the proposed anchor offsets to \(2b,4b,6b,8b\)
and these plus \(n/4\). This protects two adjacent
intervals rather than merely the target. The agent
suggests negative anchors \(-1,-2^{51}\), with
signed payload halves. Test all \(2^{102}\) consecutive
choices per raw coordinate by proving coverage, plus
the original nonnegative subrange. For the general
tensor also test equally spaced pairs at distance \(2b\)
between their first inputs to get two empty adjacent
intervals. Use seed 20261220355 for all random digits.

### Added uniform construction after the first replay

The initial 18-of-76 construction produced a bound of
2,358,432 bits per block. The agent then found a
simpler uniform witness using a small multiple of
the multiplier modulo the field product. Test this
stronger approach with all \(0\le t<b-64\) as
active sites and the same doubled anchor spacing.
Use consecutive offsets and 37 free bits in each
of two independent coordinates per active site.
Allow translations of all four raw columns.
Prove equality of the local records and all boundary
carries, including both ends of the full scan, without
assuming random multipliers or special field selection.
Check the actual signed interval rather than just
its width. Validate small full families for odd
moduli through 127 and a direct integer replay of
the all-sites pattern at small width, with unequal
radices, both signs of the small remainder and all
three scales. Keep the packet count as a separate
proof.

## Result

For the native reciprocal square, all of the following
can be identical on many legal inputs at once.

- Both folded coefficient residues and both parities in
  65,536 consecutive positions and the two neighboring
  intervals of the same length.
- All input digits in those three intervals in both
  halves, with zero top trit.
- Both carry scans' incoming and outgoing states at
  the target boundaries, as well as the global top.

Yet the actual final digits in the target can take
at least \(2^{4844928}\) distinct values. This holds
for every odd field product \(Q<2^{128}\) and every
\(2^{1900}\le u<2^{2078}\) on the leading direct
line. It requires no statistical assumption on
multipliers, coefficients or carry behavior. The
smaller-\(u\) exception can occur only at index zero,
with probability less than \(2^{-150}\) over the
uniform start, before sieving. The result concerns
a decoder supporting the entire balanced digit box.
A decoder with distant inputs, additional records or
a proved smaller trajectory space has other information.

### General quadratic tables

First keep the hypotheses of the [quadratic product
bound](prime_norm_window_wheel_unitdisc.md). For an
interval \(s,\ldots,s+b-1\bmod n\) with \(n\ge6b^2+1\),
choose \(\delta=b\) or \(b+1\) of the same parity as
\(s\). For \(0\le i<3b,\ \ell_i=i\bmod b\), put
\[
 p_i=(s+\delta)/2+ib,\qquad
 q_i=(s-\delta)/2-ib+\ell_i .
\]
The prime-researcher agent gave these positions.
Modulo \(n\), \(p_i+q_j-s=(i-j)b+\ell_j\)
is in the target precisely at \(i=j\). The two
same-side sums relative to \(s\) lie between \(b\)
and \(6b^2-b+1\) or between \(-(6b^2-b+1)\) and
\(-1\). These bounds also prevent coincident sites.
There are three independently controlled pairs per
row for every \(b\le724\) at 6M. With \(s=n/2\)
and \(b=256\), use displacements \(2b(i+1)\) from
\(s/2\) in opposite directions, adding \(\ell_i\)
on the second side. Unintended mixed sums are at
least \(2b\) or at most \(-b-1\) relative to \(s\).
The same-side sums stay outside the three intervals
and all inputs used are outside them.

Use signed products of magnitudes at most
\(X=2^{51}-1\). Their differences have magnitude
below \(H=2^{103}\). In the earlier three-direction
argument this requires discriminant \(D>32H^8=2^{829}\).
The exceptional direct-start probability is below
\(2^{-1213}\). The signed product set has at least
\(X^2/(1+\log X)\) elements by the equal-product
count. Cubing gives more than \(2^{290}\) distinct
exact output pairs per site against fewer than
\(2^{258}\) possible observations. Choose the most
populated record separately at each site. Disjointness
makes these choices simultaneous, requiring more than
\(32b\) additional bits for exact coefficient recovery.

For one scan
\(c_{j+1}=U_j(Y_j+c_j-d_j)/B_j\), with \(U_j\)
integral and nonsingular, the emitted digits and
incoming carry determine subsequent carries modulo
odd \(Q\) from \(Y_j\bmod Q\). If possible carries
are injective modulo \(Q\), this recovers every exact
\(Y_j\) in turn. The agent's observation extends
the bound in that special case. Very large carries
require another argument. The following proof uses
the actual two scans.

### Eight independent contributions

Here \(n=48b=3\cdot2^{20},\ s=24b\).
Use the [native folding convention](prime_norm_window_wheel_nativefold.md)
with \(e_i=\lceil ri/n\rceil\), so the ordered
binary weight \(w\) is one or two. The four raw
columns are at \(s+t+jn,\ j=0,1,2,3\).
The two coordinates are
\[
 A=C_1-uC_0-C_3,\qquad B=C_2-C_0-uC_3 .
\]
For each displacement
\(d/b\in(2,4,6,8,14,16,18,20)\) use an anchor at
\(12b+d\) and a variable run at \((12b-d)\bmod n+t\),
\(0\le t<b\), with reduction before adding \(t\).
The first two displacements serve column zero,
the next two column one and so on. Add \(n\) to the
anchor for odd columns and to the run for columns
two and three. Each intended sum now has exactly
its required upper-half offset.

The anchor and run positions are disjoint and outside
\([23b,26b)\) modulo \(n\). Unintended mixed sums
relative to \(s\) have the form \(d-d'+t\) with
\(|d-d'|\ge2b\). Anchor sums range from \(4b\)
to \(40b\) and run sums from \(-40b\) to \(-2b-2\)
relative to \(s\) before reduction. Thus both
adjacent intervals have zero raw outputs, and the
target receives only the intended unordered pairs.
All diagonal contributions in these intervals vanish.

Set \(T=2^{51}\). The two anchors in each column
have digits \(-1,-T\). Use \((2/w)y\) as a run
digit with \(-T/2\le y<T/2\), independently for
each anchor and each position. The minimum radix
is \(2^{52}\), so every digit is legal. The two
orders of a mixed product give
\[
 C_j/4=-y_0-Ty_1\in[-T^2/2+T/2+1,\ T^2/2+T/2].
\]
The interval has exactly \(2^{102}\) consecutive
integers by the balanced remainder rule. All four
columns at every target position are independent.
In particular a single residue and parity record
per coordinate can leave more than \(2^{152}\)
different exact folded pairs at that site. The map
is injective before reduction since the multiplier
exceeds the range of either smaller coordinate plus
one. All observed parities are fixed.

### Carry isolation

Set the last 64 run entries to zero. Before each
target the raw columns vanish for at least \(b\)
sites. They also vanish in the last 128 positions
before each half ends. To check this last assertion,
anchor sums are multiples of \(2b\), mixed sums
are between \(6b\) and \(43b\) modulo \(n\), and
run sums are \(24b-d_i-d_j+t_i+t_j\) modulo \(n\).
The first negative constant is \(-2b\) and the
largest sum of offsets is \(2b-130\). The
[interval checks](prime_norm_window_wheel_unithalo.py)
cover all 136 pairs of support intervals, including
the same-interval products.

With zero input trit,
\(|C_j|\le 4n\,2^{104}<2^{128}\).
At either half of the first pass and at scale
\(g=1,3,6\), the absolute carry stays below \(2^{2160}\)
by
\[
 6(2^{2078}+2)2^{128}+2^{2160}+2^{52}
 <2^{2160+52}.
\]
Forty-three zero coefficients flush it completely.
Indeed, iterating centered rounding on zero inputs
gives an absolute endpoint at most the starting
magnitude divided by the radix product, plus
\(\tfrac12/(1-2^{-52})\), strictly below one.
Consequently both target boundaries have zero
carry in both halves, the first global carry is
zero and the second pass leaves every balanced
digit alone. In particular equality of the emitted
digits would force exact equality of the two
weighted sums over the block.

### First proof by packets

Use 862 periods of 76 positions. In each period
only sites \(0,2,\ldots,34\) are active and the
last active site leaves 65 blanks. At each active
position fix a most populated joint record. A column
difference aggregated over one period in units of
\(C_j/4\) has magnitude at most
\(2^{102+1796}/(1-2^{-104})<2^{1899}\),
since \(\lceil34r/n\rceil=1796\). A nonzero column
difference cannot cancel completely by the 104-bit
minimum spacing. For the aggregate fold, the larger
of the changes to the two terms containing \(u\)
dominates the possible changes to the other terms
by the same calculation as at a single site.
The scaled folded differences have magnitude below
\(24(2^{2078}+2)2^{1899}<2^{4012}\), and the
minimum period spacing is 4,012 bits. Read the
earliest different packet modulo the next weight
to see that the two carried sums cannot agree.
This gives more than \(18\cdot862\cdot152=2358432\)
bits of uncertainty, with no need to expose raw
coefficients to the decoder.

### Stronger proof with every consecutive site

The agent proposed a simpler simultaneous construction.
Among \(2^{64}+1\) residues \(ju\bmod Q\), two
coincide or the smallest circular gap is below
\(2^{64}\). Subtraction gives
\[
 1\le a\le2^{64},\qquad |h|<2^{64},\qquad ua=h\bmod Q.
\]
This is a counting argument with no need to generate
a physical table. Since \(u\ge2^{1900}\), \(h-ua\ne0\).
For each \(0\le t<b-64\) choose independent signed
37-bit integers \(c_t,d_t\) and set the raw tuple
in units of four to
\[
 \frac{T}{2}(1,1,1,1)
 +(a c_t,\ h c_t+a d_t,\ h d_t+a c_t,\ a d_t).
\]
The change in any entry is strictly less than
\(2^{65}2^{36}=T^2/2\), so the exact interval
above contains every choice. The folded pair
divided by four equals
\[
 -u(T/2)(1,1)+(h-ua)(c_t,d_t) .
\]
Every observation in the three intervals is constant.
Equality of the emitted digits, after canceling the
nonzero common scalar \(4g(h-ua)\) from the two
exact sums, would imply equal weighted sums of
the two streams. At the first different position
the difference has magnitude below \(2^{37}\);
the next radix is at least \(2^{52}\). This proves
injectivity of the final carried block. The 64-site
guard therefore leaves \(74(65536-64)=4844928\)
bits of required information from outside the record.

### Cost and checks

The lower bound is 605,616 bytes for one such block,
or 1.893 microseconds for one hypothetical materialized
read at 320 GB/s. Information may also be supplied by
computation or by other inputs. For a fixed uniform
supplement of \(w\) bits at each site, usable throughout
the target and its two neighbors, \(3bw\ge4844928\)
requires \(w\ge24.64258\), or at least 25 whole bits.
The illustrative linear spectral price has room for
only 20 bits per pair above \(2\cdot128\) before
reaching \(9\cdot92/3=276\) bits. Charging all 25
extra bits as spectral work gives 6.81112 ms per
step, 1.812% above that reference. Even 1,957,419
primaries and one independent replay at that price
plus 75 reserve days already take 140,343 years,
granting other work free. This last comparison is
conditional on uniform spectral storage. It does
not price global lookups, variable coding or a
different representation.

The two [low-priority replays](prime_norm_window_wheel_unithalo.py)
checked 91 general geometries and 336 exact raw boxes.
Shortened spacing, wrong lift and omitted weight
failed 320, 116 and 242 times. A miniature example
uses \(n=3072,\ r=34816\), the two
[unit fields](prime_norm_window_wheel_unitfold.md)
and \(u=3+6Q\). At the first target site compare
raw tuples divided by four of zero and \((1,3,1,0)\).
All observations agreed. At scales 1, 3 and 6 the
first emitted digit changed from zero to \(-24,-72,-144\)
and 8, 8 and 9 digits changed in total. All complete
squares were checked against independent integer
evaluation modulo \(L^2+uL+1\). The stronger witness
passed 1,008 finite record tests and another 36 full
squares with both remainder signs.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -u prime_norm_window_wheel_unithalo.py
~~~

Two runs used .83 CPU and .87 wall seconds on one M4
thread, peak RSS 25,575,424 bytes. The [direct 50%
projection](prime_norm_window_queueprice.md) stays near
138,000 years including proof and independent replay.
No GPU, cloud, training or production powers.
