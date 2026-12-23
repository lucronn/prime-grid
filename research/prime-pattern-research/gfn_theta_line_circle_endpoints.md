# Pricing a signed interval by its scalar endpoints

## Protocol · December 21, 2026

Use the [fixed 14-request tree](gfn_theta_line_circle_prefix.md#a-deterministic-fourteen-call-rule)
on the same \(2^{23}\) inputs and compare a 23-request
parity walk. Let \(R=3H/16\) and F the [signed product](gfn_theta_line_circle_euler.md#one-product-for-every-signed-read).
Replace each interval by endpoint coefficients of F
divided by \(1-q^R\) or its square. Charge separately
the number of endpoints, the bits delivered and the
work of supplying the answers. Check every kind of
path, including the all-even path ending at n, the
first and last slots and parity of an unqueried end.
Check direct finite sums, a literal quotient recurrence
on smaller panels, signs, lower widths and carrying an
old prefix into the selected interval. Require exact
agreement under the promised support, with the same
square and pair debits. Compare a full one-pass parity
bitmap whenever individual positions are available.

Try these variants from the price discussion and
independent review.

* Use two second-order endpoints modulo twice the
  actual leaf width, subtracting the known parity of
  the lower endpoint times the width. Compare binary
  widths, a pure parity classification of the inner
  cuts, and a straight descent to 512-rank leaves.
* Use \(F/(1-5q^R)\) at 11 bits for 512 ranks. Recover
  the signed power by differencing the two ends and
  match by a table of 512 public symbols. The low bit
  is parity. Test using 13 parity reads and upgrading
  only the final pivot and its chosen neighbor.
  Verify the cost of an implementation by expansion
  through six ordinary rational terms.
* For 14 single endpoints including any lifts, keep
  10 levels at parity and choose final widths so
  every unresolved nonsingleton has two high ends.
  Test the proposed 16-leaf blocks at 56 bits
  total, 11 parity levels as a missed control, and
  the mathematical cost of the best width schedule
  at the same lower bound. Compare to the full-size
  23-parity and 15-query alternatives. Count the
  arithmetic still needed to acquire the coefficients.

Only low-priority one-thread M4 tests, no GPU, cloud,
training or physical labels. Budget one CPU second
plus independent review and replays.

### A degree-two alternative after the first checks

The geometric endpoint needs up to six terms when
expanded in ordinary denominators through 11 bits.
Test \(U=2Q-P\) for the same 512-rank leaf instead.
Its parity remains the prefix bit. The difference
over the leaf is an odd tag up to sign plus
\(1024P(a)\), so the previously known low bit at a
should remove the entire drift modulo 2048.
Check all signs and addresses against unrelated
old residues. Try reusing the same power-of-two
modulus on the uneven leaves with only one bit of P.
Charge the two actual components when U has to be
formed separately.

## Cost of a difference at either end

On the [original uniform starts](gfn_theta_line_circle_cofactor.md#a-longer-interval-of-starts)
put \(n=2^{23}, t_i=H(1+3i)/16, R=3H/16,\ z=q^R\).
Write \(J_i=[q^{t_i}]F(q)\). Define
\[
 P(x)=[q^{t_{x-1}}]\frac{F}{1-z},\qquad
 Q(x)=[q^{t_{x-1}}]\frac{F}{(1-z)^2},
 \qquad P(0)=Q(0)=0 .
\]
Since \(0<t_0<R\), P sums exactly the first x
terms and Q gives them weights \(x-i\). The
[signed alternatives](gfn_theta_line_circle_section.md)
give the same physical values at every endpoint.
For \([a,b)\) of width w,
\[
 Q(b)-Q(a)=wP(a)+\sum_{a\le i<b}(b-i)J_i.
\]
Once the leaf contains just one nonzero term
\(J_i=\pm1\), two Q values **modulo \(2w\)**
and just the low bit of \(P(a)\) suffice. Subtract
the drift \(w(P(a)\bmod2)\) modulo \(2w\). The
smaller absolute residue is \(b-i\), including
the unambiguous value w. Subtract from b and check
the range. This promise follows from the [first
divergence charges](gfn_theta_line_circle_prefix.md#a-deterministic-fourteen-call-rule)
for the selected prime on the scored event. Arbitrary
earlier terms are permitted.

A parity descent needs one new P value at each cut
because the left endpoint parity is already known.
On the all-even path the unqueried end n may be
unknown. Assuming an odd final block on that path
recovers its end parity on the entire credited event.
In a blank final block any nomination can fail.

For the [fourteen-request layout](gfn_theta_line_circle_prefix.md#a-deterministic-fourteen-call-rule)
the first 11 cuts leave a 4,096-slot block. Let
\(b_1,b_2,b_3\) denote its three successive ends.
The ternary sum is
\(2P(b_3)-P(b_1)-P(b_2)\bmod4\).
For child ends \(c_1,\ldots,c_4\) the second
sum is \(4P(c_4)-P(c_1)-P(c_2)-2P(c_3)\bmod8\).
The respective right ends are known at parity.
This costs two new two-bit endpoints then two
three-bit and one two-bit endpoint. The final two
Q terms take at most ten bits each. Thus 18
coefficient values with at most 43 bits suffice.
When computing them separately one can ask just
parity at **all five internal cuts**. In a block
with a single prime the odd differences locate
both digits. The same proof then needs at most
36 bits in 18 values. Either version has 14 rounds
if simultaneous values are available. At the
nonbinary leaf sizes the Q modulus has an odd part.

## A binary alternative for uniform leaves

Use the [discounted pair cap](gfn_theta_line_circle_prefix.md#discount-from-the-forbidden-log-mass)
\(C_*=31.086458513828,\ L=1+2^{-128},\
D=.0224\cdot85849936\). Charge every companion in a
prime-bearing leaf of size w with all factors one
modulo eight. The loss is at most
\(2LnC_*(w-1)/D^2\). Under the [same .34 conditions](gfn_theta_line_circle_local.md#fifteen-sequential-calls-and-prices)
the calculated figures are

| Parity depth | w | Pair upper | Nominal net lower | .99 net lower |
| ---: | ---: | ---: | ---: | ---: |
| 13 | 1,024 | .144275 | .447374 | .444554 |
| 14 | 512 | .072067 | .519582 | .516762 |
| 15 | 256 | .035963 | .555686 | .552866 |

Keep the same total prime mean, fresh-column and
independent terminal assumptions, .0040042001
execution debit, gate correction \(1.2^2/(2^{25}-1)\),
\(2^{-127}\) sampling loss and .000291 square
debit with no prior exclusions. The uniform 512
version needs 14 one-bit P values and two ten-bit
Q values. One can also do the last two binary cuts
as one four-way parity split for 12+3+2 values
in 14 rounds. This schedule is valid with the
same credit by simulating the last two cuts.

### Returning the last pivot at greater precision

Use instead
\[
 U(x)=2Q(x)-P(x)=[q^{t_{x-1}}]F\frac{1+z}{(1-z)^2}.
\]
It has parity P. On a clean leaf
\[
 U(b)-U(a)=2wP(a)\ \pm\ (2(b-i)-1).
\]
Modulo \(4w\) the drift depends only on the low
bit at a. Subtract it and recover the odd magnitude.
For w equal to 512, take 13 ordinary parity cuts
then obtain **the last midpoint U modulo 2048**.
Its parity determines the chosen side. Request
only its other U endpoint, which can include n.
The midpoint is reused, so at most 15 values
and 35 bits are needed. If U must be computed
from P and Q separately, each high value can
instead cost an 11-bit P and a ten-bit Q.

A geometric prefix \(G(x)=[q^{t_{x-1}}]F/(1-5z)\)
serves identically. Its transported difference
\(G(b)-5^wG(a)\) is one signed power of five.
For w equal to 512 the transport is one modulo
2048. Match against the [small signed table](gfn_theta_line_circle_geometric.md#two-endpoint-values-identify-the-rank).
At other widths the multiplier often matters.
The actual lift at 11 bits can cost as much as
six conventional series queries by the identity
\[
 \frac1{1-5z}=\sum_{j=0}^5\frac{4^jz^j}{(1-z)^{j+1}}
                                  \pmod {2048}.
\]
Their output precisions are 11, 9, 7, 5, 3 and
1 bit. At 12 bits increase each by one. The U
construction needs a shorter ordinary denominator.
The [mixed-width geometric trees](gfn_theta_line_circle_geometric.md)
go further, giving 14 values without any upgrades.
Their varying widths would require additional
drift data for U with a fixed power-of-two modulus.

## Matched prices

The table counts maximal uncached, separately
evaluated cumulative prefixes. At each parity depth
the rightmost path attains all the maxima. For the
fixed irregular tree also compare all 12 leaves
in the last block. Reuse of a prefix already
obtained at sufficient precision is included.

| Reader | Scalar values | Bits at most | Literal rank visits |
| --- | ---: | ---: | ---: |
| Binary walk | 23 | 23 | 184,549,377 |
| 11 cuts then three local masks by differences | 18 | 36 | 142,603,552 |
| 14 cuts then two Q values | 16 | 34 | 125,829,120 |
| 13 cuts then two U or G values | 15 | 35 | 117,441,024 |
| Ten low and four mixed geometric levels | 14 | 56 | 109,053,567 |

For prices per scalar endpoint \(p,q_{10},u_{11}\),
including all extraction and operand preparation
charged per read, the binary 512 versions require
\(14p+2q_{10}\) or \(13p+2u_{11}\). Against 23p
they save 30.43% or 34.78% of endpoint counts,
1.4375× or 1.5333×. They improve the reader price
only when \(q_{10}<4.5p\) or \(u_{11}<5p\)
respectively at equal other costs. The 18-value
version saves 21.74% (1.2778×) in coefficient
count, with ten-bit Q priced at the actual
modulus and a threshold of \(3.5p\) for the
parity implementation. If price scales linearly
with bit width all three lose to 23p.

After [75 days for preparation and reserves](gfn_theta_line_circle_cofactor.md#price-and-validation),
one deterministic proof and its independent replay
at 7,390,834.534344016 seconds each, require every
reader, additional setup, retry, transfer and check
to fit 10,295,930.931 seconds. The 15 equal-cost
endpoint allowance with zero other overrun is
686,395.395 seconds each. If the traversal exposes
individual labels, a **single 1 MiB parity bitmap**
suffices for all selection decisions of the binary
walk. Counting the costs of each cumulative prefix
separately is then pessimistic. Even the improved
[shared modular search](gfn_theta_line_circle_section.md#price-over-the-actual-starts)
exceeds \(2^{110730951}\) setups. No measured
campaign saving, 0% or 1.0000× against the
[matched baseline](gfn_wave_dispatch.md#repricing-on-the-same-valuations).

## Checks

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_circle_endpoints.py
~~~

The [checker](gfn_theta_line_circle_endpoints.py)
matched 6,240 intervals of the exact signed series
on three small panels. All 384 geometric expansions
agreed. Removing the sixth term failed 218 times.
In 24,576 fixed-tree paths with both signs and
arbitrary old prefixes all clean decodes passed.
Ignoring the drift caused 8,168 errors. Introducing
a second even contribution in the chosen leaf
changed 24,504 answers. In 16,832 U checks all
weights worked modulo \(4w\). Halving the modulus
at width 512 caused 2,048 errors. Using 2048 at
the other widths with only parity to correct the
drift failed 9,552 times. Independent boundary
classification by the binary order of each cut
verified 65,532 nonexternal incidences in the two
geometric layouts.

Final M4 run .14 CPU / .15 elapsed seconds. Both
runs .28 CPU / .30 elapsed, peak 22,315,008 bytes.
The independent endpoint analysis is included in
the [geometric experiments](gfn_theta_line_circle_geometric.md#prices-controls-and-next-step).
No GPU, cloud, physical labels or fitting. See the
[two-reply alternative](gfn_theta_line_circle_half.md)
for a binary vector output on the same slots.
