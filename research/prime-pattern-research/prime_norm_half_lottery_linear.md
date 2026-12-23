# One progression with a common linear phase and shorter dyadic cycle

## Protocol · 2026-12-20

The [two-level reader](prime_norm_half_lottery_cut.md)
has a phase jump and the [low contraction](prime_norm_half_lottery_low.md)
can require two separate parity counts per diagonal.
Try a single physical level of \(2^{23}\) translated
starts instead. Keep the TF25 wheel, the original
dyadic depth, the odd slope and trace three. Use
three odd powers over the field of size \(2^{31}\)
so that the phase is linear on **all** sums before
cyclic reduction. Check the period and sample a
physical decoder including the last address.
Charge every slope where the inverse fails.

* At \(X=2^H,\ H=332192840\) aim for origin
  \(9X/2^{37}\) rounded up to the allowed progression,
  width \(2^{23}\), and normalized cycle
  \(G=2^{H-60}\). Verify the digit count and upper
  bound with directed logarithms. Recalculate the
  proof, replay, composite, slope and pair charges.
  Compare with the 69-bit two-level design. Use a
  full register, with no projection or ties.
* Write \(\Delta=96G\). For an alias at offset
  \(h\ne0\) assign an inert prime \(p\) with
  \(A_0=-h\Delta\bmod p\). Predict that at each
  \(p=5\bmod12\) **one** coordinate can be removed
  at residue zero, preserving every core pair while
  killing all alias representations, even for
  \(p^2\mid N\). For all inert primes through
  \(2^{16}\) start with \(h=2\) since \(-2\Delta\)
  has square class \(-3\). Cover both signs up to
  \(2^{19}+2^{18}+1\). Assign remaining offsets
  distinct primes \(5\bmod12\) in \((2^{20},2^{25}]\).
  Compare with the explicit GRH progression lower
  bound. Independently check the small cover by
  factoring signed differences. Include \(h=2\)
  and avoid any zero core class.
* As a second option allow a shorter proof depth
  to avoid every deletion and keep **pure** quadratic
  inputs. Double the cycle to \(2^{H-59}\), take
  \(h=1\) and the same small primes. Protect exact
  valuations one modulo the squares with
  \(A_0=-\Delta\bmod p^2\). Give each remaining
  alias a separate large squared guard. Count how
  many dyadic bits are consumed and recheck the
  distance guard before crediting this variant.
  Compare the same construction at \(2^{H-60}\).
* In small cases use \(G=128,256,512\), four
  labels, and one inert guard \(p=5,17,29,41\)
  at offset one per panel. Vary starts, take
  multiples of \(p\) for the stride, and retain
  only origins for which no alias outside \(\pm1\)
  fits. For an unguarded negative offset either
  prohibit it by the clip or count it explicitly.
  Check signed and positive counts, raw cyclic sums
  and transformed products at three odd powers.
  Include a genuine square-divisible alias, errors
  with the wrong coordinate or dropped guard, and
  an incorrect answer from reducing the phase
  modulo the cycle first. Use only small grids,
  exponents and small integer sieve data.
  Keep all evaluator costs open.

### Response to the initial guard count

The initial count stopped at the supply check.
At \(H-60\) there were 529,861 uncovered signed
offsets, more than the 453,281 guaranteed primes
in one class. For a magnitude with both signs
uncovered, take a prime \(11\bmod12\) instead
for **one** sign. Negation swaps quadratic
character. Use whichever sign makes the core
a nonsquare so the second coordinate can be
pruned. Reserve the other sign for \(5\bmod12\).
Count the pairs before crediting any saving.

At \(H-59\) the initial 25-bit-per-guard upper
bound misses the proof distance requirement.
Use at least 80,000 inert primes from
\((2^{20},2^{22}]\) at 22 bits, the rest
in \((2^{22},2^{24}]\) at 24. Use the same
progression inequality at modulus three.
Test a wrong lift where a squared guard leaves
the central offset alive. On the tiny grids
choose every origin in \([0,G-3p)\) with
\(p\mid96(E+G)+31\) and stride \(p\).
Check both odd powers beyond one with the
degree-five fixture \(x^5+x^2+1\).

### Explicit clipped alias

The second run stopped on the negative-control
requirement. A diagnostic repeat counted zero
represented aliases on the 248 panels. At stride
\(p\) with \(E+3p<G\), a contributing upper
alias requires **both** degrees at least \(G-3p\).
Keep the 248 panels and add \(G=128,\ p=5,\ E=36\),
stride 30. Here \(u=-9,\ t=2\) gives \(a=126\),
\(b=38\), \(x=-55,\ y=35\), reaching \(E+G\)
exactly with the last allowed first degree.
Use the normalized even stride and verify every
moment including this first slot.

For a separate lower alias use \(G=128,\ p=5\)
and degree 39 from \(a=1,\ b=38\). At \(E=167\)
the lower label is divisible by 25. Check that
every representation there is removed while
every core representation remains, independently
of any unguarded upper offset.

### Decoder boundary and a pure guard test

An independent audit noted that a valid
degree-31 syndrome can describe positions beyond
the physical row. Check the first off-row slot
both alone and mixed with zero. Reject empty and
out-of-range decodes. For a separate pure input
test use \(p=5,17\), stride \(p^2\), and
\(G=512,2048\) whenever \(3p^2<G\). At the
first four admissible origins with exact valuation
one at offset one, test all three moments against
direct counts **without deleting any coordinate**.
Require the wrong lift at offset one to have a
square divisor. Keep the existing represented
square as an explicit reason the lift matters.

## Result

A single progression with all \(2^{23}\) addresses
distinct admits a common linear phase on every
integer sum. With a restriction on the two unary
inputs the normalized cycle has length
\(2^{332192780}\), a factor \(2^{28}\) shorter
than the [two-level cycle](prime_norm_half_lottery_cut.md).
With unrestricted inputs the cycle is twice that
length and the proof depth decreases. Both
constructions give a conditional discovery and
proof floor above **.52523208** under Dirichlet
GRH, zero prior exclusions and the stated execution
and cost assumptions. The full register needs
93 bits. The price of reading it is open.

### Progression and clip

Write \(k=166096420,\ H=2k,\ X=2^H,\ n=2^{23}\),
\(K=2^{k+400},\ J=2^{k+368}\). Let \(W_0\)
be the odd primorial through \(2^{25}\), and
\(W=W_0\) or the specified multiple on the
same prime support below. As in the
[low-origin construction](prime_norm_prefix.md),
take the least odd \(\ell\ge\operatorname{bits}(W)+457\)
and put \(d=k-\ell,\ D=2^d,\ m=2DW\).
Draw independent uniform \(0\le a_0<K,\ 0\le b_0<J\).
Set
\[
 \begin{aligned}
 A_*&=9X/2^{37},&
 A_0&=m\lceil A_*/m\rceil+Dc_0-1,\\
 A_i'&=A_0+m(a_0+i(2b_0+1)),&
 E_i&=(A_i'-31)/96=E+iF,\quad 0\le i<n .
 \end{aligned}
\]
Here \(c_0\) is the unique odd representative
in \((0,2W)\) realizing the CRT assignments
for \(A_0\). Use one at three, three at seven,
the guard assignments below, and one at any
remaining prime. At five the assigned residue
is three in both variants, a nonresidue for
the [trace-three certificate](prime_cube_certificate.md).
Every label is 31 modulo 96 and a wheel unit.
The labels in a draw strictly increase.
The [rational log bounds](prime_norm_section_shift.py)
give \(A_*>10^{99999999}\), by comparing
\((H-34)\log2+\log(9/8)\) with
\(99999999(3\log2+\log(5/4))\).
Since \(2nJ=K/256\) and \(mK<X/2^{56}\),
including the counting endpoint we have
\[
            A_*< A_i'< A_*+2mK<X/2^{33}.
\]
In particular the labels have exactly 100 million
digits. The normalized step is
\(F=B(W/3)(2b_0+1),\ B=2^{d-4}\).

Use the signed quadratics
\(a_u=u(3u-1)/2,\ b_t=8t^2+3t\), each through
\(I=E_{n-1}\), and the coordinates \(x=6u-1\),
\(y=16t+3\). Then
\[
             96(a_u+b_t)+31=4x^2+3y^2 .
\]
The [sign choice](prime_norm_half_lottery_low.md)
counts each positive solution once. Set
\(G=2^{H-v},\ \Delta=96G\) for \(v=60,59\).
Any extra diagonal \(E_i+hG\) in the rectangle
has \(0<|h|\le A_*/\Delta+1\), since its label
is between 31 and \(2A_{n-1}'-31\) and
\(4mK<\Delta\). Thus use both signs through
786,433 and 393,217 respectively. The guard
proofs below exclude even partly clipped diagonals.

### Deleting impossible coordinates at \(v=60\)

Here \(\Delta\) has square class six.
For every prime \(p=2\bmod3,\ 5\le p\le2^{16}\)
put \(A_0=-2\Delta\bmod p\). These 3,281
assignments cover \(h=2\bmod p\), with core
square class \(-3\) modulo \(p\). In particular
at five \(\Delta=1\bmod5\). The core residue
is always a nonsquare. A core solution cannot
have \(p\mid y\), so omit such terms on the
second side. At a covered alias, \(p\) divides
the norm, hence divides **both** coordinates by
inertness. This eliminates every representation
even if the label is a multiple of \(p^2\).

There are 529,861 uncovered signed offsets,
including 79,429 magnitudes with both signs
uncovered. Assign one distinct \(p=11\bmod12\)
to each such pair, in increasing order of
magnitude and prime. Choose the sign \(h\)
for which \(-h\Delta\) is a nonsquare at \(p\),
possible since \(-1\) is a nonsquare. Put
\(A_0=-h\Delta\bmod p\) and again omit \(p\mid y\).
This leaves **450,432** signed offsets. Assign
them in increasing order to distinct \(p=5\bmod12\)
in increasing order. Set \(A_0=-h\Delta\bmod p\).
For a nonsquare core residue omit \(p\mid y\).
For a square core residue omit \(p\mid x\),
since \((3/p)=-1\) and \(3y^2\) cannot give
this nonzero square. Combine the deletions by
union on each side. Every core representation
survives every restriction. Each unwanted
diagonal is killed by at least one of them.

Use \((2^{20},2^{25}]\) for both large classes
so \(p>|h|\) and the core residues are units.
Under Dirichlet GRH the [explicit progression
bound](quadratic_line_radius_strip_grh.md)
at modulus 12 has bracket below 2.3 at both
endpoints. Each class contains at least
\[
 \left\lfloor\frac{2^{25}-2^{20}}{4\cdot25\log2}
     -2.3(5793+1024)\right\rfloor=453281
\]
primes. This is sufficient even for the larger
class. The test used the lower bound and exact
offset counts. Production requires generating
and checking the assigned primes and enforcing
the CRT conditions. No prime powers are added
to \(W_0\), so \(d\ge117521799\).

### Pure quadratics at \(v=59\)

Repeat each assigned prime once in \(W\).
Here \(\Delta\) has square class three and
\(\Delta=2\bmod5\). At the same small inert
primes put \(A_0=-\Delta\bmod p^2\).
This excludes offsets \(h=1\bmod p\) except
\(h=1\bmod p^2\) by exact valuation one.
Offset one itself remains and receives a large
guard. There are 273,903 uncovered offsets.
Give each a distinct large inert prime \(p\),
with
\[
                      A_0=p-h\Delta\bmod p^2 .
\]
Now every extra diagonal is impossible on the
whole grid, with no coordinate restriction.
In increasing offset order take the first 80,000
inert primes above \(2^{20}\) through \(2^{22}\),
then the first 193,903 above \(2^{22}\) through
\(2^{24}\). The same bound at modulus three
gives at least 96,078 and 364,062 respectively.

Summing the small prime bit lengths and charging
22 and 24 bits per large prime adds at most
6,462,285 bits to the original upper bound of
48,574,163. Rounding to an odd \(\ell\) gives
\(\ell\le55036905,\ d\ge111059515\).
In particular \(3d-H-24\ge985681\).
Using this same square strategy at \(v=60\)
with center two leaves 566,450 large guards.
Even 20 bits per such prime, combined with
the small prime lower lengths, adds at least
11,374,332 bits. With the original wheel over
48 million bits this violates \(3d>H\).
This tests the specified cover, not an optimum
over all assignments.

### One common phase

Work in the product of three copies of
\(\mathbb F_{2^{31}}\). Let \(\beta\) be the
class of \(x\) modulo \(x^{31}+x^3+1\).
The [replay](prime_norm_half_lottery_linear.py)
checks irreducibility with the repository field
constructor and primality of \(P=2^{31}-1\)
by trial division. Thus \(\beta\ne1\) has order
\(P\). Write \(T=(\beta,\beta^3,\beta^5)\).
Only a multiple of \(P\) in \(2b_0+1\) can
prevent \(F\) from being a unit modulo \(P\).
Charge the entire event by \(1/P+1/J\).
Elsewhere put
\[
 \xi=T^{F^{-1}\bmod P},\qquad
 c=(F/B)^{-1}\bmod G/B,\qquad
 w=G-1-(n-1)B .
\]
Use \(Y=1+z\) modulo \(z^G\), so \(Y^G=1\).
For the appropriate clipped inputs the answer is
\[
 \boxed{\displaystyle
 [z^w]\,\xi^{-E}Y^{w-cE}
 \left(\sum_u \xi^{a_u}Y^{ca_u}\right)
 \left(\sum_t \xi^{b_t}Y^{cb_t}\right) .}
\]
Evaluate the weights on the integer degrees.
Lucas tests exactly the \(n\) residues
\(w+iB\bmod G\), since these fill the 23 free
places. Undoing \(c\) gives \(E_i\bmod G\).
All other lifts have been excluded. On the core
\(\xi^{a_u+b_t-E}=T^i\). At every other integer
sum the weight is also constant on the diagonal.
There is no interval correction or repeated
address. The same formula in the pure case uses
the ordinary parity at each sum through \(I\)
and may discard *all* terms of higher sum before
folding, by the exact valuation proof. Equivalently
use the [ordinary norm series](quadratic_line_radius_strip_riesel.md)
on the progression \(31\bmod96\) truncated at
\(I\), with common twist \(\xi\) and dilation \(c\).

After full low contraction the remaining high
cycle has exponent \(H-56-d\) for the restricted
version, 28 bits less than the two-level design
at identical \(d\). The pure version has exponent
\(H-55-d_{\rm pure}\), larger by
\(1+d_{\rm restricted}-d_{\rm pure}\) than the
restricted version. Simplifying the input in this
way can add millions of positions to the binary
length of the high index.

### Probability and decoder

Assume Dirichlet GRH, zero prior exclusions
and the [ordinary prime and pair model](prime_norm_prefix.md)
with the following endpoint adjustment. Use
\(L=2^{21}\) and
\(.03240017066179<V=\varphi(m)/m<.03240017180909\)
from the [independent wheel calculation](prime_norm_split.md).
Let \(V_-,V_+\) denote the two endpoints. Take
\[
 \begin{aligned}
 u&=\frac{L}{V_+(H-33)\log2}-2^{-180},&
 v_0&=\frac{L}{V_-(H-34)\log2}+2^{-180},\\
 C_2&=v_0^2+2^{-180},&
 \epsilon&=\frac{v_0(H-34)}{2^{25}(H-290)}+L2^{-127}.
 \end{aligned}
\]
The replay rounds the logarithms outwards.
Each prime probability is between \(u/L\) and
\(v_0/L\) at every fixed slope. For \(i<j\)
freeze \(a_0+i(2b_0+1)\). The second label
varies on a clipped interval at step \(2m(j-i)\),
supported on the wheel. Its class is a unit since
\(j-i<2^{25}\). The same two endpoint errors
are at most \(2^{-371}\) per single and, after
summing fewer than \(2K\) frozen values, at
most \(2^{-338}\) in the second stage. This
gives \(C_2/L^2\) per ordered distinct pair
averaged over slopes. The loss for composite
marks \(pf^2\) is at most \(\epsilon/L\) per
slot by the same cofactor division through
\(f=2^{128}\) with lower logarithm
\((H-290)\log2\), then the integer tail.

For each \(i\), \((A_i'+1)/D\) is uniform on
odd residues modulo \(D\) at fixed slope since
the step in \(a_0\) is \(2W\). Require distance
at least \(2^{H-2d}\) from \(D\mathbb Z\).
The union debit is at most \(2^{H-3d+24}<2^{-60}\).
There are over \(2^{k+377}\) proof-eligible
prime anchors at each slot at every fixed slope
since \(u>1/4\) with ample slack.

The [locator decoder](theta_decode.py) supplies
even moments by squaring. Two different supports
of size at most three cannot agree on all six
powers by Vandermonde on their symmetric
difference. Recheck the syndrome, require a
nonempty tuple entirely in \([0,n)\), and take
one proof proposal. Other supports can cause
failure. For prime count \(Z\),
\[
 \mathbf1_{1\le Z\le3}\ \ge\ (3Z-Z(Z-1))/4 .
\]
The right side is nonpositive from four onward.
Subtract all extras, slope failures, distance
and .002002 execution loss. The resulting floor is
\[
 3u-(4-1/L)C_2-4\epsilon-1/P-1/J-2^{-60}-.002002
       > .52523208 .
\]
The two independent prime-researcher audits
checked the probability reasoning at the nearby
\(X/2^{33}\) origin, the guard allocation and the
larger decoder orbit. The displayed endpoint
bounds use the lower final origin.

### Calendar and replay

The two random words occupy 41,524,201 bytes.
Charge 16–80 seconds input, 10,800 setup, 75 days
reserve, .001 seconds for each of \(n+93\)
bookkeeping actions and .001 per counted visit.
For [both trace-three passes](prime_cube_compact.md)
use \(b=H-d-34,\ z_0=d-2\), since \(A_i'+1\)
has \(H-33\) bits. Each costs \(2b+z_0\)
squares at .0066899224 T4 seconds and \(3b+z_0\)
linear operations at 0–.001 each.

| Inputs | Squares per pass | Linear per pass | Seconds left, packed | Seconds left, 93 visits per label |
|---|---:|---:|---:|---:|
| Restricted | 546,863,811 | 761,534,818 | 16,188,320–17,711,453 | 15,416,568–16,939,701 |
| Pure | 553,326,095 | 774,459,386 | 16,076,006–17,624,989 | 15,304,254–16,853,237 |

The remaining work includes generating guard
primes, CRT, restrictions, inverse, acquisition,
traffic, decoder, retries and any setup overrun.
For both sides even \(0\le u,t<2^{k-22}\)
fits inside the clip. On each complete block
of \(W_0\) parameters at least a fraction
\(\varphi(m)/m>.0324\) survives, by imposing
the stronger requirement of avoiding zero at
every assigned prime independently by CRT.
More than half the interval lies in complete
blocks. That leaves over \(2^{k-28}\) terms
per input. At 320 decimal GB/s just one bit
per term takes over \(2^{k-95}\) years.
Neither the cycle reduction nor the linear
phase gives a priced production reader. The
[direct projection](prime_near_precision.md)
remains 139,017–159,354 years for 50%.

Run the [replay](prime_norm_half_lottery_linear.py)
with the [single-thread command](prime_norm_half_mix.md).
Five trials including the initial supply stop,
the missing-alias stop and its diagnostic repeat
used **3.08 M4 CPU seconds**, 3.58 summed wall
and 71,680,000 bytes peak RSS. Signed-offset
coverage agreed with a second count by absolute
differences at both depths. All 1,000 restricted
core incidences passed, 54 panels deleting first
coordinates and 196 second. One represented
upper and one lower alias were removed. All
747 complete moment comparisons agreed. Wrong
coordinate, omitted protection and premature
phase reduction changed 507, 3 and 663 answers.
The pure tests passed 48 labels and 36 moments.
All seven physical field decoder tests passed,
including the first address beyond the row alone
and paired with zero. The controls use miniature
norm counts and full-degree field arithmetic.
No full-size primality test, accelerator or cloud
work was performed.
