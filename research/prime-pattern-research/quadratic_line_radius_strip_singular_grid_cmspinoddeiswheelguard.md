# Keeping just the true lift in the primitive Fourier layer

## Protocol · 2026-12-19

The usual high window forces a separate coarser
count because one [signed block](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelgalois.md)
may come from the opposite lift. Seek a replacement
window with a short formula that is uniform across
all slots of a sampled start. Require every true
integer contribution, including all multiplicities
and descendants. Test a dilation by one odd CRT
constant protecting the opposite address and then
both quarter addresses. Try clearing the first
five possible correction levels of the [univariate
moment](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelmoment.md)
with one common dilation. Separately try a finite
binary recurrence for the allowed offsets that
kills every off-target univariate contribution.
Charge the cost of representing and applying the
new window.

Compare an odd accumulator modulo \(2^{48}-1\)
with a substantially shorter signed accumulator.
Try one independent random linear sign per block
using shared binary seed bits across rows. Demand
an overflow bound within the .002 joint loss
including any certificate failures. Account for
the number of output channels, how their weights
are computed and the cost if they have to be
acquired separately.

For the CRT test, solve locally on the actual
wheel at two sample unit targets and at both
signs, checking all directed index obstructions.
Use the \(17\cdot23\) miniature wheel with \(q=2\)
at four heights and two starts per height to
test an opposite-lift guard. Choose a short
representative or enlarge the toy shape to fit
it, and check the alias displacement bound.
Test the binary recurrence through twelve bits
and all addresses of all 2,960 miniature trees,
including an incorrect endpoint and both signs.
Compare exact Fourier inversion on small graphs
with odd modular arithmetic including negative
counts, deliberate wrap and early parity. Test
all 386-draw budgets with outward rounding.
Use tiny local single-process experiments only.

### Accumulator and sketch controls before the runs

Compare the 48-bit method with widths 34 and
36 for positive weights, and with 18 and 23 bits
for random signs constant on each contributing
block. Include the signed reconstruction of an
individual locator bit. Check seed reuse across
a full schedule by a joint bound. On finite
binary tags check all linear sign seeds for an
orthogonality identity, all supports through
13 on a small set of distinct field tags, and
several higher-cardinality examples. Use the
degree-three projected locator only with a
separate error charge. Test repeated copies
of a genuinely even slot. Price the extra signs
and channel widths before any compute projection.

### Further tests registered after the first controls

Use a union bound for 19 possible scalar outputs per
row, including an ideal adaptive path, at 20 signed
bits. Then try independent signs at the leaves to
cover an entire tree at 18 signed bits. Check a
maximal inequality on every sign assignment for
short nonnegative leaf magnitudes and show why signs
cannot be identical across leaves. Decode a subset
by centering it at half the signed total. Check every
pair of integers in the certified range for small
words, including ties and a deliberately wrong
origin. Price 20-bit deterministic and 22-bit
projected vectors, and the capped hybrid separately.

Finally replace the long label seed by two elements
of a binary field of 64 bits. Test an explicit field
modulus by repeated squaring and a polynomial gcd,
and check the sign identity on small fields with
collisions. Bound the effect of bias for every row
size using just the first moment. Attempt to attach
all within-slot signs to the first quadratic factor
of the input, without locating a block. Charge seed,
sign evaluation, leaf table and all reads separately.

Two compact versions of the leaf signs will be checked
against the independent table. For the tree use one
Walsh sign from an 18-bit seed. For a vector use eight-wise
independence from the count and powers 1, 3, 5, 7 of the
slot tag, then price the eighth moment with constant 105.
Check linear independence on all small tag subsets and
eighth moments on short signed sums. Include the bias of
the first-factor seed in both budgets.

## Two ways to suppress the opposite address

Use the [whole-wheel distribution](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md)
with \(P=2^j=D/4,\ j=111490644,\ q=65536,\ R'=T'/q\).
In the physical mask take
\[
             x=x_0+iR'+4Cv,\qquad 0\le v<P ,
\]
where \(C\) is odd. The low remainder modulo \(P\) of
\((x-x_0)/4\) determines \(v\) uniquely. Impose the high
equality as well. Use the same padded slot indices
\(-2q\le i<2q\) and the same low bit restrictions on \(i\)
at descendants. Every true point still occurs at \(v=0\).
At nonzero \(v\) the graph discrepancy has valuation
\(v_2(v)\) by the [address identity](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelmoment.md).
Only \(v=P/2\) contributes with the wrong sign.

**Odd CRT dilation.** To remove one prescribed offset
\(v=Pn/2^b\) with \(n\) odd, assign two fresh primes
\(p>1024,\ p=17,23\bmod24\) dividing the wheel. For
each choose \(\rho^2=2\bmod p^2\) and either sign of
\(\rho\). Prescribe
\[
           C n D/2^b=-x_0-\rho y-2qR'\pmod {p^2}.
\]
The multiplier is a unit at \(p\). For a represented
point the [local anisotropic norm](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcode.md)
implies that divisibility of \(x+\rho y\) by \(p\)
forces divisibility by \(p^2\). Since \(p\) divides
\(R'\) exactly once this forces \(i=2q\bmod p\).
The pair product exceeds \(4q\), excluding all padded
slots. Combine the prescriptions with oddness by CRT.
One pair suffices for the opposite lift. Protecting
\(b=1\) and every odd numerator at \(b=2,4,6,8,10\)
uses 683 offsets and 1,366 primes. This also clears
the first five possible levels of the univariate
moment correction. The positive representative below
the CRT modulus uses at most 39,103 bits. In particular
\(4CP<2^{111529749}\ll R'\). The scale must be built
from each start, including the reductions of its large
coordinates, and applied to every address test.

**A binary mask without dilation.** Take \(C=1\)
and allow zero together with every \(v\ne0\) having
odd valuation below \(j-1\). Its generating polynomial is
\[
 F_1=F_2=1,\qquad
 F_j(X)=F_{j-2}(X^4)+X^2\prod_{a=2}^{j-1}(1+X^{2^a})
 \quad(j\ge3).
\]
The second term takes all \(v=2\bmod4\); the first
removes two low zeros recursively. The expression
has a linear number of formal gates with shared powers
and suffix products. The opposite endpoint is absent.
For even \(j\), every off-lift univariate correction
would need \(v_2(v)=j-2r\), hence is absent as well.
Every weight on the true inputs is preserved. The cost
of applying this filter to a large coefficient sum is
separate from writing its polynomial.

### Exact normalization in an odd word

For either guarded mask the [primitive identity](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelgalois.md)
alone gives the weighted true count
\[
                X=2^{1-T_j}\sum_{\text{charts},\alpha}B_\alpha,
                 \qquad T_j=167235963 .
\]
No coarser count is needed. Weights depending on a
physical point go into the input mask before taking
the trace. A sign constant on each complete block can
instead multiply its signed bins after grouping.
Reduce the integer bins modulo \(L_w=2^w-1\).
Multiplication by \(2^{(1-T_j)\bmod w}\) is a cyclic
rotation, identifying the all-ones word with zero.
Only the normalized integer needs a range guarantee.
Taking parity of a residue before range recovery
can change the answer.

Write \(N_r\) for the true raw count on row \(r\).
The [two-lift mean](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelgraph.md) gives
\(E=\sum_r\mathbb E N_r<386\cdot72322=27916292\).
With unsigned zero-one channels, Markov gives a single
overflow probability at most \(E/L_w\) for **all**
channels including adaptive submasks. A 34-bit word
gives less than .001624943 across the full schedule.
The [locator analysis](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelprobe.md) gives
a 127-channel deterministic mismatch debit
\(88\cdot.00370/(15\cdot14)\), and adds
\(88\cdot.00370/768\) for its randomized 26-channel
alternative. Including overflow gives less than
.001956712 at 36 unsigned bits for the former and
.001974534 at 48 bits for the latter.

## Signing the counts before recovering parity

Multiplication by either sign preserves integer parity.
A first idea is a random binary dot product on the
\(111490641\) [compatible label bits](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheeldecode.md).
Outside the simultaneous uniqueness exception
\(2^{-1490557}\) the occupied blocks are distinct
within each row. The expected square of a signed
sum for a prescribed submask is at most the row mass
by orthogonality. For \(c\) prescribed channels the
centered-residue risk is at most \(4cE/L_w^2\),
plus the exception once. This gives .001624955 for
18-bit roots only. Taking \(c=19\) covers the root and
all 18 queries on the ideal correct descent of *each*
row. Before the first decoding error this path agrees
with the actual one. Its choice is independent of
the sign seed. At 20 bits the bound already fits .002.
Charging 127 channels at 23 bits together with the
four-vector cap gives less than .001886008. This
method needs 13,936,331 seed bytes and a long dot
product on each label used.

### A 128-bit seed on just the first pair

There is a way to dispense with the block labels in
this signing step. Within one true slot, fixed \(x,y\)
and first pair \((u,v)\) determine the radius
\(c^2+w^2\) and projection \(w^2+2cw-c^2\) of the
second pair. The complex number \(z=(c+iw)^2\)
has known magnitude and known \(-\Re z+\Im z\).
Two choices would be reflections \(z'=-i\bar z\).
This would make \(-i\) a square in \(\mathbb Q(i)\),
impossible since its square roots have irrational
real part. The orientation \(c=1\bmod4\) chooses
the unique sign. Thus all first pairs within a
single slot are distinct, even at exceptional blocks.

Encode both signed entries with \(K/2+2\) bits each,
using \(|u|,|v|<\sqrt{2T}\). Pack the 166,490,650 bits
in 2,601,417 fixed 64-bit chunks as coefficients of
\(A_{u,v}\) over the binary field with modulus
\(X^{64}+X^4+X^3+X+1\). Choose independent uniform
64-bit \(a,b\) once. Attach the sign
\[
             (-1)^{b\cdot A_{u,v}(a)}
\]
to the first factor, where the dot is on binary
coefficients. The field test below checks
\(X^{2^{64}}=X\) and coprimality with \(X^{2^{32}}-X\).
For distinct inputs, averaging over \(b\) kills
the product of signs unless the two polynomial
values agree. The root bound gives bias at most
\(\varepsilon=2601416/2^{64}\). The sign is a linear
function of the input bits once \(a,b\) are fixed.
One can form it by Horner evaluation per first pair
or precompute a 166,490,650-bit dot mask by the dual
recurrence. Applying either to an implicit sum is
an outstanding cost.

Let \(a_i\) be the signed total within slot \(i\)
and \(V=\sum_i a_i^2\). Conditional on a row with
\(N\) points, \(\mathbb E V\le N+\varepsilon N^2\).
If an independent slot-sign scheme has conditional
failure at most \(rV\), the unconditional bound at
this fixed row is
\[
          \min(1,rN(1+\varepsilon N))\le(r+\varepsilon)N.
\]
Use the first expression when \(N\le1/r\), otherwise
bound by one. This needs only the first moment of \(N\).
The bias debit for all draws is below .000003937.
No bound on occupancy collisions is needed here.

### A maximal bound for the whole scalar tree

Multiply each slot by \((-1)^{s\cdot(i+2q)}\) for
an independent uniform 18-bit seed \(s\), shared
across rows. Keep the original index at every lift.
Write \(X_v\) for the signed sum at a tree node and
\(E_v\) for the event that some absolute sum at or
below it reaches \(H=2^{w-1}\). Then
\[
          \mathbb E[X_v^2\,1_{E_v}]\ge H^2\Pr(E_v).
\]
This is immediate at a leaf. At an internal node,
on the union of the two child events the cross
term has zero expectation. Flipping the seed bit of
the split reverses every sign in one child, fixes
the other and preserves both events. The squared
terms dominate the two child expectations restricted
to their respective events. Off that union a failure
must occur at the node itself. This proves the
inequality by induction. At the root orthogonality
gives \(\mathbb E X_{\rm root}^2=V\). The same proof
works with independent signs at every leaf, at a
cost of 262,144 random bits instead of 18.

Thus \(r=1/H^2\) protects every adaptive subquery of
the original tree at once. The **146-bit total seed**
permits an 18-bit centered word throughout, with
risk below .001628879 for all 386 draws. The unknown
integer is unique in \([1-H,H-1]\) modulo \(2H-1\).
This result uses a consistent sign on each input
across all descendants of its root.

### Short words for weighted vectors

For the [field tag](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelprobe.md) \(z=i+2q\)
take one independent 73-bit dot product on
\((1,z,z^3,z^5,z^7)\). Any subset of at most eight
distinct columns is linearly independent. A dependency
would annihilate powers zero through seven by squaring
and contradict the Vandermonde determinant. Thus the
slot signs are eight-wise independent, including at
zero. They also allow the preceding tree bit flips.

Read the signed total \(X\) first. For each of the
other \(c\) binary channels, lift its residue \(Y\)
nearest \(X/2\). This succeeds if \(|2Y-X|<L_w\).
For each such contrast the weights on the \(a_i\)
are fixed signs times the common slot signs. Its
eighth moment is at most \(105V^4\), by pairing
equal indices in the expansion and counting the
105 pairings. After a union bound over the contrasts
use \(\min(1,t^4)\le t\). Including the total gives
\[
                  r=H^{-2}+(105c)^{1/4}/L_w^2 .
\]
Take the slot seed independent of any checksum seed.
For the four-vector cap one can charge fewer than
280 effective rows. On correct paths a row reached
before the first failure has no earlier independently
retained singleton. The current row overflow event
is independent of those earlier retained successes
even with common seeds. Use the geometric multiplier
\((1-(1-a)^{386})/a<280,\ .001808<a<.001809\).
The cap itself costs less than .000134 in addition
to deterministic mismatch. The table locator uses
the separate five-bit checks with debit
\(88\cdot.00370/192\).

| Plan | Word bits | Simultaneous overflow upper | Total reader loss upper |
|---|---:|---:|---:|
| 19 prescribed path masks | 20 | .001933556 | .001933556 |
| Entire binary tree | 18 | .001628879 | .001628879 |
| 127 bits, deterministic locator | 20 | .000377928 | .001928405 |
| Count then at most four more vectors | 20 | .000274145 | .001958621 |
| 26 bits, projected locator | 22 | .000021647 | .001996081 |
| 23 bits, table locator | 20 | .000281701 | .001977535 |

Each row is a separate plan. The widths describe
the integer accumulators per channel. For example
127 channels at 20 bits take 318 packed bytes.
Use of an odd modulus shortens only accumulation.
Positions, exponents, slot extraction, masked summation
and any desired phase still require their own precision.

## Controls, costs and implications

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelguard.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsigns.py
~~~

The [guard and ring controls](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelguard.py)
checked 5,464 local equations in 2,732 guards for
two test unit pairs and both signs. At \(M=17\cdot23\)
with size \(M2^9,\ D=32,\ q=2\), one prime suffices.
The 16 signed tests on eight starts preserved all
36 true terms. Omitting the guard left an opposite
term four times. The recurrence kept 2,730 of 8,190
offsets through 12 bits. On the same 2,960 miniature
starts as the [decoder](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheeldecode.md), both
dilation signs preserved 237,920 tree answers.
Reintroducing the opposite endpoint changed 21,493
answers in one copy. All 576 ring tests passed, with
144 failures of early parity and nine sign-family
checks. In 32,768 odd subsets of sixteen selected
tags the locator accepted exactly the sixteen singletons.
The theorem guarantees rejection through size 13.
The observed size-15 rejections apply to this sample.

The [short-seed controls](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsigns.py) checked
820 oriented second pairs, 511 nonzero small-field
differences including 308 with roots, 6,656 maximal
inequalities and 5,151 half-total lifts. Identical
signs failed 243 tree cases. Centering at zero lost
620 subset lifts. There were 124 excluded ties.
All 12,910 nonempty subsets of at most eight of
fourteen tag columns passed, as did 243 exhaustive
eighth moments. The rational budget checks include
upward-rounded fourth roots. The two guard runs
including an incorrect multiplication in the first
sign control used 1.97 M4 CPU seconds, 2.05 wall
and 46,776,320 bytes peak RSS. The short-seed run
used .13 CPU seconds, .17 wall and 35,110,912 bytes.

The [schedule](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md) allows
15,612,801–17,612,443 T4 seconds after reserve,
setup, deterministic proof and independent replay.
At 404 calls the price is 38,646–43,595 seconds
per scalar including all input work and retries.
At 386 whole vectors it is 40,447–45,628 seconds
per vector. For lower cost each vector would need
to cost less than \(404/386\) scalar calls, or each
extra capped vector less than 4.5 scalar calls after
paying for 386 roots. Any further errors must fit
the remaining portion of .002. No evaluator for
the required weighted sums has met these prices.
