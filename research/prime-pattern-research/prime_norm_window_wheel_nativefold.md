# A transform for squares on the reciprocal prime line

## Protocol · December 20, 2026

On the [direct family](prime_norm_window_reciprocal.md)
write \(L=2^r,\ r=166096404,\ N=L^2+uL+1\) and
\(u=3+6x\). Target the 332,192,807 modular squares
per path. Test the following proposals from the
prime-researcher agent against exact arithmetic before
assigning any price. Separate the actual long-origin
family from a compact panel \(x=i,\ 0\le i<2^{27}\).

1. Center the square by dividing by \(L\) modulo \(N\).
   Ask whether two local folded values per site modulo
   \((2^{31}-1)(2^{61}-1)\), even with their parities,
   determine both exact signed values. At 9M and 10M
   weighted digits prove or refute the complementary-pair
   count at site \(n/2-1\) where \(2n\) is the width and
   M denotes \(2^{20}\). Check the bound exhaustively
   on short intervals of coefficients. Require an
   explicit collision for an admissible large \(u\).
   Bound possible ordinary binary cyclic embeddings
   separately. Limit conclusions to the specified decoders.
2. For the compact case use \(n=5\cdot2^{20}\) and
   primes just below \(2^{61}\), minus one modulo
   \(5\cdot2^{31}\). Prove their primality and root
   orders independently of library probable-prime checks.
   Require two distinct split roots in each of two fields,
   explicit twists, a proof of spectral storage by
   conjugate pairing including fixed frequencies, signed
   CRT recovery, and bounded carries back to valid inputs.
   Examine the harder range through \(u<2^{32}\).
   Include arbitrary inputs at and beyond balanced-digit
   endpoints, top carry, fused multiplication by 3 or 6,
   all proof comparisons and a two-scan carry bound.
3. Use \(n=10,20,40\) and \(r=\lfloor166096404n/(5\cdot
   2^{20})\rfloor\). Compare explicit small transforms to
   ordinary integer squares and a schoolbook weighted
   convolution. Test both signs, shortened fields, packed
   reconstruction, absent twists, missing top correction,
   and the decision about the final residue. Replay
   complete toy Euler powers with both bases. Verify
   parallel carry grouping separately. Include failed
   controls. Use no fitted data, new prime labels or
   target powers.
4. On the first and last 8,192 compact positions measure
   the available split fields among the first eight such
   primes, before and after a wheel through \(2^{14}\).
   Check the sieve against independent modular evaluation.
   Reprice the .50 threshold conditionally at final depth
   only, charging sieve generation, replay, setup, transfer,
   75 reserve days, execution and any supply requirement.
   Reject transferring the original long-origin variance
   guarantee without proof. Compare spectral width and
   price limits with a zero-padded square and with the
   historical 9M Mersenne rate. Require a complete lower
   price at matched odds before crediting an improvement.
   No target transforms, GPU or cloud. Aim under three
   CPU seconds on one M4 thread.

### First control

The proposed three-digit carry grouping with a second
incoming bound of \(2^{94}\) failed its range assertion
before timing the transforms. The physical minimum is
95 bits per triple, but rounding \(r\) down on the
10-site miniature gives 94. Keep the original inputs
and tighten the two carry bounds to \(2^{91},2^{93}\)
using the actual coefficient limits. Verify both
algebraic inequalities before repeating. For the wheel
test compare a direct primorial evaluation every 257th
position and the final one in both panels.

## Result

For compact \(u\) a square with the same number of spectral
values per field as input digits is possible. Two 61-bit
fields suffice with exact worst-case bounds and two
carry passes. This uses **33.70% less spectral data** than
a zero-padded 20M square in the 31- and 61-bit fields,
but **47.34% more** than the 9M Mersenne reference. On
the original 2,048-bit-origin panel a local recovery
obstruction applies even if the parity of each folded
value is free. There is no demonstrated reduction to the
[direct .50 calendar](prime_norm_window_queueprice.md).

### Local coefficient recovery

Use \(2n\) digits at \(e_j=\lceil jr/n\rceil\), so
\(e_{j+n}=e_j+r\). At each site \(0\le i<n\) let
\(C_b\) be raw square coefficient \(i+bn\) for \(0\le b<4\).
The weight of a term from \(j,k\) is
\(2^{e_j+e_k-e_{j+k}}\in\{1,2\}\). Represent the residue
\(x\) by \(xL\bmod N\). After squaring divide by \(L\)
to maintain that scale. Since \(L^{-1}=-u-L\) and
\(L^2=-1-uL\) modulo \(N\), the required pair at a site is
\[
 A=C_1-uC_0-C_3,\qquad B=C_2-C_0-uC_3 .
\]

The following count was suggested by the prime-researcher
agent. At \(i=n/2-1\), the unordered complementary pairs
of positions in the first half have no fixed point.
There are \(n/4\) pairs of sum \(i\) and \(n/4\) of sum
\(i+n\). Split the first set equally between blocks zero
and one and the second between two and three by lifting
zero, one or both indices by \(n\). There is just one
active lift per position. No cross pair can contribute
at this site.

Put \(D=2^{\lfloor r/n\rfloor-1}-1\),
\(m=(n/8-1)\lfloor D/2\rfloor D\). With weight \(w\)
assign the two digits \((2/w)x,y\) for
\(0\le x\le\lfloor D/2\rfloor,\ 0\le y\le D\).
An unordered pair contributes \(4xy\). In each group
use all but one pair with \(x=\lfloor D/2\rfloor\)
and use the last pair for the remainder. Thus each
\(C_j/4\) independently covers \([0,m]\). All inputs
are legal positive or zero digits.

Let \(C_0/4,C_3/4\) vary over the full range, and
\(C_1/4,C_2/4\) over \([0,\min(m,u-2)]\). For two
such inputs let \(H=\max(|\Delta C_0|,|\Delta C_3|)/4\).
If \(H>0\), the larger change in the two linear forms
\(uC_0+C_3,C_0+uC_3\) is at least \(4(u-1)H\).
The other two digits cannot cancel it. At \(H=0\)
they are read directly. Hence all images are distinct
and have fixed even parity. Two local residues each
modulo \(Q\) can determine the exact pair only if
\[
 Q\ge(m+1)\min(m+1,u-1).
\]

| Words | Bits required per pair at \(u\ge m+2\) | Maximum \(u\) allowed by this bound at \(Q=(2^{31}-1)(2^{61}-1)\) | Count \(u=3\bmod6\) through this maximum |
|---|---:|---:|---:|
| 9M | 345 | 57 | 10 |
| 10M | 314 | 13,108 | 2,185 |

For example \(u=3Q\) is a valid long-origin multiplier.
Setting \((C_0,C_1,C_2,C_3)=(4,0,4,0)\) gives
\((-4u,0)\), identical to zero modulo \(2Q\) at that site.
These observations only rule out local decoding of both
exact coefficients from those two residues and parities.
Other sites, extra records and different representations
may convey more information.

An ordinary binary cyclic or negacyclic embedding also
has a constraint. Suppose \(N\mid2^m\pm1\) with
\(m=kr+s,\ 0\le s<r\). For \(k=0\) the integer is too
small. For \(k\ge1\), multiplication by \(2^{r-s}\)
would give \(L^{k+1}=\pm2^{r-s}\bmod N\). Set
\(a_0=0,\ a_1=1,\ a_{j+1}=u a_j-a_{j-1}\). Then
\(L^{k+1}=(-1)^k(a_{k+1}L+a_k)\bmod N\). For
\(u\ge3\) these positive terms increase and
\(a_{k+1}\le u^k\). If \(u^k<L\) the magnitude is
strictly between \(L\) and \(L^2\), and its distance
from \(N\) also exceeds \(L\). This is impossible.
Even for \(u<2^{2078}\) one needs \(k\ge79931\).
The quadratic transform below uses a different relation.

### Two split roots

Take \(n=5\cdot2^{20}\) and \(P=5\cdot2^{31}\). Search
downward for \(p=jP-1<2^{61}\) and a pair \(\rho\)
representing a norm-one element modulo \(p\) with
\(\rho^{P/2}=-1,\ \rho^{P/5}\ne1\) in the ring with
\(\mathrm i^2=-1\). The first equality forces the order
modulo every prime divisor \(q\) of \(p\) to be divisible
by \(2^{31}\). The norm-one group has size \(q-1\)
when minus one splits and \(q+1\) otherwise. Thus
\(q\ge2^{31}-1>\sqrt p\), proving primality. The other
check gives order exactly \(P\). The code prints all
eight certificates. The first two primes are
2,305,842,989,886,341,119 and 2,305,842,861,037,322,239.

Choose two fields where \(t^2+ut+1=0\) has two distinct
roots in the prime field. For each root put
\(\eta=\rho^{P/(2n)},\ \zeta=\eta^2,\ y=t2^{-r}\).
Choose \(\epsilon=0,1\) so \((-1)^\epsilon y\) is a
square. Since \(n\) is coprime to \((p-1)/2\), take
\[
 h=\eta^\epsilon \left((-1)^\epsilon y\right)^{
 n^{-1}\bmod((p-1)/2)} .
\]
Thus \(h^n=y\). Transform the length-\(n\) vector
\((x_j+t x_{j+n})2^{e_j}h^j\) using the positive
powers of \(\zeta\). Square pointwise, invert and
divide term \(i\) by \(t2^{e_i}h^i\). A wrap of \(n\)
contributes \(t2^{-r}\) exactly as required by the
weight. The output is \(A+tB\), since the division by
\(t\) centers the square. Interpolate at the two roots
and combine both prime fields by signed CRT.

Frobenius takes \(h\) to \(h\zeta^{-\epsilon}\)
and \(\zeta\) to its inverse. Frequency \(k\) pairs
with \(-\epsilon-k\bmod n\). Fixed points contribute
one base-field word each and conjugate pairs contribute
two. Each field therefore needs \(2n\) base-field
spectral values for the two roots. Transform scratch,
weight tables, layout changes, prime-specific reduction
and interpolation require their own resources.

### Exact normalization

Let \(b_j=2^{e_{j+1}-e_j}\). Store balanced digits
\(-b_j/2\le d_j<b_j/2\) and a top trit \(c\) at
\(L^2\). Before input replace \(d_0,d_n\) by
\(d_0-c,d_n-cu\). This uses the defining relation
and handles the \(N-L^2\) excess states. In particular
any centered residue has a balanced expansion with
top in \(\{-1,0,1\}\), by the bound on balanced sums
below. Put \(D=2^{31}\). At most four ordered terms
per raw site involve either adjusted index. For
\(3\le u<2^{32}\) the bounds are
\[
 C=4nD^2+8(D+u)^2<2^{87},\qquad
 \max(|A|,|B|)\le(u+2)C<2^{119}.
\]
Both fields exceed \(2^{60}\), so the signed CRT lift
is unique. After recovery multiply by 1, 3 or 6 to
fuse a binary proof step. The actual upper bound
\(6(u+2)C\) is below \(2^{121}\).

Run a centered carry pass on the concatenation of the
two recovered blocks. At each coefficient \(z\) and
incoming carry \(a\), emit
\(a'=\lfloor(z+a+b_j/2)/b_j\rfloor\) and digit
\(z+a-b_j a'\). Since \(b_j\ge2^{31}\), the first
carry stays within \(2^{91}\). Substitute the outgoing
carry by subtracting it at zero and \(u\) times it at
\(n\). Run a second pass with carry bound \(2^{93}\).
The two inductive inequalities use, respectively,
\(6(u+2)C+2^{91}+D<2^{91}D\) and
\(2^{91}u+2^{93}+2D<2^{93}D\).
Signed 128-bit arithmetic suffices.

Any balanced sum has magnitude at most
\(L^2/(2(1-2^{-31}))<.501L^2\) by geometric summation
from the top digit. After substituting the first carry
the represented integer \(Y\) has magnitude below
\(.51L^2\), as the adjustment is at most
\(2^{91}(1+uL)\). Subtracting the second balanced sum
leaves an integer multiple of \(L^2\) of magnitude below
\(2L^2\). Save that trit. Start the proof at \(3L\) or
\(6L\). At the end, the only representative congruent
to \(-L\) in this interval is \(-L\), whose unique code
is a single minus one at \(n\) and top zero. The
[deterministic proof](prime_norm_window_reciprocal.md)
applies since \(u=3\bmod6\) and \(u^2<L\).

For a parallel version, in each consecutive triple start
the local pass with carry \(-K\) at the relevant bound.
Pack the three unsigned digits \(d_j+b_j/2\) into \(z\)
in their actual radices, with product \(E\). The local
outgoing carry is \(q\). For true incoming \(a\) the
adjusted packed digits are \((z+a+K)\bmod E\) and the
outgoing carry is \(q+[z+a+K\ge E]\), because \(2K\le E\).
Thus only a single threshold bit propagates between
groups after including the previous local \(q\). Each
threshold is monotone in the preceding bit, so ordinary
binary prefix composition works. Process up to two
terminal digits directly. At physical size the triples
have at least 95 bits and the smallest pilot has 94.

### Checks, supply and calendar

The [replay](prime_norm_window_wheel_nativefold.py)
checked 91 injective boxes, four explicit collisions
and 11,433 forbidden short embedding cases. It verified
all eight norm-one certificates and 16 physical order
and twist pairs. On \(n=10,20,40\) and \(u=3,2^{32}-1\),
5,880 recovered sites matched both the packed and full
transforms and a direct weighted square. Of 126 inputs,
102 exceeded a single centered field, omitting the twist
gave 90 failures and dropping the incoming trit changed
84 residues. All 378 scaled outputs matched integer
arithmetic and both triple-scan controls. None emitted
a nonzero second trit. Two deliberate boundary probes
produced both signs. Two full miniature Euler chains
matched ordinary powers at all 1,262 steps, with separate
planted checks for the final comparison.

| Sample | Raw | At least two fields | After wheel | After wheel with two fields |
|---|---:|---:|---:|---:|
| First | 8,192 | 7,907 | 1,409 | 1,364 |
| Last | 8,192 | 7,905 | 1,426 | 1,380 |

The wheel used primes from 5 through \(2^{14}\) and
66 independent primorial checks. The 96.79% retention
on wheel survivors is descriptive. The two endpoint
samples are deterministic, have no prime labels and
do not give confidence bounds for the final list.
All \(2^{27}\) compact labels are distinct and have
exactly 100 million digits. The full 2,048-bit random
origin and its variance bound have been lost.

For a conditional comparison, sieve this panel from
scratch through \(B=1448\cdot2^{57}\), select the first
two available fields per eligible candidate and require
at least 1,926,362 such survivors. Assume each eligible
final survivor independently has prime probability
\(e^\gamma\log_2(B)/332192809\), about one in 2,763,159.
The .50 probability after .002002 execution loss crosses
from .499999931299 to .500000111527. This is conditional
on sufficient supply and on that prime model *after*
the field selection. A field failure gives no evidence of
compositeness. The candidate count at final depth is unknown.

Compare the same chosen positions on a T4 and M4 thread,
starting tests after the last publication. Use the
[ordinary-stride calendar](prime_norm_window_reciprocal.md)
with 2,219 bands, the TF58 stream switch, .6 and .8
microseconds per narrow and wide public prime, .001 s
per raw position including field selection, 2,201,000 s
for setup and handoffs, prior bitmap and transfer charges.
This projects 4,629,348,849,242 CPU seconds or 146,695.21
years before the first power. The serial plan intentionally
prices an observed final list without a nested-law assumption.
Reserve 75 days and one independent base-six replay.
Each primary and replay includes a one-second handoff and
at most 30 products at .002 or .003 seconds respectively,
even if the product is fused. Square prices must include
all normalization, layout, setup amortization, checking and
storage costs. As a sensitivity only, scale the historical
.0066899224 seconds by packed spectral bits per square.

| Price assumption | Packed bits | Days per primary | Power budget in years with reserve | Serial .50 years |
|---|---:|---:|---:|---:|
| 9M Mersenne price reference | 868,220,928 | 25.72 | 135,658.29 | 282,353.50 |
| Two 61-bit fields at 10M | 1,279,262,720 | 37.90 | 199,882.86 | 346,578.07 |
| Linear 31/61 at 20M | 1,929,379,840 | 57.16 | 301,462.53 | 448,157.74 |

The compact plan could spend up to 1.508× as much per
spectral bit as the linear alternative before losing the
square advantage. Equal price per bit would save 22.67%
(1.293×) on that matched serial calendar. Actual arithmetic
throughput, frame traffic and final supply are unknown.
Even eliminating all GPU work in that schedule would cost
more than the prior overlapping calendar. The next test
is whether smaller fields and a narrower transform can
reduce the price with enough compact candidates left.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_wheel_nativefold.py
~~~

Including the failed initial triple check, two passes
used 1.73 CPU and 1.77 wall seconds on one low-priority
M4 thread, peak 21,757,952 bytes. No production powers,
GPU, cloud or training.
