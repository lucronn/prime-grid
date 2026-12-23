# Removing unwanted positions from a complete signed cell

## Protocol · 2026-12-19

The [two-depth reconstruction](quadratic_line_radius_strip_singular_grid_bandmask.md)
asks for restricted counts and has one target per component on
the short scan. Try to obtain an actual **four-position XOR**
from a single **unrestricted raw** signed color at depth
\(k-6\), then recover its children by the next two depths.
Fix \(k=166096402,\ W=4096,\ d=k-W,\ w=1+b2^{d-1}\).
Use positive \(w/2^k<1/128\), \(b=9\bmod18\). Signed
representatives in this cell have step \(9\cdot2^{k-7}\).
Keep offsets 0 through 3. Force an odd valuation of exactly
one at a prescribed prime \(q=17,23\bmod24\) for every
other offset. Compare with merely forcing divisibility.
Check that no target is struck by any assigned prime,
the four target prefixes have ordinary sparse certificates
and all four can simultaneously pass TF45 at more than
\(2^{2000}\) choices of the free start. Reject the width if
the CRT multiplier leaves fewer than 2040 free input bits.

Check complete small analogues at depth \(k-4\) with two
targets and \(k-5\) with three, using exact labels at
manageable bit sizes. Cross-check modular witnesses against
direct integer valuations, exact cell membership, signed
tags and full child partitions. Reserve the larger offset
range and target exponents for the final replay. Count
case failures if one does not control the valuation modulo
\(q^2\). No prime ranking or primality test of a giant
integer. Price the parity queries, sparse proof and the
obstruction to scaling a distinct-prime assignment.

## A four-target mask without a population restriction

Use \(H=2k+3,\ s=k-6,\ A=2^H\). In the raw signed
color of \(w\) at depth \(s\), choose each signed
representative \(x\) to be one modulo four. Agreement of
squares gives \(x=w\bmod2^{s-1}\), and agreement of tags
gives \(x=w\bmod9\). Exactly the following representatives
satisfy \(x^2<A\) for \(0<w/2^k<1/128\):
\[
       x_j=w+j\,9\cdot2^{k-7},\qquad -40\le j\le40.
\]
In fact \(361/128<\sqrt8<368/128\). Normalization makes
their absolute values distinct. All have tag one. For
\(j=0,1,2,3\),
\[
        x_j=1+b_j2^{d-1},\qquad b_j=b+9j2^{W-6}.
\]
These four odd positive prefixes are below \(2^W\), so
each has the [sparse proof](quadratic_line_radius_strip_singular_grid_sparseproof.md)
and the right digit length. All 81 labels have square
coordinate one through \(d\), so none is inherited
from a proper order.

Write \(N_j=A-x_j^2\). For each of the 77 other
indices choose a distinct prime \(q>81\) with
\(q=17,23\bmod24\), imposing \(N_j=q\bmod q^2\).
Then \(v_q(N_j)=1\), and \(N_j/q=2\bmod3\) since
\(N_j=7\bmod24\). The cofactor is a nonsquare.
The factorization formula for \(\tau\) proves
\(\tau(N_j)/2=0\bmod2\). This removes all 77 terms
from the ordinary parity **before** imposing a digit
cutoff or a sieve on the cell.

### Building the progression

There are two roots of \(A\bmod q\), since \(2\)
is a square there. Substitute either into \(x_j\)
and keep a sign for which no \(N_i,\ i=0,1,2,3\)
vanishes. Skip a prime if neither sign works. Solving
for \(b\bmod q\) is linear. At a root \(r\) the
derivative \(-2r2^{d-1}\) is a unit, so there is
a unique next digit giving the desired \(q\bmod q^2\).
Another digit gives zero modulo \(q^2\). Controlling
only \(q\mid N_j\) would allow this latter outcome.

Combine the resulting classes with \(b=9\bmod18\).
The [replay](quadratic_line_radius_strip_singular_grid_isolate.py) takes primes
in increasing order and the smaller positive root
first. The resulting \(b=b_0+Mu\) has
\(M=18\prod q^2\) of bit length 1,497, primes
89 through 2,153 and \(0<b_0<M\). Every choice
\(0\le u<2^{2040}\) satisfies the small-prefix bound
with 552 bits to spare in \(b<2^{W-7}\). All unwanted
labels stay unmarked for every choice. The unrestricted
raw answer therefore equals
\[
                f(N_0)+f(N_1)+f(N_2)+f(N_3)
                \quad\text{in }\mathbb F_2.
\]
At depth \(s+1\) choose either half by \(j\bmod2\).
At depth \(s+2\) the four targets have distinct indices
modulo four. Hence a known odd answer takes at most
two further raw readings to locate an ordinary mark.

### Simultaneous screening

At the assigned primes the target labels avoid every
strike by construction. At every other prime above
three, \(u\) still moves \(w\) invertibly. At seven,
write \(v=w/2^k\). The four shifts \(9j/128\) exclude
six residues by \(v+9j/128=\pm1\bmod7\), leaving
\(v=2\bmod7\). For other split primes through
\(2^{45}\) allow eight roots and use the
[order-41 bound](quadratic_line_radius_strip_singular_grid_bandmask.md). The only
change is the factor at seven, now \(1/7\), so the
density lower bound before rounding is
\[
 \tfrac17(4/11)^{13}
   -\left(4(2.77-2/7)\right)^{42}/42!
       >2.7715\cdot10^{-7}.
\]
Subtracting \(2^{1972}\) for all endpoint errors
still proves **over \(2^{2018}\)** choices with all
four targets surviving TF45. Different choices have
different small \(w\) in an interval narrower than
the step, so the complete cells are disjoint.
This is global supply. Selecting a survivor, obtaining
a raw parity, and eliminating prime times square
impostors each require additional work.

### Controls, burden and scale

For \((W,k-s)=(512,4),(1024,5)\), the smaller cells
had respectively 21 and 41 labels, with two and three
targets. The CRT strides had 283 and 657 bits. Four
choices of \(u\) per case checked all 248 integer
labels, both child depths, the exact geometric endpoints
and every prescribed witness. Across the three cases
all 134 forced digits admitted an alternative lift with
valuation at least two. At the large height all checks
use small modular powers. The two proof paths at
\(W=4096\) cost 25.7238–29.5695 projected T4-days
each, 51.4476–59.1391 together. The larger CRT stride
changes root calculation and the group sieve, so the
short-scan root price and prime odds cannot simply be
imported. No improvement to discovery probability is
inferred.

One raw cell of depth \(k-a\) can include at most
\(1+\lfloor2^a/9\rfloor\) positive sparse addresses,
from their interval of length \(2^{k-1}\). To contain
\(2^{21}\) of them requires \(a\ge25\). At \(a=25\)
the unrestricted signed cell has at least
\(\lfloor4\sqrt8\,2^{25}/9\rfloor=42180562\) positions,
so leaving only \(2^{21}\) requires removing at least
40,083,410 others. Even eight bits per distinct prime
square exceed the prefix budget \(W\le55365465\) from
\(k-W\ge2W+7\). This rules out extending this **one
assigned prime per unwanted position** construction
with a full free CRT period to such a group. Reuse of
witnesses or cancellation of their summed contributions
would need another argument.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_isolate.py
~~~

One M4 run used .04 CPU, .06 wall seconds and
16,367,616 bytes peak RSS. No target powers or cloud.

### Independent arithmetic

A [second implementation](quadratic_line_radius_strip_singular_grid_isolate_check.py)
scaled out \(2^{d-1}\), enumerated the possible second
digits directly and checked both endpoints of the free
interval. It reproduced all 77 prime witnesses and
the 1,497-bit modulus. The origin modulo \(10^{12}\)
is 34,933,677,945. The allowed class modulo seven
is \(u=3\), giving normalized residue two. It verified
every pair of offsets against each target at the child
precisions and the same \(2^{2018}\) supply conclusion.

An alternative count through \(2^{16}\) gives a
mass below 5.3 above seven and an extra negative
log below one there. With the [Mertens product bounds](https://doi.org/10.1215/ijm/1255631807),
charging all remaining primes gives total mass below
\(5.3+8\log(.0507/.0175)<14\). Use order 49, leaving
density at least \(((4/11)^{15}-14^{50}/50!)/7\).
The prime count bound \(\pi(2^{45})<2^{41}\) gives
rounding cost below \(2^{1950}\) by the binomial
estimate in the replay. Even this alternative proves
more than \(2^{2014}\) choices.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_isolate_check.py
~~~

The independent run used .04 M4 CPU, .05 wall
seconds and 17,154,048 bytes peak RSS.
