# Can small side channels replace an entire square field?

## Protocol · December 21, 2026

For the [signed octet square](gfn_skip_layers.md) keep the
radix C, length, signed wrap, [midpoint preconditioning](gfn_skip_slope.md)
and per-attempt arithmetic risk bound. Give ten fields their
largest available product under three word caps. Test both
the current uniform lift and a more general local decoder.
The latter may use arbitrary nonlinear functions of the
coefficient residues, preceding coefficient and integer
carry, input low bits, full draw table and a bounded side
alphabet. The primary question is how much extra information
a uniformly reliable first-square decoder must still retain.
The [earlier repacking test](gfn_packing_floor.md) required a
uniform guard under arbitrary integral carries. Here fix the
rounding rule and also test recovery without a centered guard.

Check exact binomial tail lower bounds independently by
fixed-point recurrence. Compare both physical shift-four
radices, verify the prime inventory twice, enumerate the
small low tags and signs, and calculate three adjacent
coefficients by direct signed convolution at shorter length
with physical radices. Include an input where losing the
wrap and unmasking the pads have visible effects. Require
a proof for every fixed incoming residue before any device
work. No selection, search or elapsed credit from this test.

## Result

For \(n=2^{21}\), \(C=(16D)^4\), use the [upper retained
endpoint](gfn_wave_quantile.txt) \(D=56032534376\). Let P be
the product of the largest ten distinct primes \(q=1\bmod 2^{19}\)
up to each cap. The [replay](gfn_skip_ten_check.py) grants the
wider arithmetic for free. No implementation of those wider
fields is assumed. The following counts are necessary side
alphabet sizes for the current local carry, with exact
coefficient residues and its parity supplied. A column
headed by b additionally supplies **all** signed input
digits modulo b. Each entry counts extra states, inclusive
of all side channels taken together.

| Field cap | \(P/C^2\) | b = 1 | b = 2 | b = 256 | b = 16384 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1,103,626,241 | .00000558656 | 217,173,064 | 108,586,532 | 848,333 | 13,256 |
| \(2^{31}-1\) | .00430371 | 281,908 | 140,954 | 1,102 | 18 |
| \(2^{32}-1\) | 4.70825 | 258 | 129 | 2 | 1 |

For example even the last cap with all input parities
requires at least eight additional binary bits. At the
[shift-four timing input](gfn_grid_t4.py) \(D=55826137939\),
the b = 2 counts are 105,427,646, 136,854 and 126. The
proof below needs b to divide \(C/2^{14}\).

For a redundant current output word let its alphabet size be
at most \(\min(2^{32},2\lfloor3q/4\rfloor+1)\), allowing
every signed representative under the [current bound](gfn_skip_root_lift.md)
or any 32-bit word at the widest cap. Replace P in the
state-counting formula by the product of these sizes.
At b = 2 the three new counts are **1,883,057, 2,445 and
119**. This includes any information hidden in the chosen
representatives. Count extra information in noncanonical
predecessor words or other inspected digits in the side
alphabet too. For example, a previous word in the same
three-quarter range with known residue has at most two
aliases. Granting ten such words at the first cap still
leaves at least \(\lceil1883057/1024\rceil=1839\) states.

### A separate bound for centered lifts

Take the [all-half input](gfn_packing_floor.md). The
[14-bit midpoint](gfn_skip_slope.md) floor independently
chooses each half sign uniformly. The incoming unit changes
each digit by at most one. At index \(n-1\) the square
has \(n/2\) disjoint pairs with no wrap. Dividing by
\(C^2\), its coefficient is a centered binomial of
\(n/2\) fair trials plus error of magnitude at most
\(n(C+1)/C^2<1\). Its absolute value therefore exceeds
3432 with probability above \(2\cdot10^{-11}\) on a single
square. For a centered lift of period \(2PA\) including
parity, covering this input at the required reliability
needs \(PA>3432C^2\). This requires at least 30, 20 or
10 additional bits respectively. Matching the current
eleven-field period including parity needs 30, 21 or
11 bits. Under the current cap, preserving the period by
adding one more ordinary field needs at least 1,053,818,881,
the original eleventh prime. At either wider cap the smallest
available field is 5,767,169. Those alternatives still
require a transform and wider arithmetic.

### A local decoder without a centered guard

Let \(t=n-1\), \(L=2^{14}\), \(T=C/L\), \(K=C^2/4\),
\(G=n/4\), \(W=2^{52}\). Consider a distribution on canonical
digits x fixed before the draw table. Write the signed input
as \(d_i=x_i-Cg_i+g_{i-1}\), negating the last incoming
carry at zero. Here \(g_i=\lfloor x_i/C+U_i+e_i\rfloor\)
with U on the midpoint grid and \(|e_i|\le.000026524\).
The [existing error bound](gfn_skip_root_lift.md) includes the
tail. Every chosen digit is either a multiple of T or small
enough that this error leaves its floor fixed. Thus g is
determined by x and U alone.

Use G pairs \(i=4j,\ k=t-i\). Put \(x_{i+2}=0\) and take
\(x_{i+1}\) independently uniform from 0 through W−1. Then
\(d_{i+2}=0,\ d_{i+1}=x_{i+1}+g_i\). Condition on all
\(1\le d_{i+1}<W\). This event has probability
\((1-1/W)^G\ge1-G/W\) for every other input and table.
Even after revealing all these pad outputs the other input
choices have their original law. Every \(x_k\) below is fixed
and \(d_k=x_k-Cg_k\), so reveal them too. The incoming term
at each i is fixed, including the wrap. All \(x_i\) are
multiples of b, so revealing \(d\bmod b\) is free under
this conditioning.

Outside \(j=1,\ldots,260\), take \(x_k=C/2\) and \(x_i\)
independently either zero or \(C/2\) with equal probabilities.
For the fixed table, after removing the known incoming terms,
the contribution to \(c_t/2=\sum_j d_i d_k\) is K times a
sum of independent signed fair bits. Each sign is fixed, so
this is a translate of a binomial with \(m=G-260=524028\)
trials scaled by K.

Use the first two reserved pairs for
\((x_i,x_k)=(uT,C/2),(vT,T)\) with independent uniform
\(0\le u,v<L/2\). Choose z independently, uniformly among
multiples of b from 0 through \(T^2-b\). Realize z by the
remaining 258 pairs as follows. Put \(w=\lceil T/(16b)\rceil\),
\(M=bw\) and divide \(z/b=M a+r\), \(0\le r<M\).
Use \((b(r\bmod w),1)\) and \((b\lfloor r/w\rfloor,w)\),
then split \(a<256w\) as a sum of 256 nonnegative \(a_j\le w\)
and take \((ba_j,M)\). Their ordinary products sum to z.
All these digits are at most M, with
\(M/C+.000026524<1/(2L)\), hence all these floors vanish.

The reserved sum after removing the known incoming terms
is a bijection modulo K onto the \(K/b\) multiples of b.
Indeed reducing modulo \(T^2\) recovers z. Divide the
remainder by \(T^2\). Modulo \(L/2\) it yields v because
the second multiplier is \(1-Lg_k\) and the first is
\(\pm L/2\). Once v is recovered its full term is known,
including the floor. Removing it and dividing by \(L/2\)
determines u modulo \(L/2\). Thus the exact coefficient
distribution consists of \(K/b\) disjoint translated
copies of the binomial with equal weights.

The preceding coefficient \(c_{t-1}\) uses only pairs
of positions 3 with 3 and 1 with 1 modulo four, since
all positions 2 vanish. The former sum F is divisible
by C. Each reserved marker pairs with a fixed half outside
the reserved range and both diagonal positions are halves.
The latter sum has magnitude at most \(GW^2\). Also
\(|c_{t-2}|\le2GCW\). At either multiplier \(a=1,3\),
the integer carry
\[
 z_{t-1}=\left\lfloor a c_{t-1}/C+a c_{t-2}/C^2+U_{t-1}+e\right\rfloor
       = aF/C
\]
is known, since \(.000026524+3G(W^2+2W)/C<1/(2L)\).
Consequently the preceding coefficient and carry supply
no new information. Even emitting the next digit correctly
requires distinguishing the possible \(c_t\) for a fixed
residue vector. Its value modulo C is \(a c_t+z_{t-1}\).
Equal outputs and equal coefficient residues force the
coefficient difference to be divisible by \(PC\), since
\(\gcd(3P,C)=1\). The difference is at most
\(2nC^2<PC\). A bounded signed output digit is itself
unique given its full field image.

### Counting and checks

With D side states, at most PD coefficient values can be
decoded correctly for fixed public data. Private random
coins can be fixed too. If \(PD\le4853 K/b\), even choosing
the most probable values leaves at least the binomial mass
strictly beyond radius 2426 in every copy together. The
unconditional failure probability is therefore at least
\((1-G/W)\cdot2.02700\cdot10^{-11}>2\cdot10^{-11}\).
Averaging gives a fixed input violating the uniform bound.
This also proves the formula for redundant observations by
counting their larger alphabet. It addresses local recovery
under the stated input law. A nonlocal algorithm, a different
packing or rounding scheme, or a test restricted to proved
reachable states could escape the argument. No measured
elapsed saving or change to campaign odds.

For \(2k\) fair trials the Wallis lower bound on the center
is \(1/\sqrt{\pi(k+1/2)}\). Replace \(\pi\) by \(22/7\),
round down to 64 fractional bits and multiply by successive
ratios \((k-j+1)/(k+j)\). Sum 512 masses on each side past
the radius. An independent recurrence starting at the
zero-trial distribution rounds down at every step to 128
bits and sums 4,096 terms per tail. Respectively the two
methods exceed 2.02444 and 2.02616 in units of \(10^{-11}\)
for the centered guard and 2.02700 and 2.02745 for the
side count. The Wallis upper bound \(1/\sqrt{\pi k}\)
also bounds one atom in each binomial. With no extra
information, average success is bounded by
\(G/W+bP/(K\sqrt{\pi k})\). For the three caps at b values
16384, 256 and 2 these ceilings are 404, 4,858 and 41,516
parts per million.

Both prime inventories agreed through the complete 32-bit
progression. All 64 sign cases and 491,520 small tag cases
passed. At length 4,096 with the two physical radices, 64
paired snapshots gave equal public data and different last
coefficients. All 64 wrong wraps and 64 unmasked pad controls
were detected. The final M4 replay took 1.16 CPU / 1.44
elapsed seconds, peak 19,972,096 bytes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 /opt/homebrew/bin/python3 -B -u gfn_skip_ten_check.py
~~~
