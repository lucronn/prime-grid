# Can the 907,461 survivors share the squaring stream?

The [two-power test](grid_affine_power_share.md#two-shared-powers-on-any-draw)
uses one stream of squares to evaluate all surviving positions. On the
first [lifted line](grid_affine_projection.py), writing a full residue
after each square would take **1,240 device-years** at 320 GB/s.
Even if a group can store any common rational representative at the
cost of its larger component, a tree that splits at arbitrary times
requires **over 24.80 device-years**. On four small lines, allowing
the cheapest regrouping after each square saved 2.61% in charged
bits over the best fixed partition.

For the [16 fresh draws](grid_affine_support.md#what-a-mark-measures)
with order 256, the probability that even one line containing a prime
can fit the split-only method into 24 device-years is below **8.497%**.
The same ceiling applies at one device-year to arbitrary regrouping
with at most 40 labels per group, or nine incoming and nine outgoing
groups per group. The bound grants free selection of the line.
[Exact checks and replay](grid_affine_prefix.py)

## The repeated calculation

Put \(N=332192810,\ L=2^{22},\ X=2^N\). Write a line as
\(n_i=n_0+iD,\ X<n_i<3X,\ 0\le i<L\). Strike every position with
a prime divisor through L. To get \(3^{(n_i-1)/2}\bmod n_i\), the
two-power calculation forms \(U=3^{(n_0-1)/2}\) and \(V=3^{D/2}\),
then distributes \(UV^i\) to the individual positions. Both powers
can use the same [radix buckets](grid_radial_order_tree.md#one-stream-for-several-powers).
With four-bit digits, U has at least N exponent bits and the stream
contains at least \(T=4\lfloor(N-1)/4\rfloor=332192808\) successive
squares. Charge the states \(3^{2^j}\) for \(1\le j\le T\).
The initial value, bucket products, distribution, reads and proof are
free in this calculation.

Every state partitions the positions into groups. A group stores a
reduced rational \(R=A/B\) agreeing with that state modulo each
member, with B invertible there. Charge \(h(R)=\log_2\max(|A|,|B|)\)
bits, written once at that state. The device-year budget is
\(8\cdot320\cdot10^9\cdot365\cdot86400\) bits. Each result assumes
the stream covers every screened position on the selected line. Earlier
elimination, selecting individual positions within a line, skipping
states, on-chip retention and direct evaluation of an aggregate can
change the cost.

## A 406-bit check for the entire line

Call a position active if its residues never equal \(1\) or \(-1\)
on this stream. For the first lifted line the replay found
\[
 n_0-1\equiv38384896,\quad D\equiv234349568\pmod {2^{28}}.
\]
Thus \(v_2(n_i-1)=8\) for every i. Some prime \(p\mid n_i\) has
\(v_2(p-1)\le8\), since a product of numbers equal to one modulo
512 would also be one modulo 512. If a state is \(\pm1\bmod n_i\),
the order of three modulo p is a power of two dividing \(p-1\).
Then \(p\mid3^{256}-1\). Reducing the product of all 907,461
survivors modulo this 406-bit integer gave gcd one. Every survivor
is active. The replay also checked that the start and stride are
coprime, so no two survivors share a prime divisor, as such a divisor
would divide their index difference below L.

The binary exponents of U and V contain 218,947,083 and 218,949,334
constant six-bit windows, respectively. The [earlier prefix argument](grid_axis_prefix.md#bound-for-one-path)
discounted long constant windows for left-to-right powering. The
activity check handles the pure right-to-left squaring stream directly.

## How fractions constrain group changes

Follow K pairwise coprime active positions. A reduced representative
has \(h\ge1\) because it is nonzero and differs from both units
\(\pm1\) as a rational. For consecutive groups G and H sharing m
positions, let R and Z represent their states. An exact rational
transition \(Z=R^2\) doubles h. Otherwise the cleared numerator of
\(R^2-Z\) is a nonzero multiple of all m labels, so
\[
              2h(R)+h(Z)\ge Nm-1\ge(N-1)m.                 \tag{1}
\]
The following table gives lower bounds in device-years using the
indicated K. Values are rounded down. Each row is a separate schedule
assumption.

| Group changes | First lift, K = 907,461 | Fresh threshold, K = 878,000 |
|---|---:|---:|
| Full-width writes | 1240.40026 | 1200.13029 |
| Splits only, arbitrary sizes and timing | 24.80794 | 24.00255 |
| Free changes with size capped at 41 / 40 respectively | 1.00845 | 1.00010 |
| Weighted overlap loss at most 1.91% on the tracked positions | 1.11635 | 1.08011 |
| Weighted degree at most 28 / 27 respectively | 1.00681 | 1.01021 |

### Bounding the degree of mixing

A group meets d groups at the next step and e at the previous one.
Its weighted degree is \(2d+e\). In each window of 44 states, if a
single position sees only exact transitions, its path costs at least
\(2^{44}-1\) bits. Otherwise each position encounters an inexact
edge. Sum (1) over the inexact group intersections within the window.
The right side is at least \(K(N-1)\) and no group height receives
weight above the degree cap F. The charge is therefore at least
\(\min(2^{44}-1,K(N-1)/F)\). There are 7,549,836 disjoint windows.
Groups of arbitrary size are allowed here, even if nine neighboring
groups all merge and the result splits nine ways on the next step.

### Bounding size and overlap loss

At each position and transition define
\[
 \delta(G,H)=1-\frac{|G\cap H|}{\max(|G|,|H|)} .
\]
The overlap loss in the table is the mean of this quantity over the
\(K(T-1)\) position-transitions. For that row and the split row,
let \(W_j=N|G_j|\) along a path, and \(k=48\), giving \(W_j<2^{k+1}\).
For the size cap, instead use \(W_j=N,\ k=28\) and zero loss, since
each transition still serves its individual position. Put \(y_j=h_j/W_j\).

Partition the path into maximal exact runs. For a run of r states
from s through t with an outgoing inexact edge, put
\(M=\max_{s\le j\le t+1}W_j\) and \(a=k/(k+2)\).
Exact doubling gives
\[
 \sum_{j=s}^t y_j-a y_s+a y_{t+1}
 \ge\frac{2(1-(1+a)2^{-r})h_t+a h_{t+1}}M .
\]
For \(1\le r\le k\), both \(1-(1+a)2^{-r}\) and a are at least
\(r/(k+2)\) by concavity and the endpoints. The final intersection
satisfies
\[
 \frac{N |G_t\cap G_{t+1}|}{M}
 \ \ge\ \prod_{j=s}^t (1-\delta_j)\ \ge\ 1-\sum_{j=s}^t\delta_j.
\]
Indeed, starting at a largest group, each step retains at least the
indicated fraction of its size, using the intersection itself for the
last step. For constant \(W_j=N\) the left side is at least one.
Equation (1) now gives a contribution of at least
\((1-1/N)r/(k+2)-\sum_{j=s}^t\delta_j\).

For \(r>k\), already \(\sum_{j=s}^t y_j-a y_s\ge
(2^r-1-a)/2^{k+1}\ge r/(k+2)\), by the first possible r and doubling.
A short final run without an outgoing edge loses at most one. Adding
runs cancels the a terms, leaving
\[
 \sum_{j=1}^T y_j\ge (1-1/N)T/(k+2)-1-\sum_{j<T}\delta_j.
\]
For splits only, the loss sum along each path is at most
\(\log K<14\) by telescoping log size ratios. With \(W_j=N|G_j|\),
summing over paths counts each height divided by N exactly once.
For the size cap J, the corresponding sum counts it at most J times.
These give the charges in the table.

## How often is a prime on an unusually cheap line?

Fix any allowed q and use the original independent uniform draws
of A and B. A line containing a prime must have coprime start and
stride because \(D<X\). Hence its survivors are pairwise coprime.
We bound the chance that such a line has fewer than 878,000 active
survivors. The argument uses only necessary conditions for this event.

Write \(n_i=1+256(a+bi)\), with a an affine function of A and b
a multiple of B, both with the same odd slope \(qW/2\) for
\(W=9699690\). Take the product P of primes from 23 through L.
The period \(2^{10}P\) has 6,048,093 bits and both draw lengths
exceed \(2^{221243867}\). Replacing A and B by independent uniform
residues modulo this period costs less than \(2^{-1000}\) in
probability per line by counting complete periods. The slope is a unit
modulo this period.

In that model let \(d=\min(v_2(a),v_2(b))\), capping the valuations
at ten. Charge \(d\ge5\) in full with probability \(4^{-5}\).
For each smaller d choose t as below. Positions with
\(v_2(n_i-1)>t\) form either an empty set or one index class of
fraction \(f=2^{7+d-t}\). Of the remaining survivors, every inactive
one must contain a prime divisor of \(3^{2^t}-1\), by the 406-bit
argument with t replacing eight. Each such prime exceeds \(2^{22}\).
On a prime-bearing line they are distinct across positions. Their
count is at most \(E=\lfloor\operatorname{bitlength}(3^{2^t}-1)/22\rfloor\).

Condition on the two-adic residues, the odd stride residues and the
absence of an odd screen prime dividing both start and stride.
The opposite event excludes any prime. The other screen primes each
strike one independent uniform index class. Let S count survivors
and H count survivors in the exceptional two-adic class. Then
\[
 \mu=E[S]\ge L\prod_{23\le p\le L}(1-1/p)>902940,\quad
 \operatorname{Var}(S)\le\mu .
\]
Products here are over primes. For a nonempty class, \(E[H]=f\mu\)
and \(\operatorname{Var}(H)\le f\mu\), since its step is a power
of two. For an empty class both are zero.

For completeness, the [fixed-stride variance argument](grid_affine_sanity.md#survivor-count-at-fixed-b)
uses the joint survival at gap u divided by the product of the two
marginal probabilities. Each striking prime p contributes
\(p(p-2)/(p-1)^2\cdot(1+[p\mid u]/(p-2))\).
Expand over squarefree products l. Among M consecutive indices at
most \(M^2/l\) ordered distinct pairs have gap divisible by l,
by the balanced sizes of residue classes. Thus in the upper bound one
can replace each indicator by \(1/p\). Each resulting factor is one,
so the second factorial moment is at most the squared mean.

Consequently \(S-H\) has mean at least \((1-f)\mu\) and variance
at most \(\mu(1+\sqrt f)^2\) by Cauchy–Schwarz. For a line to contain
a prime and have too few active survivors requires \(S-H<878000+E\).
Apply the one-sided variance inequality with
\(v=\mu(1+\sqrt f)^2\) and \(g=(1-f)\mu-878000-E>0\).
The upper bound \(v/(v+g^2)\) decreases with \(\mu\), so use 902940.

| d | t | f | E | Conditional upper, rounded up |
|---:|---:|---:|---:|---:|
| 0 | 15 | 1/256 | 2,360 | 0.002801 |
| 1 | 16 | 1/256 | 4,721 | 0.003646 |
| 2 | 16 | 1/128 | 4,721 | 0.006134 |
| 3 | 17 | 1/128 | 9,442 | 0.014781 |
| 4 | 17 | 1/64 | 9,442 | 0.371799 |

Weight the unrounded bounds by \(3/4^{d+1}\), add the tail and
period error, and multiply by 16. The result is below 0.08497.
Restrict any larger prime-bearing line to 878,000 active positions.
Dropping other members cannot increase the maximum group size or
degree, or destroy the split-only condition. The overlap loss condition
in the table refers to the restricted positions themselves.

## Reduced experiment

For even b take the first eight survivors of trial division through
127 at \(1+256(2^{b-8}+3)+3072i,\ 0\le i<128\). All 32 positions
passed the activity check. Every squaring agreed with direct powering,
and the recovered Euler residues matched individual Euler tests.
For every nonempty subset and state, use the [minimum fraction bit width](grid_parallel_regroup.md#optimization-experiment)
and optimize by all bipartitions. The numerical charges use the larger
component's integer bit length. The theoretical lower bounds used its
logarithm.

| b | Primes | Separate | One group | Best fixed | Best splits | Free regrouping |
|---:|---:|---:|---:|---:|---:|---:|
| 32 | 5 | 3,682 | 3,397 | 3,397 | 3,307 | 3,203 |
| 48 | 2 | 8,509 | 8,057 | 8,057 | 7,937 | 7,764 |
| 64 | 1 | 15,308 | 14,721 | 14,721 | 14,554 | 14,304 |
| 96 | 1 | 35,075 | 34,167 | 34,167 | 33,917 | 33,497 |

The unrestricted cost was 58,768 bits against 60,342 fixed.
This comparison measures storage and grants free conversion.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_prefix.py
~~~
