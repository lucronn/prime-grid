# Shift-one packed arithmetic and order certificate

## Protocol · December 21, 2026

For \(B=2xy,\ L=2^{23},\ N=B^L+1\) take odd x and y
coprime to three with prime factors at most 5,000. Keep
\(256\cdot3256033567\le B\le256\cdot3536515888\).
Use all distinct odd prime factors in the
[order proof](gfn_doubled_order.md). Test the proposed
five-chunk divider and two-position signed carry comparator.
A preliminary integer simulation on six base values found
no mismatches in 30,720 chunks or 750 local carry triples.
An inherited single-position rule failed on 200 triples.

* Prove a uniform correction bound, CRT and signed-limb ranges.
  Use the archived six-field columns. Challenge the low radix
  word and one-position comparison with explicit failures.
  Reproduce the preliminary controls. Add edge quotients,
  square and tripled-square tests in small negacyclic rings,
  positive and negative wrap carries and corrupt digits.
* Check the new side calculations independently against direct
  powers for one through nine components, including nonunits.
  For two smaller exponents use a fixed grid of pairwise products
  and check every decision against direct powers and FLINT.
  Require no false certificates and at least one inconclusive
  prime. Keep the full base-three miss allowance conditional.
* Bound mixed and plain steps and charge the terminal powers,
  three separate copies, check spans, recovery prices and
  independent replay using the [archived tariffs](gfn_doubled_order.py).
  Compare the shift change at equal maximum width. The winning
  plan still needs separate screening and supply calculations.
  No target power, device timing or newly labeled target.

## Full order certificate

Write \(D=xy,\ B=2D,\ M=N-1=B^L,\ F=2^L\).
The [symmetric grid](gfn_symmetric_grid.md) has
\(D<2^{39}\). Ten distinct odd primes at least five would
give \(D\ge5\cdot7\cdots37=1,236,789,689,135\), above
452,674,033,664. For every distinct prime \(r\mid D\)
take the smallest \(w_r=r^{e_r}\ge2^{37}\) and set
\(W=\prod w_r\). Then \(e_r\le16\) by comparison with
\(5^{16}\). Consequently \(W\mid D^L\) and
\[
 W<2^{37\cdot9}D<2^{372}.
\]
Factor the complete odd product against every prime from
five through 5,000 and require final cofactor one. The
[earlier factor routine](gfn_doubled_order.py) only had
to handle one small axis and can leave a composite cofactor
on this grid.

Compute \(H=3^{M/(2W)}\bmod N\) with the bit stream of
\(D^L/W\) and \(L-1\) final plain squares. Require exactly
\(H^W=-1\) and \(H^{W/w_r}\ne-1\) modulo N for all r.
The sign at a prime is forced by \(N\equiv5\bmod12\).
A sign failure proves compositeness. A sign pass with any
side failure leaves the candidate unresolved.

To see sufficiency, let O be the order of three and
\(I=M/O\). The full sign implies \(O\mid M\) and forces
the full two-part F at every prime divisor of N. For an odd
\(w_r\) the complementary power is a square root of one
exactly when it is minus one, since raising it to \(w_r\)
gives minus one. This condition is \(w_r\mid I\).
Every passed side limits \(v_r(I)\) to \(e_r-1\). Therefore
\[
 I\le\prod_r w_r/r<2^{333}<\min(F^2,\sqrt N).
\]
The order modulo each prime power dividing N equals that
modulo its underlying prime, since any extra prime factor
of the order from lifting would divide M and N. For
\(N=pq\), including a square, each order divides both
\(p-1\) and \(q-1\), yielding \(O\le\sqrt N-1\).
With at least three prime factors counted with multiplicity
the lcm of their predecessor orders is at most the product
of all the predecessors divided by \(F^2\). This gives
\(O<M/F^2\). Both cases contradict the index bound.

At a prime the uniform nonsquare model bounds the probability
of any failed side by \(9/2^{37}<6.549\cdot10^{-11}\).
Applying the \(10^{-10}\) first-prime allowance to fixed
three after earlier misses requires a separate modeling
assumption. The deterministic implication of a complete pass
uses no miss-rate assumption.

## Complementary powers and costs

Sort the components in decreasing order. At a node with
sublist S store \(H^{W/\prod S}\). Split into the first
\(\lfloor |S|/2\rfloor\) and remaining entries. Raise the
node value to the product of the opposite child to reach
each child. This uses no inversion and produces a side
at every leaf, even on a nonunit. Complete the full test
by raising the last leaf to its component.

For binary powering the square count is
\(\lfloor\log_2 e\rfloor\) for positive exponent e and
the product count is no larger. At each of the first three
tree levels the products of all exponents used divide W.
Each level thus costs at most 371 of each operation. For nine
components the two smallest occupy the only fourth-level
leaves and their product is at most \(W^{2/9}\). The final
power uses the smallest component, at most \(W^{1/9}\).
Allow 82 and 41 more operations of each kind respectively.
For eight or fewer components the last exponent is below
\(5000\cdot2^{37}\), with no fourth level. Thus the uniform
limit is **1,236 squares and 1,236 products**, with at most
\(2(9-1)+1=17\) powers. Charge 17 conversions, 17 comparisons
and ten seconds per independent copy. Require three separate
trees with immutable inputs and unanimous decisions. As in
the prior proof, the same conditional incident limits must
cover the longer terminal interval, and disagreements consume
recovery resources.

The [arithmetic driver](gfn_symmetric_carry.py) compared every
side and full power directly for 63 component-count and base
pairs modulo 77. These included zero and nonunits. The largest
observed separate costs were 1,154 squares and 576 products.
Independent FLINT factorizations of 416,795,486,393 and
452,669,259,245 agreed on W, of lengths 240 and 282 bits.
The physical component powers at a small modulus cost
(667,319) and (834,409) squares and products.

On all unordered pairs of distinct odd integers from 5 to
49 coprime to three, set \(w_r\) to the least r-power at
least four, so \(w_r=r\) and the index ceiling is one.
Check every sign and side by direct powers, and compare
the acceptance result with FLINT primality. Among 120 pairs
at each exponent 4 and 8, respectively, there were 26 and
8 prime occurrences, 21 and 6 certificates, and 5 and 2
inconclusive primes. Every accepted integer was prime.
Repeated products in these arithmetic controls provide
no independent evidence for the physical miss rate.

## Repairing the wide packed carry

In the [six-field divider](gfn_doubled_carry.md) the old
packed radix \(C=B^2=2^{16}S\) admitted a 64-bit S.
For the new odd D, \(C=4D^2\equiv4\bmod8\), so the low
16 bits are essential. Dividing \(C-1\) by the radix
after dropping the low 16 bits from both arguments
incorrectly returns one. The [eleven-field primary](gfn_dither.md)
uses \(C^2\) and residue projections. Its magnitude and
even-radix conditions still hold. The [export code](gfn_dither_export.cuh)
and generated plans hard-code the old shift and base range,
so a deployment needs new constants and a wider grid identifier.

Use the exact bias
\[
 Y=ac+(C+C^2)/2+2^{24}C^2,
\]
where c is the signed convolution and \(a=1,3\).
Use the same six CRT columns starting at 0, 16, 44, 72,
100 and 128. Charge all 65,535 possible low-word units
in the accumulation bound. Repeating the old column bounds
gives absolute intermediates at most 1,522,642,279,714,384,221
and 2,384,769,913,022,024,132 for ordinary and lazy inputs.
The same endpoint bounds for \(C\) give the old CRT load
and lift error. With \(K=C+2^{24}\) or \(C/2+2^{24}+1\),
the strip gives \(3\cdot2^{22}(K/C)^2<2^{24}\) and the
maximum biased coefficient is below \(2^{184}\).

For \(0\le r<C\) and \(0\le x<2^{28}\), write
\(T=2^{28}r+x\), and use
\[
 m=\lfloor2^{111}/C\rfloor,\qquad
 q=\left\lfloor\frac{\lfloor r/2^{48}\rfloor m}{2^{35}}\right\rfloor .
\]
The two multiplicands fit 32 bits since \(2^{79}<C<2^{80}\).
The loss before the outer floor is nonnegative and below
\(2^{76}/C+C/2^{83}<.193499\). The first term covers the
truncated r and the new word together. The second covers
rounding m. Hence
\[
 0\le T-qC<C+2^{76}+C^2/2^{83}<.797964\cdot2^{80}.
\]
Represent \(C=2^{16}S+\delta,\ r=2^{16}h+t\), with
unsigned low parts. Compute
\[
 l=2^{28}t+x-q\delta,\qquad
 H'=(2^{28}h-qS+\lfloor l/2^{16}\rfloor)\bmod2^{64}.
\]
Here \(|l|<2^{44}\). The provisional remainder is exactly
\(2^{16}H'+(l\bmod2^{16})\) by the bound above. The low
64 bits of \(qS\) use the original two half-word products.
There is an extra product \(q\delta\) and a two-limb compare
and conditional subtraction. One correction suffices.

Start with \(Y\gg112\), feed words at offsets 84, 56, 28
and zero. The returned quotient \(X=\lfloor Y/C\rfloor\)
has at most 105 bits. Start the fifth division at
\(X\gg28\) and use the last 28 bits. Subtract \(C/2\)
from each remainder and \(2^{24}\) from the final quotient.
These three components reconstruct ac exactly. Split each
remainder and half-radix at bit 48, subtracting high and
low separately. The high differences fit signed 32 bits
by the endpoint bound on \(C/2\). Sums use widened signed
arithmetic. Shift the last two components forward by one
and two with sign reversal at every wrap. For lazy digits,
recenter the sum of the first and shifted second before
adding the shifted recentering correction and third.

## Comparing whole checkpoints

For wide decoded digits let \(\Delta_i=x_i-y_i\) and
\(c_{i+1}=(\Delta_i+c_i)/C\), \(c_n=-c_0\).
Equality modulo \(C^n+1\) is equivalent to such integral
carries. Indeed if \(\sum\Delta_i C^i=t(C^n+1)\), take
\(c_0=-t\) and extract successive low words. Conversely
the equations telescope. Their maximum gives
\(\max |c_i|\le2(C+2^{24})/(C-1)<3\).
The old one-position rule assumes \(8\mid C\), and a
carry to the next position now changes its result.
Substitute the next equation once to obtain
\[
 c_i\equiv-\Delta_i-C\Delta_{i+1}\pmod8,
 \qquad \Delta_n=-\Delta_0.
\]
Here \(8\mid C^2\). Center this expression modulo eight,
reject magnitudes above two, and check the exact two-limb
equations with the signed next carry. Checking a position
and its next carry needs two following input positions,
including the signed wrap. The test in this driver assumes
the input digits have already passed full residue decoding.

Using the two old strip endpoints, the two nearest inward
shift-one bases at distance two and the two extreme
off-diagonal products, the 6,144 five-word divisions matched
integer division. Of 30,720 steps, 1,906 needed correction.
Another 126 exact quotient boundaries passed. Truncating
the radix failed on all four shift-one controls. Both
ordinary and lazy calculations agreed with direct arithmetic
in 432 signed square or tripled-square transitions on lengths
3, 8 and 17. All 750 carry triples decoded correctly with
the extra position. The one-position rule missed 200.
The full comparison accepted all 3,750 generated equivalent
four-digit pairs, rejected 15,000 unit mutations and 3,000
incorrect wraps even after balancing the altered digits
back into range. Six out-of-range pairs were rejected.

## Step and price limits

The base-power bit lengths lie from 332,192,807 to
333,192,839. The long exponent sacrifices one bit for
division by two and at most 372 for W, and starts at
the leading bit. Its step count therefore lies between
332,192,433 and 333,192,837, with 8,388,607 plain steps
and at most 324,804,230 mixed steps. In blocks of
\(2^{20}\), the first 316 are full, at most 310 include
mixed steps, and both possible tail blocks are plain.
At most nine intervals per job include a plain step.
Indeed the plain suffix is one step short of eight
blocks, and splitting a short remainder into two tails
uses the previous full block. The [length routine](gfn_checks.py)
passed 1,544 checks around the split and phase boundaries.

With the [doubled-order prices](gfn_doubled_order.py), the
initial interval budget rises from 17,984.047244 to
18,316.878550 seconds. One terminal copy rises from
23.796211 to 32.161051 seconds. A retry with all copies
costs 11,733.565919 seconds before draws and exports, up
26.349246. A generic replay costs 6,465,796.586338 seconds.
The [windowed replay](gfn_window_replay.md) charges 27,071,116
products including setup table entries and costs
2,911,279.907665 seconds. The driver returns the legacy
screen as a placeholder in the seven-field price tuple.
A new campaign must price the symmetric join and its own
quotas, include proof, recovery and independent verification,
and choose the applicable replay cost once.

At the [protected phase prices](gfn_transition_budget.md)
of .005390360982187437 and .005554901164078655 seconds,
moving \(7L\) plain steps to mixed saves 9,661.841603
seconds. Added checks and three terminal copies cost
357.925826 seconds. At equal maximum length and zero extra
valuation the protected initial payment falls from
1,856,849.260236 to **1,847,545.344459 seconds** per
job, a .501059% reduction or 1.005036×. Applying only
this change to 1,653,886 initial jobs would save 487.604129
T4-years. This is a component sensitivity. The arithmetic
controls supply no target primality labels, transfer estimate
for the fixed witness or measurement of device execution.
A sustained extra 27.92 microseconds per step would absorb
the initial gain. The checkpoint and replay costs especially
need testing with the new low radix and comparison halo.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_symmetric_carry.py
~~~

Four low-priority runs on one M4 thread took 2.71 CPU
and 2.81 wall seconds together, with peak RSS 71,745,536
bytes. The last run used .65 CPU and .67 wall seconds.
The earlier standalone divider check took .06 CPU and .07
wall seconds. No GPU or cloud work. The next test is a
host replay of regenerated wide CRT and export kernels
with the new radix constants, followed by a matched
paired timing only if the full projected saving survives.
