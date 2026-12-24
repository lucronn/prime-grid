# Can another input bit replace two quarter transforms?

## Protocol · December 23, 2026

Keep the [eleven-plane square](gfn_discovery_parity_grid.md), the
two archived arithmetic fixtures and the two deleted quarter
branches in the [mask replay](gfn_discovery_quarter_mask.md).
Ask whether the input alone can provide a cheaper exact
measurement of the missing square.

* Derive the odd rows modulo four from the parity map. Compare
  exact raw squares to direct binary cyclic products, then
  change higher input bits, parity and wrap as controls.
  Distinguish computing all rows from computing a linear trace.
* Try the sum of all signed output coefficients modulo eight.
  Compute it from input residues by an ordered scan, and also
  check arbitrary weighted polynomial evaluations without
  requiring a root. Exhaust short binary and signed examples.
  Price the passes in units of 32-lane instruction visits against
  5,156,864 for two branches and 10,313,728 for a whole plane.
  Only count a useful saving if the extra information suffices
  to recover the required square at the existing error allowance.
* Test every pair of removed branches on both fixtures. Check
  whether the trace distinguishes the earlier aliases. Try two
  copies with opposite signs in one factor to defeat all sums
  within residue classes simultaneously, and rearrange the
  retained prime factors to force equality modulo eight or
  higher at every coefficient. Check projection into retained
  and deleted branches, redraw probabilities and the integer
  target. Include cases in which the decoder receives all
  input parities and sees the public draw table.
* Keep each deleted pair fixed in advance for the probability
  calculation. Use only the two public arithmetic inputs,
  low-priority single-thread host checks and no accelerator.
  Record any remaining scope for data-dependent choices,
  verification or fallback. No campaign repricing.

### Extensions after the sparse pilot

The first trace separates the earlier examples. For each fixed
mask, try multiplying the two factors by complementary divisors
of 4 or 3 in the quartic ring, rebalancing by units and changing
the assignment of the 42 retained slots. Require simultaneous
agreement of all raw coefficients modulo 16, or separately modulo
12, and every signed coefficient sum in the 262,144 index
classes. Use random seed 202612231109 and at most 1,024 shuffled
assignments after the original assignment. Require the common
redraw probability divided by two to exceed the full segment
allowance even on the least favorable mask of each fixture.

For a single missing branch compare the price of obtaining
the low nine or ten bits of the entire raw square with the
2,578,432 visits saved. Try independently recoding the low
eight or nine input bits to mean zero, then using one small
odd prime transform with the free parity. Bound any loss
over up to 2,097,835 fixed inputs. Also bound a randomized
linear-time verifier of a proposed full raw square. Require
the verifier to catch a wrong proposal even when it vanishes
on every retained branch, under the published coefficient
guard. Charge every evaluation and distinguish verification
from recovery. Use the short-integer seed 202612231110.

## Result

The sum of the signed output coefficients modulo eight can
be computed from the input in linear time. It distinguishes
all 1,892 earlier examples across the two fixtures. Changing
the inputs defeats this trace even when the decoder receives
**262,144 exact integer sums and every square coefficient
modulo 16**. This happened on every fixed pair of deleted
branches. A separate family defeats modulus 12.

For a single missing branch the low nine or ten output bits
can be obtained by one auxiliary odd-prime square with a small
rigorous error bound. A conventional full radix-two implementation
exceeds the 39.34375 saved warp visits per word. A linear scan
can verify a separately proposed raw answer using six field
evaluations, provided the answer already agrees on the retained
branches and both sides obey the guard. The experiment supplies
no method to predict that answer cheaply.

## What lifting parity requires

Write $c=x^2$ in $\mathbb Z[X]/(X^n+1)$, $n=2^{21}=2m$,
and $x=E(X^2)+XO(X^2)$. The odd entries are exactly

$$
c_{2j+1}=2(EO\bmod (Y^m+1))_j .
$$

Any two length-m binary vectors can be E and O. Thus the odd
entries modulo four already include arbitrary binary cyclic
multiplication, since the negative wrap disappears modulo two.
Modulo 512 they include arbitrary negacyclic multiplication
of two byte vectors modulo 256. This reduction permits faster
multiplication algorithms. It rules out an independent local
rule reading only the opposite input pair as for parity.
Even a single odd row modulo four depends on all n input bits
in the worst case.

For comparison, forming these $m^2$ products directly at a
generous 8,192 one-bit products per warp visit would take
134,217,728 visits, before gathering operands and summing.
This applies to enumerating the individual products. It gives
no lower bound for a transform or a circuit sharing mixed terms.

### An exact trace

Write $s=\sum_i x_i$, $H=\sum_{j=m}^{n-1}x_j$ and
$P_i=\sum_{j=1}^i x_{n-j}$. All high-high pairs wrap,
all low-low pairs stay, and low i meets exactly the high
suffix of length i in wrapped pairs. Each wrapped term loses
twice its value relative to ordinary multiplication. Hence

$$
\sum_i c_i=s^2-2H^2-4\sum_{i=1}^{m-1} x_i P_i.
$$

Modulo eight the scan needs $s\bmod4$, the high-half parity
and one XOR of products modulo two. The last two use the old
parity map alone. The missing second input bit can be taken
from the preceding [carry](gfn_discovery_parity_check.py)
as described below. A parallel reduction combines low and high
sums and the ordered cross term. For adjacent intervals use
$(A,B,D)$ for their low sum, high sum and cross sum. Merging
left and right adds the two A and B values and uses
$D_l+D_r+A_r B_l$. The work is linear, with a logarithmic
reduction depth.

For the [original two-branch aliases](gfn_discovery_quarter_mask.md#two-polynomials)
the difference of squares is $4X^t A(Y)B(Y)$,
$Y=X^{n/4}$. Both quartic norms in the explicit construction
are odd. In characteristic two $Y^4+1=(Y+1)^4$, so
$A(1)=B(1)=1\bmod2$. The two traces therefore differ by
four modulo eight, including when wrapping changes some signs.

## Stronger collisions

Set $L=n/4$, $K=L/2$. For each omitted pair partition the other
42 slots into two groups of 21. Use the same quartic factors as
the [earlier construction](gfn_discovery_quarter_mask.py).
Call the resulting two polynomials U and V after the additional
multiplications below. Form

$$
x_\pm=(1-X^K)U(Y)\pm X V(Y).
$$

The input parities agree, and in the signed ring

$$
\Delta c=4X(1-X^K)(UV\bmod (Y^4+1)).
$$

All retained branches vanish on this difference. Each missing
branch distinguishes it. After quartic reduction no further
wrap occurs, so folding the ordinary integer coefficients by
index modulo K gives identical results. This includes any sum
with periodic weights whose period divides K. It holds at
arbitrary precision.

To kill the entire difference modulo 16, distribute eight
factors $1+Y$ between U and V. Their product is divisible
by four since $(1+Y)^4=4Y+6Y^2+4Y^3$ in the quartic ring.
To kill the difference modulo 12 instead, give a factor 3 to
one side, or split $(1+Y-Y^2)(1-Y-Y^2)=-3Y^2$ across them.
Each step may multiply by an integral unit to balance the
coefficients. These constructions test two separate side
moduli. They make no joint claim for modulus 48.

Every accepted U has maximum digit below C, and every V has
maximum digit below $C/2$. At most twelve positions are
occupied. Both squares lie within $12C^2<.995Q$, $Q=ST$.
The coefficients of the difference have absolute value
below $8C^2$, and distinct nonzero terms have spacing at
least K. The highest index is at most $3L+K+1$. Evaluation
at C therefore gives a nonzero integer of magnitude below
$C^n+1$. Both multipliers and the stored scale are units
there, so the required answers differ.

### A bound on failure for fixed masks

Use the [independent midpoint contract](gfn_discovery_quarter_mask.md#rounding-tables)
with 8,192 bins, error at most $2^{-15}$, and inverse tail
at most $1/(C-1)$. For a signed digit z allow the lowest
$b(z)=8191-\lfloor8192|z|/C\rfloor$ bins if positive and
the highest if negative. The extra bin omitted covers both
errors. Both signs are allowed in at least
$\max(0,2b(z)-8192)$ common bins. Off the support every
midpoint works. The two copies of U have fixed signs,
and both signs of V must work at once.

For the same draw table the observations agree for both
inputs. Averaging their errors gives at least one fixed input
with failure probability at least

$$
\frac{\left(\prod_i b(U_i)\right)^2
\prod_i\max(0,2b(V_i)-8192)}{2\cdot8192^{12}} .
$$

| Fixture | Raw residues | Masks checked | Minimum failure floor, rounded down | Maximum shuffles |
| --- | ---: | ---: | ---: | ---: |
| 484 | mod 16 | 946 | $3.0952\cdot10^{-11}$ | 543 |
| 538 | mod 16 | 946 | $4.7467\cdot10^{-11}$ | 14 |
| 484 | mod 12 | 946 | $8.7996\cdot10^{-11}$ | 19 |
| 538 | mod 12 | 946 | $2.5239\cdot10^{-8}$ | 5 |

All exceed $2\cdot10^{-11}$. The search over partitions
constructs individual deterministic witnesses. The mask is
fixed before the draws. This leaves room for adapting the mask,
reading additional input data such as the full second-bit map,
or using a verified fallback. The examples concern legal
starting residues. Their frequency on actual witness
trajectories remains unknown.

## Getting nine or ten output bits

For $b=256$ or 512, replacing x by $x+bw$ preserves
$c\bmod 2b$ since $2b$ divides $b^2$. The current carry gives
the necessary input $x\bmod b$ at the previous output.
The digit is $a(\sum_j k_j(T/q_j)v_j+\ell T)-Ch+Jh$.
Each T prime equals 1 modulo $2^{19}$. Thus use

$$
x=a\left(\sum_j k_j v_j+\ell\right)-Ch+Jh\bmod b .
$$

This extends the [previous low-bit import](gfn_discovery_direct_budget.md#bound-and-edge-sign-with-small-products)
to these live output cofactors. Generating the low words
costs a small dot, storage and transfer.

At a fixed input independently replace each low residue
$r_i\in[0,b)$ by $y_i=r_i-b$ with probability $r_i/b$ and
by $r_i$ otherwise. Each resulting digit is centered in
expectation with variance $r_i(b-r_i)\le b^2/4$ and magnitude
at most $b-1$. For a fixed square coefficient there are at
most two diagonals with combined absolute value at most
$D=2(b-1)^2$. The other unordered pairs are disjoint.
Their signed products with multiplicity two are independent,
centered and bounded by D, with total variance at most
$V=2n(b^2/4)^2$.

Use a single prime q and the free parity of the square.
If the integer coefficient has magnitude below q, the
residue $r\in[0,q)$ or $r-q$ with the desired parity recovers
it exactly. For $t=q-D$ Bernstein and the union bound give
the following risk over $F=n+683$ fixed inputs.

$$
\Pr(\text{any range loss})\le 2nF
\exp\!\left(-\frac{3t^2}{6V+2Dt}\right).
$$

| Required modulus | q | Exponent | Loss bound |
| ---: | ---: | ---: | ---: |
| 512 | 469,762,049 | 96.206 | $1.788\cdot10^{-29}$ |
| 1024 | 2,013,265,921 | 110.296 | $1.487\cdot10^{-35}$ |

The replay rounds the exponent down and uses $e>2.71828$.
Both primes support length n with negative wrap. Independent
fresh recoding per step also suffices by conditioning on its
fixed input. The same random table can serve a trajectory
fixed before that table. A passing bound concerns the integer
range, with correct modular arithmetic and guards still required.

### Cost per saved branch

At 32 words per warp visit, the proportional prices for one,
two and four quarter branches are 39.34375, 78.6875 and 157.375
visits per word. A scalar radix-two square with full forward
and inverse transforms has 42 layers producing all n outputs.
Even charging just one visit for 32 scalar outputs per layer
costs 2,752,512 visits, above the 2,578,432 single-branch
allowance. This comparison grants free twiddle preparation,
modular reduction, pointwise squaring, side-word generation
and merging. It applies to that full-length scalar schedule.
Fused layers, matrix instructions, packed words or a different
algorithm would require their own prices.

## Checking a proposed answer

For a nonzero z modulo $p=2^{31}-1$, substitute $x_i z^i$
for $x_i$ in the trace sums. Write W for the resulting
$H^2+2\sum x_i z^i P_i$. The exact evaluation at z is

$$
c(z)=s^2-(1+z^{-n})W\bmod p.
$$

This tests a full proposed answer fixed independently of z.
The correction allows arbitrary nonzero z, including values
without a prescribed root order.

Suppose both raw squares have magnitude at most Q per
coordinate and agree in every retained branch, with at
most two quarter branches missing. A nonzero difference
has some offset j where $\delta(Y)=\sum_{a=0}^3\Delta c_{j+aL}Y^a$
is nonzero. Its absolute quartic norm
is at most $16(2Q)^4$. It is divisible by the product of
the retained slot primes, at least $Q^4/1103626241^2$,
including repeated slots at the same prime by the
[kernel-column argument](gfn_discovery_quarter_mask.md#two-polynomials).
If every coefficient vanished modulo p then $p^4$ would
divide the same norm. Since p differs from every field
prime and $p^4>256\cdot1103626241^2$, this contradicts
the upper bound. Thus the difference is nonzero modulo p.

Six independent uniform nonzero points give a union bound
$(n+683)((n-1)/(p-1))^6<1.820\cdot10^{-12}$ over one
proposal per step. This permits fresh independent draws
after each proposal. Multiple guesses per step would require
their own allowance. It is a randomized check, with a
definitive proof and independent verification still required.

With precomputed powers and both word vectors already reduced
modulo p, each parallel evaluation charges about $2n$ products
to weight the two inputs, $n/2$ products for the leaves and
$n/2$ for merging. The three scan sums and the answer reduction
cost about $3n$ additions. At one visit per 32 field operations
the leading count for six evaluations is 2,359,296 visits.
At four visits per product and one per addition it becomes
5,898,240 visits. Neither proxy includes conversion, random
point and power preparation, proposal generation, inter-warp
traffic or retries. A complete algorithm must also guard the
proposal and the true coefficient range. No device or campaign
speed credit follows.

## Replay

The [checker](gfn_discovery_parity_lift.py) verified 11,370
odd rows, 4,405 scalar evaluations and 8,064 signed recoded
positions. Omitting the wrap changed 524 traces. Supplying
only the input parity changed 156. Every constructed mask
agreed on all 42 retained branches and differed on both
deleted ones. Direct short integer powers gave distinct
answers at both multipliers.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_parity_lift.py
~~~

The final M4 replay used 4.23 CPU seconds, 4.25 elapsed
seconds and 93,110,272 peak resident bytes. Exploratory
partition searches were additional. No GPU allocation,
new candidate data or Colab expenditure.
