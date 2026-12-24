# Moving the last inverse fourth root into the carry

## Plan · December 24, 2026

Test a second option after the [cache bound](gfn_family_cache_volume.md).
Keep the [five variable fields](gfn_discovery_parity_grid.md), six
fixed fields, physical scales adjusted per field, both multipliers
and the same absolute safe threshold on the unmultiplied square.
Use only the two existing d = 484 and 538 controls. The
[first forward root](gfn_discovery_prefix_weight.md) already has
an output-row implementation. Here change the **inverse**.

* For a fourth root $\beta$ choose two odd integers A,B with
  $B=\beta A\bmod q$. Put A in the lower variable cofactor,
  B in the upper cofactor. Require the lower scale equation.
  Test whether a signed sum and raw reverse difference can each
  use a two-operation floor fold in place of the old centered
  fold and product. Compare a cheaper lower-only fold on the
  ordinary basis too. Allow a fixed multiple of the receiving
  prime in the first paired dot bias. Account for all signed
  widths and projection error. Reject a configuration on any
  missing guard proof.
* Generate the physical weights and replay them on short rings
  with actual paired arithmetic, both signs at the seam, the
  parity tag, both draw edges and several consecutive steps.
  Verify the true value modulo the short candidate and compare
  wrong signs, wrong half, and neighboring positions. Measure
  the selector overhead that erases the independent improvement.
  Retire this version before hardware if even removing all
  selector costs leaves little arithmetic headroom. Also bound
  extension to four successive eighth-root phases.
* Use one low-priority CPU thread offline. Keep later candidate
  outcomes sealed. No cloud or GPU runs, and no device savings
  without time measurements and independent confirmation.

### Single-bank refinement before the replay

For the cheaper control try floor on all eleven lower words.
Choose the sign of each fixed cofactor to make the lower row
midpoint nonnegative. Both signs permit the required scale.
Bias its dot by the multiple of the receiving prime nearest
to R times 70 million minus two thirds of the unscaled dot
midpoint. Use the same coefficients and bias for both halves.
Attempt a bound on the entire production strip with the
AM–GM lower bound on the sum of the five variable primes.
Also check whether the shifted ranges would allow adding
the preweighted forward column. Price both changes against
the staged interval with 1,583 internal boundaries.

### Refinement after the first single-bank bound

The proposed bias passed the ordinary forward guard but gave
2,159,423,062 against a signed limit of 2,147,483,648 on the
optional preweighted first sum. Choose common signs for the
five variable cofactors as well. Limit every absolute dot
midpoint to three times one worst term, then orient each
fixed cofactor separately. Use the maximum of 40 million
minus the scaled midpoint and 16 million minus half that
midpoint as the new scaled bias. Check all sixteen subsequent
depths. Keep the preweighted change separate in pricing.

## One common bank works on the physical grid

The [arithmetic replay](gfn_family_gaussian_exit.py) establishes a
cheaper option than a different matrix per half. Replace the final
rounded reduction of each of the **eleven lower sums** by
$x-q\lfloor x/2^{30}\rfloor$. Keep the usual weighted differences.
Choose signs and dot biases once per candidate. The estimates below
use the [existing grid](gfn_discovery_parity_grid.md) with $458\le
d\le638$, $C=dS$, $ST\ge5450C^2$, five variable primes $q_i$
and six fixed primes $p_j$. They concern the internal square and
its carry. Price a conversion back to original scales at external
boundaries if those boundaries still expect the old representation.

With $K=2^{30}$ and $R=2^{32}$ the four possible signed quotients
are −2, −1, 0 and 1. For an entire signed 32-bit input the lower
output interval has midpoint $(q-1)/2$ and length
$K-1+3|K-q|$ between extreme values. Implement the low word with
unsigned wrap. The upper arm still forms
$w\Delta-q\lfloor(z\Delta+R/2)/R\rfloor$ with
$\Delta=b-a$, centered fourth root w and $z$ nearest to $Rw/q$.
Its absolute value is at most $3q/4$ by the two rounding errors.
An initial replay used a congruent Montgomery representative here.
The [staged transform](gfn_rounded.py) rounds half ties upwards.
The corrected replay checks 100 signed probes on the 64 fields
where this changes the word by exactly one prime.

### Balancing the two halves

Let $D_j=\ell_jT/p_j$ be a fixed cofactor, and
$L_i=k_i S/q_i$ a variable cofactor. All coefficients are odd.
The first dot uses centered weights
$w_{ji}=R^2 L_i/(S D_j)\bmod p_j$. Each prime is 1 modulo 8,
so either sign of a cofactor permits the required square scale.
Change a variable sign to flip one column of the matrix. Change
a fixed sign to flip one row.

For $A=(\max q_i-1)\lfloor\max p_j/2\rfloor/(2R)$ each signed
term of the scaled lower midpoint has magnitude at most A. In
any row, at most four of the 32 sign assignments make the
absolute sum exceed $3A$. For a positive excess, all signs agree
or exactly one term is negative. Two different single negatives
cannot both work, since the larger negative magnitude cancels
the smaller positive one, leaving at most $3A$. Zero terms may
take either sign and satisfy the same count. Reflect for the
negative excess. Six rows exclude at most 24 patterns. Choose
the smallest maximum and flip fixed signs to leave
$0\le c_j=\sum_i w_{ji}(q_i-1)/(2R)\le3A$.

Use the same bias in both halves, the multiple of $p_j$ nearest
to $R\max(40000000-c_j,16000000-c_j/2)$. This changes the existing
[paired-dot cross constant](gfn_discovery_direct_carry.cuh).
The lower output center after dividing by R is at least 40 million
before the bias rounding error. The upper center uses just the
bias. By [AM–GM](gfn_discovery_parity_bridge.py),
$\sum q_i>5\cdot945000000$. Thus
$\sum|K-q_i|\le5(K-945000000)+10(\max q_i-K)$.
The sum of the five lower radii is below 3,924 million.

Charge half a receiving prime for the signed Montgomery reduction
and another half divided by R for bias rounding. The worst radii
of the two first results are at most 1,042,979,783 and 1,074,695,122.
Including their centers gives a peak below **1,163,556,183**.
The fixed lower words lie between −30 million and 1,134 million.
Even the positive transfer is below
$1134000000+1042979783-40000000<2^{31}$.
Both other extrema and the retagged first word fit as well.

The [original projection checks](gfn_discovery_parity_check.py)
then give total absolute projected mass at most 4,184,179,468,
lift including error below .995094, level at most 13, and
$|h|\le 10379467$. The emission mass 4,204,938,415 fits below R.
The optional [preweighted forward](gfn_discovery_prefix_weight.py)
has a two-word bound of 2,145,180,582 and at most 2,141,433,536
in the following sixteen layers. This is an interval certificate.
The connected tests use the ordinary forward scale.

## Moving the upper product as well

For each variable q and its forward fourth root $\beta$, take
$a^2+b^2=q$, $b=\beta a\bmod q$. The Euclidean remainder search
and direct integer checks produce such a pair on both plans.
For odd u,v try $A=au-bv$, $B=av+bu$. Then both entries are
odd and $B=\beta A\bmod q$. Retain pairs admitting
$(N/8)\sigma_i^2 A_i S/q_i=R\bmod q_i$, $N=2^{21}$.
Choose between $(A,B)$ and $(B,-A)$ in each field to minimize
the larger radius across the halves. The raw difference uses
the upper cofactor B because the usual output is $\beta(b-a)$
for butterfly operands a,b. Both outputs now use the floor fold.

In each half let $r=\sum L_i u_i-mS$ with $L_i$ from its bank
and m the nearest even integer to the midpoint of the sum
divided by S. All $L_i$ are odd and m is even, preserving the
original parity tag. The required receiving bias is
$-R^2m/D_j\bmod p_j$. Pick its representative to put the scaled
dot midpoint within $p_j/(2R)$ of 70 million. This bias also
fits in the existing cross constant.

| d | Half | m | Radius of r/S | Allowance before lift error |
| ---: | --- | ---: | ---: | ---: |
| 484 | Lower | 65,730 | 116,448.275 | 638,693.747 |
| 484 | Upper | −63,976 | 109,935.411 | 638,693.747 |
| 538 | Lower | 90,694 | 117,734.729 | 125,091.945 |
| 538 | Upper | −90,068 | 112,412.173 | 125,091.945 |

On the second plan both uncentered radii exceed 202,000.
For radius $\rho$ the lift bound is
$.995\cdot5450C^2/(ST)+\rho(C+1)/T$. This uses the existing
absolute coefficient threshold $.995\cdot5450C^2$, including
on plans with surplus modulus. After projection error the
bounds are .840007 and .997625 rounded up. Opposite-half
predecessors are included in the transfer extrema.

### Four-phase extension

Suppose $k_j=k_0\gamma^{-j}\bmod q$ for $0\le j<4$ and
$\gamma$ a primitive eighth root, $k_0\ne0\bmod q$.
Then $K(X)=\sum k_jX^j$ vanishes at three of the four
primitive eighth roots modulo q. Its nonzero cyclotomic
norm is divisible by $q^3$, since q splits into four distinct
prime ideals. Parseval at the four complex roots and AM–GM
bound that norm by $(\sum k_j^2)^2$. Some $|k_j|$ is at least
$q^{3/4}/2$. Even a centered independent q-word then contributes
radius at least $(q-1)q^{3/4}/(4q)$ in some phase. This exceeds
the entire allowance $T/C-.995\cdot5450d<1134672$.
This excludes the four-phase version with independent
word intervals and the same guard. Coupled intervals would
need their own argument.

## Cost and decision

For the [staged B interval](gfn_family_dot_link.md), 1,584
squares have 1,583 resident boundaries and 230,414,886,974
modeled instruction visits. There are 32,768 pairs per field
in warp units at each boundary. Compare the two shifts, add
and low multiply-add in the rounded sum with one shift and
a low multiply-add. If the compiler saves one or two visits
per pair and all other instructions stay equal, the one-bank
version saves **.247636% or .495271%** of visits. Setup,
scales, external conversion and scheduling require a native
check before assigning any time reduction.

Replacing the weighted upper arm in the five variable fields
by a floor fold saves another 163,840 visits per boundary
under a three-versus-two instruction assumption, **.112562%**
of the full interval. Just 2.5 additional visits per 65,536
ordinary carry warps on average exhaust this increment. The
[seed routine](gfn_discovery_direct_ring.cuh) also reads the
opposite bank at lanes 0 and 1 of start rows 0 and 256.
Select by the wrapped source index and reconverge before the
six full-warp shuffles. At row zero project before negating
the transfer and h. The dual-bank margin is small even with
free selection. Retire this version before hardware. The
one-bank path warrants native instruction and scheduling
comparison if a matching toolchain is available.

## Checks and reproduction

Use the [one-thread environment](gfn_family_four_flags.md#reproduction).

~~~sh
probe gfn_family_gaussian_exit.py
~~~

For each method the short integer replay synthesized inverse
inputs at guard edges, then ran 24 connected squares across
lengths 16 and 64 on the two physical plans. It checked
12,320 field words at 1,120 positions, 2,993 alternate signs,
both multipliers, draw extremes, both seams, import and redraw.
Direct evaluation modulo $C^n+1$ agreed throughout. Both wrong
upper bank and reversed sign failed in 2,800 variable words
each. Dropping the two-bank bias changes 6,720 residues.
The final local M4 run took 1.71 CPU / 1.74 wall seconds
and 78,381,056 peak resident bytes. No device or cloud work.
No credited change to search time.
