# Synthesizing restricted carry responses from a fixed slope

## Protocol · 2026-12-20

Fix the known low target residue before the
[second carry bit](prime_norm_block_descent.md).
On the same paired TF25 population let \(C=2^h\)
be the shared modulus, \(M=2^{k-2}\) the square
side per parity and \(L=M/C\). Use a power of
two \(R\ge4L\) and consider the response modulo
\(CR\) on the one physical residue modulo \(C\).
For each branch allow any binary weight on each
active pair of residue classes. Keep the cost
of obtaining the weights and the information
needed to choose them.

* At \(R=4L\) predict exact dimension \(2L+2\).
  More generally predict dimension \(R-2L+2\)
  and a constructive inverse whenever \(C\ge4R^2\).
  Seek two cells isolating a chosen target, two
  giving an actual varying upper bit, and a
  description of every allowed response across
  the restricted modulus. Test one common slope
  on all slots including both anchors. Check
  whether a mask can specify arbitrary responses
  on the actual slots without knowing any prime
  labels. Compare the cost of a short synthesized
  mask with reading all \(2C\) input weights.
* The prime-researcher derived a progression
  at \(R=4L,\ C\ge64L^2\) with derivative
  difference \(8L\bmod16L\). Test the general
  step \(E=C/(2R)\) and compare a second seed
  using a dyadic square root. Include the
  wrap inside the second coordinate, the
  correct physical half-bit in the low target,
  a shorter step-precision control and examples
  with \(C=2R^2\). Check every shift and every
  active affine tape on small grids. Verify
  the elementary construction by direct
  evaluation of the original signed quadratic
  sums. Use \(L=2,4,8,16\), multiples four,
  eight and sixteen, signed origins, centered
  boxes and the padded starts. Include a
  rank-deficient example where a single tiny
  grid has too few inputs. Compare binary rank
  and full reconstruction including the final
  two parity classes. Reject on one discrepancy.
* Challenge the physical result by counting
  **actual** hits through the stated residue
  sieve. Let the selector inspect the low
  target words and full slope. Allow even a
  full family of cells with a given derivative
  ratio on every slot and reveal any exact hit.
  Test a bound of \(2^{-400}\) per slot and
  ratio for \(4L\le R\le2^k\), even when the
  selector increases precision on the empty
  path. Compare to selecting one cell, omitting
  the low-word restriction, and allowing a
  coarser slope description. Check the counts
  on short full anchor intervals, including
  collisions within one residue class, both
  parities, and a selector which sees additional
  anchor bits. Debit proposals even with no hit
  by the interval prime upper bound. Charge
  primary proof, independent replay and all
  acquisition costs separately.

Use the earlier two rows, zero historical
exclusions and the same timing assumptions.
Run small offline arithmetic checks on one
low-priority M4 thread. No prize-size labels
or accelerator work, no prime-rate fitting.

### Stronger alias and scalar tests before replay

Independently of the slope selection bound, test
a pointwise multiplicity claim even when shifts
and weights can use the whole label. In a square
of short steps take all differences from a member
of the largest linear fiber, orient the differences
to stay in the true clips, and compare the first
two positive multiples. Require more than
\(2^{375210}\) different false matches per retained
true point in its own cell through 220 million
bits. Include the factor four for orientation
and multiplicity. Test small translated rectangles,
border points, both parities and straight-line
chords with two exact points.

Also check an all-cell implementation by sliding
XOR on grouped histograms, and a simultaneous
counterexample using a single slope to alter the
entire response while preserving every exact site.
The separate prediction test with hidden top
anchor bits will use its own protocol.

## Result

At the paired split the \(2C\) weighted low cells
can generate a space of dimension **\(2L+2\)**
on the known target class modulo \(4M\). A single
derivative ratio already spans this entire space.
Two explicitly located cells can produce a pulse
at any prescribed residue modulo \(2L\) of the
high word. With overwhelming probability one can
even set the projected answers on **all slots
of both rows arbitrarily** by a single mask.

That variation can be generated entirely by false
carries. With probability greater than \(1-2^{-377}\)
the whole generating slope at the fixed split
contains no true point anywhere. On this event
one may change the restricted response by any
allowed tape while leaving the weight on every
genuine point untouched. Computing the needed
change from an unknown tape would still require
its acquisition.

### Fixing the low word

Use the [paired TF25 sampler](prime_norm_cyclic_guards.md)
and [signed lists](prime_norm_matched_roots.md).
Write \(k=166096420,\ X=2^{2k},\ C=2^h,\ h=d-4\),
\(110944625\le h\le111817598,\ M=2^{k-2},\ L=M/C\).
Use one square per parity \(e=0,1\) on
\[
 F_e(v)=6v^2+(6e-1)v+e,\qquad g(t)=8t^2+3t .
\]
Take any \(M\) consecutive coordinates on each
axis. For the physical test center each interval
at zero with right endpoint excluded, containing
the whole true clip. Since \(N+1\) has two-part
\(2^d\), the normalized target \(\rho=(N-31)/96\)
has common residue
\[
 \rho_*=(C/2-1)/3\bmod C,\qquad
 w=(\rho-\rho_*)/C\bmod R .
\]
Division by three here is dyadic. Dropping the
half-bit changes the active cells. The construction
below works for any prescribed \(\rho_*\).

For each \(v_0\) in the first \(C\) positions there
is a unique \(t_0\) in the first \(C\) second-axis
positions with \(F_e(v_0)+g(t_0)=\rho_*\bmod C\).
This follows from the odd difference quotient
of \(g\). All other cells have zero output for
this entire target class. Write
\[
  \nu=(F_e(v_0)+g(t_0)-\rho_*)/C,\qquad
  p=12v_0+6e-1,\quad q=16t_0+3.
\]
After adding \(Ci,Cj,\ 0\le i,j<L\), the remaining
degree is \(\nu+pi+qj+C(6i^2+8j^2)\). In the
construction \(R\ge4L,\ C\ge4R^2\), all dyadic.
The response on \(w\bmod R\) from this cell is
therefore
\[
   z^\nu S_p(z)S_q(z),\qquad
   S_a(z)=\sum_{i=0}^{L-1}z^{ai}
       \quad\bmod 1+z^R.                                    \tag{1}
\]
Each \(S_a\) for odd \(a\) has order \(L-1\)
at one, so every cell has order \(2L-2\).
Even without the affine bound the divided unary
quadratics are dyadic isometries, and the
[order argument](prime_norm_block_descent.md)
proves the same statement. The dimension of all
weighted responses is at most \(R-2L+2\).

### All translates with the same derivative ratio

The parent and a prime-researcher found two
ways of choosing a diagonal progression. Use
the agent's full-length version, extended here
to \(R\) beyond \(4L\). Work in branch zero.
Let \(E=C/(2R)\ge2R\). Choose \(v_*\) in the
first \(E\) positions with its low match \(t_*\)
such that
\[
  3v_*-4t_*-1=R/2\bmod R,\qquad
  p_*-q_*=2R\bmod4R .
\]
The first map in \(v\) is a dyadic isometry:
\(t(v)\) is 1-Lipschitz and the coefficient of
\(v\) is odd. Solve first modulo \(R\), then lift
\(t\) modulo \(C\). Alternatively impose \(p=q+2R\)
and use
\[
    (7q+8R)^2=7(31+96\rho_*)-12(2R)^2.
\]
The right side is \(25\bmod32\). The square root
equal to five modulo 16 is unique modulo \(16C\)
from precision \(32C\), since
\(((5+16x)^2-25)/32=5x+8x^2\) is an isometry.
Then \(q=3\bmod16,\ p=3\bmod4\), so
\(v=(p+1)/12,\ t=(q-3)/16\) exist dyadically.
Move \(v\) into the first \(E\) entries by an
integer multiple of \(E\) and \(t\) by the
opposite amount, recentering it modulo \(C\).
The following calculation verifies this move.

For \(0\le j<2R\) use \(v_*+Ej,\ t_*-Ej\),
wrapping only the second coordinate into its
\(C\)-window. The change in the sum before
wrapping is \((p_*-q_*)Ej+14E^2j^2\), divisible
by \(C\). The derivative difference stays equal
to \(2R\bmod4R\), and \(p=q\bmod R\) stays fixed.
There is at most one wrap, so one segment contains
at least \(R\) consecutive indices. Start that
segment at \(v_0,t_0\). Its offsets are
\[
  \nu(j)=\nu(0)+\frac{p-q}{2R}j+
                    \frac{14C}{(2R)^2}j^2 .
\]
The linear coefficient is odd, the quadratic
one even. This permutes every residue modulo
\(R\). Thus a desired shift costs one inversion
of a quadratic with odd derivative. The seed and
inversions can use precision doubling. At the
smaller \(C=2R^2\) the quadratic coefficient is
seven and both parities of the input map into
a single parity on each uninterrupted segment.

### The responses that can be written

All \(R\) cyclic translates of the single kernel
\[
        H(z)=S_p(z)^2=\sum_{i<L}z^{2pi}
\]
occur by (1) and Frobenius. They span its ideal,
of dimension **\(R-2L+2\)**, attaining the upper
bound. Two cells at shifts \(\nu,\nu+2p\) give
\[
        z^\nu(1+z^{2p})H(z)=z^\nu(1+z^{2pL}).               \tag{2}
\]
In particular at \(R=4L\) these two pulses give
one indicator of \(w=\nu\bmod 2L\).
Shifts \(0,p\) give the indicator
\([p^{-1}w\bmod4L<2L]\), and \(0,2L\) give the
even-word indicator. They need no sum over the
other cells. All phases use the signed endpoints.

For a binary tape \(B\), XOR the positions in
each class modulo \(2L\). Exactly the allowed
tapes have this result constant on each parity
of the class. Necessity follows by reducing
modulo \(1+z^{2L}\) and using order \(2L-2\).
For sufficiency remove the two parity baselines
\(H,zH\) as needed. Every remaining class has
even sum. The edges (2) form one cycle in each
class since \(p\) is odd. Prefix XOR along each
cycle gives the desired edge weights, costing
\(O(R)\) binary operations and at most \(R\)
individual shift inversions after collecting
repeated cells. Only requested sparse pulses
can be priced at two inversions each.

A general input is a different problem. Group
the \(2C\) cells by parity and \(v_0\bmod R\).
Within each group \(p,q\bmod R\) are fixed,
so XOR the weights into the histogram at
\(\nu\bmod R\). Convolve twice by a length-\(L\)
sliding XOR along the respective odd steps.
This costs \(O(C+R^2)\) record operations plus
the root generation, including both endpoints.
Process one group at a time for \(O(R)\) scratch
bits plus arithmetic, assuming indexed access
to the input. Already \(2C\) input bits alone
would take over \(2^{110944559}\) years to read
at 320 decimal GB/s. No such scan is charged
for succinct masks which admit a direct formula.

### What the physical positions see

Let \(l=\log_2 L\) and \(r=\log_2 R\).
The construction reaches \(r=\lfloor(h-2)/2\rfloor\),
hence normalized precision \(h+r\ge166416936\).
For \(R=4L\) it uses exactly \(k\) target bits.
The available \(l\) is between 54,278,820 and
55,151,793. In each row \(w_i\) is affine, with
slope \((W'/3)(\Delta_0+b)\) where the first
factor is odd and \(b\) has \(k+368\) uniform
bits. Its order modulo \(2L\) is at least
\(2^{22}\) except with probability \(2^{20-l}\).
Then the \(n=2^{22}-1\) slots are distinct within
each row. Between rows, condition on the slope.
The anchor difference is uniform modulo \(2L\)
and there are fewer than \(2^{23}\) distinct
slot differences. The total failure probability
is below \(2^{23-l}\le2^{-54278797}\).

On this event, for any prescribed set of slots
select (2) at each desired \(w_i\bmod R\).
Its second position is in the same class modulo
\(2L\) and differs from the first. Thus it cannot
touch another slot. This one joint mask has any
requested binary values on the paired draw with
at most two cells per set bit. It depends on
the low addresses and the specified outputs.
The construction supplies no information about
which outputs should be prime.

### Probability of capturing an actual site

Let the selector observe the full slope and
both anchors modulo \(R\), hence the entire
restricted input through \(CR\). This observation
does not include high-dependent clip endpoints.
For a particular slot and a selected active cell,
at most \(L\) pairs match, since there is at
most one \(t\) per \(v\) inside that cell.
Each exact integer equality fixes one of the
\(K/R\) remaining anchor completions, \(K=2^{k+400}\).
Thus a chosen cell costs at most \(LR/K\) in
hit probability, at most \(2^{-55472716}\) over
the construction range. In the whole \(R\)-cell
progression exactly \(L^2\) pairs match each
\(w\), one shift per \((i,j)\). Even that whole
progression costs at most \(L^2 R/K\le2^{-320923}\).

There is a bound for a **full slope**, allowing
all cells and keeping the true points from the
ordinary physical clips. Let \(4L\le R\le2^k\).
Fix any odd ratio \(\lambda=p/q\bmod R\) at the
point itself. Its class modulo four fixes the
branch \(e\). For \(v\) in the universal centered
interval of length \(M\), the low sum determines
\(t(v)\) uniquely modulo \(CR\), with at most
one representative in its centered box. The
ratio requires
\[
 3v-4\lambda t(v)=(3\lambda+1-6e)/4\bmod R/4 .
\]
Again the left side is a dyadic isometry. There
are at most \(4M/R\) choices of \(v\). Each true
point fixes at most one anchor completion, so
the probability is at most \(4M/K=2^{-400}\).
This bound is unconditional and holds even if
the selected slope differs at every slot. The
physical ratio is used here. Replacing it by
a coarser ratio requires counting all its lifts.

For a query granting every exact hit at its
selected ratios over both rows the upper bound
is \(2^{-377}\). Follow the fictitious all-empty
path before conditioning on any failures.
The bound sums over the queries on that path.
For nondecreasing precision, if the event of
choosing a particular \(R\) and its ratios at
the current query uses only the words available
there and independent coins, weight the bound
by that event's probability and sum over \(R\).
The query needs no extra factor for the number
of precision choices. Access to additional
anchor bits for a coarser query changes the
conditional count.

In particular set \(\lambda=1,\ R=4L\) on every
slot. Outside this single exceptional event
**the entire spanning set has no exact sites**.
On the same draw this holds for every synthesized
tape at that split. XOR any mask with a mask
supported there to make its projected response
arbitrary within the allowed space while preserving
all of its exact weights. This proves the claim
even when the tape to be changed is expensive
to obtain.

### A pointwise check with full high information

There is a separate obstruction to keeping only
individual genuine points. Allow arbitrary starts
containing the actual unary clips, even chosen
after seeing the full targets. Suppose a weight
constant in each low cell retains an exact point
\((v,t)\). Let the test modulus be \(2^D\) for
\(h\le D\le220000000\).
For \(I=\max_i\rho_i>X/192\) one of \(F_e(v),g(t)\)
is at most \(I/2\). That coordinate can move by
\(2^{k-10}\) either way in its clip. Indeed the
absolute first derivatives there at the point
are below \(2^{k+1}\), and the increment costs
at most \(X/512+X/131072<I/2\).
The other clip contains \([-2^{k-10},2^{k-10}]\)
and is an interval, so it has that clearance
in at least one direction.

Put \(B=2^{k-h-11}\). Among the \((B+1)^2\)
pairs in \([0,B]^2\) take a largest fiber of
\(pi+qj\bmod2^{D-h}\) using the derivatives at
the true point. Subtract one member from all
the others. This gives at least
\(2^{2k-D-h-22}-1\) distinct nonzero differences.
Orient each to fit the tighter coordinate.
After scaling by \(C\) both the first and second
positive multiples fit the real clips and give
the same sum modulo \(2^D\), since \(2h+1\ge D\).
The quadratic along the direction has strictly
positive leading coefficient. At least one of
the two additional points must be false. Each
false displacement has at most four possible
preimages from orientation and doubling.
Consequently more than **\(2^{375217}\)** false
matches remain in that very cell. A parity
cancellation need not enumerate these points.

### Price and verification

On the all-empty path a proposal based on the
slope and low words alone has prime probability
at most
\[
                  \frac{62}{(k+400-r)\cdot .69314}
\]
by [interval Brun–Titchmarsh](prime_norm_half_preselect.md),
using the same prime support. This bound is
below \(8.12\cdot10^{-7}\) through the synthesis
range, and below .223621 at \(r=k\). Use the
largest allowed transcript for that proposal
and add the hit probabilities. Even \(2^{67}\)
full sparse slope queries add less than \(2^{-310}\).
This prices a specific restricted reader, with
no assumption of uncorrelated prime flags.

Use [the replay](prime_norm_cell_pulses.py) with
the [single-thread offline command](prime_near_stream_order.md)
substituting its filename and omitting arguments.
It verified 360 seeds, 8,400 programmed cells
and as many pulse identities, 480 full reconstructions,
15,960 slot patterns, 14,256 general affine cells
and 12 grouped histograms. Ignoring the wrap
broke 4,584 offsets. All 60 short-precision panels
lost half the shifts. Three undersized grids
lacked rank. The prime-researcher's separate
\(4L\) replay matched 3,840 cells and 11,520
two-cell queries. The slope checks covered
1,080 contexts. Coarser ratios broke three
bounds and extra anchor information broke 28.
All 864 directed border panels passed, including
six chords needing the second multiple.

One low-priority M4 run took 1.06 CPU seconds,
1.13 wall seconds and 52,264,960 bytes peak RSS.
Agent checks were separate. No GPU, cloud or
target-size tests. With zero previous exclusions
the [paired law](prime_norm_cyclic_guards.md)
still has over \(2^{k+377}\) eligible prime
anchors per slot and slope under Dirichlet GRH.
Its .57910896 floor assumes exact answers within
16,082,413–17,631,792 seconds after reserve,
setup, input, visits, deterministic proof and
independent replay. No demonstrated change to
the direct calendar.
