# Exact shell sums, adaptive rounded masks and the last binary shift

## Protocol · 2026-12-20

Continue the [shared projection experiment](prime_norm_half_lottery_groups.md)
and the [complete trace](prime_norm_half_lottery_orbits.md).
Keep both packet laws, both proof paths, the original start and
slope distributions, zero prior exclusions, and charge the optional
screen. Use theory followed by tiny offline checks.

* Try summing all matches on a thin concentric shell by intersecting
  parallel lattice lines with the annulus and solving a single
  quadratic congruence per line. Count both inner and outer ends
  exactly, including isolated roots and opposite signs. Require
  both the total count and alternating signed sum over consecutive
  degree offsets. Compare doing this on the actual parent and
  the last integer test. Charge every line, reduction, interval,
  exact division and output. Require a reduction in the leading
  exponent over the earlier nonlinear reader before treating
  this as a competitive acquisition method.
* For actual rounded masks, try to cover **all** fine splits
  \(\lceil b/2\rceil\le h\le b\) and grouping depths
  \(0\le d\le10000000\) simultaneously at each packet law.
  A prime-researcher proposed using one common sequence of
  nearby labels per block and bounding occupancy by the lengths
  of parallel chords. Check the changing parent modulus, the
  rounded bins at both ends, row and branch losses, exceptional
  directions and independence between packets. Target at least
  \(2^{80}\) occupied classes in at least one packet at every
  common choice of split and depth with probability above .9
  under Dirichlet GRH. Compare the two-root bound to a single
  progression control. A nearby prime is only a witness for the
  intermediate calculation.
* After summing all coordinates, test whether the scalar parity
  table on the shifted degrees can be represented or approximated
  by binary translates of low rank or low Boolean degree. Use
  valuation one at five as a forced zero. Check changing masks
  and the mask frozen at the original target separately. Allow
  the small-prime screen and include a control discarding all
  multiples of five in the unscreened count.
* For direct selection on the **physical** starts, allow the full
  small-prime sieve, both slopes, the complete changing real masks
  at all \(h\ge110730990\), arbitrary coins and the low bits of
  both starts. On blocks of a power of two successive surviving
  congruence-class indices, test whether even missing just the
  last binary shift can preclude 50% success with one proposal.
  Price partially filled blocks, changed masks, repeated primes
  at the same slot and choice of either packet. Consider arbitrary
  adaptive scalar features with the specified shift-rank bound,
  including carry extraction. Give a numerical success ceiling
  and the minimum error mass needed to overcome it. Check the
  scope of the result against methods that inspect the input
  directly.

### Fixed small panels

Use the seed 177 for any random choices. For the shell tests use
\(h=3,4,5,6,\ R=8,16,32\), all \(0\le d\le h-2\), and
\(T=\lfloor49(MR)^2/16\rfloor+c,\ c=0,13,47\).
For each branch use the original degree, neighbors through
\(2R\) steps of \(2M^2\), and the common sequence for the
next smaller split. Check actual rounded membership of every
site supplied by a direct discriminant enumeration. Compare
all projections by row, branch and low class, and test the
claimed bound even for nonprimitive shortest vectors in the
ordinary grid. Record failures of ignoring clipping or using
only one residue class.

For the scalar table take \(T=13,31\), step 8 or 32,
\(s=8,10,12\) index bits, both original and changing masks,
and compare every entry with independent signed-site counts.
Check the binary polynomial degrees and cyclic ranks and the
periodic approximation error. For the selection experiment
use small odd wheels, complete and partial terminal blocks,
actual geometries and exact prime labels. Compare paired
success with an exhaustive optimum over the shared observations,
including two independently drawn packets and prime twins.
Verify the physical schedule, moments, rank and selection
inequalities using integer exponents and rational bounds.

### Additional controls after the component checks

The ordinary two-packet toy (bin size 128, target
\(10013+4a+32768i\)) had no changed masks within pairs.
Add targets starting just before one prescribed upper or
lower cell threshold with an interior pair crossing it.
Test both true and frozen profiles on a larger central
target with step 8, bin size 64 and 256 entries, including
nontrivial populated frozen profiles. Stress the alternating
reader with long synthetic lines and both possible roots.
Use a negative control retaining the sign of the first
sample throughout a progression. Require the period-four
rule to handle integer-valued quadratics whose second
binomial coefficient is odd.

### Endpoint refinement before the last run

At \(M=128,\ T=56834\), the rounded mask still contains
\((e,x,y)=(1,0,0)\) although its largest integer degree is
56833. The first independent checker used that latter cutoff.
Use the first **outside** integer on the horizontal axis and
the actual last integer on the vertical axis. The corrected
upper threshold for the other branch at the central cell
is \(a_0(-65)+g(-64)=57991\). Check both sides directly.

Try moving the vertical endpoint out one integer too.
Test whether the resulting mask is the difference of a
downward closed disk and its diagonal translate. Predict
its total from just a constant number of axis lines, and
its weighted answer by a first difference inside the disk.
Check on both branches for \(M=4,8,16,32,64\), four
radii \(R=2,4,8,16\), offsets 0, 13, 47 and 516 at
\(49(MR)^2/16\). Use the true affine parent weights at
every low input and a constant control. Measure how many
bulk differences vanish. Require agreement with direct
weighted sums for the padded domain and quantify the
change of domain, including the small bins with clipped
heights. Bound any physical error over all large splits.

## A clipped strand can be summed in constant many reads

Use the [unguarded draw](prime_norm_half_lottery_runs.md)
\[
 \begin{aligned}
 L&=166096399,\quad A=2^L,\quad b=110730997\ \text{or}\ 166096015,\\
 F&=2^{2L-17},\quad K=2^{2L-21-b},\quad J=K/2^{36},\\
 T_{ji}&=T_0+2^b(a+\lambda j)+iF,\quad
 \lambda=\lambda_0+2(2^{25}-1)u .
 \end{aligned}
\]
Here \(a<K,u<J\) are independent uniform nonnegative integers,
\(j=0,\ldots,1023,\ i=0,\ldots,32766\), and the specified
\(\lambda_0\) is odd. At target \(T\) the two-branch count is
\[
 f_e(v,t)=6v^2+(6e-1)v+e+8t^2+3t=a_e(v)+g(t)=T .
\]
For the label \(96T+31\) the [divisor identity](prime_norm_half_lottery_trace.md)
gives one integer site at a prime. All relevant radii
\(\sqrt{T+31/96}\) lie in \((1.7A,1.9A)\).

Let \(M=2^h,\ m=M/2^d\). The group fixes \(t=s\bmod m\).
First fix a branch and a position. To count the degrees
\(T+j' S,\ 0\le j'<N,\ S=2M_*^2\) with \(m\mid M_*\)
and all scales dyadic, lift \(v_0\) at \(s\) modulo \(2m^2\).
In \(v=v_0+mx,\ t=s+my\) retain the lattice
\[
 (12v_0+6e-1)x+(16s+3)y=0\bmod 2m .                         \tag{1}
\]
The omitted squares are multiples of \(2m^2\).
Its determinant in the metric \(\|(x,y)\|^2=6x^2+8y^2\)
is \(2\sqrt{48}m\). Let \(u,w\) be a Gauss basis, with
\(\lambda_*=\|u\|\le 5\sqrt m\). Write \((x,y)=zu+lw\).
Project the outer ellipse onto \(l\) by a discriminant.
At fixed \(l\) the [line calculation](prime_norm_half_lottery_lines.md)
gives the integral quadratic \(P(z)=(f_e-T)/(2m^2)\).
Use the two real intervals for \(0\le P(z)\le(N-1)B\),
\(B=(M_*/m)^2\), and the [two-adic root solver](prime_norm_half_lottery_lifts.py)
for \(P(z)=0\bmod B\). Intersect at most two progressions
with at most two intervals. Calculate the count by endpoint
division even when it exceeds a machine word.

On any clipped run \(z=z_0+pi\) the integer \(P(z)/B\)
is a quadratic in the binomial basis with integral coefficients.
Its parity has period dividing four, by
\(\binom{i+4}{2}-\binom i2=4i+6\).
Read at most the first four signs, then multiply the full
cycles and add the remainder. Thus one can sum the alternating
degree signs on a whole run, including the carry. This computes
a concentric shell total or first signed difference. A per-slot
bitmap requires the individual parities or a further decoder.
At \(N=1\) the same reader counts the exact integer sites.

### Capacity without removing any exceptional vectors

Consider any subinterval of squared radii of width \(E\)
with outer radius below \(2A\), on a fixed congruence modulo
\(2M_*^2\). This includes a translate of the preceding sequence.
There are at most
\[
     C(m,M_*,E)=4+8A/m^{3/2}+E/m^3+8\sqrt E/M_*              \tag{2}
\]
sites per branch, position and class. A prime-researcher
derived the strand argument. It replaces the proposed disk
smoothing step and handles arbitrarily short directions.

Indeed \(u=(u_1,u_2)\) has \(\nu_2 u_1=\nu_2 u_2=c\)
since both coefficients in (1) are odd and a shortest
vector cannot have both components divisible by \(2m\).
Put \(D=\log_2(M_*/m)\). The leading coefficient
\(3u_1^2+4u_2^2\) of \(P\) has valuation \(2c\).
If \(c<D\), fix a root \(z_0\). For any other root,
\[
 (z-z_0)(P_2(z+z_0)+P_1)=0\bmod 2^{2D}.
\]
Either \(z=z_0\bmod 2^{D-c}\) or the second factor
vanishes modulo \(2^{D+c}\), specifying one other class
modulo \(2^{D-c}\). If \(c\ge D\) use the full strand.
In either case the length spacing within each of at most
two classes is at least \(\max(\lambda_*,M_*/m)\).

Scale the ellipse by \(1/m\) after completing squares and
applying \((\sqrt6,\sqrt8)\). Parallel strands have separation
\(D_*=2\sqrt{48}m/\lambda_*\). At most
\(1+4A/(mD_*)\le1+2A/m^{3/2}\) strands meet the outer disk.
At signed distance \(z\) the total chord length is
\[
 H(z)=2\big(\sqrt{(r_+^2-z^2)_+}-\sqrt{(r_-^2-z^2)_+}\big),
 \qquad r_+^2-r_-^2=E/m^2 .
\]
Each positive superlevel has at most two components.
Integrating the count of equally spaced distances gives
\(\sum H\le\pi E/(m^2D_*)+4\sqrt E/m\).
Each strand holds at most \(4+2H/\max(\lambda_*,M_*/m)\)
sites. Summing yields (2), since \(\pi/\sqrt{48}<1\).
No lower bound on the reduced length is assumed.

The direct traversal still starts \(m\) charts for each
branch and row. Its upper budget for strands scales as
\(m+2A/\sqrt m\), minimized near \(m=A^{2/3}\).
This bound has leading exponent \(2L/3\), about 110.73
million. The [nonlinear reader](prime_norm_half_lottery_runs.md)
already has \(2^{99657858}\) initial calls per packet.
The constant number of reads for a signed run alone does
not meet the acquisition threshold.

## Many false matches in the actual rounded bins

### Shared witnesses for an entire interval of fine splits

Take any common split \(\lceil b/2\rceil\le h\le b\)
and \(0\le d\le10^7\). Put \(\rho=L-h\).
Cover the possible \(\rho\)'s by consecutive blocks
\([r,r+\Delta]\), starting at \(r=L-b\), using
\[
 \Delta=\min\left(r-350,\left\lfloor
   \frac{L-r-30000000-1000}{5}\right\rfloor,
   L-\lceil b/2\rceil-r\right).
\]
Increment \(r\) by \(\Delta+1\). At a single specified
column in each row of one packet put
\[
 M_0=2^{L-r},\quad n=r-\Delta-102,\quad N=2^n,\qquad
                    T'=T+i'\,4M_0^2,\quad 1\le i'\le N .
\]
The largest displacement \(E=4M_0^2N=A2^{L-r-\Delta-100}\)
is at most \(AM2^{-100}\) throughout the block. The stride
is divisible by \(4M^2\) for every split, and by \(2^{b+10}\)
on the checked schedules. Thus the other rows are distinct
by the odd slope modulo 1,024 in anchor units. The displacement
fits well inside the slack of the physical label bounds.
A prime at \(T'\) supplies one site with a nonzero residual at
\(T\), and the same site can be used at every split in the
block. These primes contribute no additional search slots.

To see the rounded membership, require
\(|v|\ge A2^{-100}\) and a margin of \(M2^{-100}\)
from both ends of the centered low bins of both \(v,t\).
If \(|v|\ge A/4\), moving \(v\) that margin toward zero
decreases \(a_e\) by more than \(E\). The rounded root
lies in the same horizontal bin. Otherwise \(|t|>A/2\)
by the radius bound. Move \(t\) the same distance toward
zero. Its decrease in \(g\) exceeds \(E\). The original
\(t\) is in the clipped vertical domain since
\(a_e(v)-e>E\) by \(\rho\ge384\) and the lower bound on
\(|v|\). Both vertical inputs are available, so the two
bounds for \(a_e(v)\) in the [actual brackets](prime_norm_half_lottery_plateaus.py)
straddle its value. This also preserves the horizontal bin.

For a fixed slope, position and shift, any given integer
coordinate allows one residue for the other modulo \(2^b\)
by the odd divided differences. Each pair fixes at most one
start. The small-\(v\) interval costs at most
\((9/4)A2^{-100}\) coordinates. The two bin margins
together cost fewer than \(9A2^{-100}\) coordinates over
both axes since \(|v|,|t|\le A\). For the other coordinate
there are at most \((9/4)A/2^b\) choices. Including both
branches and dividing by \(K\), the expected loss per label
is below
\[
      2(9/4)(9/4+9)2^{21-100}<2^{-73}.
\]
Union over fewer than \(2^{27}\) fine splits costs less
than \(2^{-46}\) per label. This counts all sites before
asking for primality.

### A signed strengthening at the larger coarse moduli

Whenever \(a_*=\log_2 m\ge\lceil2L/3\rceil+90\), use the
[coarse packet certificate](prime_norm_half_lottery_orbits.md)
at \(a_*\). All fine parent matches lie in the coarse high
box and satisfy the coarse congruence. The same argument as
equations (5)–(8) there applies since \(J\) is a multiple
of \(m\), \(L-b\ge384\), \(F\) is divisible by \(2m^2\)
and \(3a_*-2L\ge270\). For a supplied neighboring displacement
the bound for losing a genuine site to weak classes is at
most \(2^{81+2L-3a_*}\). Summing this geometric series over
the indicated \(a_*\) gives less than \(2^{-188}\), even
using the old two-packet union bound separately for one label.
A surviving class contains at most one possible high point
over both branches and all rows, and its slot is unique.
The displacement is a multiple of \(4M^2\), so the first
complete primitive trace in that class is **+1**, including
all its fine children. Another term cannot cancel it there.
For smaller coarse moduli the following count concerns
occupied groups before signed aggregation.

### Probability and scope

Assume Dirichlet GRH for the prime supply. Let \(Z\) count
neighboring primes in one block and packet over the 1,024
rows, \(\mu=1024N p_-\), \(p_-=1.30288\cdot10^{-8}\)
and \(p_+=1.30289\cdot10^{-8}\). With
\(a_Z=\lfloor(\log_2 K)/2\rfloor-110\) the
[previous two-moment calculation](prime_norm_half_lottery_orbits.md)
gives \(\mathbb E Z\ge\mu\) and
\[
 \frac{\mathbb E Z^2}{\mu^2}\le 1+\eta=
 \frac{p_+/N+18(1+2^{-190})1.12/(a_Z\log2)^2
 +1023[p_+^2(1+106.325/N)+2^{-200}]}{1024p_-^2}.
\]
The only odd primes above three entering a same-row
difference divide the difference of the two indices.
Across rows the step in the second index is a power of
two in anchor units, a unit at every extra odd prime in
the row gap and slope stride. This retains the balanced
occupancy and endpoint bounds with the new \(N\ge2^{248}\).

Cantelli for \(Z<\mu/16\) and Markov for the two losses
at \(\mu/32\) give failure at most
\[
 f=\eta/(\eta+(15/16)^2)+32(2^{-46}+2^{-188})/p_- .
\]
On success more than \(2^{n-22}\) witnesses remain.
For (2) use \(M_*=M_0\) because every displacement obeys
the largest parent modulus. Use the smallest possible
\(\log_2 m=a_0=L-r-\Delta-10^7\). The logarithm of the
capacity is bounded above by
\[
 c_0=2+\left\lceil\max\left(2,3+L-3a_0/2,
       2(L-r)+2+n-3a_0,3+(1+n)/2\right)\right\rceil .
\]
Allow all 2,048 row and branch choices in one group.
Thus \(2^{n-33-c_0}\) is a lower bound for distinct groups.
For each block the two independent packets both fail with
probability at most \(f^2\). Union over blocks gives the table.

| \(b\) | Blocks | Minimum \(n\) | Minimum group exponent | Single failure upper | Simultaneous probability lower |
|---:|---:|---:|---:|---:|---:|
| 110,730,997 | 6 | 39,219,301 | 360 | .020897 | .99737 |
| 166,096,015 | 23 | 248 | 85 | .037320 | .96796 |

Consequently a common choice of split and grouping depth
may be made after observing the draws. At least one packet
has the stated occupancy for each choice, and which packet
works may vary by block. This does not assert that one
particular packet works at every split or that the first
packet is always followed by the second. At the smallest
exponent even one bit per explicit group exceeds \(2^{18}\)
years at 320 decimal GB/s. The statement uses the unscreened
positions. The separate selection test below includes the
full small-prime screen.

## A moving boundary from four axis lines

Put \(H=110730990\). For \(H\le h\le b\) the following
indicator is exact for the original rounded cell list. For
fixed \(e\) let \(\alpha(x)\) be the minimum of \(a_e\)
in the centered integer bin at \(Mx\), and \(\gamma(y)\)
the minimum of \(g\) in the bin at \(My\). Let \(\tau(y)\)
be the maximum of \(g\) in that bin. Write \(o(x)=x+1\)
for \(x>0\) and \(o(x)=x-1\) for \(x\le0\). Then
\[
   (x,y)\text{ is present}\quad\Longleftrightarrow\quad
   \alpha(x)+\gamma(y)\le T<\alpha(o(x))+\tau(y).            \tag{3}
\]
The outer closed endpoint is the first point of the horizontal
bin admitted at the smallest vertical value. The inner endpoint
leaves this bin when the next outward integer is admitted,
giving the strict upper cutoff. At \(x=0\) both sides must
leave, so take the larger of \(a_e(-M/2-1)\) and \(a_e(M/2)\).
It is the former on both branches. If the height interval
is still clipped by \(g(t)\le T-e\), the difference between
\(T-e\) and the largest admitted \(g(t)\) is below \(16A+12\)
by one vertical step. Since \(M^2/16>16A+12\), both inner
horizontal endpoints then round to zero, and the right
inequality in (3) is automatic. At smaller splits (3)
can include extra cells.

Move the vertical endpoint one integer outward too, replacing
\(\tau(y)\) by \(\gamma(o(y))\). At \(y=0\) the larger
vertical endpoint occurs at \(-M/2\), so this is still
a one-step increase. Define
\[
 D=\{(x,y):\alpha(x)+\gamma(y)\le T\},\qquad
 O(x,y)=(o(x),o(y)),\qquad E^+=D\setminus O^{-1}(D).
\]
This padding always retains all genuine sites. At the large
splits the change interval per cell has length at most
\(16A+12\) on the relevant bins. There are at most
\(2(2R+1)^2\) cells over both branches, \(R=A/M\).
With \(R_H=A/2^H\), the number of intervals across all
\(h\ge H\), positions and packets is below \(2^{32}R_H^2\)
by summing the geometric series. At fixed slope, the chance
of falling in one interval is at most
\(((16A+12)/2^b+1)/K\). The total is below
\(2^{-55000000}\). This last estimate concerns the original
random starts and requires no primality assumption.

The inverse of \(o\) exists except at zero and one. Thus for
any weights,
\[
 \sum_{z\in E^+}w(z)=
 \sum_{z\in D}\big(w(z)-1_{z\in\operatorname{im}O}w(O^{-1}z)\big).
                                                                    \tag{4}
\]
Constant weights give just the union of the four axis lines
\(x=0,1\) or \(y=0,1\) in \(D\). Their lengths follow by
quadratic inversion, subtracting intersections. This computes
the padded **cardinality** without walking the boundary.

For the actual affine parent weights at \(h=b\), fix branch
zero and a low \(s\). The test is
\(x=U_s+L_s y\bmod 2M\) with \(L_s=3\bmod4\). In the
square \(2\le x,y\le R/4\), always inside \(D\), the two
terms of (4) cannot both be one since \(L_s\ne1\bmod 2M\).
The intercept is uniform modulo \(2M\) over the starts,
with fixed slope, by the odd difference quotient. Thus the
expected count of nonzero differences **before combining
low inputs** is at least \((R/4-1)^2>R^2/17\), summing
over \(M\) low inputs.

For comparison condition on the quotient of the start by
\(2M\). The intercept is still uniform. The possible targets
then span at most \(2M^2\), so the union of padded boundaries
lies in a scaled annulus of half-width 12 around the initial
radius divided by \(M\). Indeed the coordinate perturbation
from a center to either endpoint in (3) or its padded version
is at most \(1/2+2/M\) per axis in scaled units, and the
change in scaled radius is less than one. Cover the integer
centers by disjoint unit squares in \((x,y)\), expanding the
scaled annulus by three. Its area divided by \(\sqrt{48}\)
is below \(512R\) per branch. Each center has marginal
weight \(1/(2M)\) per low input. Hence the expected total
active boundary terms over both branches is below \(512R\).
Moving the difference into the disk expands the work for
this explicit reader. The calculation leaves open the
cancellation **after** summing over low inputs.

## Scalar profiles after summing every address

### Cyclic shifts and forced zeros

On a length \(2^s\) sequence of consecutive offsets with
power-of-two degree step, form a word \(a(z)\) of the
signed-site count modulo two. Use either the actual mask
on each target or any subset of sites, including the fixed
original mask. A label with valuation one at five has no
sites by the inert-prime obstruction. The rank of all cyclic
shifts over \(\mathbb F_2\) is
\[
            2^s-\operatorname{ord}_{z=1}a(z)
\]
with rank zero for the zero word, by
\(z^{2^s}-1=(z+1)^{2^s}\). Rank at most \(D\), a power
of two dividing \(2^s\), is equivalent to period dividing
\(D\), by multiplying by \((z+1)^D\).

For \(s\ge4\) every 16-member fiber modulo \(2^{s-4}\)
contains a forced zero. Indeed its label step is a unit
at five, giving at least three multiples of five, at most
one a multiple of 25. A nonzero word has rank above
\(2^{s-4}\). A predictor of rank at most that cutoff must
make at least one error per 15 actual ones, by comparing
each constant fiber prediction to its ones and zeros.
This applies to the common sequence of \(N\) offsets above
after summing **all** heights, classes and branches for
one position. On the good event some row has density above
\(2^{-32}\) from its share of the prime witnesses. It also
applies directly to the actual integer counts as the
original start varies. A sequence with extra odd factors
in the step can require a different inert prime.

### Boolean degree and sparse formulas

A prime-researcher derived the following independent
obstruction. For the nonzero word as a function of the
\(s\) binary index bits, let \(d_0\) be its algebraic
degree over \(\mathbb F_2\). Then \(d_0\ge\lfloor s/10\rfloor\).
If all labels excluded by a screen including five are
assigned output zero, \(d_0\ge\lfloor s/5\rfloor\).

To prove the first case, let \(c\) be the index residue
where the label vanishes modulo 25 and take a primitive
25th root \(\omega\) in \(\mathbb F_{2^{20}}\). The function
\[
      (1+\omega^{n-c})\sum_{j=0}^4\omega^{5j(n-c)}
\]
is supported exactly where the label has valuation one
at five. Multiplying the word by it gives zero, with
ten nonzero modes including the constant. For the
zero-filled case drop the leading factor to obtain five
modes. Denote the mode count by \(q\).

Take a monomial of maximum degree with support \(S\).
If \(s-d_0\ge(q-1)(d_0+1)\), allocate a disjoint block
of \(d_0+1\) unused bits to each nonconstant mode \(r\).
On its bit \(j\) apply the linear functional with weights
\((1,\omega^{-r2^j})\) at inputs zero and one. On \(S\)
use \((1,1)\) and otherwise evaluate at zero. Apply the
tensor product of all these functionals to the zero identity.
Every monomial misses at least one bit in the block of each
nonconstant mode, killing that mode. For the constant mode
only the chosen monomial contributes, with nonzero factors
\(1+\omega^{-r2^j}\). The contradiction proves the bound.
The same proof holds for every restriction to free bits,
since all their individual steps are units at five.

Suppose a formula is an XOR of \(B\) conjunctions of bit
literals, allowing negations. Choose \(t=\lfloor s/3\rfloor\)
free bits uniformly and freeze the rest to fair bits.
With probability at least the density \(\epsilon\) the
restriction is nonzero. It then needs degree at least
\(k=\lfloor t/q\rfloor\). A term of width \(w\) with \(Y\)
free literals survives with probability \(2^{-(w-Y)}\).
Its probability of surviving with \(Y\ge k\) is at most
\[
  2^{-k}\mathbb E[2^{2Y-w}]
  \le 2^{-k}\big((1-t/s)/2+2t/s\big)^w\le 2^{-k}.
\]
Expand the product over its literals and bound the chance
of any specified \(j\) being free by \((t/s)^j\).
Union gives \(B\ge\epsilon 2^k\). For a formula with
error fraction \(\eta\) the same bound uses
\(\max(0,\epsilon-2^t\eta)\) in place of \(\epsilon\).

At a fixed physical slot and slope the [prime supply](prime_norm_half_lottery_runs.md)
under Dirichlet GRH gives density above \(2^{-27}\) on
all \(K\) starts, including when screen failures are
zero-filled. The term count therefore exceeds \(2^j\)
at the following exponents.

| \(b\) | Unscreened exact parity | Screen failures filled with zero |
|---:|---:|---:|
| 110,730,997 | 7,382,032 | 14,764,091 |
| 166,096,015 | 5,536,531 | 11,073,090 |

These exponents concern explicit sums of bit conjunctions.
Factored circuits can generate many monomials. Arbitrary
values on excluded labels would invalidate the zero-filled
argument. The next calculation permits arbitrary behavior
on all discarded slots.

## A screened selector missing one shift

The previous lower bounds concern a whole output or a set
of explicit witnesses. The next bound concerns the probability
of proposing just **one genuine prime** across the two
packets, even with the full moving real masks in a range of
splits and free recognition of every potential completion.

### Information and exceptions

Let \(W\) be the product of primes from five through
\(2^{22}+1\). By the [central-binomial estimate](prime_norm_half_lottery_trace.md),
\(\log_2 W<w=8388631\). Take
\[
 s=\log_2K-2(L-H)-w-128,\qquad N=2^s,\qquad D=WN/2.
\]
In each packet split the start interval into full blocks of
length \(WN\) and a possible tail. Within a full block write
\[
              a=jWN+\alpha+Wn,\quad 0\le\alpha<W,\quad n<N .
\]
Give the policy both slopes, both \(j,\alpha\), each
\(n\bmod N/2\), independent coins, **every** small-prime
residue and all complete moving rounded masks at every
position and \(H\le h\le b\). Thus the only ambiguity in
each full block before the masks is the half-shift of its
\(n\). In particular the first \(s-1\) binary digits of
the actual start are known. The screen is identical throughout
the block at a given \(\alpha\), since \(W\) contains all
its primes. Give full success for any incomplete tail.

By (3) each cell has at most two transitions in the start.
Over all \(h\) and positions within one packet this gives
fewer than \(2^{32}R_H^2-1\) transitions, since
\(36(4/3)\cdot1024\cdot32767+1<2^{32}\).
Throw out every whole block intersecting a transition,
even in a different residue class. Including the tail the
probability is below \(2^{32}R_H^2WN/K<2^{-96}\) per draw.
The remaining half-shifts give independent fair bits after
fixing all the observations. The two-packet charge for the
exceptions is below \(2^{-95}\).

### Which scalar features preserve the ambiguity?

Allow arbitrary adaptive queries, arithmetic and decoding
of the observations. Also allow any number of cyclic features
of \(n\) that are invariant under \(n\mapsto n+N/2\).
This includes binary words of cyclic rank at most \(N/2\).
For joint queries require the bound separately in either
index for every fixed other index and fixed query parameters.
The observations agree by induction on the transcript.
A rank bound on the **answer over all cyclic shifts** is
different from rank across an arbitrary rectangular cut.

There is a version with carries. Work modulo \(2^u\),
\(1\le u\le s\). If the module generated by the \(N\)
cyclic translates needs at most \(2^{s-u}\) generators,
the entire value has period dividing \(N/2\). Indeed let
\(E\) be cyclic shift on this module \(V\). On \(V/2V\)
the dimension is at most \(2^{s-u}\), and \(E-I\)
is nilpotent since \(E^N=I\). Hence
\((E^{2^{s-u}}-I)V\subseteq2V\). If
\((B-I)V\subseteq2^j V\), squaring gives
\((B^2-I)V\subseteq2^{j+1}V\) for \(j\ge1\).
After \(u-1\) squarings the difference is zero.
This argument includes torsion and arbitrary final bit
extraction. A cyclic linear realization in \(d\) registers
over the ring has a translate module generated by at most
\(d\) elements, by the submodule theorem over a principal
ideal ring followed by the output map.

The threshold is sharp. For \(r=2^{s-u}\), the sequence
\(\binom nr\bmod 2^u\) uses at most \(r+1\) generators
by Vandermonde's identity. It repeats after \(N\) and
changes by \(2^{u-1}\bmod2^u\) after \(N/2\), since
\(\nu_2\binom{2^j}{i}=j-\nu_2 i\) for \(1\le i\le 2^j\).
All lower \(i<r\) vanish in the latter difference. At
\(u=s\), even the ordinary counter \(n\) can distinguish
the pair. For rational cyclic rank below \(N/2\), absence
of the primitive \(N\)-th root component follows directly
from the cyclotomic degree \(N/2\). Exact common divisions
then preserve the period. These statements permit a small
circuit with a high-rank output to escape the bound.

### One proposal and the error needed to escape

Assume Dirichlet GRH for the marginal estimates. Let
\(P=1024\cdot32767\). Pair each full-block start with the
other half, and map tail starts to themselves just to define
a measure-preserving permutation. The chance that either
completion in one packet has any prime is at most \(2Pp_+\).
Use independence **between packets** to bound the union
by \(1-(1-2Pp_+)^2\). Except when a single slot is prime
under both completions, choosing such a possible prime
gives conditional success at most one half.

For a fixed position and slope bound the probability of
a twin at starts \(a,a+D\) over the full interval using
the [two-root large sieve](prime_norm_prefix_message.md).
The extra primes above three dividing the difference all
divide \(W\), giving the upper
\[
 \tau=\frac{18\cdot10(1+2^{-190})}{(a_Z\log 2)^2}.
\]
The factor \(\prod_{p\mid W}p/(p-1)<10\) follows from the
[Rosser–Schoenfeld product estimate](https://doi.org/10.1215/ijm/1255631807)
at \(2^{22}+1\), with the two and three factors removed.
This sieve bound applies to the full positive shift. Restrict
to legal lower partners and charge both orientations, hence
at most \(2\tau\) per slot. Across the two packets a twin
can add at most \(4P\tau/2\). Combining all terms gives
\[
 \Pr(\text{one chosen prime})\le
        \frac{1-(1-2Pp_+)^2}{2}+2P\tau+2^{-95}.               \tag{5}
\]

| \(b\) | Block bits \(s\) | \(\tau\) upper | Proposal upper |
|---:|---:|---:|---:|
| 110,730,997 | 102,342,203 | \(3.056\cdot10^{-14}\) | .49210533 |
| 166,096,015 | 46,977,185 | \(5.433\cdot10^{-14}\) | .49210692 |

If an arbitrary predictor agrees with such a policy except
on a fraction \(\xi\) of the draws, add at most \(\xi\)
to (5). Reaching one half requires a disagreement rate
above .007893 even granting success on every departure.
The bound permits exhaustive calculations on both possible
starts and free verification after choosing. It does not
apply to a policy using the actual hidden bit before choosing,
to a nonperiodic feature, or to multiple proof attempts.

There is also an approximation bound independent of the
proposal rule. At each fixed slot the probability that
the actual label is prime and its partner has zero signed
parity is at least
\[
        p_- -2\tau -1.259\cdot10^{-9}-2^{-95}
        >1.17696\cdot10^{-8}.
\]
Use the [composite mark upper](prime_norm_half_lottery_euler.md)
on the measure-preserving partner. Both completions survive
the screen because one is prime. For each such pair a common
prediction makes at least one error. Thus the expected
number of erroneous retained bits across both packets exceeds
.78982. This is a mean number of errors. Their occurrence
need not be independent.

## Reproduction, charges and decision

[Replay script](prime_norm_half_lottery_strands.py) on one
low-priority Apple M4 thread. The panels are exhaustive in the
specified ranges and require no fitted parameters.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_lottery_strands.py
~~~

* The 126 panels covered 4,032 charts, 1,260 with an even
  shortest direction, and 36,093 projected lines. All 4,647
  site projections agreed with the 1,310 distinct direct site
  records before repeating across depths. Of 4,079 occupied
  lines, 178 needed both residue classes. Keeping the better
  single class still lost 191 projections. Ignoring the real
  clips gave 21,702 false positive lines. The 4,524 clipped
  runs canceled 233 opposite-sign pairs on their respective
  lines. Retaining the first sign throughout failed on 71 runs.
  Only six direct reads were saved on this small grid. The
  separate 12 long-line tests saved 490 reads and the merged
  triangular-number control failed with a two-sign period in
  118 of 240 cases. Across the two rounded resolutions 1,759
  neighboring entries were inside and 659 outside. All 143
  inward certificates succeeded. An independent prime-researcher
  check of positive offsets only gave 4,248 projections and
  147 two-class lines, using an independently chosen shortest
  vector in ties.
* For 22,272 indices the discriminant scan agreed with the
  separate divisor-character count. In addition to the small
  cases, use \(T=49\cdot256^2/16+c,\ c=0,13,47\), step eight,
  256 entries and bin size 64. There were 3,563 forced zeros
  and 293 odd labels divisible by 25. The three tables
  (actual, frozen, zero-filled at multiples of five) had
  5,465, 166 and 5,172 ones. Their best period-\(N/16\)
  approximations made 5,461, 166 and 5,170 errors. Three
  frozen tables vanished. Among nonzero profiles the largest
  rank deficits were 4, 4 and 5 and the minimum degree was
  within one of the full bit width. All 33 direct binary
  eliminations agreed with the Taylor transform. A separate
  in-memory prime-researcher implementation checked 86,016
  entries at 10, 12 and 14 bits, with degrees \(s\) or
  \(s-1\) in all 24 raw and zero-filled tables.
* The diagonal replay used 21,935 disk cells in 160 branches.
  The axis cardinality gave all 6,303 padded boundary cells,
  versus 5,844 ordinary cells. Clipping the vertical range
  accounted for 154 of the extra entries in the intermediate
  test (3). The weighted formula passed all 3,968 checks.
  Substituting just axis weights failed 1,526. The 3,227 active
  padded hits became 17,383 nonzero differences, leaving 10,595
  nonzero integer coefficients and 8,665 odd coefficients
  after pooling the low inputs.
* For the selection toy take wheels 5 and 35, block widths 8
  and 32 in wheel units, three full blocks and optionally one
  ninth of another, rounded down. Use four slots, step four in
  the anchor, and target spacing 32,768. For edge controls use
  initial targets \(24512-WN,57217-WN,57991-WN\).
  The first checker failed at the upper boundary described
  above. A follow-up hand-summed threshold was one too high,
  corrected by computing the integer expression directly.
  The independent formula then matched all 96,704 comparisons.
  The 4,800 ordinary pairs contained 912 twins, with 176
  additional tail starts. Of 7,200 edge pairs 3,388 changed
  masks and 1,298 had a twin. All two-packet optima respected
  the paired upper bound, which was nonvacuous on all eight
  ordinary panels and vacuous on the twelve edge panels.
  The 531 carry checks included all 33 sharp transitions.
* Seven timed local runs including component checks, diagnostic
  and failed runs used **25.38 M4 CPU seconds**, 26.27 summed
  wall seconds and 72,187,904 bytes peak RSS. The final replay
  took 6.95 CPU and 7.12 wall seconds. The two independent
  in-memory checks were untimed. No GPU or cloud search.

Retain the two independent packets, possible overlap, no prior
exclusions, and [optional screen](prime_norm_half_lottery_sharing.md)
with prime generation through \(2^{22}+1\), reductions,
2,048 row starts per prime and all strikes. Under Dirichlet
GRH, proof-eligible prime starts at a fixed slope and position
exceed \(2^{221461753}\) or \(2^{166096735}\). The
.52667404 and .52470821 [conditional floors](prime_norm_half_lottery_runs.md)
before additional caps require exact acquisition in budget.
Charge 110,730,897 or 83,048,388 input bytes at 16–80 seconds
per 41,524,201 bytes rounded up, 10,800 seconds setup,
four .001-second actions per position, the reusable
4,194,176-byte bitmap, selection, output, 75 reserve days,
one deterministic proof and independent signed replay. Each
path costs 553,654,609 or 498,289,591 squares and 996,578,221
or 830,483,167 linear steps at .0066899224 and 0–.001 T4
seconds respectively. The remaining 15,375,589–17,368,916
or 16,448,608–18,109,703 seconds must cover the screen,
chart and index generation, reduction, root and interval
solves, signs, memory, final residuals, retries and handoffs.

No method here acquires the required answers within that
time or shows measured prime enrichment. The [direct model](prime_near_precision.md)
gives **139,017–159,354 calendar years for 50%** on one M4
thread and one T4 using pilot prices and independent final
survivors. No qualifying discovery. The December 20 checks
of the [EFF listing](https://www.eff.org/awards/coop)
and [rules](https://www.eff.org/awards/coop/rules) in the
[earlier note](prime_norm_half_lottery_balls.md) apply.
The $150,000 tier requires at least 100 million digits,
earliest verifiable UTC deterministic proof of a distinct
integer, open methods and code, hardware and timing records,
unrestricted redistribution, independent checking and a
published citation after EFF-approved refereed review.

### Next experiment

Pool the affine impulses over **all** low inputs first.
On each quadrant the difference in (4) compares two parallel
families of shifted lines on a disk. Test whether summing over
the intercepts first cancels these differences on long blocks.
Use the conic relation between the intercept change, slope and
first derivative to count correlations on the actual short
square inside the disk. Compare to the complete-plane
[secant calculation](prime_norm_half_lottery_plateaus.md)
and test the short-range errors. Try a common diagonal stride
that kills a whole slope class at once. Include every boundary
strip introduced by a longer jump. Require a scalar parity
reader, a way to distinguish the two screened half-shifts
and an acquisition cost before crediting an improvement.
