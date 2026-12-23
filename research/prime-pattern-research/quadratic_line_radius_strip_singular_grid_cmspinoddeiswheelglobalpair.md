# A larger prime-pair sieve level by keeping the full dyadic graph

## Protocol · 2026-12-19

The [two-lift test](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelliftgap.md)
needs a uniform estimate on prime pairs. The
[previous pair proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelpair.md)
fixed both coordinates at dyadic precision
\(D=2^{111490646}\) before counting. First
test the simpler estimate from the minimum of
a nonzero integral norm on its resulting balanced
box. Then keep the entire oriented graph modulo
\(D\) live. An odd congruence in the Selberg
expansion should be a coset of an ideal with a
balanced generator. In the two remaining variables
the graph is transformed by an affine bijection.
Try a complete Fourier bound on rectangles and
tile the real parallelogram. Target level
\(J_0=82820000\) with total absolute sieve
remainder under \(2^{-256}\) for the full pair
sum. Include the cases of a product of intersections,
a very small real box, both sides of the real
boundary and the zero frequency in just one
coordinate. Charge every expansion term at the
worst sign. Have an independent prime-researcher
audit the estimates.

For arithmetic checks use small exact products
of split primes, ideal congruences, balanced
generators, all dyadic Fourier frequencies through
eight bits and direct physical boxes. Compare
the affine change against brute residue counts,
signed expansion of the pair union including
intersections, and complete versus incomplete
rectangle sums. Include bad choices omitting
the intersection or the axis frequencies. Reject
any identity at the first mismatch. Use only tiny
single-process local runs, no production exponents.

### Schedule before the first run

Use the original wheel with \(K=166490646\),
\(\ell=47693,\ d=111490646,\ r=175/1024\) and
the same three credited angular pieces and full
physical scan as in the [previous plan](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md).
Try \(q=2^{15},\ldots,2^{18}\) and nonpowers
from 132,000 to 210,000 at step 2,000. For each
take \(s=\lceil\log_2 q\rceil\),
\(R'=M2^{K-\ell-s},\ T'=qR'\).
Count \(s+2\) adaptive slot descents. Try the
nearby lower height \(r=702/4096\), a dyadic
fraction below \(3-2\sqrt2\). Keep 4,096
equiprobable height slices for both. Require
the same proof and replay eligibility. Use a
.002 loss budget, price generation and the
whole schedule including rounding and retries,
and compare the total scalar requests with 404.
For a winning shape check the preceding number
of draws, exact wheel bits and population,
34-bit accumulator and both witness and false
losses independently. A lower request count
alone earns no wall-time speedup.

For nonpower controls take \(q=3,5,6,7\)
on small pure and odd wheels. Check the joint
draw law, both signs, true integer sums and
ideal parity at every node including padding,
prime copy credit, and the sign and spacing
of the decoded leaf. Test the failure of using
the old size after changing the step. Compare
two independent computations of the winning
sieve bound and row price.

An independent sampling audit before running the
scan found that the equal-height-slice proof needs
\(3\mid q(2^k-a)\) for \(r=a/2^k\). Use 702/4096
only where \(3\mid q\), and add \(2809/16384\)
throughout. This last ratio satisfies the test
independently of the width. Use the bounds
\(T'>2^{K-2}\) and \(2K-452\) in the false charge.

Before scanning, also charge the sharper number
of binary descents, the least \(b\) with
\(2^{2b}>8q^2\), which suffices by the exact
cone width. Test this choice on all controls.
When comparing widths, minimize draws plus this
cap, then maximize the modeled lower bound at
that cost. Check the coarser \(s+2\) cap too.

### Follow-up after the width scan

The scan selected \(q=176000,\ r=2809/16384\).
Check that case at the independently audited
level 82,800,000 as well as 82,820,000. Use
separate integer square-root rounding, direct
rational wheel products and rational powers.
Compare the .002 loss with an alternative .0005
using a wider accumulator. Compute exact caps for
both. Check the separate early split by residues
modulo three from the agent audit. One of its
children is identically empty, so a single
query identifies an odd child. Test all odd
starts in the nonpower controls for this split
and for signed binary lifting. Record any benefit
without assuming a free change of coefficient
implementation. Preserve the original .002 case
as the primary result.

## Result and scope

At \(J_0=82820000\) the new unconditional upper on
ordered pairs supports **151 independent starts and at
most 19 extractions** for a conditional lower probability
of .5009297739. The same primary plan also passes at
the separately audited \(J_0=82800000\). The first
moment and composite debit still use Dirichlet GRH.
A wider reader with a .0005 loss budget saves one more
start at the larger level. These are counts of calls to
a hypothetical evaluator. None of the computations
below evaluate a production row.

## The joint law

Keep the [original split and inert wheel](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelpair.md).
Its 3,263 split primes and 89 inert primes give
\(M\) of bit length \(\ell=47693\), with split fraction
\(\delta_s\) and total fraction \(\delta\simeq .1826444681190756\).
Write \(D=2^d,\ W=K-d=55000000,\ T=2^K\), and set
\[
 s=\lceil\log_2 q\rceil,\quad R'=M2^{K-\ell-s},\quad
 T'=qR',\quad X=T'^2,\quad r=a/2^k.
\]
Use the even \(y\) prime to three in \([rT',T')\)
and the oriented \(0<x_0<R'\) satisfying
\[
 x_0=1\bmod4,\qquad x_0^2-2y^2=1-D\bmod 2D,\qquad
                  (2y^2-x_0^2,M)=1 .
\]
As before choose a local wheel pair and one of the
two height classes modulo six. Lift the height by
\(6M\) and the unique oriented dyadic root combined
with the wheel address by \(DM\). There are exactly
\((1-r)T'/(6M)\) and \(2^{W-\ell-s}\) choices
respectively. For \(3\mid q(2^k-a)\) the height count
is still integral after division by 4,096 and even
by \(4096D\). Thus the slices have equal probabilities
and the total number of starts is
\[
                     H_*=(1-r)\delta X/(3Dq).
\]
For \(r=2809/16384\) the numerator difference is
13,575. For \(702/4096\) a multiple of three is
required in the width. This restriction concerns
the unranking and exact slice weights.

A uniform joint rank needs at most
\(2K-d-s-1+128\) random bits including a rejection
allowance below \(2^{-128}\), since \(q\le 2^s\)
and \((1-r)\delta/3<1/4\). All slot tests use
\(x=x_0+iR'\), both signs, \(3\nmid x\) and
\(N=2y^2-x^2>0\). This is one cyclic coefficient
with address \((x_0-1)/4\) and period \(R'/4\).

## First improvement with both low residues fixed

After also fixing \(y\bmod D\) and the pair of
classes modulo \(3M\), the two real intervals in
units of \(3DM\) have lengths \(U,V\ge 2^{54952285}\).
They give independent integer intervals after
endpoint rounding, still above this bound. The
[translated lattice discrepancy](quadratic_line_radius_strip_singular_grid_cmspinoddmaskprice.md)
is at most \(6(1+1/\lambda_m)\) where the minimum
uses the two lengths separately. For the homogeneous
difference of any expanded coset,
\(m\mid v^2-2u^2\). For a nonzero difference,
\[
         m\le |v^2-2u^2|\le 2\max(U,V)^2\lambda_m^2
\]
at the minimum. This avoids estimating the number
of possible prime divisors of every short vector.

Let \(Z=2^{2J_0}\). The Selberg coefficients have
absolute value at most one. Each prime in the least
common multiple has three allocations to the two
divisors. Its forbidden set is a union of at most
two parallel lines in each direction. Add the lines
and subtract at most four intersections, merging
coincident lines first. Thus the total absolute
weight at \(m\) is at most \(24^{\omega(m)}\le
\tau_{24}(m)\), where the latter counts ordered
factorizations. With \(1+\log Z<2^{27}\),
\[
 \sum_{m\le Z}\tau_{24}(m)\le Z2^{621},\quad
 \sum_{m\le Z}\frac{\tau_{24}(m)}{\sqrt m}
       \le 2\sqrt Z\,2^{621},\quad
 \sum_{m\le Z}\frac{\tau_{24}(m)}m\le 2^{648}.
\]
Sum the last factor first, using
\(\sum_{j\le z}j^{-1/2}\le2\sqrt z\) for the middle
bound. At \(J_0=54951000\) the normalized count
error per pair is below
\(2^{3+621+2J_0-2(54952285)}+
2^{5+621+J_0-54952285}\). Even this simpler change
reduces the old 386 starts to 352.

## Keeping the entire dyadic graph

Fix only the height slice and residues of both
coordinates modulo \(3M\), with their actual
probabilities. Pull back by the common step \(3M\).
Now the rectangle of **real** side lengths \(U,V\)
has
\[
  2^{K-\ell-22}\le U,V\le 2^{K-\ell},\qquad
  S=UV\ge 2^{332885862}.
\]
Indeed the side lengths are \(R'/(3M)\) and
\((1-r)T'/(12288M)\). Integer points must still
belong to the pullback of the preceding dyadic
graph \(\mathcal G\) modulo \(D\). This graph has
\(D/2\) points, one for each even height. Changing
a representative by \(D\) preserves its square
modulo \(2D\).

### Fourier discrepancy including the axes

At reduced conductor \(Q=2^k>1\), the magnitude
of the average of any primitive character on
\(\mathcal G\) is at most \(\sqrt{8/Q}\).
Here is a direct verification. Take \(y=2t\) and
the oriented binary root \(h^2=1-D\). The oriented
address in the binary integers is
\[
           x(t)=h+4t^2/h-8t^4/h^3+32R(t)
\]
with \(R\) an integral restricted power series.
The binomial expansion of \(h(1+8t^2/h^2)^{1/2}\)
has coefficient valuations \(2j-v_2(j!)\) at
\(t^{2j}\) for \(j>0\), giving the stated tail.
One may average over \(t\bmod Q\) since the
parametrization repeats after \(Q/2\).
For even address frequency and odd height frequency,
\(t\mapsto t+Q/4\) reverses the sign when \(Q\ge4\).
For odd address frequency use
\[
             \Delta_u\Delta_v x(t)=8uv\bmod16uv
\]
in dyadic divisibility. The mixed coefficients of
the quartic after division by \(uv\) are even.
Square the magnitude and group by shift \(u\).
When \(v_2(u)\le k-4\), translating the base by
\(v=2^{k-4-v_2(u)}\) reverses the summand's sign.
Only a fraction \(8/Q\) of shifts can survive.
For \(Q\le8\) the trivial bound suffices. An
invertible affine change modulo \(D\) preserves
the primitive conductor and this estimate.

For a half-open axis-aligned square of real side
\(b\), the integer graph count therefore differs
from \(b^2/(2D)\) by at most
\[
 128\left((b+1)(d+2)/\sqrt D+\sqrt D(d+2)^2\right).       \tag{1}
\]
Indeed Fourier inversion supplies \(1/(2D)\).
In each coordinate the zero sum is at most \(b+1\)
and the sum of absolute nonzero interval transforms
at denominator \(Q\) is at most \(Q(2+\log Q)\)
by a geometric sum. Include both choices of one
zero coordinate and sum \(Q^{1/2}\) and \(Q^{3/2}\)
over dyadic divisors. Rounding both endpoints in
the constant term costs at most \((2b+1)/(2D)\).
This proves (1), even for \(b<1\). For a rectangle
the same error holds with \(b=\max(U,V)\) and
main term \(S/(2D)\).

### Odd ideals and real boundaries

Every signed term at \(m\) is a translate of a
product of ideals in \(\mathbb Z[\sqrt2]\). At a
split prime one line fixes one component of
\(x+y\sqrt2\), and an intersection fixes both.
The step \(3M\) is a unit at these primes. The
ideal index \(n\) satisfies \(m\le n\le m^2\).
The ring is norm Euclidean by rounding both
coefficients of a quotient to nearest integers.
Multiply a generator by a power of \(1+\sqrt2\)
to put both absolute embeddings between
\(\sqrt n/2\) and \(2\sqrt n\). The multiplication
matrix and its inverse have sup operator norms
at most \(4\sqrt n\) and \(4/\sqrt n\). Its
determinant is odd, so (1) applies to the new
coordinates, including the coset translation.

The preimage parallelogram has area \(S/n\).
Write \(B=\max(U,V),\ A_0=\min(U,V),\ E=2^{1200}\).
Use a square mesh of side \(b=B/(E\sqrt n)\).
The whole parallelogram lies inside an axis-aligned
box of side at most \(8Eb\). At most \(2^8 E^2\)
squares meet it, and fewer than \(2^9 E\) meet its
boundary by counting vertical and horizontal crossings
of each edge, allowing both sides of a grid edge.
Compare the sums on contained squares and meeting
squares. After division by \(S/(2D)\) the error
for one coset is bounded by
\[
 \frac{2^9 B}{E A_0 n}
 +2^{17}(d+2)^2
 \left(\frac{E\sqrt D}{A_0\sqrt n}
              +\frac{E^2 D^{3/2}}S\right).                 \tag{2}
\]
The first term uses continuous boundary area.
The second includes (1) for all tiles, even the
boundary tiles in the upper cover. Small tiles
require no additional point count.

Sum (2) absolutely over the divisor expansion.
The first term is at most
\(2^{9+22+648-1200}=2^{-521}\).
For the two other terms the base-two exponents
are bounded respectively by
\[
 \begin{aligned}
 17+54+1200+1+621+J_0+d/2-(K-\ell-22),\\
 17+54+2400+621+2J_0+3d/2-332885862 .
 \end{aligned}
\]
At \(J_0=82820000\) the last line is \(-6801\)
and the preceding line is below \(-27000000\).
The original rectangle count differs relatively
from \(S/(2D)\) by less than \(2^{-1000000}\)
by (1). The normalized complete Selberg main term
is at most one. Dividing the entire expanded sum
by the actual conditional population thus costs
less than \(2^{-518}\) total error per position
pair. Fewer than \(2^{52}\) pairs and averaging
over the exact conditioning leave below \(2^{-256}\).
An independent prime-researcher also audited the
argument at \(82800000\), where the last raw
exponent before constants is \(-49893\).

No ideals, frequencies or real tiles at production
size need to be enumerated. This calculation bounds
a probability. The complete local densities and
Selberg denominator are the ones in the
[wheel pair calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelpair.md).

## Repricing the physical read

For the first member of an ordered pair retain
the [three angular pieces](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md).
They work for all the chosen \(r<3-2\sqrt2\).
At the small-norm end the upper translate has
height below \((3+2\sqrt2)rT'<T'\). Thus there
is one credited copy for \(2^{-128}\le N/X<1\)
and a second below \(2/9\) in this interval.
Use all positive physical partners for the other
member. Write \(Z_c,Z_p\) for the credited prime
count and the count of all prime positions at or
above this lower threshold. Then
\[
    [Z_p\text{ odd}]\ge Z_c-Z_c(Z_p-1).
\]
This only credits a lone prime. The full read
keeps all positions, and the discrepancy allowance
below includes smaller norms and composite marks.

Use the same three outward interval counts \(C_i\)
and whole-cone count \(F_i\) as before on slice
\(i\). The lower and upper endpoints in slot units
are rounded down and up. An interval of \(m\)
cells per sign costs at most \(2\lceil2m/3\rceil\)
after the exclusion modulo three. The list is
fixed by the slice and the classes modulo \(3M\).
A distinct partner is at distance less than \(3q\)
even in these enlarged lists. Only one residual
split prime above 65,536 can divide such a gap.
With \(I=1.197660572,\ \gamma=.6232\cdot.6931/2\)
and \(L=11/9-2^{-127}\), bound the first moment
below and the ordered second moment above by
\[
 \begin{aligned}
 A&=(1-2^{-256})\frac{3qL}{2(1-r)\delta(2K+1)\log2},\\
 B&=2\left(\frac{I(65537/65536)}
           {\delta_s\gamma(J_0-40)}\right)^2
              \frac{\sum_i C_i(F_i-1)}{4096}+2^{-256}.
 \end{aligned}
\]
The [progression and cofactor estimates](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcount.md)
use Dirichlet GRH. Here \(T'>2^{K-2}\) and
\(D/\sqrt X<2^{-54999998}\), so the same endpoint
errors fit within the allowances. All retained
norms exceed \(2^{2K-132}>10^{99999999}\).
In \([X/8,X)\) the class \(D-1\bmod2D,\ 1\bmod3\)
alone supplies more than \(2^{221490613}\) distinct
primes. The chosen shape has \(T'/T=.55471413448\ldots\),
so its stronger bound exceeds \(2^{221490615}\).
This is mathematical supply before any question of
discovery priority.

The [full-cone false-mark bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md)
allows four translates per ideal and norm range
at most \(2X\). For cofactors \(n\le 2^{160}\)
the prime logarithm is above \((2K-452)\log2\).
Keep the previous larger-cofactor, tiny-norm,
distance-exception and rank-rejection bounds,
using the weaker \(T'/T>1/4\) in the endpoint
errors. This gives per draw
\[
 f=\frac{12q\cdot .00000354}
      {(1-r)\delta(2K-452)\log2}+2^{-80}.
\]
In particular the larger-cofactor and tiny-norm
bounds after cancellation of \(X\) are unchanged
except for \(1/(1-r)\), and the residual endpoint
sum is \(O(qD(1+\log(2T'))/T')\) with constant
below \(2^{12}\). The distance bound divides
\(4(2X/D^2+1)(8X/D^2+1)\) by \(H_*\) and still
costs less than \(2^{-220}\).

For \(m\) independent starts the resulting lower
is \(1-(1-A+B)^m-mf-\epsilon\) for joint reader
loss \(\epsilon\). This requires independence of
the sampled starts only. Stop on the first odd
row. Successive reads on one of its two children
keep an odd residue class. At depth \(b\) with
\(2^{2b}>8q^2\) at most one physical signed index
can remain because the cone has width below
\(2\sqrt2 q\) in index units. Recover it by
intersecting the residue class with the actual
cone. One can instead split first modulo three
using one known empty class and one read. After
that \(j\) binary splits suffice for \(9\cdot4^j>8q^2\).
Both paths take at most 19 reads here. The latter
can save a read at other widths, such as 131,072.

The [signed linear construction](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsignedrow.md)
still works with \(Q=4T,\ J=R'/4=M2^{166442933}\)
and all padded slots \(-2^{19}\le i<2^{19}\).
Its geometric product now has 20 factors at the
root. The padded targets have magnitude at most
\(2M2^{K-\ell}<2T\) and the physical addresses
are inside \((-\sqrt2 T,\sqrt2 T)\). Hence
congruence still implies integer equality. At
depth 19 padding may leave two formal targets,
of which at most one can be physical.

The [integer mean calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelgraph.md)
has the same wheel and a main term proportional
to \(q(1+r)\). Its cube diameter bound uses
\(\sqrt{2T'}>2^{K/2}\), valid for the chosen shape.
The annulus error still fits \(2^{-18}\) relatively
and the absolute discrepancy before division stays
below \(2^{210000000}\), while \(H_*>2^{221490619}\).
Thus an upper for the mean integer count is
\(72323(q/65536)(1+r)/(1+175/1024)<194318\).
All decoded children are bounded by this root
count pointwise. For unsigned arithmetic modulo
\(2^w-1\), the joint overflow loss is at most
\(194318m/(2^w-1)\) by Markov and a union bound.
The remaining reader budget must cover any other
errors or timeouts.

## Numerical checks and resource budget

The [directed scan](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelglobalpair.py)
priced 102 shapes. Twenty-one tied at 170 calls
under the .002 loss. Among them \(q=176000\) and
\(r=2809/16384\) gave the highest lower bound.
The cross sum is 79,757,205,608,398. The rounded
values are \(A=.00923809414809,\ B=.00461906640462,\)
\(f=2.140553312\cdot10^{-7}\). At the old width
65,536 and old endpoint the three levels 51,900,000,
54,951,000 and 82,820,000 require 386, 352 and 249
starts, each with 18 possible binary descents.

The [independent check](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelglobalcheck.py)
uses rational products, separate integer square-root
rounding and exact powers with outward log constants.

| Level | Reader loss | Bits | Starts | Lower at one fewer | Lower at stated count |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 82,820,000 | .002 | 34 | 151 | .4986235024 | .5009297739 |
| 82,800,000 | .002 | 34 | 151 | .4984555404 | .5007614729 |
| 82,820,000 | .0005 | 36 | 150 | .4978065277 | .5001235024 |
| 82,800,000 | .0005 | 36 | 151 | .4999555404 | .5022614729 |

The wider 150-start alternative depends on the
larger level. The respective 151- and 150-start
overflow charges are below .0017080 and .0004242.
The primary plan uses at most 506,152 wheel digits
and 33,445,104,005 random rank bits. The alternative
uses 502,800 and 33,223,613,250. The same 75 reserve
days, two setup and decoding hours and modeled
86.06894–109.21294 T4-days for deterministic proof
and independent replay leave 15,612,801–17,612,443
T4 seconds. This permits **91,840–103,603 seconds**
per call for 170 calls or 92,383–104,216 for 169,
including generation, masks, long arithmetic,
summation, extraction, validation and retries.
No measured implementation reaches either budget.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelglobalpair.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelglobalcheck.py
~~~

The small checks covered 349,440 Fourier modes,
72 rectangles, 8,664 ideal translations, 1,920
nonzero norm bounds and 17,423 local unions.
Dropping the axes changed all 72 rectangles,
and omitting intersections failed 179 times.
Separate exact rank checks with \(r=1/4\) and
four equal slices reproduced all 40,992 starts
on miniature wheels 1, 5 and 7. At the selected
endpoint on wheels 1 and 5 the code checked
5,172 starts, 153,696 padded cells with independent
integer counts and ideal parity, 302,220 tree
nodes, 5,112 distinct credited primes and 6,428
credited occurrences. Both layouts decoded all
2,260 odd starts. The wrong stride changed 2,539
answers. Two preliminary checks caught the missing
selector at three in the toy credit counter. A
third rejected the conjectured 150 starts at the
lower level with a .0005 debit, as recorded above.
The scan and five check attempts cost **3.37 M4
CPU seconds**, 3.53 summed wall and 48,005,120
bytes peak RSS. No production powers or searches.
