# One reduction for a grid of signed addresses and heights

## Protocol · 2026-12-19

For the [unmasked law](quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole.md),
put one center in each of \(B=2^b\) equal height bands,
at a common random phase. Use the same signed low address
in every band. Predict that one extra integer column in
the [high equations](quadratic_line_radius_strip_singular_grid_cmspinoddeiscolumn.md)
will suffice to recover or exclude all \(B\) rows at once
for a given feasible low tuple. Charge the enlarged
kernel and any missed hits using the
[one-trace estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeisonetrace.md).
Include the ambiguity between the relaxed row coordinates
and the actual center and slot.

The first moment should add exactly across the banded
law. Test whether the squared slot count in the second
factorial moment improves enough to beat the previous
2,489 one-bit calls and 336 bitmap calls. Treat different
rows as dependent. At a split prime expect one, both
or neither of the split linear shifts to coincide. Check
the local correction and an upper on its sum over a row.
Use the previous setup, proof and replay, error allowances,
emission and late-test caps. For each band count with
\(1\le b\le8,\ 7\le s\le20,\ b+2\le s,\ s+b\le24\),
use \(2^s\) as the signed stride parameter and 256 common
phase slices. Compare to fresh independent rows at the
same width and to merging all the slots at one center.
All bounds are for preselected models, with no fit.

Check the partition, absolute norm, exact product counts,
row and column decoding on two complete tiny heights.
Check all local displacements at 7, 17, 23, 31 and 41.
Try dropping the one-sign adjustment. On fresh legal
plants with seed 401237, test four tuples each at
\(K=384,768,1536\) using the scaled gaps in the
preceding proof and twice those gaps. Include high phase
and high address changes. Require exact recovery or a
sound exclusion whenever the certificate passes. Record
every failure to certify. Check the same prefixes one
row at a time on a small batch. Reject an identity on
one discrepancy. Use a low-priority local core and no
production powers.

### Refinement after the joint replay

Reprice the same grids with the
[conventional preliminary strike](quadratic_line_radius_strip_singular_grid_cmspinoddeistoggle.md)
through \(2^{20}\) charged inside the emitter. Replace only
the mean emission bound by the established upper factor
.125676993. Keep the price of the 65,536 late screen
and the upper on false and late marks. Compare to the
318 single-center acquisitions with that strike.

## Result

One four-dimensional reduction and one rank-ten kernel
reduction suffice per **attempted low tuple for the whole
grid**. The computation uses two independent high words
for the center and address. On the full law the probability
of losing any actual tuple in 4,096 grids is below
\(2^{-339}\). At the smaller experimental widths a joint
certificate can fail even when all separate row certificates
pass.

Under Dirichlet GRH, using 8 centers reduces the one-bit
budget from 2,489 to **2,343 calls**, including the last
descent. With 32 centers the bitmap budget falls from
336 to **299 grids**, or from 318 to **283 grids** with
the preliminary strike. These are requirements on a
future evaluator. Each grid still has more than
\(2^{105355764}\) feasible low tuples before symmetry.
There is no measured production speedup.

## A partition into grids

Use the [full signed law](quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole.md).
Set \(K=166490646,\ d=111490646,\ T=2^K,\ D=2^d,\ W=K-d\),
\(q=2^s,\ B=2^b\) and
\[
    R=T/q,\qquad C=3T/(4B).
\]
Draw an even \(3\nmid y_0\) uniformly in \([T/4,T/4+C)\).
Use its unique \(a=1\bmod 4,\ 0<a<D\) with
\(a^2=1+2y_0^2-D\bmod 2D\). Take \(x_0=a+Dv\), with
\(v\) uniform in \(0\le v<R/D\), independently of \(y_0\).
Set
\[
        y_j=y_0+Cj\quad (0\le j<B),\qquad x_i=x_0+Ri
                   \quad(-2q\le i<2q).
\]
Keep all \(N_{ij}=2y_j^2-x_i^2>0\) with \(3\nmid x_i\).
Since \(3D\mid C\), every row has the same signed root,
coprimality and selector. The first interval has length
\(3\cdot 2^{K-b-2}\), giving exactly \(T/(4B)\) possible
centers. The number of grids is
\[
              H_B=\frac{T^2}{4DqB}.
\]
Half-open bands partition the original height interval.
Every ordinary start occurs in exactly one grid and row.
Thus the sum of any row statistic has expectation \(B\)
times the original expectation, even if individual bands
have different means. Independent draws apply at the
grid level. The rows within a grid share both random words.
Merging \(2^a\) different high address phases at fixed
height simply replaces \(s\) by \(s+a\), since splitting
\(i\bmod 2^a\) recovers the individual phases.

For the [reflected product](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
\(P=G(u,v)G(u^3,v^{-3})\), truncate its **output** to
\(T/8-1\le\deg_u<T/2-1\). In that polynomial read
\[
 [u^{y_0/2-1}v^{(x_0-1)/4}]P
       \pmod{2,\ u^{C/2}-1,\ v^{R/4}-1}.
\]
The brackets specify a residue class in both variables.
The truncation excludes the preceding and following
height bands. At each of \(b\) steps double the height
modulus and test one of the two lifts. Follow its parity
or infer the other from the odd parent. Then do the
same for \(s+2\) address bits. The index
\(j+B(i\bmod 4q)\) is unique because the positive shell
has \(|x_i|<\sqrt2T\). With index output, flip this bit
of a \(4qB\)-bit bitmap once per integer contribution.
An implementation must pay for the truncation, both
folds and every intermediate, or implement the same
selection on the recovered integer tuples.

## One more column

Take \(l=52677882,\ m=2^l,\ P_0=4229000,\ L=2^{P_0}\).
Both \(C,R\) are divisible by \(m^2\). For each feasible
low tuple \(r\bmod m\) the reduced affine origin \(w\),
two directions \(u,v\) and determinant \(c=[u,v]/m\)
from the [eleven-column construction](quadratic_line_radius_strip_singular_grid_cmspinoddeiscolumn.md)
work on every grid position. In its real basis
\(1,\epsilon\), where \(\epsilon=1+\sqrt2\), use the
right-hand side for \(x_0,y_0\) and append the column
\[
                    -c^2(C/m^2)(1+\epsilon)
\]
with integer unknown \(j\). Indeed the target has
coordinates \((y,x+y)\). The previous column
\(-c^2\epsilon R/m^2\) with unknown \(i\) is unchanged.
The matrix has rational rank two. Compute an exact
integer solution and the rank-ten kernel by a checked
unimodular Hermite transformation. Inconsistency
certifies an empty grid for that prefix.

Use weights \(L\) on the four linear coordinates, one
on the six relaxed products, \(L^2/(2q)\) on \(i\)
and \(L^2/B\) on \(j\). A true solution has length at
most \(\sqrt{12}L^2\) when the affine size checks pass.
The previous nearest-plane estimate gives at most
\(2^5\sqrt{12}L^2\) for the rounded solution if there
is a true lift. The two differ by less than \(128L^2\).
Require that all reduced kernel rows through the last
Gram–Schmidt length at most \(128L^2\) have zero first
four entries. As before **all** true lifts must then
have the four recovered coordinates. Cramer's formula
gives the sole possible tuple. Compute its two exact
coordinates \(x,y\), divide \(x-x_0\) by \(R\) and
\(y-y_0\) by \(C\), check the remainders, ranges, original
low residue, shell, progression and selector. Use these
recomputed indices even if a relaxed index disagrees.
To emit just once per twelve orientations, impose the
[canonical orientation](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md).
All child masks are restrictions on these exact indices.
Failing the kernel test leaves the prefix unresolved.

### Probability of missing a hit

The [one-trace proof](quadratic_line_radius_strip_singular_grid_cmspinoddeisonetrace.md)
continues to apply with its original constants. Here
are the changes to its count. For a failed certificate
some earlier row has nonzero linear projection and
length less than \(32\cdot128 L^2\), since the sum of
squared spacings through that last index costs at most
\(2^{10}-1<32^2\) times the last squared spacing.
Its two integer index differences have absolute values
below \(2^{13}q,\ 2^{12}B\). In the translated trace
identity add \(c^2(1+\epsilon)(C/m^2)j'\) alongside the
signed address term. The former box of four linear
and six translated product coordinates now gives at
most
\[
        (2^{14}L)^4 (2^{18}L^2)^6\,
           2^{15}q\,2^{14}B < 2^{16P_0+300}
\]
specifications per \(r\), since \(s+b\le24\). This
homogeneous row still prescribes the trace independently
of the unknown center above \(m^2\).

The short tangent, highly even direction and projected
line exceptions depend only on \(r\). The low law for
a uniform grid and a random feasible \(r\) is unchanged,
since the first band contains whole periods modulo
\(3m^2\). For actual tuples the partition multiplies
the previous low-event mass by \(B\), with expected
oriented tuple count below \(17qB\). Thus the same
three removals together cost under \(2^{-340}\) on
4,096 grids. The unique trace and the \(2^{4P_0-4000}\)
auxiliary points per failed low pair give the same
uniform exceptional fraction \(<2^{-1925581}\) outside
those removals. The absolute norm derivative gives
at most \(2^{3P_0+1507}\) actual tuples per failed
pair. Each specifies a unique grid, so the remaining
probability over all grids drawn is bounded by
\[
      2^{3l+15P_0+5807-(2K-d-s-b-2)+12}\le2^{-16155}.
\]
The combined debit fits inside the previous .002 joint
acquisition allowance. This part uses no GRH.

## The cross-row pair bound

Let \(Z\) count eligible prime positions above the
previous credit cut. Slice the first band into 256
equal pieces. Conditional on the piece, on \(y_0\bmod3D\)
and on \(v\bmod3\), the two coordinates vary independently
in steps \(3D\). There are \(2^{W-b-10}\) center lifts
and at least \(2^{W-s-2}\) address lifts. Their box
area therefore has base-two logarithm at least
\(2W-36\). The [two-position upper sieve](quadratic_line_radius_strip_singular_grid_cmspinoddeislocal.md)
with \(J=51900000\) has the same displacement, axis
and constant error estimates. Each prime still uses
at most four lines minus four intersections. Even
after summing the errors over fewer than \(2^{52}\)
ordered pairs the total is below \(2^{-256}\).

For distinct positions let \(h=i'-i,\ t=j'-j\)
and \(A=C/R=3q/(4B)\), an integer. At an odd split
prime \(p\) choose \(\rho^2=2\bmod p\). Write
\[
     n_p=[h+\rho At=0\bmod p]+[h-\rho At=0\bmod p].
\]
In the two independent split coordinates the survival
fraction is
\((1-1/p)^{n_p}(1-2/p)^{2-n_p}\le(1-1/p)^{4-n_p}\).
In the [twofold ideal harmonic lower](quadratic_line_radius_strip_singular_grid_cmspinoddpairprice.md)
remove one degree-one Euler factor per collision.
The remaining weights after collapsing prime powers
are dominated locally by the Selberg weights by this
inequality. Each removal multiplies the main upper
by \(p/(p-1)\). The total correction for a pair is
\[
                    E(h,t)=\prod_p(p/(p-1))^{n_p}.
\]
Only split divisors of \(h^2-2A^2t^2\) occur. This
integer is nonzero for distinct positions. Even the
enlarged cell lists have \(|h|\le 2\lceil\sqrt2 q\rceil-1<3q\), and
\(|At|<3q/4\), so its magnitude is below \(9q^2<2^{45}\).

For fixed \(t\) expand \(E\) as a positive combination
of residue indicators in \(h\), including all split
primes through \(2^{45}\). If \(p\mid At\), its local
factor is \(1+r_p[h=0\bmod p]\) with
\(r_p=(2p-1)/(p-1)^2\). Otherwise there are two distinct
classes, each with coefficient \(1/(p-1)\) in addition
to the constant. Thus the sum of local nonconstant
coefficients is always at most \(r_p\). By CRT the
sum of all coefficients divided by their moduli is
at most \(C_2=\prod_p(1+r_p/p)<1.071978650\).
The sum without division is at most
\(\prod_p(1+r_p)<26\) using the
[active-prime bound](quadratic_line_radius_strip_singular_grid_shortscan.md).

In phase slice \(z=0,\ldots,255\), put
\[
 H_j=\frac{256B+3(256j+z+1)}{1024B},
 \qquad
 m_j=2\left\lceil\frac{2\lceil\sqrt2 q H_j\rceil}{3}\right\rceil,
 \qquad M_z=\sum_j m_j .
\]
For each sign, \(\lceil\sqrt2 qH_j\rceil\) cells
cover all possibilities since \(0<x_0<R\).
The selector leaves two classes modulo three per
sign. Enlarge the row to those allowed cells in at
most four step-three runs. For a fixed source index
and a fixed target row, one residue modulo a split
squarefree \(a\) has at most \(m_j/a+4\) partners.
In the source row the bound improves to \(m_j/a+3\)
because all indicator classes there contain the
diagonal, which is excluded. This gives
\[
 \mathbb E[Z(Z-1)]\le
    2\left(\frac I{\gamma(J-40)}\right)^2
    \frac1{256}\sum_z
       \big(C_2 M_z^2+26(4B-1)M_z\big)+2^{-256},
\]
with the previous inert factor \(I\) and harmonic
constant \(\gamma\). The sum of band heights varies
less across the random phase than the height of a
single row. This reduces the squared-count term at
fixed \(qB\). No pairwise independence assumption on
primes or different translates is used.

## Conditional acquisition prices

Use the [original schedules](quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole.md)
with the last pair bound and the first, false, late,
exceptional and emission totals multiplied by \(B\).
For parity, the good-stop lower is the first moment
minus the pair bound, false and exceptional terms.
The bad-stop upper is the last two terms. For the
bitmap, use the previous consecutive-integer lower
on \([Z>0]\) and total caps \(2^{37}\) emissions and
\(2^{17}\) late tests. The optional preliminary strike
charges the full test of the odd predicate inside
the emitter. It applies to a single position, so the
emission upper also adds exactly over bands and uses
the earlier .125676993 factor. It preserves every
credited prime and only deletes other marks. The
late-test upper is kept in full.

| Read | \(s,b\) | First lower | Pair upper | Fresh grids | Calls | Conditional floor |
|---|---|---:|---:|---:|---:|---:|
| Parity | 14, 3 | .00122867875 | .00058841221 | 2,324 | 2,343 | .50303671 |
| Bitmap | 17, 5 | .03931772018 | .59860824907 | 299 | 299 | .50030133 |
| Bitmap and strike | 19, 5 | .15727088072 | 9.573135390 | 283 | 283 | .50049867 |

For parity, independent single-center calls at width
14 take 6,894 calls, and merging all slots at width
17 takes 3,091. The best prior width took 2,489.
The ordinary bitmap at widths 17 and 22 takes 777
and 336 calls respectively. The struck comparison
is 318 at width 23. The table minimizes call count
within the stated grid, breaking bitmap ties by floor.
Every row requires independent random **grids** with
\(2K-d-s-b-2\) bits per grid. The three plans need
514,744,217,148, 66,225,695,978 and 62,681,845,460
random bits respectively.

The two bitmap plans use 2 and 8 MiB per grid. Their
expected emissions across the whole plan are at most
1,719,088,924 and 817,954,906. Expected late tests
are at most 35.96 and 136.14. Charge 44,588.60 seconds
for the full cap in both, including when the preliminary
predicate would allow omitting the smaller later test.
Under Dirichlet GRH and the previous 86.06894–109.21294
T4-day proof plus replay, 75 reserve days, two setup
and decoding hours and .002 total read-error budget,
the allowed seconds per call are **6,663–7,517** for
parity, **52,067–58,755** for the ordinary bitmap and
**55,011–62,077** with a strike. These allowances charge
new random inputs, root lifting, all intermediate
work, configuration and clearing for each bitmap,
masking, every reduction and validation, reading
outputs and retries. The parity calculation prices
an implicit bit, without assuming an enumerator can
afford repeated emissions. A separate call for every
band would erase the reduction in call count.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinoddeisbatch.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeisbatch.py)
checked 3,509 complete split displacements. There were
3,276 zero-sign, 228 single-sign and five two-sign
collisions. Omitting the single-sign adjustment broke
the local Euler domination in all 228 such cases.
At \(K=7,8\) the 16 and 32 grid partitions covered
32 and 128 starts. Direct tuples agreed with folded
product counts on 296 and 2,400 selected slots, with
339 and 2,800 integer contributions. All eleven odd
descents recovered a marked position.

Use the same geometric size bound as in the column
replay with \(T-1\) as the common upper height.
The fresh sign-balanced plants at each width use
both \((s,b)=(14,3),(17,5)\). Shift the phase by
half the first band's width, preserving its range,
or toggle the highest free bit of \(x_0\). Both
changes preserve the affine origin.

| \(K,d,l\) | Recovered | Certified | Phase certified empty | Address certified empty | Doubled gap recovered |
|---|---:|---:|---:|---:|---:|
| 384, 258, 122 | 4/4 | 0/4 | 0/4 | 0/4 | 0/4 |
| 768, 514, 242 | 4/4 | 4/4 | 4/4 | 4/4 | 0/4 |
| 1,536, 1,028, 486 | 4/4 | 4/4 | 4/4 | 4/4 | 0/4 |

At the first width all 16 individual row certificates
for two eight-row grids passed despite the failed joint
tests. The measured controls check exact identities
and certificate behavior. A production evaluator and
independent validation of its timing remain open.
The scalar exploratory run, full replay and final
scalar refinement used .51, 2.28 and .56 M4 CPU
seconds, **3.35 total**, 3.43 summed wall and
36,110,336 bytes peak RSS. No target powers, fitted
rankings, accelerator or cloud use.
