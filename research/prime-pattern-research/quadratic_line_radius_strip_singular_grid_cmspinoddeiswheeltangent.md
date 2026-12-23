# Binary height sections of the two actual theta inputs

## Protocol · 2026-12-19

Start with the [height-only recurrence](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcode.md).
Determine the fewest affine lattices of oriented
quadratic input indices needed to describe a fixed
height residue after \(b\) binary sections. First
require each piece contained in the residue. Compare
an arbitrary XOR of pieces, and the possibility
of reusing shifted output series. Test a single
two-way section, its iterates and the reflected right
input with all shifts, integer carries and endpoints.
Look for a way to use one collection of low labels
through all 512 bits of the first block.

Write \(n=4a^2+2a+r^2\) using \(4a+1\) as the
oriented first coordinate. First try the tangent
line at each \(r_0\bmod2^{\lfloor b/2\rfloor}\)
of the correct parity. Include the linear correction
from the square of the step at odd precision.
Predict \(2^{\lfloor b/2\rfloor-1}\) lattice
pieces per height residue for \(b\ge2\).
Check how many different direction lattices survive
and whether every primitive height class actually
occurs before the physical cutoff.

Use all residues through \(b=10\) in the complete
parameter box and compare independent small integer
expansion at heights through 1,024. Use both signs
of the second coordinate and both possible height
orientations \(n\) and \(Y-3n\). Check that removing
the odd-level correction fails, and try a smaller
step. Test parity projection with overlapping affine
pieces separately. For exact matching keep the
physical cuts in place. Enumerate all 118,960
nodes of the prior miniature shapes, using the
new height sections to compute the actual lists.
Charge signed and cyclic address arithmetic.
One low-priority local arithmetic process at a
time, no target powers or fitting.

## Joint refinement before the runs

Allocate \(b\) low bits to height and \(l\) to
address. Compare giving every bit to height against
\(b=l+1\), which the [oriented box](quadratic_line_radius_strip_singular_grid_cmspinoddeistwist.md)
suggests should use a single rectangle per label.
Predict the exact numbers of contained affine pieces
\[
 2^{\max(0,\lfloor b/2\rfloor-l-1)}\quad(b>l),
 \qquad
 2^{\max(0,1,\lfloor l/2\rfloor,b)-b}\quad(l\ge b>0
      \text{ or } l>b=0).
\]
Take the unconstrained input as one piece. Seek
an XOR lower bound and a private monomial lower
bound after arbitrary shifts, including cyclic
addresses. Check each pair of depths through five
in a complete box. Check balanced binary lifting
of the physical inputs through six address bits
and use both coordinate signs in the tree
comparison. Check collisions separately on a
small wrapped and unwrapped example, with a
deliberate repeated translation as a control.

Independently test the three related arguments.
For the XOR test enumerate all affine cosets at
\(b=3,\ldots,7\) on the finite box, using cyclic
graph descriptions for nonvertical components.
Check the extremal weight, the chord displacement
and the effect of one extra lift on primitive linear
constraints. For the Pell map compare the positive
and signed charts through height 1,024, both
sides of the first section, all small residue
sections and the effect of the radius cut. For the
Poisson estimate count all occupied triple residues
through width three at every admissible even
\(y\le2048\), the total and second moments, and
complete centered residue sums including mixed
odd and even periods. These are exact identities
or illustrative finite counts. No inference of
production error rates from small examples.

### Additional orbit and variance controls before running them

For the independent Pell actions group the same
small integer shells into pairs of orbits and
test an upper of four pairs per group. For the
centered Fourier test, replace a separate bound
for every label by **one sum of squares over
all coordinate residues**. Approximate the
frequency after multiplying by the square of
the coordinate modulus. Predict a bound by a
constant times \(T^2\), independent of the modulus.
This would charge only the square of the target
count's relative denominator, about \(2^{6m}\)
in place of \(2^{11m}\) for three separate labels.
Test the scaled congruence on every frequency
of small complete periods and verify the summed
squared residual identity. Try even numerators,
mixed odd wheel moduli and a deliberately wrong
frequency restriction. Keep the zero mode removed
only after projecting off the mean on a shell.

## One affine piece at the balanced split

Use \(u=4a+1,\ v=2r\) and
\[
  n=4a^2+2a+r^2,\qquad
  e=r(r+4a+1)/2-2a^2-a.
\]
The simultaneous reversal of both signs chooses this
orientation uniquely in the [positive chart](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md).
For a prescribed pair \(s,z\) of residues of \(n,e\)
modulo \(2^{l+1},2^l\), respectively, there is one
rectangle
\[
              a=a_0+2^l i,\qquad r=r_0+2^{l+1}j.              \tag{1}
\]
Start with \(a_0=0,\ r_0=s\bmod2\). At level \(w\)
evaluate \(n_0,e_0\) at the two current representatives.
Put
\[
 p=(s-n_0)/2^{w+1}\bmod2,\qquad
 t=(z-e_0)/2^w\bmod2 .
\]
Add \(2^w p\) to \(a_0\) and \(2^{w+1}(p\mathbin{\rm XOR}t)\)
to \(r_0\). Indeed the two changes in the normalized
exponent digits are \(i,i+j\bmod2\) for binary steps
\(i,j\). All further lifts preserve these digits.
This proves existence and uniqueness through \(w=l-1\).

In these variables, using \(u_0=4a_0+1,\ v_0=2r_0\),
the two high coordinates are
\[
 \begin{aligned}
 (n-s)/2^{l+1}&=(n_0-s)/2^{l+1}
          +u_0 i+v_0 j+2^{l+1}(i^2+j^2),\\
 (e-z)/2^l&=(e_0-z)/2^l
          +(v_0-u_0)i+(v_0+u_0)j
             +2^{l+1}(j^2+2ij-i^2).
 \end{aligned}
\]
The homogeneous terms are identical for every
label. The first linear row recovers both original
representatives, so no two labels have the same
linear part. Subtract the high parts of the
[CRT shifts](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcode.md) from the constant terms.
For right labels \(s,z\) first solve
\(3n=Y-s,\ 3e=z-b_0\) at the respective precisions,
where \(Y=y/2-1,\ b_0=(x_0-1)/4\).
Multiply the nonconstant terms by \(-3,3\).
The constants are \((Y-3n_0-T_{s,z})/2^{l+1}\)
and \((b_0+3e_0-S_{s,z})/2^l\). The cuts
\(n\le Y,\ 3n\le Y\) refer to the original exponents.
This carries a negative address or a reflected
height without discarding its Euclidean remainder.

### The other splits

For \(b>l\) equation (1) first fixes \(r\bmod2^{l+1}\).
At any such \(r\), solve
\(2a^2+a=(s-r^2)/2\bmod P,\ P=2^{b-1}\).
Differences factor as the input difference times an
odd unit. Put \(k=\max(l+1,\lfloor b/2\rfloor)\)
and \(H=2^k\). At each allowed \(r_0\bmod H\),
compute the root \(a_0\). The whole piece is
\[
  r=r_0+Hj,\qquad a=a_0+Pi+\tau j,\qquad
  \tau=-\frac{r_0H+H^2/2}{4a_0+1}\bmod P .                  \tag{2}
\]
The square term uses \(H^2(j^2-j)=0\bmod2^b\).
The representative of \(\tau\) can be taken
divisible by \(H\), since \(P\) and \(H\) are
comparable by divisibility. Thus \(4\tau^2=0\bmod2^b\).
The address follows from (1) and the unique
low height root. The term \(H^2/2\) is essential
at odd depth when \(H^2<2^b\).

In a height-only class, the number of distinct
direction lattices in (2) is
\(2^{\max(0,b-2-k)}\).
For \(P>H\), consider \(\tau/H\bmod P/H\).
For two allowed \(r_0\)'s with difference of
valuation \(h\ge1\), their roots agree modulo
\(2^h\) by the odd-unit formula. The reciprocal
denominators in (2) agree modulo \(2^{h+2}\).
Thus the slope difference after division by \(H\)
has valuation \(h\) up to the available precision.
The same-parity representatives fill the required
residues since \(b-1-k\le k\). When \(P\le H\)
only the zero slope remains.

For \(l\ge b,\ l>0\), fix \(r\bmod2^b\) from the
balanced inverse at precision \(b-1\) if \(b>0\).
The address determines \(a=g(r)\bmod2^l\) since
its differences in \(a\) have odd multiplier.
Use \(k=\max(1,b,\lfloor l/2\rfloor)\),
\(H=2^k,\ P=2^l\) and (2) with slope replaced by
\(g(r_0+H)-g(r_0)\). This chord is exact because
its quadratic coefficient has valuation \(2k\),
and consecutive-integer products are even.
The [affine-mask proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelxor.md)
derives the valuation, both sharp lower bounds
from the protocol, and their extension to arbitrary
binary cancellation in the physical input region.

### A cost that survives arbitrary output translations

Here is a separate test of sharing the actual
truncated series. Use either input alone, and
\(b+l\le3235\). Form the sections with their
residues subtracted and divide by the respective
periods. Choose **one arbitrary monomial translation
for each section**, possibly after seeing the row.
The address may also be folded cyclically with
any node period \(2^jJ/2^l\), where \(J=R'/4\).
Each translated section still has a coefficient
one at a location private to that section. In
particular the translated sections are linearly
independent over the binary field.

To see this, put \(w=\max(b-1,l)\). Fix any one
balanced refinement through \(w\). All
\(0\le a,r<2^{K/2-6}\) are inside both physical
cuts, so (1) supplies at least
\(2^{K-13-2w}\) terms per label. For a collision
between two labels, the offsets fix one exact
difference of heights and one exact difference
of addresses up to wraps. The original address
ranges of either input have width below \(2T'\)
by \(|W|<\sqrt2 L\) and the input cuts. Thus
fewer than \(2^{21}\) wrap counts are possible
per two labels, independent of the translations.
The differences fix \(L-L'\) and \(W-W'\), with
the right-hand scaling removed first. They fix
\[
     \alpha^2-{\alpha'}^2=
     2(L-L')+W-W'+(L-L'+W-W')\sqrt2,\qquad
     \alpha=u+v(1+\sqrt2).
\]
Zero forces the same term by orientation. This
cannot occur across labels. Within one label
ignore only the identical occurrence. For every
nonzero difference the [ordered-pair bound](quadratic_line_radius_strip_singular_grid_cmspinoddeisedge.md)
is \(2^{13970120}\), since the difference actually
comes from two physical points. Multiplying by
all labels and wraps still removes fewer than
\(2^{13973376}\) terms per label, far below the
lower count. This also accounts for cancellation
inside each section after wrapping. The result
does not bound nonlinear shared circuits or the
cost of one chosen scalar coefficient.

At 512 height bits the first block needs \(2^{255}\)
affine pieces per individual label, of \(2^{254}\)
directions. A 257-bit height and 255-bit address
split gives a single lattice per label by (2),
as does the 1,618 plus 1,617 split for the full
3,235 bits by (1). The first block still has
\(2^{512}\) labels. A separate visit to each
would take over \(2^{462}\) seconds even at
\(10^{15}\) visits per second. The [unit substitution
test](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelpell.md) examines a wider class
of affine changes of the two exponents.

## Replays

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheeltangent.py
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelchecks.py
~~~

The [lattice replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheeltangent.py)
covered 349,526 height-box points in 2,046
labels, and 17,408 joint-box points in 3,969
labels. The counts include the overlapping
height-only cases in the second suite. Dropping
the square correction broke all 4,680 targeted
height cases and 136 joint-suite cases. The
shorter step failed 23,392 and 480 times. All
16 independent expansions agreed on the 1,608
terms through 1,024. With 32 synthetic translations,
1,477 terms were private before wrapping and
1,424 after wrapping at 128. Duplicating all
translated terms killed every coefficient.

On the three prior physical shapes, use (1) at
\(l=2\) to generate the first input and (2) at
\(b=4,l=0\) for the second. Keep the joint label
explicit during the join, with identical synthetic
translations on both sides. The separate CRT
certificate is needed to omit that label.
Every integer count agreed for 17,228 matches
in 2,960 trees, and the ideal bits agreed on
all 118,960 nodes. Omitting the reflected address
carry changed 34,311 nodes. The first harness
attempt consumed the one-shot iterator of hits
at the leaves. Passing a reusable list restored
the coarser levels. Both attempts together used
.98 M4 CPU seconds and 1.03 wall.

The [independent controls](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelchecks.py)
verified the two-test weight at all 7,418,536
height-label and coset choices, 32,736 primitive
rows and 1,088 chord identities. The unit maps
passed 2,396,744 label actions. At cutoff 1,024
only 175 of 806 odd terms came from the 802 even
terms inside the same disk. There were 383,541
integer pairs on 683 shells through 2,048 and
382,638 product orbits counted separately by
shell. The maximum occupancy was three. Eight
complete dyadic or mixed periods through 80
had 6,576 occupied fibers on 786,624 points
and exact centered counts. On the actual small
shells, 5,434, 41,227 and 210,831 triple classes
were occupied at widths one, two and three.
The respective sums over shells of
\(2^{3m}\sum_\lambda A_y(\lambda)^2-A_y^2\)
were 1,526,673, 18,175,945 and 170,307,849.
These checks cost 1.42 M4 CPU seconds, 1.46 wall.
Peak RSS over all three attempts was 26,492,928
bytes. The small experiments test identities
and leave the large-instance constants to the
[analytical bounds](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelpoisson.md).
