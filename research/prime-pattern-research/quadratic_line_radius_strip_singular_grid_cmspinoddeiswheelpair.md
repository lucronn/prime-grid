# Prime pairs on a wheel shared by an entire grid

## Question and bound · 2026-12-19

Check whether the [ordered-pair sieve](quadratic_line_radius_strip_singular_grid_cmspinoddeismixed.md)
survives a change of strides and an exact coprimality
condition on the start. Keep \(K=166490646,\ W=55000000,\)
\(d=K-W,\ D=2^d,\ q=2^s,\ B=2^b\) and
\[
  1\le b\le8,\qquad \max(7,b+2)\le s\le20,\qquad s+b\le24 .
\]
Let \(M\) be the product of all odd split primes
\(p=\pm1\bmod8\) through 65,536 and all inert primes
\(5\le p\le1024\) in \(\mathbb Q(\sqrt2)\). Put
\[
 \ell=\lceil\log_2 M\rceil\le60000,\quad
 T'=M2^{K-\ell},\quad X'=(T')^2,\quad
 R'=T'/q,\quad C'=3T'/(4B),
\]
\[
 \delta_s=\prod_{\substack{p\mid M\\p\ {\rm split}}}(1-1/p)^2,
 \qquad
 \delta=\delta_s\prod_{\substack{p\mid M\\p\ {\rm inert}}}(1-1/p^2).
\]
Here the subscript on \(\delta_s\) denotes split primes.
The proof only needs the indicated bit bound on \(M\).

Count prime positions \(Z\) in the centered grid
\[
    y_j=y_0+C'j,\quad x_i=x_0+R'i,\quad 0\le j<B,
    \qquad |x_i|<y_j,\quad 3\nmid x_i,\quad
    X'/8\le 2y_j^2-x_i^2<X'.
\]
For the uniform wheel draw below the unconditional bound is
\[
 \boxed{\displaystyle
 \mathbb E[Z(Z-1)]
 \le 2\left(\frac{I}{\gamma(J-40)}\right)^2
       \delta_s^{-2}\left(\frac{65537}{65536}\right)^2
       \frac1{256}\sum_{z=0}^{255} M_z(M_z-1)+2^{-256}. }
\]
Here \(J=51900000,\ \gamma=.6232\cdot.6931/2\) and
\(I=\prod_{p\ {\rm odd\ inert}}(1-p^{-2})^{-1}
<1.197660572\) as in the
[centered sieve](quadratic_line_radius_strip_singular_grid_cmspinoddeislocal.md).
The bound charges the actual split part of the wheel.
The residual collision estimate holds **for each pair**,
so no discrepancy term from averaging collisions is needed.

## Exact uniform sampling

Start with even \(3\nmid y_0\) in \([T'/4,T'/4+C')\).
Use the unique \(0<a<D,\ a=1\bmod4\) with
\(a^2=1+2y_0^2-D\bmod 2D\). Take \(0<x_0<R'\)
with \(x_0=a\bmod D\). Retain starts satisfying
\(\gcd(2y_0^2-x_0^2,M)=1\). The strides are multiples
of \(M\), and \(3D\mid C',\ D\mid R'\). Consequently
the wheel holds for every slot and the dyadic norm
condition and signed low root persist in every band.
The selector at three is still needed.

At a split prime choose the two nonzero residues
\(x_0\pm\rho y_0\) independently, with \(\rho^2=2\bmod p\).
The transformation is invertible. At an inert prime
choose an arbitrary pair other than \((0,0)\).
Thus the exact number of allowed pairs modulo \(M\) is
\[
    L=M^2\delta
      =\prod_{p\mid M,\ {\rm split}}(p-1)^2
       \prod_{p\mid M,\ {\rm inert}}(p^2-1).
\]
Take \(r=\operatorname{bitlength}(L)+128\) fair bits
as an integer \(u\). Skip the entire draw if
\(u\ge L\lfloor2^r/L\rfloor\). Otherwise \(u\bmod L\)
is uniform. Its mixed-radix digits give the independent
local choices, combined by CRT to \(y_M,x_M\bmod M\).
The skip probability is below \(2^{-128}\) per draw,
so coupling 4,096 draws to exact ranks costs less
than \(2^{-116}\).

Choose \(2\) or \(4\bmod6\) by a fair bit. Intersect
this class and \(y_M\bmod M\) with the first band,
then lift uniformly by steps \(6M\). There are exactly
\(C'/(6M)=2^{K-\ell-b-3}\) choices. Compute \(a\)
from this height. The least positive joint address is
\[
   x_* =a+D\big((x_M-a)D^{-1}\bmod M\big).
\]
Lift by steps \(DM\) with \(2^{W-\ell-s}\) choices.
All counts are independent of the chosen local digits.
There are precisely
\[
   L\,2^{K-\ell-b-2}\,2^{W-\ell-s}
     =\delta X'/(4DqB)
\]
equiprobable starts. The input charge is at most
\(2K-d-2\ell-s-b-2+r\) bits per draw before field
seeds. Charge the CRT and square-root setup, the
mixed-radix operations, rank rejection, the long dyadic
root, the reduction of \(a\) modulo \(M\), both lifts
and all subsequent mask and coefficient operations.
The wheel needs no per-position strike at its primes.

## Conditioning and number of positions

Partition the first band into 256 equal slices. Condition
on slice \(z\), the accepted residue pair modulo \(M\)
and \(y_0\bmod3D\). For every possible choice the height
has exactly \(2^{W-\ell-b-10}\) lifts with step \(3DM\).
Indeed the slice length is \(3DM\,2^{W-\ell-b-10}\).
This also shows that the slices are equiprobable.
The value of \(a\) is fixed. Now condition on \(x_0\bmod3\)
with its actual class probabilities. The address has
at least \(2^{W-\ell-s-2}\) lifts with step \(3DM\).
Its dependence on the height has disappeared, so the
conditional box is a product of two uniform intervals.

The [same centered cell counts](quadratic_line_radius_strip_singular_grid_cmspinoddeisstop.md)
apply because \(R'/T'\) and \(C'/T'\) have their original
values. In row \(j\) set
\[
 t_-=\frac{256B+3(256j+z)}{1024B},\qquad
 t_+=t_-+\frac{3}{1024B},
\]
\[
 n_j=\left\lceil q\sqrt{\min(t_+^2,2t_+^2-1/8)}\right\rceil
       -\left\lfloor q\sqrt{\max(0,2t_-^2-1)}\right\rfloor,
 \qquad M_z=\sum_{j=0}^{B-1}2\lceil2n_j/3\rceil .
\]
Each sign has at most \(n_j\) consecutive cells before
the selector at three, since \(0<x_0<R'\). The selector
removes one class out of three as \(3\nmid R'\).
The enlarged list is fixed on the conditional box.
There are at most \(M_z(M_z-1)\) ordered distinct pairs.

## Local weights and collisions

Sieve both positions at all split primes through \(2^J\)
outside \(M\). A prime counted on the real window is
larger than \(2^J\) because \(T'>2^{K-1}\). Ignore the
real window after forming the enlarged list. For a
distinct pair put \(h=i'-i,\ t=j'-j,\ A=C'/R'=3q/(4B)\).
For a residual split prime \(p\), both \(3DM\) and \(R'\)
are units. In a complete residue box, \(x_i\pm\rho y_j\)
are independent coordinates. Put
\[
 n_p=[h+\rho At=0\bmod p]+[h-\rho At=0\bmod p].
\]
The local survivor fraction is
\[
   1-g_p=(1-1/p)^{n_p}(1-2/p)^{2-n_p}
             \le (1-1/p)^{4-n_p}.
\]
In the [twofold odd ideal sum](quadratic_line_radius_strip_singular_grid_cmspinoddpairprice.md)
through \(2^J\), the harmonic lower is
\(\gamma^2(J-40)^2/2\). Remove the inert Euler factors
from both copies at cost \(I^2\). This already includes
every inert wheel prime. Removing the split wheel factors
from both copies costs exactly \(\delta_s^{-2}\). Remove
another \(n_p\) degree-one factors at each residual
collision. For these nonnegative convolutions the full
removed product times the remaining truncated sum bounds
the original truncated sum from above. Collapsing
positive powers shortens each product index. At \(p\)
the resulting nonconstant local weight is at most
\((1-1/p)^{-(4-n_p)}-1\le g_p/(1-g_p)\), as required
for the Selberg denominator.

The remaining upper multiplier is
\(\prod_{p\nmid M}(1-1/p)^{-n_p}\) over residual split
primes. Each sign collision forces \(p\mid h^2-2A^2t^2\).
If both signs collide then \(p\mid h,\ p\mid At\),
so \(p^2\) divides that integer. For distinct positions
the integer is nonzero by irrationality of \(\sqrt2\).
Even on the enlarged lists \(|h|<2q,\ |At|<3q/4\),
so its magnitude is less than \(2^{45}\). Three factors
above \(2^{16}\), counting multiplicity, would exceed
\(2^{48}\). Hence \(\sum n_p\le2\) and the multiplier
is at most \((65537/65536)^2\).

## Finite sieve error

The log-base-two box area is at least
\[
   S=2W-2\ell-36\ge109879964 .
\]
Cancel the common step \(3DM\) in each homogeneous
difference. For a squarefree sieve modulus \(m\) the
scaled difference then satisfies \(m\mid 2u^2-v^2\).
There are at most four forbidden lines and four
intersections per residual prime, and at most three
allocations into the two Selberg divisors. Thus the
[lattice error calculation](quadratic_line_radius_strip_singular_grid_cmspinoddmaskprice.md)
uses \(24^{\omega(m)}\) and its squared majorant
\(\tau_{576}(m)\). Both interval lengths are at most
\(2^W\). For nonzero scaled differences of length at
most one the absolute norm is below \(2^{2W+2}\).
Use \(\Omega=2^{19}+\lfloor(2W+2)/20\rfloor\) for
the number of possible distinct odd prime factors.
Since \(1+\log(2^{2J})<2^{27}\), the three error
exponents from the [two-position calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeislocal.md)
are at most
\[
 5+2J+23\cdot27-S,\quad 5+24\cdot27+W-S,\quad
 6+(2J+575\cdot27+26+\Omega-S)/2 .
\]
The largest is at most \(-20056.5\). All conditioning
was exact, so averaging the conditional bounds incurs
no multiplicity or rounding factor. Even after fewer
than \(2^{52}\) ordered pairs the total error is less
than \(2^{-256}\), proving the displayed bound.

For the [sparse interval multiplier](quadratic_line_radius_strip_singular_grid_cmspinoddeiswindow.md)
the exact same real ratios allow the same certification.
The first 256 binary places now require dividing the
top \(\ell+256\) numerator bits by \(M\) for each of
\(y_0/T'\) and \(x_0/R'\). Conditional on the exact
height and CRT residues, the address phase has spacing
\(2^{-(W-\ell-s)}\), giving the same \(2^{-99}\)
per-grid ambiguity bound. This loss and the rank
rejection loss apply to implementation of the draw,
outside the exact pair estimate. This is a paper
calculation, with no acquisition timing or new search.
