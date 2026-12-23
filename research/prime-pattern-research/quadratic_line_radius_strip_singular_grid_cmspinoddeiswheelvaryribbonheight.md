# Does a small variable height suffice on the random affine row?

## Protocol · 2026-12-19

Use the [variable-height reduction](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonturn.md).
On the original input distribution count every source
point that can give a short vector at a height below
\(2^{165745000}\), before filtering for signs, primitivity
of the source, shortest ownership, prime labels or parity.
Reject that initial segment if the probability of a single
hit anywhere in the row is below one half. Use the
complete stride information and keep the full high
equation available. Also allow a list of arbitrary
heights chosen by weaker predictors. Do not assume that
source angles are uniform.

For a finite check use norm classes minus one and
\(H/2-1\) at \(H=2^h,\ h=5,7,9\). Compare complete
exponential sums from the actual points to an independent
chart expansion and check the slope conditions over all
frequencies at the two smaller moduli and a signed
low-frequency square at the last. Verify the angular
separation and dual support counts with \(R=8H\)
and dyadic heights up to \(R\). These finite checks
address the auxiliary bounds. Use the full grids of
the [rotation protocol](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonturn.md)
for point-level checks. In the second replay also
check the separate signed dyadic construction for
one through eight factors, the original sector
and the unweighted identity. Test the small examples
with independent equivalent ways of doing the counting.
Verify the numerical cutoffs of the whole-row local
screen. Use exact integer arithmetic except when comparing
small complex sums, where the absolute tolerance is
\(10^{-7}\).

## Counting all early heights, with the whole label available

Write \(R=2^{166490646}\) for a **common upper radius**
in this note, \(H=2^{111490647}\),
\(K=R^2/(2^{49}H)\). Condition on all stride
data in the [affine law](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbon.md).
At each position a source \(a,b\) determines at most one
intercept \(k<K\), since its norm fixes the label.
The possible norms are in one odd class \(C\bmod H\).
It suffices to count points with this congruence in
an enlarged region, divide by \(K\) and sum over
at most \(2^{27}\) slots. This includes all
composites and does not require GRH.

In a dyadic shell \(M\le m<2M,\ M\le R\), put
\(W=\sqrt{R/M}\). Use every primitive direction
\((c,d)\) modulo joint sign with \(m=c^2+6d^2\)
in this shell, and both signs of the source coordinates.
The rotated coordinates are
\[
 \binom{A/m}{B/m}=
 L\binom ab,\qquad
 L=\frac1m\begin{pmatrix}c^2-6d^2&12cd\\-2cd&c^2-6d^2\end{pmatrix}.
\]
The determinant is one. By (4) of the
[reduction](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonturn.md) every owner in
the shell satisfies \(|A/m|\le R,\ |B/m|\le W\).
Ignore every other owner condition. For this larger
set let \(E_M\) count incidences, with multiplicity
over all the directions. The bound is
\[
 \frac{E_M}{R^2/H}\le
  \frac{2^9}{W}+2^{76}\left(
       \frac{\sqrt{HM}}{R}+\frac{MH^{3/2}}{R^2}\right).       \tag{1}
\]
Using separation on **both** sides of the Fourier
sum improves the one-sided angular error by a factor
of \(W\) in the last term. The two-sided argument
and the constants were independently developed by
a prime-researcher during review.

### Complete binary sums

Set \(H=2^h,\ U=2^{(h+1)/2},\ J=H/(2U)=U/4\).
For integers \(u,v\), take
\[
 S(u,v)=\sum_{\substack{a,b\bmod H\\a^2+6b^2=C\bmod H}}
                \exp(2\pi\mathrm i(ua+vb)/H).
\]
Then
\[
    S(0,0)\le4H,\qquad
    |S(u,v)|\le64\sqrt H\gcd(u,v,H).                         \tag{2}
\]
Indeed write \(a=r+Ux,\ b=s+Uy\) with \(r,s\bmod U\).
The chart has \(r\) odd and \(r^2+6s^2=C\bmod2U\).
There are at most two \(r\)'s per \(s\) by pairing
the four possible odd square roots. In the chart
\(x,y\bmod2J\) satisfy
\[
       rx+6sy=(C-r^2-6s^2)/(2U)\pmod J .
\]
This gives \(4J=U\) points. The phase sum vanishes
unless \(u\) is even and \(rv-6su=0\bmod2J\), by
translation by \((J,0)\) and \((-6s,r)\).
Put \(g=\gcd(u,v,H)\). If \(g<J\), the second
condition forces \(u/g\) odd and fixes \(s/r\bmod J/g\).
Substituting this slope in the norm fixes \(r^2\bmod J/g\)
since its coefficient is odd. Thus there are at most
four possibilities for \(s\bmod J/g\), at most \(4g\)
lifts each, and two \(r\)'s per lift. This leaves
at most \(32g\) charts. For \(g\ge J\), \(2U\le8g\)
suffices. Multiplying by the chart size proves (2).
This is the frequency version of the
[low-chart calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonmass.md).

### Positive majorant and frequency support

Use \({\rm sinc}(t)=\sin(\pi t)/(\pi t)\), with value
one at zero. In the rotated coordinates \(x=A/m,y=B/m\)
majorize the box by
\[
        (\pi/2)^4\,{\rm sinc}^2(x/(2R))\,{\rm sinc}^2(y/(2W)).
\]
Each sinc has absolute value at least \(2/\pi\)
inside its interval. The Fourier transform in the
original coordinates is bounded by \(28RW\), since
the transform of the squared normalized sinc is
the triangular function on \([-1,1]\). Its support
at frequencies \((u/H,v/H)\) requires
\[
 \begin{split}
    |u(c^2-6d^2)+2vcd|/m&\le H/(2R),\\
    |-12ucd+v(c^2-6d^2)|/m&\le H/(2W).
 \end{split}                                                 \tag{3}
\]
These follow from \(L^{-\mathsf T}\). In particular
\(\max(|u|,|v|)\le T_0=2H/W\), using
\(|cd|/m\le1/(2\sqrt6)\) and \(W\le R\).
Periodize the majorant on the lattice of step \(H\)
and sum over norm classes. The series of translates
converges uniformly on a fundamental box by the
product decay in the rotated coordinates, and the
Fourier side has finite support. Each retained
frequency contributes at most
\(28RW\,|S(u,v)|/H^2\) per eligible direction.

For \(\theta=\arg(c+\mathrm i\sqrt6d)\bmod\pi\)
the angles \(2\theta\bmod 2\pi\) have circular
spacing at least \(\sqrt6/M\). Indeed the sine
of the original separation is at least
\(\sqrt6/(2M)\) by the nonzero integer determinant.
There are at most \(4M\) directions. Thus the zero
frequency in (1) costs at most \(448/W\).

### Summing the nonzero frequencies

Write \((u,v)=q(u_0,v_0)\) with \(q\ge1\) and
primitive signed pair in the dyadic band
\(B_0\le\max(|u_0|,|v_0|)<2B_0\).
Here \(B_0\) is a frequency bound, independent of
the imaginary coefficient \(B\). Put
\(\phi=\arg(u_0+\mathrm i v_0/\sqrt6)\bmod2\pi\).
The nonopposite directions have spacing at least
\(1/(12B_0^2)\) by the same determinant argument,
since each squared length is less than
\(14B_0^2/3\). Opposites are separated by \(\pi\).
There are at most \(16B_0^2\) such primitive pairs.
The first line of (3) implies
\[
          |\cos(2\theta-\phi)|
              \le\frac{\sqrt6 H}{2RqB_0}.
\]
For either angle fixed, the other lies in two arcs
of length at most \(4H/(RqB_0)\) each. This follows
from \(\arcsin t\le\pi t/2\) on the unit interval.
Count neighbors first from one side, then from the
other, and use the smaller bound. The number of
pairs for fixed \(q,B_0\) is at most
\[
              2^9\left(\min(M,B_0^2)+
                            \frac{MB_0 H}{Rq}\right).        \tag{4}
\]
In fact the two estimates are at most
\(4M(2+96B_0 H/(Rq))\) and
\(16B_0^2(2+8MH/(\sqrt6 RqB_0))\).

For \(L_0=T_0/B_0\ge1\), sum the weights from (2)
by divisors of \(H\). Using \(h+1<2^{27}\) and
\(1+\log(2H)<2^{27}\) gives
\[
 \sum_{q\le L_0}\gcd(q,H)\le 2^{27}L_0,\qquad
 \sum_{q\le L_0}\gcd(q,H)/q\le 2^{54}.
\]
The dyadic sums of \(\min(M,B_0^2)/B_0\) and \(B_0\)
are at most \(4\sqrt M\) and \(2T_0\), respectively.
Consequently the weighted pair count is at most
\(2^9(2^{29}T_0\sqrt M+2^{55}MHT_0/R)\).
Multiply by \(28\cdot64\,W/(R\sqrt H)\) for the
normalized Fourier cost, insert \(T_0=2H/W\),
and obtain (1).

### What reaches the original row?

For \(M\le 2^{165745000}\),
\(\log_2(H^{3/2}/R)=745324.5\), whereas
\(\log_2(R/M)\ge745646\).
The last term of (1) is at most \(2^{-245.5}\)
and the first two are each below \(2^{-300000}\).
There are fewer than \(2^{28}\) shells. Multiply
by \(2^{49}\) for the actual intercept denominator
and \(2^{27}\) for positions. The probability of
even one hit on the row from **any** height
\(m<2^{165745000}\) is below **\(2^{-140}\)**.
This is a statement on a single original random
draw, even with unrestricted access to that draw
and a free oracle for the entire initial segment.
It does not address simultaneous tests of later
heights. It uses the original unscaled labels.

## Sparse arbitrary heights, under an information restriction

Return to the [outer-digit model](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonmass.md).
At each position the list can use the full stride and
up to 55 million outer intercept digits. Give it
\(2^{74}\) arbitrary heights \(m<2^{166490650}\),
which covers all relevant heights since
\(\sqrt{N_i}<R/2\). The number of primitive directions
of norm \(m\) modulo sign is below \(8m^{1/4}\).
Indeed the ideal count is bounded by
\(\prod_{p\ {\rm split}}(\nu_p(m)+1)\).
For \(p\ge17\), \(e+1\le2^e\le p^{e/4}\).
For \(5,7,11\) each ratio \((e+1)/p^{e/4}<2\)
by checking exponents zero, one and two and using
the decreasing successive ratios thereafter.

Write \(w=83245323\). A fixed direction satisfying
(4) of the reduction gives a sine of the angle
from its target at most
\(\sqrt{2/(m\sqrt{N_i})}<2^{-w+9}\).
Allowing both source signs gives at most four
ordinary arcs in the positive quadrant, each of
length below \(2^{-w+11}\). The coordinate
\(t=\tan(\theta/2)/\sqrt6\) is Lipschitz with
constant at most one there. Fewer than \(2^{16}\)
cells of width \(2^{-w}\) cover these preimages.
The outer-digit bound \(2^{160-w}\) already counts
the whole row for one choice per slot. Union over
the lists, directions and cells gives an upper below
\[
            2^{74+41622666+16+160-w}<2^{-41622400}.
\]
The result permits failed attempts that return only
an empty answer before the first hit. A full-label
rule for locating a late height is still open.

## Finite results

The [independent checks](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonheight.py)
compared 36,864 complete Fourier sums with the chart
formula, including 1,542 nonzero sums and 858
cancellations among charts with allowed directions.
The angular test used 297 pairs of shells and
multiplicities, 14,524 near-perpendicular incidences
and 14,104 inside both support inequalities. The
second test also checked the [local screening
thresholds](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonwide.md) and the
[dyadic selector](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonsector.md).
For the latter, the entire smallest joint window
gave 30 points, only six surviving inverse replay.
The tangent comparison at half a radian used the
bounds .54630 and .54631, obtained for example by
alternating series for sine and cosine through
degree eleven. All 165 coprime unweighted counts
matched. Omitting the shared-seven restriction
caused differences on 27 inputs. The minimal binary
construction covered all even output residues on
672 source grids, covering 42,840 assignments for
one through eight signs.

The [rotation replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonturn.py)
including its two failed sign diagnostics used
.84 CPU seconds. The Fourier and selector replay
used 1.05. Total 1.89 CPU seconds, 2.14 summed
wall seconds, 40,386,560 bytes peak resident memory
on one low-priority Apple M4 core, Python 3.14.6
with bytecode disabled. No training, production
powers, accelerator or cloud work. Reproduce with

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonturn.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonheight.py
~~~
