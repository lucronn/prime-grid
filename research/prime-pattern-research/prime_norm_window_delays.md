# Matched differences after summing the two coordinates

## Protocol · 2026-12-20

Continue the [interval reader](prime_norm_window_radix.md)
on the [linear guarded draw](prime_norm_window_strips.md).
Use the actual rank stride \(K=AWJ\) with 32,768
ranks. Work first on \(I=[T/128,T/64)\) in the
vertical coordinate. Combine both signed horizontal
roots into triangular numbers. A prefix window at
rank \(i\) uses the integer levels from \(t+iK\)
through \(t+(i+1)K-1\). A second copy shifted
by one recovers rank endpoints by XOR. Combine
the horizontal witnesses at each ordinate before
counting support. Test the following possibilities.

* Permit arbitrary different cyclic delays or
  reversals of the vertical coordinate for the
  two copies, changing with rank, translate,
  seed and requested mask. An ordinary scalar
  sum is invariant under any such permutation.
  Look for cancellations after **all** these
  operations. Attempt a uniform upper bound
  on coincidences of two distinct real shell
  predicates using exponential sums of the two
  moving normal roots. Test large and small
  nonzero shifts, reflected centers and independent
  starts. Check whether any one unmatched full
  rank bin forces more than \(2^{159249800}\)
  surviving entries, including arbitrary XOR
  stencils of up to \(2^{6800000}\) terms. Require
  no unjustified independence between nearby roots.
  State how close target centers are excluded or
  charged on the real draw. Exact aligned differences
  must escape this argument.
* For matched copies, test the entire short interval
  at once. Enclose the paired events of both signs
  and all ranks on a secant of the triangular root.
  Use Euclidean floor sums and a single clipped
  progression for the thin real tube. Take the rank
  difference on that progression using a dyadic
  quadratic congruence, then check the whole integer
  equation, avoiding an individual test for every
  crossing or rank. Test for an address length
  independent of the supplied mask. Price the
  full traversal, including how to find occupied
  blocks. Compare to the earlier lifted progression
  and segment methods.
* Use independent signed integer enumeration,
  every endpoint convention, repeated levels,
  multiple hits, separately shifted prefixes,
  wrong reflections and broken carry controls.
  Require zero mismatches for every exact identity.
  A further comparison will allow almost all
  annulus crossings to cancel and price access to
  only what remains. Retain the calendar and success
  floor only for an exact scalar. No production
  candidates, predictive holdouts, GPU or Colab.
  Use tiny offline experiments on one low-priority
  M4 thread.


### Second strip before testing

Replace the proposed dyadic root lift on an
occupied segment by a second ordinary Euclidean
strip. Along the first progression, twice the
level difference is \(a j^2+b j+c\), hence
\(bj+c\bmod 2K\) must be in \([-a(J-1)^2,0]\).
For \(a(J-1)^3<2K\) all possible second lifts
are again a single progression. A discriminant
and two divisibility tests should now give every
rank at once with at most two exact hits. Try the
same solver on the lifted lines, on the ordinary
secant pieces and on longer aligned progressions
with deliberate overfill. At both stages keep all
integers on the inclusive edges. Require the
identity on the true \(K\), including the odd
parts. Compare to modular filtering on the same
dyadic cases. Count the number of supplied
addresses before attributing a gain.

For delays use the Fejér kernel on the triangular
root over the positive arc, including an arbitrary
cyclic cut. Require a uniform coincidence bound
for all relative translations and reflections.
The near-parallel case must keep the resonant
frequency sum. Include one deliberately identical
pair as a negative control. Test price sensitivity
to the number of taps and to reserving only a
short portion of the ordinate arc.


### Lifted version and fixed constants

Before the first strip try \(S=2^s,\ S^2\mid K\).
For a vertical residue \(v_0\bmod S\), lift the
horizontal root affinely modulo \(S^2\). Use both
horizontal signs. For \(v=v_0+Sj\) and \(h=2^p\)
successive \(j\)'s, round the two normal roots
after subtracting the affine part and dividing
by \(S^2\), using units \(1/(64h)\). Try an upper
strip of width \(1/(8h)\) for all ranks and the
second congruence strip on its entire progression.
Use \(1024 h^3\le T,\ 128hnK\le TS^2,\ h\ge S\)
and \(32 S^2 h^3\le K\). Check all allowed heights
through integer bounds and the maximum at \(s=0\)
and near \(s=17338823\). Also test the single
chart with both horizontal signs folded into a
triangular index at \(S=1\). Use all the controls
on smaller exact powers where the inequalities
can be checked with ordinary integers.

For the physical delay comparison let
\(H=2^{6846400}\). Price all cyclic translations
and reversals of the ordinate arc. Include the
first 24 simultaneous quartets and the alternative
shifts through 255. Test at most \(2^{6846280}\)
individual prefix terms. Require joint incidence
at most \(2^{33}T/H^2\) for distinct baseline
and permutation pairs, and at least \(K/256\)
incidences private to a rank apart from other
permutations and baselines. Treat any unmatched
pair after coefficient merging as a possible
obstruction. Test exact nonnegative and signed
stencils and a pair matching only in a proper
portion of the arc.

### Last block check

The first miniature grid kept both interpolation
endpoints inside the arc. When the residue is
nonzero, the last sampled ordinate belongs to
the arc but the right interpolation endpoint can
pass it by up to \(S-1\). Permit just this extension.
Plant an upper-rank hit at the final sampled ordinate
of every residue for \(S=8,32\). Check both signs
against the same independent reader and keep the
earlier deliberately wider delay band. The first
two narrow bands alone had zero nonidentical joint
hits and zero changes in the partial-delay control.

## Result

Two successive thin strips recover **all rank hits**
on a supplied block using a bounded number of
progressions, even when the rank stride has a large
odd part. The largest block certified below handles
\(2^{41524093}\) ordinates of a given residue at once.
Locating the blocks remains the expensive step.

Moving the two copies of a prefix independently
also preserves the requested scalar. But a single
unmatched copy forces more than \(2^{159249925}\)
nonzero ordinate entries after all XORs, under
the size and draw conditions below. This is a
bound on listing the residual word. An implicit
parity calculation could avoid listing it.

### Input and cancellation

Use \(r=166096404,\ T=2^r,\ X=T^2,\ P=X/2^{18}\),
\(A=2^{110730963},\ K=AWJ,\ \Delta=AK\) and
\(n=32768\). Here \(W\) is the product of primes
from 5 through \(2^{25}\) and \(J\) repeats
7,284 inert guards. The [wheel calculation](prime_norm_window_middle_lanes.md)
gives \(159249934.161<\log_2 K<159249934.162\).
With \(C_0=W/J,\ Y=2^{221229713-\operatorname{bits}(C_0)}\),
take an independent uniform passing \(y_0<C_0\)
and uniform high word \(z_0<Y\) per quartet. Set
\[
 \begin{aligned}
 t_0&=(X+1+4A(3+18(c_*+J^2(y_0+C_0z_0)))-17)/72,\\
 s&=t_0+dP+u\Delta,\qquad 0\le d<4,\quad 0\le u<256,\\
 t_i&=s+iK,\qquad N_i=72t_i+17,\\
 F(x,v)&=f(x)+b(v)=2x^2+x+9v^2-2v .
 \end{aligned}
\]
All levels used here are in \([3636P,3648P)\).
By the [signed norm identity](prime_norm_window_strips.md)
the parity at an exact level marks every prime.
A false odd mark requires a prime times a nontrivial
square. This paper treats the contribution of one
arc \(I=[T/128,T/64)\) of integer \(v\)'s.

Folding \(x\) into \(j\ge0\) gives \(f(x)=j(j+1)/2\).
Use \(x=j/2\) for even \(j\) and \(-(j+1)/2\)
for odd \(j\). For each \(s,i,\sigma\), with
\(\sigma=0,1\), count at each ordinate the sites in
\[
                  t_i+\sigma\le F<t_{i+1}+\sigma .
\]
XOR of the two copies retains just the two endpoint
levels. For an even-weight binary rank mask use the
running XOR of the weights as coefficients of these
paired bins. The endpoint coefficients then equal
the mask including at the last rank. An odd mask
needs a separate endpoint. Permuting ordinates in
each term preserves its sum, even for signed sums.

### Distinct baselines

Except on draws of probability below \(2^{-62211900}\)
all different baselines have distance at least
\(D_0=T^2 2^{-62212000}\). Within a quartet use
\(\Delta>D_0\) at fixed \(d\), and \(P-255\Delta>P/2\)
otherwise. For another quartet freeze the first
start and the second wheel word. The second baseline
moves in steps of \(K\), so a given close pair costs
at most \(2D_0/(KY)+2/Y\). Use \(YK>X/2^{25}\)
and fewer than \(2^{16}\) baselines across 56
quartets. This union precedes any choice of terms
or permutations. No prime hypothesis enters it.

### Interior hits of one rank

Write \(\delta=K/T,\ H=2^{6846400}\), and define
\[
 z=(v-1/9)/T,\qquad C=(2s+17/36)/T^2,\qquad
 U=C-18z^2,\quad g_C(z)=\sqrt U,\quad
 w_s(v)=Tg_C(z)-1/2 .
\]
Then \(w_s\) solves the triangular equation at \(s\).
On the arc, \(1/129<z<1/64,\ .023<U<.029\),
\(|g_C'|<2,\ 100<-g_C''=18C/U^{3/2}<160\)
and \(|g_C'''|<2^{14}\). These loose derivative
bounds also hold at the other levels and through
the short endpoint extension below. A hit in any
bin of this baseline implies
\(\|w_s(v)\|\le2^{20}\delta<1/(2H)\), by
differentiating with respect to \(s\).

For a lower bound take the periodic triangle
\(\max(1-\|w\|/\delta,0)\) at \(w=w_{t_i+K/2}(v)\).
A positive value places a triangular energy strictly
between \(t_i+K/4\) and \(t_i+3K/4\), by the slope
of the triangular polynomial. No other rank at
this baseline and permutation can hit there.
Successive triangular energies in this band are
more than \(T/8\) apart, exceeding the entire
rank range. Both copies of the current bin hit.

The triangle has nonnegative Fourier coefficients
summing to one, constant coefficient \(\delta\)
and tail beyond \(M=2^{14000000}\) at most
\(2/(\pi^2\delta M)\). For each nonzero frequency
through \(M\), the derivative of the phase is
monotone, has range at most \(4M\) and has slope
of absolute value at least \(1/T\). Remove unit
intervals meeting a derivative within
\(\epsilon=2^{-80000000}\) of an integer. Each
integer costs at most \(2+2\epsilon T\) intervals.
On each remaining run the successive phase differences
are monotone in one interval
\([k+\epsilon,k+1-\epsilon]\). Summation by parts
using \(1/(e^{2\pi i x}-1)\) bounds that run by
\(4/\epsilon\), since the imaginary part is a
monotone cotangent there. The total nonzero
frequency sum for each phase is below
\(T2^{-50000000}\). The constant contribution
\(K/128\), less both errors, leaves more than
\(K/256\) interior hits.

### Two independently permuted groups

A group consists of one baseline and one cyclic
translation or reversal of the arc. Reindex by the
first permutation. On at most two pieces the second
root uses \(g_D(z+\beta)\), where \(D\) replaces
\(C\) for that baseline. A translation has
\(\beta\in\mathbb Z/T\). For a reflection use
evenness of the square root, giving
\(\beta=(2/9-k)/T\) with integer \(k\).
Thus any nonzero shift has \(|\beta|\ge2/(9T)\).
For distinct groups \(a=|C-D|+|\beta|>0\).
All estimates below apply on arbitrary subintervals
of either piece.

Take the phase
\(\Phi(v)=l w_s(v)+m(Tg_D(z+\beta)-1/2)\)
with \(0<\max(|l|,|m|)<H\).
First suppose \(a\ge2^{-62212000}\). Put
\(V=D-18(z+\beta)^2\) and
\(R=g_D''(z+\beta)/g_C''(z)\in(1/2,2)\).
Differentiating in \(z\) gives
\[
 (\log R)'=\frac{54z}{UV}
       \left[C-D+\beta(C/z+18(z+\beta))\right].
\]
When \(16|\beta|\le a\) the bracket has magnitude
at least \(a/2\). Otherwise its derivative has
magnitude \(|\beta|(C/z^2-18)>5a\) with fixed sign.
The prefactor exceeds 400. Put \(\eta=2^{-16000000}\).
Discarding at most \(\eta\) normalized length leaves
at most two monotone pieces with \(|R'|\ge a\eta\).
For \(m\ne0\) discard \(|l+mR|<a\eta^2\) at cost
at most \(4\eta\) more. For \(m=0\) keep the pieces.
Now
\[
             |\Phi''(v)|\ge 2^{-94212000}/T .
\]
The slope is monotone on each remaining interval,
with range at most \(8H\). Apply the previous
unit-interval argument with \(\epsilon=2^{-120000000}\).
Each nearby integer costs at most
\(2+2\epsilon T2^{94212000}\) intervals and each
remaining run costs \(4/\epsilon\). Including
discarded lengths and rounding, the exponential
sum is below \(T2^{-15999900}\).

When \(0<a<2^{-62212000}\), the separation event
forces \(C=D\). For \(l+m\ne0\) use
\(|m|2^{14}|\beta|<1\) to retain curvature
above \(1/T\). For \(l=-m\ne0\), the slope has
absolute value between \(100|l\beta|\) and
\(160H|\beta|<1/2\). It is monotone on at most
two runs by the formula for \(g_C''\). Direct
summation by parts bounds this resonance by
\(T/|l|\) per piece. Treating the two copies as
independent random events would miss this term.

The Fejér kernel
\(H^{-1}|\sum_{j=0}^{H-1}\exp(2\pi i j w)|^2\)
is at least \(H/3\) for \(\|w\|\le1/(2H)\).
Its Fourier weights lie in \([0,1]\). Bound joint
incidence by \(9/H^2\) times the summed product of
the two kernels. In addition to the constant term,
allow \(8H^2 T2^{-15999900}\) for nonresonances
and \(4T(1+\log H)<2^{25}T\) for resonances.
This gives fewer than
\[
                 2^{33}T/H^2=2^{152403637}
\]
joint incidences per distinct pair of groups,
uniformly in the permutations, masks and levels.

Merge identical terms modulo two. If a particular
group and rank retains exactly one copy, use its
interior hits. With at most \(2^{6846280}\)
individual terms, all other groups combined can
cover at most \(2^{159249917}\) of them. The
remainder exceeds \(2^{159249925}\). If only a
fraction \(2^{-q}\) of the arc is retained as one
interval, \(0\le q\le200\), the same proof gives
\(K/2^{8+q}\) interior hits and the same pair upper
bound. Reducing the term allowance by \(2^q\)
keeps the resulting support bound divided by
\(2^q\). This local statement applies on a piece
with fixed permutations. Matched copies and
arbitrary fragmentation need separate analysis.

## Two thin strips for matched copies

For one supplied progression write
\(v=v_0+Sj,\ 0\le j<h=2^p,\ S=2^e,\ B=S^2\mid K\).
Require
\[
 1024h^3\le T,\quad128hnK\le TB,\quad h\ge S,
 \qquad32Bh^3\le K .
\]
Use \(t=s\) and solve \(F(x_0,v_0)=t\bmod B\).
The difference quotient of \(f\) is odd, so this
is a permutation and the [doubling inverse](prime_norm_window_joint.py)
applies. Let
\[
 \lambda=-S(18v_0-2)/(4x_0+1)\pmod B,\qquad
 x=x_0+\lambda j+\sigma B y,\quad \sigma=\pm1 .
\]
Both \(S^2\) and \(\lambda^2\) vanish modulo \(B\).
This gives precisely the required horizontal class
at every \(j\). Choose \(\sigma\) by the sign of
\(4x+1\). The real normal root is
\[
 y(j)=\frac{\sqrt{1+8(t-b(v))}-\sigma(1+4(x_0+\lambda j))}{4B}.
\]
At \(S=1\) we can instead use the single folded
root \(w_t(v)\) and double the final polynomial.

These functions are concave, with second derivative
in \(j\) bounded in magnitude by \(160/T\), since
\(S^2/B=1\). The maximum shift from changing rank
is \(8nK/(BT)\). Round the values at 0 and \(h\)
down to units of \(1/(64h)\) by integer square roots
and interpolate. The last interpolation endpoint
may extend through \(T/64+S-1\), even though the
samples all lie in \(I\). The above bounds hold
on this extension since \(S\le h\le(T/1024)^{1/3}\).
Every hit is on or above this secant and at most
\[
       1/(64h)+20h^2/T+8nK/(BT)<1/(8h)
\]
above it. Write the rounded secant as
\((c+d j)/(64h^2)\). Keep precisely the strip
\[
       (c+8h+d j)\bmod 64h^2\ \le 8h
\]
with the ordinary nonnegative remainder, using its
quotient for \(y\).

For a linear remainder in \([0,w]\) over a domain
of span \(L\), if \(wL\) is below the modulus,
all points lie on a line. Indeed a triangle formed
by three points has doubled area a multiple of the
modulus and at most \(wL\). The affine lattice
intersected with the line in a rectangle gives a
complete clipped arithmetic progression. The
[strip reader](prime_norm_window_floors.py) uses
two Euclidean floor sums per count and bisects for
the first two members. Empty and singleton cases
are immediate. Here \(8h(h-1)<64h^2\).

Let the first progression have \(J_1\) points and
index \(l\). The actual energy difference along it
is \(a l^2+b_1l+c_1\), with modulus \(K\), or twice
the difference with modulus \(2K\) on the folded
chart. Denote the modulus by \(m\). For at least
two points the step in the horizontal coordinate
has magnitude at most \(3S\,dj\), with \(dj\) the
positive index step. Indeed the real-root slope
is below 2 in the physical ordinate, and the strip
and rounding allow at most \(B(1/8+1/64)/h<S\)
extra displacement between points. The same estimate
holds for the folded index. Thus
\[
 0<a\le27B(dj)^2,\qquad dj(J_1-1)<h,\qquad
               a(J_1-1)^3<m .
\]
The second strip is
\[
       (-b_1l-c_1)\bmod m\ \le a(J_1-1)^2 .
\]
Every solution lies on its single progression of
indices and residuals. Substitute this progression
into the **ordinary** equality of \(al^2\) and the
residual. A square discriminant, divisibility and
interval checks yield at most two hits. Recover
the rank by division by \(m\), check its range,
then query the requested mask. This handles the
full odd part without enumerating modular lifts.
The two-hit conclusion is per signed chart or
per folded block.

### Limits and calendar

For each \(e\) the upper bound on \(p\) is the
floor of the least of
\[
 (r-10)/3,\quad r+2e-22-\log_2 K,\quad
                 (\log_2 K-5-2e)/3 .
\]
The increasing and decreasing affine bounds cross
near \(e=17338824\). Checking the adjacent integers
gives \(p=41524093\) at \(e=17338825\), with
\(p\ge e\) and \(2e\le110730963\). At \(e=0\)
the maximum is 6,846,447. The lifted traversal
uses \(S\) residues and \(T/(128Sh)\) blocks per
residue. Even one sign on this arc costs
\(2^{124572304}\) addresses before the inverse,
roots, floor sums, bisections, discriminant and
rank retrieval. This exceeds the earlier counts
of \(2^{112814063}\) [secant subblocks](prime_norm_window_secant_lines.md)
and \(2^{96055763}\) [supplied quartic families](prime_norm_window_liftfamilies.md).
The new local decoder improves neither calendar.
A year at 320 GB/s allows fewer than \(2^{67}\)
bits of traffic.

The [23-answer plan](prime_norm_window_zero.md) uses
56 independent quartets, 7,340,032 positions and
at most 1,548,608,600 input bytes. No historical
exclusions. Under Dirichlet GRH it has more than
\(2^{221229661}\) prime starts per position and
a conditional .500027405556 floor with timely
answers, including seed, guard, digit, false-mark
and .002002 execution allowances. The projected
deterministic base-3 primary and independent base-6
replay require 2,444,125.94 and 2,555,016.36 T4
seconds. Allow 75 reserve days, one CPU second,
4,700 seconds for each of 224 real starts and
.0010003 seconds per position. This leaves
19,018,314.47 seconds for acquisition, input,
transfer, decoding, records and overruns. The
[75-answer alternative](prime_norm_window_middle_lanes.md)
uses 14 quartets, 54 shifts, 99,090,432 positions
and 5,766,536.54 remaining seconds at a conditional
.50047482 floor. Neither has a priced reader.
The [direct model](prime_norm_window_reciprocal.md)
still estimates about 138,222 years for .50 on
one T4 with one concurrent M4 thread.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_delays.py
~~~

The [replay](prime_norm_window_delays.py) compared
284 cases against separate signed integer counts.
It found 226 hits including 80 negative roots and
114 final ranks. All 1,420 mask comparisons and
100 folded cases agreed. The 668 supplied charts
included 40 last-block cases across the two
residue grids. Four candidate roots lay outside
the requested ranks. Two cases had multiple hits.
The second strip retained 52 points in 32 calls.

On 750 separate modular lines there were 1,731
second-strip points, 256 nonsingleton progressions
and 375 comparisons with the dyadic solver. Ignoring
the modular carry failed 364 times. A planted last
index occurred 278 times. All 24 overfilled examples
had more than two roots.

All 36 aligned masks, 288 reindexings and 180 signed
sums agreed. Delays changed 172 signed parity words.
Partial delays changed the residual weight 16 times.
A wrong reflection changed 13 words. There were
50 identical hits and 37 joint hits over 138 distinct
comparisons, maximum four. The numerical checks
covered 579 kernel evaluations and 1,152 derivative
identities. A separate researcher audited the
uniform coincidence and interior-hit bounds.
The first run stopped on the empty partial-delay
control described above. A wider toy band and then
the last-block cases gave two passing replays.
The three runs used 2.97 M4 CPU seconds, 3.23 summed
wall seconds and 69,189,632 bytes peak RSS. No GPU,
Colab, predictive holdout or production label.

For the next test, allow the rank selector to use
all wheel words and relative shifts of groups of
quartets before charging for any new binary answers.
Measure how much of the unknown absolute shift must
be exposed to improve the 22-answer limit.
