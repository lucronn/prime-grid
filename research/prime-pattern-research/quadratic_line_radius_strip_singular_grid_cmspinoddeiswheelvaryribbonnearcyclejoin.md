# A two-dimensional lookup across all slots from a partial coordinate

## Protocol · 2026-12-19

Use the [dyadic cube](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md) and keep the full
signed norm equation and every tag. Supply the
odd residue of the **positive** coordinate \(x\)
modulo \(2^r\), \(r=2k/3+64\). A sign-folded
index can be tried in both orientations. Test the
following claims before considering the cost of
selecting a residue.

1. One oriented Gauss reduction shared by all
   slots suffices. Project the affine offset onto
   the two determinant coordinates. A short first
   vector permits a one-line exact fallback for
   each slot. Otherwise two small circular intervals
   cover all possible hits.
2. At the physical precision, two rounded phases
   per shift and a 12+12 split should recover every
   matching tag without materializing the whole
   cube. Use fixed-point arithmetic with guard
   bits and count **every visited bucket pair**
   before any exact verification. Challenge both
   boundaries, collisions and zero wraparound.
3. Estimate the probability over the uniform anchor
   that **any occupied** residue has a short direction
   or a second visited slot, for every frozen grid.
   Union over short displacements and signed subset
   differences. Include possible singular dyadic
   squares. A shortcut which discards ambiguous cells
   must charge the joint event even for adaptively
   chosen residues. Keep an exact fallback.
4. Test deterministic synthetic phases against full
   subset scans, including repeated keys, negative
   phases, rounding and wrap. Feed positive planted
   points and neighboring or unrelated residues to
   small dyadic grids. Compare all outputs against
   direct square-root enumeration over positive
   coordinates, including the gcd and slot index.
   Use two increasing height panels, seeds fixed by
   their parameters, wheels 3 and 105, and exercise
   both long and short vector cases. Test a missing
   sign and omitted mask shifts. Reject any missing
   or extra record, duplicated tag visit or failure
   of the bound on visited pairs. This is an exact
   arithmetic test with no prime ranking or training.
   Price the unsupplied residue separately. Use one
   low-priority local thread.

## A shared lattice at 110,731,000 bits

With the [signed lifts](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycleplane.md) and
[short offsets](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclerow.md), put
\[
 \begin{gathered}
 k=166096404,\quad r=2k/3+64=110731000,\quad R=2^r,\\
 t=k-r-1=55365403,\quad T=2^t,\quad B=R/2=2^{193}T^2,\\
 S=2^{k-2046},\quad E=S/(8R)=T/2^{2048},\quad M=8\cdot2^{2k}.
 \end{gathered}
\]
Here \(A=A_0+SWa\), \(a\) uniform below \(K=2^{k+449}\).
The fixed grid gives \(P<2^{2472}\) odd and 24
positive offsets whose subset sums \(D_e\) are
distinct, below \(2^{4068}\), and satisfy
\(P(N_e-A)=-S D_e\bmod M\).

Given odd \(0<x_0<R\), lift the unique root
\(y'=1\bmod4,\ 0<y'<4R\) of
\(3y'^2=A-4x_0^2\bmod8R\). Set \(y_0=y'-2^k\).
Every positive point is represented exactly once
with the sign on \(y\) normalized by
\[
  x=x_0+Ri,\qquad y=y_0+4Rj,\qquad 0\le i,j<T .
\]
Write \(C=P(4x_0^2+3y_0^2-A)/(8R)\), an integer.
Modulo \(M/(8R)\) the condition is
\[
 C+P x_0 i+3P y_0j+ED_e+PB(i^2+12j^2)=0 .
\]
Thus with \(v=(3P y_0)^{-1}\bmod B\) set
\(c=-vC,\ s=-vP x_0,\ q=-vE\bmod B\). All slots
use the same two-dimensional homogeneous lattice
\[
             j=si+c+qD_e\bmod B.                           \tag{1}
\]
Gauss-reduce \((1,s),(0,B)\) to the oriented
basis \(w,z\), shortest first, determinant \(B\).
The angle \(\theta\) satisfies
\(\sin\theta\ge\sqrt3/2\). For either row \(u\),
put \(H_u=T(|u_x|+|u_y|)\). Any possible lift has
\[
   \ell_u=\det(u,(i,j))=u_x(c+qD_e)\bmod B,\qquad
   |\ell_u|<H_u.                                             \tag{2}
\]

The shortest length is at most
\((4/3)^{1/4}\sqrt B\), so \(H_w<B/2\). For any
slot the centered determinant in (2) therefore
puts **all** possible points on one line. If
\(\|w\|<16T\), the exact fallback starts with
\(p=(0,(c+qD_e)\bmod B)\), translates it by
\((\ell_w-\det(w,p))z/B\), then centers along
\(w\) by an integral step. Substitute the line
in \(4x^2+3y^2=N_e\). Its leading coefficient
is positive, so the discriminant and divisibility
tests give at most two integral roots. Clip both
indices and verify the original norm, tag and gcd.
This branch can cost one long calculation per slot.

If \(\|w\|\ge16T\), for **both** rows
\[
  16T^2\le H_u\le \sqrt{8/3}\,B/16 < .103B .
\]
Now each determinant has just one possible
centered lift. The corresponding integral pair is
\[
                   (i,j)=(\ell_w z-\ell_z w)/B .             \tag{3}
\]
It belongs to the coset since these determinant
residues come from \(p\), and changing either by
a multiple of \(B\) just translates by a lattice
vector. Test the box and the original equality.
Only the visited slots require full-precision
inversion.

## Rounding with a bound on all visited pairs

Use a tick \(U=T^2/64\) and circle length
\(B/U=2^{199}\). For each row take the first
199 fractional bits of \(u_x c/B\bmod1\).
For \(u_xq/B\bmod1\) retain 199 plus 4,068
fractional bits, multiply by each singleton
offset, then floor to ticks. All reductions are
downwards after taking the positive residue.
Over a subset the total error is less than
26 ticks. The bias costs less than one, the
common multiplier costs less than one since
\(\sum_j D_{\{j\}}<2^{4068}\), and there are at
most 24 individual floors. The replay uses the
actual bit length of the total instead of 4,068
when smaller. The two long modular products per
row are still required.

Use the smallest power-of-two bin width \(J_u\)
at least \(\lceil H_u/U\rceil+26\) ticks.
It divides the circle, with at least four bins.
Make two lists of 4,096 subset phase pairs. Index
the right list by its two bins, retaining ties. For
each left point, negate its phases including the
bias, and visit its bin and both cyclic neighbors
on each axis. Thus there are 36,864 bin lookups.
Sorting right keys and using binary search gives a
deterministic alternative to the replay's dictionary.
All hits of (2) are covered, including a wrap through
zero. Each pair of masks is visited at most once.

Even before the exact check, every visited pair has
centered determinants of magnitude below
\[
 (2J_u+26)U \le 4H_u+130U
              \le (4+130/1024)H_u .
\]
Indeed \(J_u<2(H_u/U+26)\), since the previous
power of two is an integer. By (3) and the angle
bound, every visited pair lifts to a point of
Euclidean norm below
\[
  (4+130/1024)\,2\sqrt{8/3}\,T <14T.                         \tag{4}
\]
This bound counts false positives from adjacent
bins, including those just outside the box.

## One long verification on all occupied residues simultaneously

Call a residue bad if some \((a_1,a_2,F)\ne0\)
with \(|a_i|\le16T\) and \(F=D_f-D_e\) satisfies
\[
        P(x_0 a_1+3y_0a_2)+EF=0\bmod B .                    \tag{5}
\]
There are at most \(3^{24}\) signed differences,
including zero. If both components vanish then
\(B/E>2^{4068}\) forces \(F=0\). A short first
vector implies (5) with \(F=0\). If a true point
exists and another slot is visited, subtract its
lift (4) from the true one. This also gives (5),
because the offsets are distinct. Consequently
an occupied good residue has exactly one visited
slot, one lift and one physical record.

Here is a bound for the joint exceptional event,
using the independently derived [line identity](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclecollision.md).
Fix \(F\) and let \(h=\min_i\nu_2(a_i)\le t+4\),
\((a_1,a_2)=2^h(l,m)\), \(n=r-1-h\). Write
\[
 C_1=l^2+12m^2,\quad L=lx_0+3my_0,\quad Z=4mx_0-ly_0.
\]
Equation (5) fixes \(PL=-EF/2^h\bmod 2^n\)
or fails divisibility. Since the low conic is
minus one modulo \(B\),
\[
      3Z^2=-C_1-4L^2\bmod 2^n,\qquad C_1 x_0=lL+3mZ.         \tag{6}
\]
These necessary conditions depend on the residue
and grid alone, since \(8R\mid S\).

* For \(h<t-2048\), \(L\) is even and \(l,m\)
  are both odd. Hence \(C_1\) is odd. Only two
  of the four odd square roots in (6) have
  \(Z=-l\bmod4\). This gives at most \(2^{h+2}\)
  possible \(x_0\bmod R\) for each pair. There
  are \((16T/2^h)^2\) ordered odd pairs at this
  valuation. Summing gives fewer than \(2^{11}T^2\)
  residues for this \(F\).
* For \(h\ge t-2048\), \(|l|,|m|\le2^{2052}\).
  Set \(F'=EF/2^h\), an integer when admissible.
  Then \(3P^2 Z^2=-P^2 C_1-4F'^2\bmod 2^n\).
  The positive integer on the right before negation
  is below \(2^{9053}\), with \(n\ge t+189\).
  Thus \(\nu_2 Z\le4526\), giving at most four
  classes modulo \(2^{n-4526}\). Also
  \(\nu_2 C_1\le4\), since an even \(l=2l'\)
  forces \(m\) odd and \(l'^2+3m^2\) is odd or
  four modulo eight. The second identity in (6)
  gives at most \(2^{h+4533}\) residues per pair.
  There are less than \(2^{4108}\) possible original
  displacements in this entire range by dividing by
  \(E\), hence fewer than \(2^{t+8645}\) residues.

The [wheel and shell mean](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycleadvice.md) bounds
the expected record count of each slot at any fixed
odd residue by \(8\cdot2^{-r}\). Even using 16,
the probability over a uniform anchor that **any**
bad residue is occupied is less than
\[
   3^{24}2^{28-r}(2^{11}T^2+2^{t+8645}) < 2^{-116}.           \tag{7}
\]
The first term is \(3^{24}2^{-155}\), the second
below \(2^{t+8712-r}\). No prime-density assumption
enters. A prime-researcher separately recovered
both constants for (6) and checked the wheel bound.

This permits a capped variant. Stop at a short vector
or a second bucket visit and return no contribution
for **that residue only**. For the whole original
cube all such omissions, even on adaptively chosen
residues, cost at most (7) in probability. They can
lose representations and must be debited if used.
The exact variant verifies all visits and solves the
short-vector fallback. A fresh anchor draw or a
search biased toward exceptional anchors needs its
own accounting.

## Replay and costs

~~~sh
uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclejoin.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclejoin.py) tested 143 long-vector phase
panels at three scales. Among 36,608 subset records,
the exact projection boxes accepted 188, the rounded
buckets visited 245 and 25 panels had repeated
visited keys. All projection hits were present.
A synthetic 24-shift input with the full 199-bit
phase width visited just its planted slot 9,874,519.
The large synthetic control uses an explicit basis,
artificial offsets and a prescribed point.

The two height panels \((k,d,r)=(26,23,21),(34,31,27)\)
used wheels 3 and 105, seeds \(1000k+W\), and all
64 planted slots per panel. A direct integer square
root loop over positive \(x\) and all labels agreed
on 768 probes. These included 33 short bases, 386
empty fast probes, 81 multiple visits and 445
visited pairs. We recovered 245 fast and 11 fallback
records, including 19 nonprimitive records. Dropping
the negative sign lost 117 and setting the mask phase
to zero lost 241 fast records. Planted data test
correctness only. No ranking gain can be inferred.

At physical size the lookup needs a long dyadic
square root, inversion, lattice reduction and modular
products for **each supplied residue**, followed by
the short lists, exact checks, gcd and tag. The
miniature code uses bitwise lifting, direct Gauss
reduction and full oracle arrays. A practical timing
would need fast long arithmetic and implicit singleton
offsets. The full positive search still has \(2^{r-1}\)
odd residues. Even a perfect implementation cannot
make this scan fit the annual budget. A method to
locate useful residues is required separately.

## Follow-up protocol · an entire low transcript

The low tests use the anchor only through
\(a\bmod B/E\). Test the resulting selection bound
by comparing probes on **all** compatible high
anchors, using the same frozen grid, supplied
residue and common anchor class. Before checking
the high equality, a nonshort basis with one
visited pair must predict at most one high anchor.
For every planted probe additionally count the
actual low box points by direct lift enumeration,
including all masks and both physical signs. Price
probes that inspect the low transcript and then
make only equality queries about the high part.
Reject any disagreement on a successful capped
probe. Include short and multiple-visit cases in
the control totals, with zero claimed credit on them.

## The full low transcript still misses the target

In (1) the contribution of the anchor to \(C\)
is \(-PWEa\), with \(PW\) odd. All roots, bases,
phase lists, bucket contents and low lifts for
**every** residue are fixed by the grid and
\[
 a_L=a\bmod 2^f,\qquad
 f=\log_2(B/E)=2r-k+2048=55367644 .
\]
This includes every low congruence obtained by
reducing to a smaller precision. Write
\(a=a_L+2^f a_H\). Even if this entire low
transcript is given away for free, \(a_H\)
is still uniformly distributed among
\[
             K/2^f=2^{110729209}
\]
values. On an unambiguous capped probe its one
candidate, if present, predicts a **single** value
of \(a_H\) by integer division:
\[
  \frac{4x^2+3y^2-A_0-m(a_L+\sum e_j\Delta_j)}
       {m\,2^f}.                                             \tag{8}
\]
Reject nonintegral, out-of-range and invalid
coordinates before comparing. The predicted value
and the gcd are computable from the low transcript
and the grid.

Thus a selector with all this information and an
additional \(q_0\) bits of arbitrary advice about
the upper anchor, making at most \(L_0\) residue
probes, has success probability bounded by
\[
         2^{-116}+ L_0\,2^{q_0-110729209}.                    \tag{9}
\]
Count all predicted values over the possible
advice messages at each fixed low anchor. Even
if earlier probes return a high equality bit,
follow the path with all misses up to the first
hit. Other feedback about the actual upper anchor
must be charged. The first term pays for any
occupied bad cell in the original **unconditional**
draw, by (7). It can be removed when considering
only successes of the capped lookup. No division
of the exceptional probability by the number of
low classes is assumed. For zero additional advice,
even \(2^{110729207}\) probes cannot give half odds.
For one exact successful output with probability
at least half the advice budget must reach at
least 110,729,208 bits. This is an information
requirement for this particular lookup. The anchor
is available to an actual algorithm and reading it
is inexpensive. The open task is to invert (8)
using its high value rather than search an index
formed only from (1).

The follow-up to the [same replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclejoin.py)
grouped the 256 planted probes over 78,995
compatible high-anchor cases. It recomputed the
low constant at the canonical least base and
enumerated both positive square-root classes
against the masks grouped by their label modulo
\(m2^f\). This counts every matching high value
at once, even in the exact fallback cases. The
187 capped predictions all matched the unique
physical record in their group, 165 of them at
nonzero high indices. The other 69 groups had
a short basis or multiple visited buckets. All 256
groups happened to have a single physical record.
This finite observation cannot replace (7).
