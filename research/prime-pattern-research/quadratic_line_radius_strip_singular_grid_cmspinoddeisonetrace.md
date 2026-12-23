# At most one small tuple per prescribed trace

## Protocol · 2026-12-19

Test whether the [eleven-column certificate](quadratic_line_radius_strip_singular_grid_cmspinoddeiscolumn.md)
works at \(l=K/3-2819000\). In a failed certificate,
two putative tuples in the same low class with the same
translated trace data have an exactly vanishing trace
difference. Use both their common absolute norm modulo
\(m^2\) and the tangent of the relative norm to force
the scaled difference onto a single ordinary 2-adic
direction. Require a finite mass bound at every
valuation before counting one possibility per trace.
Check the simpler direct count at a gap of 2,618,000.

Refine the upper at 2,819,000 in two independent steps.

* For each failed pair of low tuple and center modulo
  \(m^2\), construct a large set of small lifts that
  all have the required absolute norm modulo \(m^2\).
  Their translated trace patterns should be disjoint
  across pairs and lifts. Compare the resulting upper
  with both the total low population and actual starts.
* Impose the remaining absolute norm bits **after**
  that counting step. Look for an odd derivative in
  the four reduced tangent coefficients, fixed before
  the other three are chosen. Require at most two
  completions in the fourth coefficient. Compare the
  conclusion at a larger gap and check the cutoff.

Use exact local enumerations on two independent tiny
ranges. Compare a direct tangent calculation with the
trace-zero condition, projected real direction, fourth
power and root bound. Demand nonvacuous examples of
the exceptional differences and test the effect of
dropping the absolute norm assumption. Check all
shadow lifts and the two-completion argument at small
moduli. For actual signed addresses test a distinct
seed 32419 on widths 384, 768 and 1,536, using
\(c\) rounded to an even scaled gap. Verify every
reconstructed point and compare with an address that
differs at one high free bit. Include a still shorter
control. Small parameters cannot test the asymptotic
error bound directly. Use scalar inequalities only
at production size. No fit, accelerator or target powers.

### Refinement after the planted check

Sample eight fresh low prefixes from the complete
projected norm law at each scaled width with seed
32421. Draw legal centers and starts conditionally
and run the same certificate without a planted witness.
Record inconsistency, deterministic rejection,
uncertified prefixes and actual tuples separately.
Also require exact unimodular reduction checks and
size coefficients bounded by .51 in both dimensions,
including the earlier column replay.

## Certified precision

The same full-row test works at
\[
 \begin{gathered}
 K=166490646,\quad d=111490646,\quad
 l=K/3-2819000=52677882,\quad m=2^l,\\
 P=(K-3l)/2+500=4229000,\qquad L=2^P .
 \end{gathered}
\]
The probability that **any true contribution** across
4,096 draws fails to have the certificate is below
\(2^{-339}\). A uniformly drawn feasible prefix also
fails the test with probability below \(2^{-339}\).
Both results are unconditional. As before, the test
is deterministic when it certifies. The exceptional
probability covers unresolved prefixes if they are
skipped, and cannot certify any particular skipped
prefix as empty.

Relative to the initial
[eleven-column threshold](quadratic_line_radius_strip_singular_grid_cmspinoddeiscolumn.md)
this removes another 1,219,000 low bits per coordinate.
It removes 2,819,064 compared with the
[affine threshold](quadratic_line_radius_strip_singular_grid_cmspinoddeisisolate.md).
The remaining \(3m^2/2>2^{105355764}\) feasible
prefixes per low target still defeat literal traversal.

### Setup and exceptional directions

Use the notation of the eleven-column proof, including
the relative trace \(B(a,b)=a\bar b+\bar a b\), the
chosen reduced basis of \(\Lambda_r\), and the
absolute norm \(H(\gamma)=2y(\gamma)^2-x(\gamma)^2\).
Use \(\pi=\sqrt2,\ \delta=\sqrt{-3}\), and let a bar
fix \(\pi\). All choices in reducing \(\Lambda_r\)
depend on \(r\) alone. The reduced origin \(w\)
depends in addition on \(y\bmod m^2\), since that
fixes the low signed address.

The [two exceptional tangent estimates](quadratic_line_radius_strip_singular_grid_cmspinoddeiscolumn.md)
remain valid with these exponents. Remove a nonzero
tangent of sup norm at most \(2^{-100}\sqrt m\), or
one of sup norm at most \(2^{P+400}\sqrt m\) divisible
by \(2^J\) in all coefficients, for
\(J=2P+1500=8459500\). The complete low fractions
are at most \(2^{-383}\) and \(2^{-1383}\).
The original proof of the bounds on the affine basis,
the coordinates \(z,t\) in that proof, the weighted
kernel test and the translated trace uses only the
displayed inequalities on \(l,P,J\) and \(K-3l\).

Specifically a failed kernel certificate supplies a
nonzero \(U\in\Lambda_r\) below the second size
threshold. For any point \(\gamma=w+m\eta\) with
bounded real coordinates of \(\eta\) as in (1) of
the eleven-column proof, the translated equation
(3) there gives a specification of \(U\) and
\(B(\gamma,U)\). There are fewer than \(2^{16P+300}\)
specifications for each \(r\). This algebra uses the
**homogeneous** kernel row. The point need not satisfy
the high target, only the affine conditions and
coordinate bounds. This distinction permits counting
auxiliary lifts below.

## A prescribed trace identifies at most one point

Suppose \(\gamma,\gamma'\) have the same low tuple
\(r\), the same specification, sup norms below
\(2\sqrt T\), and \(H(\gamma)=H(\gamma')=-1\bmod m^2\).
Write \(W=(\gamma'-\gamma)/m\). Then \(B(W,U)=0\).
Put \(t_0=l-J=44218382\). Removing the full power of
\(\pi\) from \(U\) leaves a unit \(U'\). Since
\(2^J\nmid U\) and \(B(r,U)=0\bmod m\),
\[
     U'/r=\delta z\bmod2^{t_0}
\]
for some real unit \(z\), by the relative trace kernel.
The equation \(B(W,U')=0\) now says that \(W/r\) is
real modulo \(2^{t_0}\). In fact the trace of
\((a+b\omega)\bar\delta\) is \(3b\).

Next \(g=\nabla H/2\) is integral. Subtracting the
two absolute norms gives \(g(r)\cdot W=0\bmod 2^{l-1}\).
The [trace formula](quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole.md)
gives \(g(r)\cdot W=H(r)\operatorname{Tr}_{E/\mathbb Q}(W/r)/2\)
over the two-adic integers. The half-trace is integral
on the entire ring. On a real value \(A+\pi b\) it
equals \(2A\). Hence
\[
               W=r\pi b\bmod 2^{t_0-1},
                       \qquad b\text{ an ordinary integer}.   \tag{1}
\]
The real trace has removed a second component. Crucially
this last direction is independent of which kernel row
forced the failed certificate.

For \(W\ne0\) set \(V=2^{K/2-l+2}\), so
\(\|W\|_\infty<V\). If \(i\) is the minimum ordinary
valuation among its four coordinates, then
\(i\le\log_2 V<t_0-5\). Both sides of (1) have
\(\pi\)-valuation \(2i+1\), because the right side
has odd valuation and neither side can vanish at
this precision. Thus \(b=2^i b_0\) with \(b_0\)
odd. Reducing one more bit than necessary to allow
division by \(\pi\) gives
\[
            W/(2^i\pi)=r b_0\bmod 2^{t_0-2-i}.
\]
For fixed \(W\) the absolute norm fixes \(b_0^4\)
there since \(H(r)=-1\) at this precision. There
are at most eight possibilities, each fixing \(r\)
in the projected low space. Its size is
\((3/4)2^{3(t_0-2-i)}\) with equal lift counts.
There are at most \(81V^4 2^{-4i}\) possible vectors
at each \(i\). The complete low fraction where **any**
such difference exists is therefore less than
\[
                   2^{17} V^4 2^{-3t_0}=2^{-10385357}.      \tag{2}
\]
On the complement a specification identifies at
most one point in the stated box. To transfer all
three removed sets jointly to true-tuple mass, use
the [absolute low-residue error](quadratic_line_radius_strip_singular_grid_cmspinoddeisisolate.md)
once. Multiply by at most \(17q\) expected oriented
tuples and by 4,096 draws. The removal probability
is below \(2^{-340}\) at \(q\le2^{24}\).

Counting one actual tuple per specification already
works at gap 2,618,000. The exponent of its per-plan
bound is then \(3l+16P+300-(2K-d-24-2)+12=-13662\).
At the new gap this direct exponent is positive.
Two further counts are needed.

## Many auxiliary lifts for one failed pair

Fix the pair \((r,y\bmod m^2)\). Let \(b_i\) be the
four reduced tangent basis vectors. For every
\(0\le a_i<2^{P-1000}\), take the auxiliary point
\[
             \eta=\sum_{i=1}^4 a_i b_i,\qquad
             \gamma=w+m\eta .
\]
These are \(2^{4P-4000}\) distinct integral points.
Since \(\|b_i\|_\infty\le2^{307}\sqrt m\), one has
\(\|\eta\|_\infty<2^{P-691}\sqrt m\) and
\(\|\gamma\|_\infty<2^{-190}\sqrt T\). The alternating
determinant formula bounds the two real coordinates
of \(\eta\) by \(8\|\eta\|_\infty\max_i\|b_i\|_\infty/m<L/2\).
Thus every point is within the translated specification
bounds. It also has the original low relative norm
modulo \(m^2\), hence its absolute norm is \(-1\bmod m^2\).
Each point determines \(r\) and \(y\bmod m^2\).

If the certificate fails, **every** auxiliary point
uses a specification. By (2) distinct points with the
same \(r\) cannot share one. Therefore at most
\(2^{3l+12P+4300}\) pairs outside the removed sets
can fail. Divide by the \(3m^4/4\) equally likely
pairs on a uniform input and uniform feasible prefix.
The resulting fraction is below
\[
                          2^{12P+4301-l}=2^{-1925581}.
\]
The three earlier low-event fractions apply directly
to this draw of \(r\). This argument counts points
in the affine relaxation. It does not replace the
source distribution of actual integer hits.

## At most two choices of one remaining coordinate

Now charge actual tuples to a failed pair. For such
tuples \(\|\eta\|_\infty<2^{P-498}\sqrt m\).
The reduced basis has determinant of absolute value
\(m^2\). Its inverse entries have absolute value at
most \(6(2^{307}\sqrt m)^3/m^2\) by minors, so
\(|a_i|<2^{P+500}\). Define
\[
 X(\eta)=\nabla x(w)\cdot\eta/m+x(\eta),\qquad
 Y(\eta)=\nabla y(w)\cdot\eta/m+y(\eta).
\]
They are integral polynomials in the \(a_i\) by
tangency. Thus so is
\[
 \Phi(\eta)=\frac{H(w+m\eta)-H(w)}{2m^2}
     =2y(w)Y(\eta)-x(w)X(\eta)
                    +\frac{m^2}{2}(2Y(\eta)^2-X(\eta)^2).
\]
In the tangent basis its derivative modulo two is
constant. Indeed the polar term of the relative norm
on tangent directions is even, since they are
\(\delta r z,\delta r z'\bmod m\), with polar term
\(6 r\bar r zz'\bmod m\). The derivative of the last
term also vanishes modulo two.

There is an odd derivative. Each \(m e_j\) belongs to
the tangent lattice, and the directional derivative of
\(\Phi\) there at zero equals \(g_j(w)\). The latter
vector is primitive modulo two by the independent
low gradients. Hence some basis coordinate has odd
derivative for all values of the other three. Choose
it before fixing those three.

An actual tuple has \(H=D-1\bmod 2D\). Relative
congruence fixes \(H(w)\) modulo \(2m^2\), because
squaring changes an increment divisible by \(m^2\)
by a multiple of \(2m^2\). Consequently \(\Phi\)
has a prescribed value modulo \(2^{d-2l}\).
For fixed other coordinates, there are at most two
roots modulo two and each lifts uniquely by the odd
derivative. Here \(d-2l=6134882>P+502\), so each
residue gives at most one integer in the allowed
interval. At most \(2^{3P+1507}\) actual tuples
can belong to a failed pair.

On the full law each true tuple specifies one start.
Summing over 4,096 draws gives a probability below
\[
       2^{3l+15P+5807-(2K-d-24-2)+12}=2^{-16155}
\]
outside the removed sets. This proves the claimed
combined debit. At gap 2,820,000 the same exponent
is \(+3345\), so this bound stops giving information.
An independent paper audit checked the prescribed
trace, unique-direction argument, auxiliary injection,
odd derivative, coordinate widths and both exponents.

## Cost and small controls

The acquisition remains a low-class selection followed
by the [full signed certificate](quadratic_line_radius_strip_singular_grid_cmspinoddeiscolumn.md).
The four-dimensional and rank-nine reductions are
charged per attempted prefix. Even at one operation each
the exhaustive scan still exceeds the annual allowance.
The [unmasked parity price](quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole.md)
allows 6,272–7,076 seconds per entire query including
selection, verification of reductions, and all retries.
The exceptional probability fits easily inside the
existing .002 acquisition error allowance. Production
time is unmeasured.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinoddeisonetrace.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeisonetrace.py)
checked 1,536, 24,576 and 393,216 incidences in the
unit projections modulo 8, 16 and 32. The largest
multiplicity was four. At \(l=10,15\) a total of
1,728 planted trace pairs gave 1,152 agreements in
absolute norm modulo \(m^2\). All the others failed
the projected line test, demonstrating the need for
the absolute norm. The 256 auxiliary points and 8,192
one-coordinate completions all passed. There were
2,304 two-root fibers, so a one-root claim fails.

| \(K\) | \(d\) | \(l\) | Certified recoveries | Altered addresses certified empty | Affine recoveries | Doubled gap recoveries |
|---:|---:|---:|---:|---:|---:|---:|
| 384 | 258 | 122 | 4/4 | 4/4 | 0/4 | 0/4 |
| 768 | 514 | 242 | 4/4 | 4/4 | 0/4 | 0/4 |
| 1,536 | 1,028 | 486 | 4/4 | 4/4 | 0/4 | 0/4 |

The wrong-address test toggled the highest free bit.
At the doubled gaps \(l=116,228,460\) no certificate
passed on the planted originals. The 24 fresh uniform
prefixes all certified empty. The sampler lifts an
initial uniform admissible class modulo four, choosing
three free bits per level and correcting the fourth
by an odd component of \(g\). It then draws a compatible
center uniformly, lifts its signed root and draws the
free high part of the start. No primality label is
assigned to an unresolved slot. These checks test
arithmetic and scope, without any fitted enrichment.

The two runs used **2.67 M4 CPU seconds**, 2.77 summed
wall, peak RSS 49,741,824 bytes. A separate rerun of
the initial column replay including the new basis
certificates used .66 CPU seconds and .85 wall, with
all recorded counts reproduced. No target powers,
accelerator or cloud.
