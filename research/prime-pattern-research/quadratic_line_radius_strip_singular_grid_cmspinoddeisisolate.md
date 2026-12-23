# Isolating one integer representation with half of the norm precision

## Protocol · 2026-12-19

Take the [unmasked coupled law](quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole.md)
with \(d=2h\). Split the four integral coordinates
of \(\gamma\) into their low \(h\) bits and a bounded
integer lift. Try to recover a hit from one low class
by two linear congruences and a fixed-dimensional
nearest-point calculation. Demand correct treatment
of the orientation, the prime above two, the possible
offsets of the box, and a competing solution at a
different center with the same low data.

First test a deterministic prediction. When two
bounded differences lie in the tangent space of the
relative norm modulo \(2^h\), their alternating product
is too small to be a nonzero multiple of \(2^h\).
Hence the affine lifts lie on a line over
\(\mathbb Q(\sqrt2)\). Check both the regime where
the size inequality holds and a shorter precision
where it fails. Seek an explicit counterexample.

Next test the stronger prediction that almost every
actual hit has **no** short tangent vector, even before
checking the exact center and position. Bound the
exception under representation mass by the complete
low-residue distribution and the absolute error in
the cube calculation. Count the exceptional residues
for fixed vectors at each valuation by reducing to a
real norm square. Include the union over short vectors,
all integer contributions, and repeated draws.

Compare direct four-coordinate enumeration at small
heights with the affine conditions and nearest lifts.
Independently test the complete reduced classes, their
low-bit lift counts, primitive and imprimitive tangent
conditions and the real norm equation. Use a separate
larger precision sample with fixed seed 31971 and short
vectors. Check the cost of choosing residue classes
given the entire center and partial information on the
start, and given just the shared low center. Reject any
identity on one discrepancy. Keep all tests local and
small. Do not construct production powers.

### Refinement before the replay

Replace \(h\) by a variable low precision \(l\le h\).
Use just \(y,x\bmod 2^{2l}\) in the affine lift, and
reserve their remaining digits for exact checks. Seek
a sharp scale near \(l=K/3\). Test the short-vector
argument at \(K/3+64\), and predict at least \(2^{32}\)
additional affine hits on the annulus at \(K/3-128\)
away from its two thin boundaries. These extra points
are for the relaxed congruences only. Check the
pigeonhole construction at miniature parameters.
For the large-precision controls, test the determinant
identity on planted pairs as well as random vectors.

### Constructive check

Use the existing FLINT implementation of basis reduction
in dimension four, followed by exact rational orthogonal
rounding to the requested bounded lift. Check the basis
index, the squared-length inequalities and the residual
congruences. Certify success only when the shortest
orthogonalized length exceeds twice the radius. Test all
actual shell tuples at a very small dimension and plant
larger affine instances independently, using short and
long precisions. For the latter, distinguish a planted
relative norm from the additional progression condition.
Use an exclusion radius sixteen times the coordinate
scale to cover basis reduction.

### Refinement after the affine controls

The first two complete shells had many collisions,
and the larger planted lifts omitted the high norm
progression. Add two intermediate regimes with
\((K,h)=(36,14),(42,16)\). Produce genuine small
progression hits by lifting a low tuple and matching
two pairs on **one** linearized absolute norm equation.
Then keep just the low class and the public center and
origin congruences for the **two** relative equations.
Test the certificate on the first sixteen distinct
low classes with a legal hit at each width, with
seed 31972. Compare the hit-weighted prime rate implied
by the full-shell bounds against the direct screened
baseline. A constructed sample for these identities
does not represent a uniform draw of production starts.

## Result

For the actual draw one can recover a contribution
from its four low coordinates at precision
\(l=55,496,946=K/3+64\), using a single four-dimensional
basis reduction and four exact rounding steps. The only
other inputs needed to construct the lift are
\(y,x\bmod 2^{2l}\), determined by \(y\bmod 2^{2l}\).
Then check the real height, full address and sign.
With probability at least \(1-2^{-309}\) across up to
4,096 independent draws, **every** true contribution
admits this certificate. This is an unconditional
probability over the input law. The exceptional set is
charged as a potential failed read. A failed certificate
alone cannot discard a candidate with a guarantee.

At \(l=K/3-128\), the relaxed linear conditions typically
admit at least \(2^{32}\) further lifts per contribution.
At the higher precision the cost moves to identifying
which low classes to ask about. Even with the full
center, an algorithm with only partial information about
the remaining origin needs exponentially many guesses in
the number of unobserved bits. A blanket scan of low
classes fails the acquisition budget by a wide margin.

## Exact affine lift

Use the notation and integral norm formulas of the
[whole-shell calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole.md),
and write \(h=d/2=55745323,\ l\le h,\ m=2^l\).
A bar denotes conjugation of \(\omega\) alone. A true
tuple obeys
\[
       \gamma\bar\gamma=\epsilon(x+y\sqrt2),\quad
       \gamma=r+m t,\qquad r\in[0,m)^4,\quad t\in\mathbb Z^4.
\]
For a proposed \(r\) first check the two low congruences
modulo \(m\). For each \(f\in\{x,y\}\), the rest through
\(m^2\) is exactly
\[
      \nabla f(r)\cdot t=(f_{\rm target}-f(r))/m\bmod m .
\]
The two gradients have binary rank two. Indeed if
\(r=(a,b,c,f_0)\), they reduce to
\((b+f_0,a+c,b+f_0,a+c)\) and \((b,a,f_0,c)\).
The two pairs of input bits are distinct nonzero vectors.
Inverting any odd two-column minor supplies a particular
solution \(t_0\) and a basis of the homogeneous lattice
\(\Lambda\) of index \(m^2\). Independently varying
the two free coordinates and adding \(m\) in each
pivot coordinate already generate that lattice.
All slots have the same \(x\bmod m^2\). Indeed \(m^2\mid D\)
and \(x\bmod D\) is the specified square root determined
by the center. For the truncated root it suffices to
know \(y\bmod m^2\), using the original square equation
modulo \(2m^2\) including its \(-D\) term.

Put \(S=\sqrt T/m\). The eigenvalues of either block
of the height form are \(1/2,3/2\), so actual tuples
satisfy \(\|\gamma/m\|_2<\sqrt2 S\). Use a reduced
basis \(v_1,\ldots,v_4\) of \(\Lambda\) with orthogonalized
vectors \(v_i^*\) satisfying
\(\|v_{i+1}^*\|^2\ge\|v_i^*\|^2/2\), as in classical
LLL reduction. Check these inequalities, membership
and the determinant directly. Starting at \(r/m+t_0\),
in order \(4,3,2,1\) subtract the nearest integer
multiple of \(v_i\), using the projection onto \(v_i^*\).
If
\[
                    \min_i\|v_i^*\|^2>8 S^2,                 \tag{1}
\]
any point inside the ball must be the result. In fact,
the component of such a point along each orthogonal
direction is less than half its step. Later subtractions
in the descending algorithm have zero projection there.
This proves both recovery and uniqueness, including a
certificate of absence from the ball when the rounded
answer is outside. All tests can use rational arithmetic.

If there is no nonzero homogeneous vector of sup norm
at most \(R=16S\), the first reduced vector has Euclidean
length above \(R\). The successive inequalities give
\(\min_i\|v_i^*\|>R/\sqrt8\), sufficient for (1).
Neither the reduction nor its verification has been
timed at production size.

### Deterministic restriction on collisions

For a homogeneous vector \(u\), identified with a ring
element in the same integral basis,
\[
                  \bar r u+r\bar u=0\bmod m.                 \tag{2}
\]
The residue \(r\) is a unit there. For two such vectors
\(u,v\), eliminate \(r\) to get
\(u\bar v-\bar u v=0\bmod m\). After dividing by
\(1+2\omega=\sqrt{-3}\), a unit at two, both coefficients
in \(1,\epsilon\) are sums of at most four signed
two-by-two determinants, with repetitions allowed since
\(\epsilon^2=1+2\epsilon\). Their magnitudes are at most
\(8R^2\) for vectors in the indicated box. When
\(8R^2<m\), they vanish as integers. All short vectors
therefore lie on one line over \(\mathbb Q(\sqrt2)\),
since \(u/v=\bar u/\bar v\) when \(v\ne0\).
The possible lifts in the enclosing ball have affine
dimension at most two over the rationals. This applies
at both upper precisions below. At \(m=8\) and
\(r=(-1,0,0,1)\) the two tangent directions
\((-2,-2,-2,2),(-2,0,0,-2)\) give alternating
coefficients \((0,-16)\), so the size condition matters.

## How often a short direction exists

The [full-shell Fourier majorant](quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole.md)
bounds the absolute error for **any subset** of the
low residues modulo \(B_0=2^{h+1}\), relative to the
main term for the entire shell. Restricting the residue
sum can only reduce that absolute majorant, and the
same boundary cubes cover every subset. Thus for a
uniformly counted representation tuple its low-event
probability is bounded by the complete low fraction
plus \(2^{-7499978}\). Projection to any
\(2^t\) with \(2\le t\le h+1\) gives exactly the
uniform low fraction on
\[
 x(r)=1\bmod4,\qquad H(r)=-1\bmod 2^{t+1},
 \qquad H(r)=\mathrm N_{E/\mathbb Q}r .
\]
There are \(3\cdot2^{3t}/4\) such residues and
each has eight lifts at every subsequent bit. The
modulo-three condition cancels in these fractions.

Fix a nonzero \(u\) in the box and let \(j\) be the
least two-adic valuation of its four integer coordinates.
Write \(u=2^j\pi^e u'\), \(\pi=\sqrt2,\ e=0\) or 1,
with \(u'\) a unit at \(\pi\). This uses the irreducibility
of the polynomial of \(\omega\) over the residue field
at \(\pi\). Set \(t=l-j-1\), always above three at the
tested upper precisions. By (2), the relative trace
of \(r/u'\) vanishes modulo \(2^t\). In the basis
\(1,\omega\) the trace is \(2a-b\), so necessarily
\[
        r=u'\sqrt{-3}\,z\bmod 2^t,\qquad
         z=A+B\sqrt2,\qquad
        9H(u')(A^2-2B^2)^2=-1\bmod 2^t .
\]
For each \(B\), taking two successive square roots
of odd residues gives at most sixteen \(A\)'s.
Consequently (2) costs at most
\((64/3)2^{-2t}\) of the projected residue space.
This also handles imprimitive vectors.

At most \(81R^4\,2^{-4j}\) vectors have that minimum
valuation. Sum over \(j\) before charging the Fourier
error, by treating existence of any short vector as
one subset of low tuples. The complete low fraction is
bounded by
\[
             2^{17}R^4\,2^{-2l}
                   =2^{\,2K-6l+33}.                          \tag{3}
\]
For the actual draw multiply the representation fraction
by \(12\mathbb EM<17q\), using the unconditional integer
mean. This bounds the chance of **any** exceptional
tuple on the draw by its expected count. No independence
between contributions is needed.

| Low bits \(l\) per coordinate | \(\log_2 R\) | Exponent in (3) | Upper probability across 4,096 draws |
|---:|---:|---:|---:|
| 55,745,323 | 27,500,004 | −1,490,613 | \(2^{-1490571}\) |
| 55,496,946 | 27,748,381 | −351 | \(2^{-309}\) |

The last column includes the cube error and the worst
\(q=2^{24}\). The uniform statement is over random starts.
A deliberately chosen center can have a different
exceptional fraction. An independent paper audit checked
the tangent equation, line argument, valuation split,
low-count estimate at \(h\) and conversion by tuple mass.

### Below the change of scale

Take \(l=K/3-128=55496754\), even. Among the
\((2^{l/2}+1)^4>2^{2l}\) vectors in the nonnegative
cube of side \(2^{l/2}\), two agree under both linear
forms. Their difference \(u\) is a nonzero homogeneous
vector. From any actual point \(\gamma\) take the
\(2^{32}\) further points \(\gamma+3mj u\) for
\(1\le j\le2^{32}\). They preserve both linearized
congruences and the residues at three. In the metric
\(\sqrt y\) their displacements divided by \(\sqrt T\)
are at most
\[
           3\sqrt6\,2^{32+(3l-K)/2}<2^{-157}.
\]
Thus they remain in the real annulus except for an
original tuple within \(2^{-156}\sqrt T\) of a boundary.
The fourth-power volume comparison and the same cubes
bound the latter representation fraction by \(2^{-149}\),
or a probability below \(2^{-108}\) of any such tuple
in 4,096 draws. This concerns the relaxed conditions at
\(2^{2l}\). The exact height and all remaining norm and
address bits can reject these competitors.

## Information required to select the low class

For a nonexceptional hit, the input
\((r,y\bmod m^2)\) determines the whole tuple by (1).
This gives the center and \(x\), hence the unique start
and signed slot by division by the stride. With just the
low center public the number of equilikely completions is
\[
             H=2^{K-2l-1+55000000-s}.
\]
Indeed each even low center has \(2^{K-2l-1}\) lifts
in the height interval after selection at three, and
each admits \(2^{55000000-s}\) starts. At the lower
of the two successful precisions, \(\log_2 H=110496753-s\).
With the entire center public, use \(H=2^{55000000-s}\)
instead.

Allow \(b\) further bits to select the branches, even
arbitrary functions of the hidden data. Suppose each
branch query names one low tuple, returns actual hits
in the requested start or an empty reply, and the
algorithm requires a hit to get credit. Follow the
all-empty path for each public input, advice string
and random seed. Among \(J\) requested tuples at most
\(J\) hidden completions can be hit outside the exceptional
event. Thus across \(n\le4096\) draws the probability is
at most
\[
                        nJ\,2^b/H+2^{-309}.
\]
For example, give away the full center, take
\(s=16,\ b=54999884\) and permit \(2^{75}\) requests
per draw. There are still 100 hidden bits and the bound
is below .000123. This applies to sparse hit queries.
A procedure which uses the full start, obtains other
information on failed probes or contracts many tuples
at once requires a separate analysis.

The complete relative norm fiber modulo \(m\) has
\(3m^2/2\) tuples at the low target. At two there are
six solutions since all ordered distinct nonzero residue
pairs give \(y\) even and \(x\) odd. Every further lift
multiplies the count by four by the two independent
gradients. Scanning this set fails even at one operation
per tuple and \(10^{15}\) operations per second for
a year. The one-bit plan still allows 6,272–7,076
seconds per acquisition including **selection** and
completion, subject to the prior proof and replay prices.

One might instead sample individual representations.
Under Dirichlet GRH the eligible-size prime share under
uniform integer-contribution mass, before distance
rejection, is \(\mathbb EZ/\mathbb EM\) because each
prime has exactly one integer contribution. Applying the
[full-shell bounds](quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole.md)
puts this share between \(6.83850\cdot10^{-9}\) and
\(1.96778\cdot10^{-8}\). Even the upper endpoint is
below a twelfth of the [direct TF45 modeled
rate](quadratic_line_radius_strip_singular_grid_shortscan.md)
of \(2.4127030\cdot10^{-7}\). The comparison concerns
the two specified populations with their respective
screens. The miniatures below are identity controls.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinoddeisisolate.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeisisolate.py)
checked 20,928 low-residue and vector cases. Of 564
passing the weakened trace test, 500 passed the original
condition. It verified 55 alternating products, a
nonzero counterexample at short precision, and three
pigeonhole constructions. At \((K,h)=(6,2),(8,3)\)
direct enumeration gave 1,008 then 4,056 full-shell
tuples in 180 then 2,124 fibers. Every first sample
fiber and 1,236 of the second had collisions. None
certified, though ordinary rounding returned a hit
126 then 1,540 times.

On planted affine inputs at \((K,l)=(48,14)\), rounding
missed all 32 and certified none. At \((48,21),(96,42)\)
and \((192,84)\) it recovered and certified all 96.
These plants imposed only the relative-norm addresses.

For full progression controls choose \(l=h\). Lift the
low tuple until \(H(r)=-1\bmod 2m\). Write \(g=\nabla H/2\).
Modulo \(2m^2\),
\[
 H(r+mt)=H(r)+2m(1+m/2)g(r)\cdot t .
\]
Indeed the only possible extra second-order bit comes
from \(-m^2(\nabla x\cdot t)^2\), equal modulo \(2m^2\)
to \(m^2 g\cdot t\). The odd factor \(1+m/2\) is its
own inverse modulo \(m\) for \(h\ge2\). Match two
coordinate pairs on the resulting single congruence
and retain the first legal height. In each of the
two intermediate samples all sixteen distinct classes
tried produced hits. From just the low data, the two
relative equations recovered all 32 original tuples,
with sixteen then fifteen certificates. The uncertified
case illustrates why the final test is needed. Two runs
used **.89 M4 CPU seconds**, .94 summed wall, peak
RSS 32,735,232 bytes. No production powers, accelerator
or cloud.

### Test of shared completion data

At one fixed low target, try sharing the reduced basis
of (2) between low tuples before forming their affine
origins. Predict exactly eight tuples per equal kernel,
and \(2^{2l-5}\) classes up to common Eisenstein units
and conjugation for \(l\ge3\). Require a primitive vector
in each full basis to identify its kernel uniquely.
Compare direct graph matrices with the orbit prediction
over all targets at 8, then 16. Include 4 as a control
for the lower precision limit.

### Equal kernels and transported bases

Let \(R_0=\mathbb Z[\sqrt2]\). Modulo \(m\), (2) is
equivalent to
\[
              \Lambda_r/m\mathbb Z^4
                    =r\sqrt{-3}\,(R_0/m R_0).
\]
A vector which is a unit at \(\pi\) in this image
generates the whole module over \(R_0/m R_0\). Every
full integral basis has at least one such vector since
nonunits form the ideal \((\pi)\). Thus sharing even
one primitive tangent vector forces equal kernels.
Equality is equivalent to \(r'=ar\) with a real unit
\(a\bmod m\). For the same relative target one also
needs \(a^2=1\). For \(l\ge3\), one of \(a-1,a+1\)
has \(\pi\)-valuation at most two, so the other is
a multiple of \(2^{l-1}\). The eight solutions are
\(\pm1+2^{l-1}b\) with \(b\bmod2R_0\).
All such high affine targets have solutions by the
two independent gradients. The eight origins can differ.

Allow transporting the basis by a common sixth root of
unity or complex conjugation, including the carry from
returning the low tuple to its fixed box. Signs already
give equal kernels. The three rotations are different
modulo real units by reduction at \(\pi\). Conjugation
cannot coincide with a rotation on these kernels. If
\(\bar r=\zeta a r\) with \(a^2=1\), reduction modulo
**two** gives \(\bar A=\zeta A,\ \bar C=\zeta C\)
because \(a=1\bmod2\). But \(\bar A/A=A\) and
\(\bar C/C=C\) in \(\mathbb F_4\), and \(A,C\) are
nonzero and distinct. Consequently exactly six kernels,
or 48 low tuples, share each orbit. The resulting count
is \(m^2/32\), still \(2^{110993887}\) at \(K/3+64\).
This rules out an individual precomputed basis per
orbit. It leaves open a recursion across related kernels.

An independent paper calculation verified the orbit sizes.
The final replay computed graph matrices for every
admissible low tuple modulo 4, 8 and 16. Across 2, 8
and 32 relative targets there were 48, 768 and 12,288
tuples. Each kernel occurred four times at the lowest
precision, eight times thereafter. The orbit counts per
target were 1, 2 and 8. An additional .57 CPU seconds
and .59 wall brought the total to **1.46 M4 CPU seconds**,
1.53 summed wall, peak RSS 36,732,928 bytes.
