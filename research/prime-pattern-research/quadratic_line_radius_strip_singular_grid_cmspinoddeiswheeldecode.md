# From a proposed slope block to a signed point

## Protocol · 2026-12-19

Take the [two physical lifts](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelgraph.md)
of a full wheel start. Try to recover the unique
point of a specified finest complete slope block
using the actual height and the low address, with
an unconditional failure charge below \(2^{-256}\)
over the entire 386-start schedule. Test if knowing
the height removes one of the three slope indices
and one chart bit even before applying the real
cut. Price the remaining supply of possible blocks,
including the cost of identifying a nonempty one.

Use the projective tangent \(h=(\beta,1)\) of
the [quartic graph](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcurvature.md).
Predict the single compatibility test
\(xV(h)+yU(h)=0\) at one bit less than the
slope precision. Check sufficiency on complete
small residue spaces, including either sign in
the final address bin. Try inverting the slope
by one scalar **square** root of \(x\Delta/U\)
with its physical sign and one matrix product.
Test the wrong square root, a coarser test and
omission of the last binary quadratic carry.
Compare direct tangent lifting against the
[earlier integral basis method](quadratic_line_radius_strip_singular_grid_cmspinoddeisisolate.md).
Prove the required simultaneous uniqueness
both by an independent canonical argument and
directly in the physical coordinates.

Check every chart and every graph triple at
parameter depths one through four. Also try
completing the third slope from either pair of
the others. Use every integer contribution on
the prior three miniature wheels to test
reconstruction from signed charts, plus larger
planted tests chosen by the first 16 hits at
each of two widths on both lifts with seed 31974.
Use exact congruences and checked rounding
certificates. A returned point must agree with
the physical input if certified. Check the
contrary case with the center changed and search
for collisions at deliberately short depths.
Transfer the [signed block identity](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelgalois.md)
to low-degree moments and test whether a small
family of weighted sums can identify active
blocks without the original full coefficient.
On small denominators \(2^j,\ j=8,10,12\),
check signed and unsigned lifts and neighboring
addresses through independent partial Fourier
sums. Include the first bit at which a derivative
correction can survive. Use one low-priority
arithmetic process at a time, no fitting or
production-size powers.

## The compatible labels

Use \(K=166490646,\ T=2^K,\ d=111490646,\ D=2^d,\)
\(P=D/4=2^j,\ k=j/2+1,\ m=k-3,\ L=m+2=55745322\)
and \(M_0=2^L\), so \(P=M_0^2\). The odd wheel
\(M\), size \(T'=M2^{K-47693}\), stride \(R'=T'/65536\)
and joint start \((x_0,y)\) are as in the
[whole-row calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md).
Both physical lifts share \(x=x_0\bmod M_0^2\).
In the [graph coordinates](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcurvature.md) write
\[
 Z=(u,v,c,w)^t=(1,2\epsilon,1,2\delta)^t+4(t_1,t_2,t_3,s)^t,
 \quad x=Z^tAZ/2,\quad y=Z^tBZ/2,\quad \Delta=x^2-2y^2.
\]
For \(s=f(t)\) the graph is \(J=(\Delta-1)/8=-D/8\bmod P\).
Its slope block has \(h=(\beta,1)^t\) with
\(\beta=-\nabla f(t)\bmod 2M_0\). Put
\[
 S=xA-2yB,\quad g=SZ,\quad C=B^{-1}AB^{-1},\quad G=B^{-1},
 \qquad U=h^tCh/4,\quad V=h^tGh/4.
\]
Here \(h=g/g_4\bmod2M_0\). Since \(Ch\) is even,
\(U\bmod2M_0\) and \(V\bmod M_0\) are intrinsic.
For the exact tangent, expansion using \(AB^{-1}A=2B\) gives
\[
                 U=\Delta x/g_4^2,\qquad V=-\Delta y/g_4^2 .
\]
The same identities hold at the respective precisions for
the reduced tangent. The opposite lift agrees with the graph
modulo \(P/2\), enough for these formulas.

For a supplied start the **one compatibility condition** is
\[
                         x_0 V+yU=0\bmod M_0.                 \tag{1}
\]
Exactly two charts have \(y=2(1+\epsilon+\delta)\bmod4\).
In chart order \(00,10,01,11\), the low classes of \(\beta\)
are \((3,1,3),(1,3,7),(5,3,3),(7,1,7)\bmod8\).
Write \(\beta=a_0+8b\) in its class. The residual in (1)
modulo four vanishes precisely for the two compatible charts.
A change of \(b_i\) by \(n\) changes \(V\) by \(4n\)
times an odd unit, since \(Gh\) is odd in each entry.
It changes \(U\) by a multiple of \(8n\).
After division by four this is a permutation modulo \(2^m\)
in each coordinate separately. Any two \(m\)-bit coordinates
therefore determine the third by binary lifting.

For sufficiency take the graph point behind any proposed
slope in its class. The [gradient bijection](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelgalois.md)
gives precisely one parameter triple modulo \(2^m\).
Denote the graph outputs by \(x',y'\). Equation (1)
says \(y'/x'=y/x_0\bmod M_0\). Since both ratios are
even, twice their squares agree modulo \(4M_0\). Both
norms equal one modulo \(4M_0\), so \((x'/x_0)^2=1\bmod4M_0\).
The orientation \(x'/x_0=1\bmod4\) forces \(x'=x_0\bmod2M_0\),
then \(y'=y\bmod M_0\). Conversely even \(y'=y\bmod M_0\)
already implies that address congruence on the graph.
There are exactly
\[
                     2^{2m+1}=2^{111490641}
\]
possible low labels on the row. Prescribing a particular
true slot gives no further reduction by dyadic lifting.
At each step the two output rows \(AZ,BZ\bmod2\) are
\((1,1,1,1),(1,0,1,0)\), so each compatible solution
has four extensions per bit. The first extension must
keep \(x\bmod2M_0\). For differences \(M_0d'\) between
such extensions the coordinate sum of \(d'\) is even.
Then \(Ad'\bmod2\) has all entries equal, so the new
normalized gradient is unchanged modulo \(2M_0\).
The real size constraint still matters.

### Inversion and the missing graph bit

Solve
\[
     g_4^2=x_0(x_0^2-2y^2)/U\bmod2M_0,\qquad
     g_4=1+2\delta\bmod4.
\]
This fixes \(g_4\bmod M_0\). The inverse is
\[
             Z=g_4(x_0C+2yG)h/(2(x_0^2-2y^2))\bmod M_0 .
\]
Indeed \((xC+2yG)S=2\Delta I\). Keep the extra
numerator bit before dividing by two. Changing the chosen
root to its negative reverses the orientation of \(u,c\).
When deriving a tangent from a low triple, first lift the
pivot one extra bit on the graph. An arbitrary representative
of \(Z\bmod M_0\) need not have the required address bit.
The square root in this inverse is for a proposed block.
It does not evaluate the phase of an individual frequency.

## Direct completion in the signed coordinates

For the residue \(r=Z\bmod M_0\), put \(Z=r+M_0t\).
The two rows for \(t\bmod M_0\), after subtracting the
outputs at \(r\) and dividing by \(M_0\), are exactly
\[
      Ar+(M_0/2)\mathbf 1,\qquad Br+(M_0/2)\mathbf 1 .        \tag{2}
\]
All diagonal entries are odd and \(t_i^2=t_i\bmod2\).
The first two columns have odd determinant. Hence we can
find one origin \(t_0\) and an index \(M_0^2\) kernel lattice.
Let \(b_i\) be reduced basis rows and \(d_i\) their duals
scaled so that \(d_i\cdot b_l=M_0^2[i=l]\).
From \(Z_0=r+M_0t_0\) subtract
\[
       M_0\sum_i b_i\,\operatorname{round}(d_i\cdot Z_0/M_0^3).
\]
The four roundings certify uniqueness if
\(8T\|d_i\|^2<M_0^6\) for all \(i\). Indeed every physical
answer has \(\|Z\|^2\le2y<2T\), so its four projections
are strictly inside half a step. Verify lattice membership,
determinant and dual products, then check the point's chart,
height, signed address and requested slot exactly. A failed
inequality alone gives no exclusion.

### A distributional check independent of the integral basis

Assume size reduction and successive squared Gram–Schmidt
lengths at least half the preceding one. A sufficient
condition for certification is no nonzero kernel vector
of sup norm at most \(R=64\sqrt T/M_0\). Then all four
orthogonal lengths exceed \(R/\sqrt8\). The inverse of
the unit triangular matrix of reduction coefficients has
absolute row and column sums at most eight by back
substitution, even using \(|\mu_{ij}|\le1\).
Thus \(\|d_i\|<8\sqrt8 M_0^2/R\), as required.

A short vector \(2^a v\) with \(v\) primitive at two
forces \(Z\cdot Av=Z\cdot Bv=0\bmod2^t\), where
\(t=L-1-a\). These rows have first Smith invariant odd
and the second has valuation at most one. Otherwise
\(Av=\lambda Bv\bmod4\) and \((B^{-1}A)^2=2I\)
would force \(\lambda^2=2\bmod4\). There are at most
\(2^{2t+1}\) solutions modulo \(2^t\). Multiplying by
odd units preserves both linear equations. On each orbit
the fraction also satisfying \(\Delta=1\bmod2^t\)
is at most \(8/2^{t-1}\), by the kernel size of the
fourth power on binary units. This bound uses the larger
homogeneous solution set before restriction to a chart.
Each chart has \(2^{3(t-2)}\) low graph classes, uniformly
lifted. Thus the bad fraction for this vector is at most
\(2^{11-2t}\). Summing over at most \(81R^4 2^{-4a}\)
vectors at each \(a\) bounds the fraction by
\[
    81R^4 2^{13-2L}\sum_{a\ge0}2^{-2a}
                <2^{2K-6L+45}=2^{-1490595}.                 \tag{3}
\]

To transfer this fraction to actual starts, include both
lifts by using the graph modulo \(P/2\). Enlarge to the
entire centered parameter box of side \(H=2^{K/2}\)
in each chart, dropping the annulus and odd restrictions.
Put \(B_0=2^{55745321}\), \(R_0=H/B_0=2^{27500002}\).
The bad subset is determined by the low graph modulo
\(B_0\). In each residue the high variables run over four
intervals of length \(R_0\). They obey one affine equation
modulo \(P/(2B_0)=2B_0\) since \(4B_0^2=P\) in the
[graph expansion](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcurvature.md).
For a nonconstant character of reduced denominator \(Q\)
the pivot frequency is odd. This gives a zero interval
sum when \(Q\le R_0\). For larger \(Q\) the pivot fixes
the numerator and the other three frequencies fix the
gradient modulo \(Q\). Each vector of four frequencies
has at most \((8B_0/Q)^3\) low preimages by the gradient
bijection. The geometric-series bound summed over the
four frequency coordinates for normalized intervals is
at most \((Q/R_0)^4(3+\log Q)^4\).
After division by \(B_0^3\), the total absolute error
relative to the unrestricted chart main term is below
\[
      2^9\sum_{R_0<Q\mid 2B_0}Q(3+\log Q)^4/R_0^4
                          <2^{-54000000}.
\]
This charges the union of all bad low classes just once.
Each physical point determines at most one start in its
lift. Multiply the full-box mean \(H^4/(P/2)\) by four
charts and 386 draws and divide by the start count
\(H_*>2^{2K-d-23}\). The factor is below \(2^{37}\).
By (3) the probability of any occupied block failing the
direct certificate over the schedule is below
\(2^{-1490557}\). The separate [integral-basis proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelunique.md)
uses a different metric and obtains \(2^{-1490594}\).
Either argument suffices on its own.

## Replay and counterexamples

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheeldecode.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelmomentscan.py
~~~

The [direct and canonical controls](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheeldecode.py)
tested 18,720 points in 120 chart-height fibers at one
through four parameter bits. Each omitted coordinate
was recovered. Omitting the graph lift changed **9,352**
gradients. Dropping the last compatibility bit admitted
56,160 wrong slopes. At miniature shapes
\((M,k',d',s')=(5,6,3,2),(7,6,3,2),(5,7,4,3)\),
with size \(M2^{k'}\), stride \(M2^{k'-s'}\) and
\(D'=2^{d'}\), 17,228 true and 19,920 opposite points
gave 111,444 successful inverse checks at raw precisions
two through four. These tiny graph orders use each
point's actual outputs. The numbers of colliding groups
at those short precisions were 6,923, 8,574 and 5,060.

For seed 31974, split the single linearized graph equation
into two pairs and match them. Take the first sixteen
distinct allowed hits on each lift per shape. At
\((5,38,32,3),(7,46,38,4)\) this took 20 and six
proposals. All 64 points were recovered by both (2)
and the [previous Euclidean integral-basis decoder](quadratic_line_radius_strip_singular_grid_cmspinoddeisisolate.md).
Direct certificates covered 27 and 32, the previous
ones 25 and 32. All 59 direct certificates rejected a
substituted height differing by \(M_0^2\). Omitting
the quadratic carry in (2) mattered 12 and 16 times.
These selected hits test arithmetic only. The proof
above controls the production distribution separately.

The [independent displacement tables](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelmomentscan.py)
checked the [weighted recurrence](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelmoment.md)
at \(j=8,10,12\) for four charts, three axes, powers
zero to two and all offsets. All 193,536 comparisons
passed with at most four extra roots. There were 1,300
nonzero off-lift linear answers and 96 last-bit
corrections. All 21,456 tested clean offsets vanished.
The 2,048 mixed comparisons agreed modulo \(2^{j-6}\),
with 308 differences above that precision. At \(j=8\)
the full phase sum agreed over 131,072 directions.

The four decoder attempts on the M4 cost 1.94 CPU
seconds, 2.17 wall and 41,222,144 bytes peak RSS.
This includes the missing system flint module, the
one-bit error and a counter-name error. The moment
run cost .93 CPU seconds, .97 wall and 41,435,136
bytes peak RSS. The samples require neither training
nor primality labels. No production call was timed.
Finding the occupied labels and summing the mask
remain unpriced, as do the production square root,
rank-four reduction and exact checks per candidate.
