# Secant blocks and two rounded endpoints

## Protocol · 2026-12-20

Work on the positive arc of the [shared cubic](prime_norm_window_hulls.md)
at the [same physical parameters](prime_norm_window_annuli.md).
Keep the wheel through \(2^{25}\), the 7,284 guard squares and
zero prior exclusions. The geometric tests below hold for each
admissible band separately and use no prime-frequency hypothesis.

1. Predict that one rational secant and one arithmetic progression of
   unit corrections recover every rounded root on a block with
   \(16h^3L^2=T\). Compute the progression by two affine floor sums,
   bisection and one quadratic clip. Check every root and full block
   sum on 384 seeded miniature blocks. Require errors from dropping
   the corrections and from accepting the whole envelope.
2. Give the decoder both successive rounded roots. Test whether
   their fractional parts jointly visit a square grid on every long
   interval. Use exact crossing comparisons at three levels and four
   grid sizes. Restrict the sweep to one difference cell as a negative
   control. Compare a rounded derivative at the left endpoint.
3. Extend the [one-state sign partition](prime_norm_window_overlap.md)
   to two variables, including zero polynomials and arbitrary switches
   inside a fixed library. Check mixed derivative signs and omit them
   in a broken control. Separately count possible correction words for
   3 through 19 adjacent endpoints, including strict boundary cases.
   Require the integer count to match the geometric formula and every
   sampled word to belong to that set.

These controls follow the independent exploratory calculations recorded
below. Reject each proposed identity on one counterexample. Keep all
replays local, offline, on one low-priority thread. Use only exponents
and small coefficients for the physical case.

## Result

On one positive arc the \(2^{97703782}\) successive rounded normal
coordinates have an exact representation by **\(2^{87933392}\)
secant blocks**. Each block supports random access and a sum of the
coordinates in polynomial bit cost. Even arbitrary binary corrections
to an affine floor require more than \(2^{83048194}\) consecutive pieces.

The two rounded endpoints can also encode a list of \(2^{23}\)
successive floors by fewer than \(2^{67}\) possible correction words.
The word choice can be free. On this arc, even a library of \(2^{67}\)
ordinary polynomial formulas in the two endpoint floors and the
segment index still requires more than \(2^{19707269}\) consecutive
runs under the degree bounds below. The first result compresses
the state of the sweep. Generating only the occupied site addresses
remains open.

## Geometry and exact floor compression

Let \(T=2^{166096404}\), \(L=2^{68392615}\),
\(M=18L\), \(\delta=L^2/T=2^{-29311174}\).
For the free coordinate \(v\), put
\[
 v_j=T/128+jL,\qquad
 y(j)=\frac{\sqrt{1+8(t_{n-1}-9v_j^2+2v_j)}-1}{4},
 \qquad X_j=\lfloor y(j)\rfloor .
\]
Here \(t_i=t+iK\) is the physical norm index in one translate.
The labels are \(N_i=72t_i+17\). A true site satisfies
\(p^2+2q^2=N_i,\ p=12x+3,\ q=18v-2\).
We take the positive branch on \(T/128\le v\le T/64\).
It has \(p>.91T\) at every rank. There are
\(J=T/(128L)=2^{97703782}\) complete segments.
By the [curvature calculation](prime_norm_window_hulls.md),
\[
             36\delta \le -y''(j)\le74\delta .
\]
Indeed with \(E=4y+1\) and \(\theta=(18v-2)/E\),
\(-y''(j)=L^2(18+4\theta^2)/E\) and on this arc
\(.30T<E<T/2,\ 0<\theta<1\).

### A whole block from two roots

Set \(h=2^{9770390}\), so \(h^3\delta=1/16\).
At the two endpoints \(j,j+h\) of each aligned block take
\(a=\lfloor h^2y(j)\rfloor,\ b=\lfloor h^2y(j+h)\rfloor\).
These need just two directed integer square roots. For \(0\le l<h\)
the secant \(G(l)=(ha+(b-a)l)/h^3\) satisfies
\[
  0\le y(j+l)-G(l)
  \le h^{-2}+37\delta l(h-l)
  \le E_0=h^{-2}+\frac{37}{64h},\qquad hE_0<1.
\]
The first error term covers downward rounding. The second follows
by subtracting the parabola of curvature \(-74\delta\) and using
the secant inequalities for convex and concave functions.

Write \(D=64h^3,\ c=64ha,\ d=64(b-a)\) and
\(W=64h+37h^2\). Look only at integer pairs
\[
       0\le l<h,\qquad G(l)<k\le G(l)+W/D .
\]
The strict lower endpoint matters when the secant is integral.
There is at most one \(k\) per column. In the sheared coordinates
\((l,k-G(l))\) twice the area of a triangle is at most
\((h-1)E_0<1\). This determinant is unchanged by the shear and is
integral before it. All candidate pairs are collinear.

For a prefix of \(s\) columns the count is
\[
 \sum_{l<s}\left(
   \left\lfloor\frac{c+dl+W}{D}\right\rfloor-
   \left\lfloor\frac{c+dl}{D}\right\rfloor\right).
\]
Use the [Euclidean floor sum](pell.py) and the
[thin-strip routine](prime_norm_window_floors.py). Bisect for the first
two pairs if there are at least two. Their difference generates all
pairs in the strip since any intervening lattice point lies in the
same convex strip. The routine returns the upper residual
\(r_l=(c+dl+W)\bmod D\); recover \(k=(c+dl+W-r_l)/D\).
Without enumerating the progression retain precisely the interval
of its parameter satisfying
\[
           (4k+1)^2+72v_{j+l}^2-16v_{j+l}\le 1+8t_{n-1}.
\]
Here \(k\) is positive. The left side is convex quadratic in the
parameter, so a single discriminant clips it. Handle zero and one
candidate directly. Project the retained progression to its column
set \(C\). Then
\[
                      X_{j+l}=\lfloor G(l)\rfloor+[l\in C].
\]
This construction costs two endpoint roots, one strip count, at most
two bisections of \(\log_2 h\) prefix probes, and at most one quadratic
clip per block. The sum on any subinterval uses one more affine floor
sum plus the progression count. A specific block needs no preceding
blocks. The number of blocks in a full traversal is \(J/h\).

### Limit for bounded corrections

Suppose on a consecutive piece one can instead choose any real
\(a,b\) and any sequence \(e_j\in\{0,1\}\) with
\(X_j=\lfloor a+bj\rfloor+e_j\).
Then \(-1<y(j)-(a+bj)<2\). Three indices \(j,j+m,j+2m\)
in the piece give
\[
 36\delta m^2\le 2y(j+m)-y(j)-y(j+2m)<6.
\]
The piece therefore has fewer than \(2/\sqrt{6\delta}+2\) indices.
Dividing \(J\) by this length gives the stated lower bound even with
free corrections. This comparison charges a piecewise affine
representation of the rounded states. Implicit aggregation of other
quantities can have a different cost.

## Two phases and their dependence

Write \(u_j=\{y(j)\},\ w_j=\{y(j+1)\}\) and
\(d_j=y(j)-y(j+1)\). Then \(w_j=\{u_j-d_j\}\) and
\[
       36\delta\le d_{j+1}-d_j\le74\delta,\qquad
       18\delta\le d_j+y'(j)\le37\delta .
\]
At constant \(d_j\) the two phases would lie on a single diagonal
modulo one. The following longer-interval argument uses their drift.

Partition each phase into \(Q\) equal half-open cells. Assume
\(65536 Q^4\delta\le1\). Every interval with more than
\(2/\delta+2\) successive indices visits **every pair of cells**.
For desired cells \(r,s\) let \(m=(r-s)\bmod Q\). The decrements
cross an integer plus
\[
              \frac mQ+\left[\frac1{16Q^2},\frac1{8Q^2}\right].
\]
Choose an integer for which the whole window is crossed inside the
interval. From the first decrement in the window the next
\(32Q^2\) steps remain there because
\(74\delta(32Q^2+1)<1/(16Q^2)\).
Every \(Q\)-th first phase therefore moves downward modulo one by
between \(1/(16Q)\) and \(1/(8Q)\). In \(32Q\) such steps it
crosses a full turn. Select a visit in the middle half of cell \(r\).
Subtracting \(d_j\) puts the second phase strictly in cell \(s\).

This gives a direct witness for a requested pair by bisection on the
decrement and at most \(32Q+1\) phase evaluations. For the pair
\((u_j,\{-y'(j)\})\) use \(m=s\); the derivative error is less
than \(1/(16Q^2)\). The integer first difference is a linear
combination of the two floors. Also \(\lfloor-y'(j)\rfloor\)
is \(X_j-X_{j+1}\) plus one of \(-2,-1,0\) by the bounds above.

### A whole window of rounded values

Consider \(H_0\) successive floors, with \(37\delta H_0^3<1\).
At a fixed starting index define
\[
 r_l=y(j+l)-(1-l)y(j)-ly(j+1),\quad
 c_l=\left\lfloor(1-l)u_j+l w_j+r_l\right\rfloor .
\]
Then \(r_0=r_1=c_0=c_1=0\), and for \(2\le l<H_0\)
we have \(-37\delta l(l-1)\le r_l<0\). Exactly
\[
                    X_{j+l}=(1-l)X_j+lX_{j+1}+c_l .
\]
Allow \(u,w\) to vary continuously over the unit square for these
fixed remainders. The family of possible correction words is the
same at every starting index. To see this, intersect the strips
\[
             c_l-r_l\le (1-l)u+l w<c_l+1-r_l .
\]
Both sides can be made strict by increasing \(u,w\) simultaneously
by a sufficiently small positive amount. The first two strips
include the square constraints. By planar Helly, feasibility of
this finite family is equivalent to feasibility for every triple.
At \(a<b<c\) put
\[
 I=(c-a)c_b-(c-b)c_a-(b-a)c_c,
 \qquad R=(c-a)r_b-(c-b)r_a-(b-a)r_c .
\]
A linear function at \(b\) is the convex interpolation of its two
end values. Thus the three open strips intersect precisely when
\(|I-R|<c-a\). Curvature gives
\(0<R\le37\delta(b-a)(c-b)(c-a)<1\).
Since \(I\) is integral the test is just \(-(c-a)<I\le c-a\).

At each \(l\ge2\) there are \(2l-1\) line crossings of the open
square where \((1-l)u+lw+r_l\) equals an integer between \(1-l\)
and \(l-1\). The floor values themselves range from \(-l\) to
\(l-1\). The strict triple bound excludes all triple crossings,
including intersections with the boundary lines at \(l=0,1\).
For \(2\le l<m<H_0\) two line families have exactly \(m-l\)
intersections. Indeed the integer linear map on the two-torus
has determinant \(m-l\), and no solution lies on the boundary.
Every word describes a convex region. Adding the lines one by one
gives exactly
\[
 1+\sum_{l=2}^{H_0-1}(2l-1)+
     \sum_{2\le l<m<H_0}(m-l)
       =(H_0-1)^2+\binom{H_0-1}{3}=\binom{H_0+1}{3}
\]
possible continuous words. Actual visits can be a subset. Even at
\(H_0=2^{23}\) there are fewer than \(2^{67}\) words.

## Switching among formulas with two endpoint inputs

Keep the [canonical row model](prime_norm_window_overlap.md).
On each consecutive run give the decoder a library of \(F\) ordinary
integer-coefficient polynomials in \(j,X_j,X_{j+1}\) for the
coefficients of rows of spatial degree at most three. Bound index
degree by \(a\) and **total** degree in the two floors by \(D_0\).
Allow arbitrary selection at every index. Require a nonzero row
of magnitude below one on the whole real segment at the specified
rank. A shared cubic must be small at every rank and nonzero as
a shared canonical row. A single formula in \(H_0\) consecutive
floors becomes a library of at most \(\binom{H_0+1}3\) such formulas
by the preceding substitution. The decoder may choose the word
freely. Discard the last \(H_0\) indices when using lookahead.

### Coefficients that must be small

As in the [one-endpoint argument](prime_norm_window_overlap.md), apply
\(\mathcal D=p\partial_q-2q\partial_p\). This angular derivative
preserves integral canonical coefficients after reducing
\(p^2=N_i-2q^2\). Its angular mean is zero. For each valid row \(G\),
seven-node interpolation on the segment gives
\(|\mathcal DG|\le H=2^{22}T/M\). For a shared cubic choose a
rank among \(0,1,2,3\) in centered coordinates with formally
nonzero derivative. Otherwise all four evaluations of an assigned
row are integral constants of magnitude below one, hence zero.
Interpolation in rank would make the shared row zero.

Take the lexicographically highest nonzero pair of powers \(b,c\)
in the two floor inputs of \(\mathcal DG\), with coefficient
\(A(j,p,q)\). For each formula fix an interior \(\lambda\) as below,
set \(q=q_0+M(j+\lambda)\), \(q_0=18T/128-2\), and take the positive
\(p\) on its chosen conic. Form
\[
 P_j(u,w)=\mathcal DG(j,y(j)-u,y(j+1)-w,p,q).
\]
Its coefficient at \(u^b w^c\) equals \((-1)^{b+c}A(j,p,q)\);
the two translations preserve the lexicographic leading pair.
At an assigned index, \(|P_j(u_j,w_j)|\le H\).

For clarity, substitute \(j=(q-q_0)/M-\lambda\) into \(A\) and
denote the resulting spatial degree by \(m\le a+3\). The
[homogeneous divisibility proof](prime_norm_window_origins.md)
gives a choice of \(\lambda\) with top harmonic at least
\((T/(2\sqrt2 M))^m/2\) for \(m\ge2\). At \(m=1\), write the
result as \(\alpha(\lambda)q+\beta(\lambda)p+\gamma(\lambda)\).
The same proof gives \(\sup|\beta|\ge1\) for nonzero \(\beta\),
or \(\sup|\alpha|\ge M^{l-1}/4^l\ge1/4\) for
\(l=\deg\alpha>0\). If \(\beta=0\) and \(\alpha\) is constant,
substitute back for \(\lambda\) in the zero angular mean. The
highest power of \(j\) rules out nonconstant \(\gamma\) and the
constant must vanish too. Thus \(\alpha\) is a nonzero integer.
This also excludes \(m=0\). At \(m=1\) retain a top harmonic of
at least \(T/(16\sqrt2)\). In each case a choice in the interior
is possible by continuity.

### A simultaneous grid

Put \(Q=512F(D_0+1)^3\). At each of the \((Q+1)^2\) grid nodes
partition the real index interval by signs of all mixed partials
of \(P_j^2-H^2\) of orders \(0\le i,k\le2D_0\) for each formula.
Every nonzero expression has at most \(16(a+D_0+3)\) zeros.
Indeed after adjoining the two endpoint radicals and the interior
normal radical its norm is a nonzero polynomial of at most that
degree. Each radical counts as one degree and there are eight
sign conjugates. The interior choice can avoid finitely many
shared roots of the radicands. The two endpoint quadratics have
simple disjoint roots since their centers differ by one segment,
far smaller than the distance between their two roots. The three
square classes are then independent. Ignore identical zeros and
count all cut indices separately.

On a fixed sign interval mark both cells adjacent to any grid edge
with different signs at its ends for any partial, including zero
versus nonzero. Along each grid line a nonzero partial has at most
\(2D_0\) roots, marking at most \(4D_0\) edges. A zero restriction
marks none. At most
\(16D_0(Q+1)(2D_0+1)^2\) cells per formula are marked, so at least
\(3Q^2/4\) remain simultaneously unmarked. On each such cell,
all signs persist throughout by descending total derivative order.
The two first partials of each current polynomial have fixed
signs there, so its extrema occur at corners.

On an interval longer than \(2/\delta+2\) indices every cell is
visited. At a visit to an unmarked cell some formula is small
there, and the signs imply it is small throughout that cell for
the whole interval. One formula therefore has at least
\(3Q^2/(4F)\) cells. At least \(3Q/(8F)\) rows have at least
\(3Q/(8F)\) assigned columns each. Choose the lower left nodes.
For \(b>0\), among \(R\ge3Q/(8F)\) columns one can select
\(b+1\) nodes with spacing at least \(3/(16bF)\), since
\(\lfloor(R-1)/b\rfloor\ge R/(2b)\). Interpolation in \(u\) costs
at most \((16bF/3)^b2^b/b!\le(32F)^b\) for its leading coefficient.
Apply the same argument in \(w\) to that coefficient, at degree \(c\).
A degree zero needs no interpolation. Thus on this entire interval
\[
                     |A(j,p,q)|\le H'=(32F)^{D_0}H .
\]

For \(F=1\) also partition by pairwise grid comparisons of \(P_j^2\)
and by \(P_j^2-4H^2\) at the nodes. This fixes a maximizing grid
node on each interval, including ties. Markov's polynomial inequality
in each variable bounds either partial of \(P_j\) by
\(2D_0^2\sup|P_j|\). Hence the grid maximum is at least
\((1-4D_0^2/Q)\sup|P_j|\). If it exceeded \(2H\), a fixed incident
cell would have \(|P_j|>H\) throughout, contrary to its visit.
Consequently the continuum maximum is below \(4H\).
Successive Chebyshev bounds in the two variables give
\(H'=4^{D_0+1}H\).

### Length of a consecutive run

The total number of cuts is bounded by
\[
 16(a+D_0+3)
 \left(F(Q+1)^2(2D_0+1)^2+[F=1]\,2(Q+1)^4\right).
\]
At \(a\le2^{25}\) the cases below have \(65536Q^4\delta<1\).
The cuts and all short intervals cost fewer than \(2^{29311580}\)
indices. For each formula combine the long intervals assigned to it.
The [chord interpolation estimate](prime_norm_window_origins.md) on
\(R\ge2m+1\) such indices bounds the top harmonic by
\((4\pi e T/(MR))^{2m}H'\). Comparing with the lower bounds above
gives at most \(2^9(T/M)\sqrt{H'/T}\) indices for \(m=1\) or
\(2^7\sqrt{T/M}(H')^{1/4}\) for \(m\ge2\), allowing another \(2m\)
for a small set. Sum over the library. The replay uses
\(\log_2(T/M)<97703785\), charging half the arc for endpoints.

| Library size | Total rounded degree | Run length below | Runs above |
| ---: | ---: | ---: | ---: |
| 1 | \(2^{25}\) | \(2^{97061931}\) | \(2^{641850}\) |
| \(2^{67}\) | \(2^{18}\) | \(2^{77996512}\) | \(2^{19707269}\) |

These are bounds for explicit consecutive libraries satisfying
the real smallness condition. Other states, or an implicit sum
over the sweep, need their own cost analysis.

## Independent replay and calendar

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_secants.py
~~~

The [replay](prime_norm_window_secants.py) uses
\(t_{n-1}=\lceil(T^2-17)/72\rceil+17,\ L=512\)
in the miniature panels.

* At \(T=2^{46},h=256\), seed 269, all 98,304 coordinates and
  all 384 block sums matched. The 181 nonempty envelopes included
  36 with multiple points, up to 18. Omitting corrections lost
  138 increments. Accepting every candidate added 100 false ones.
* At \(T=2^{54}\), grids \(4,8,16,32\) and integer levels
  \(221,345,469\), 130,740 paired visits covered all 4,080 required
  cells for each endpoint and derivative experiment. Keeping only
  \(m=0\) missed 3,883 cells. The decrement bisection checks the
  sign before squaring a second time.
* Enumeration through 19 endpoints matched 5,984 continuous
  words summed over the tested lengths. At \(T=2^{47}\) the 512
  sampled words accounted for 9,728 positions. The first exploratory
  enumeration used the lowest line threshold as the minimum floor
  and missed the word \((0,0,-2)\). The replay includes it.
* On twelve bivariate panels 285 unmarked cells matched their
  midpoint sign vectors. Omitting derivatives gave five wrong
  midpoint decisions.

The single timed independent M4 replay used .75 user and .03 system
CPU seconds, .80 wall seconds and 52,805,632 bytes peak RSS. Earlier
small exploratory controls took .1851, .0614 and .1328 CPU seconds
for paired visits, secants and the corrected word test, respectively.
The initial failed word check stopped at three endpoints before
its CPU counter printed. No GPU, Colab, production labels or fitted
models were used.

The [stopped-list budget](prime_norm_window_annuli.md) still gives
17,063,849.79 seconds for all acquisition, including empty regions
and at most 18,166,655 sites. This allows .93929 seconds per site
after setup, reserve, and the projected primary and independent
replay of 2,444,125.94 and 2,555,016.36 seconds. The state
compression alone does not meet this conditional .50001 schedule.
The [direct projection](prime_norm_window_reciprocal.md) remains
about 138,222 years for a 50% chance on one T4 with a concurrent
M4 thread. No qualifying prime was tested or claimed.
