# Full rank-step congruences on a rounded arc

## Question and result · 2026-12-20

Use the [guarded wheel](prime_norm_window_strips.md) and one
[positive arc](prime_norm_window_hulls.md). Take consecutive integer
columns. Can a [secant block](prime_norm_window_secants.md) be filtered
by the entire rank step \(K\) without iterating through the columns
or prescribing a rank interval?

Two exact algorithms do so. The first costs
\(O(\sqrt h\,\operatorname{polylog}T)\) per block in the worst case.
The second costs \(O((h/B)\operatorname{polylog}T)\) in expectation
over the high word for a fixed block, with \(B\) a dyadic length of
order \(K^{1/3}\). At the physical parameters the second still visits
**at least \(2^{112814063}\) subblocks on this arc alone**.

The test requires exact equality with the directly rounded graph,
including solutions away from the top level. Check both the relaxed
list and the final list. Require errors from dropping the odd factor
and from omitting the corrections. One disagreement with direct
enumeration rejects the corresponding identity. The seeded panels
plant hits for coverage. They measure arithmetic correctness only.

## Graph and corrections

Use the [annulus draw](prime_norm_window_annuli.md) with zero prior
exclusions. Write
\[
 T=2^{166096404},\quad A=2^k,\quad k=110730963,\quad
 K=AM_0,\qquad 2^{48116051}<M_0=WJ<2^{49116055}.
\]
Here \(W\) contains the primes 5 through \(2^{25}\) and \(J\) the
7,284 guard primes. Conditional on any permitted low word, the top
index of one translate is \(t=t_{\rm first}+Ku\) with
\(0\le u<Y=2^{221229713-\operatorname{bits}(W/J)}\) uniform.
In particular \(Y\gg T\). Set
\[
 F(x,v)=f(x)+b(v)=2x^2+x+9v^2-2v,\quad
 y(v)=\frac{\sqrt{1+8(t-b(v))}-1}{4},\quad X(v)=\lfloor y(v)\rfloor .
\]
List all columns \(T/128\le v<T/64\) for which
\(F(X(v),v)=t+Kz\) with **unrestricted integer \(z\)**. The labels
are \(72(t+Kz)+17\). The additional test \(-(n-1)\le z\le0\)
selects the desired rank window. Every positive-branch equality in
that window uses this floor since \(nK\ll T\) and
\(4y+1>.30T\) throughout. Other charts, signs and translates
require their own coverage.

Put \(h=2^{55365466}\), so \(64h^3=T\). For a block
\(v=v_*+i,\ 0\le i<h\), the previous construction gives
\[
 x_i^0=\left\lfloor(c+di)/D\right\rfloor,\qquad
 X(v_*+i)=x_i^0+[i\in\mathcal C],\qquad D=64h^3 .
\]
Indeed \(36/T\le -y''\le74/T\) and \(|y'|<1\). Round each
endpoint down to a multiple of \(h^{-2}\) and interpolate.
The secant lies below the graph by at most
\[
 h^{-2}+\frac{37h^2}{4T}\le h^{-2}+\frac{37}{64h},
 \qquad |d|\le2D.
\]
With spacing \(L\) in place of one the second error term acquires
a factor \(L^2\). Thus \(16h^3L^2\le T\) suffices for the same
conservative strip. Its width times \(h\) is less than one.
The determinant argument, Euclidean floor sums, first two point
searches and quadratic clipping in the
[secant proof](prime_norm_window_secants.md) give \(\mathcal C\)
in polynomial bit cost.

Both algorithms first filter \(x_i^0\). Remove matches whose index
is in \(\mathcal C\). Add matches from the single progression
of *incremented* points. For two or more points its direction is
primitive since consecutive points of the convex strip have no
intervening lattice point, and clipping keeps a consecutive interval
of that progression. Use the line calculation below once for this
entire progression. Handle a singleton by substitution.

## Deterministic line filter

Choose a continued fraction convergent \(p/q\) to \(d/D\) satisfying
\(1\le q\le Q=\lceil\sqrt h\rceil\) and
\(|qd/D-p|\le1/Q\). The last convergent before the denominator
exceeds \(Q\) works, as does the exact ratio if reached first.
For \(i=r+qj\), \(0\le r<q\),
\[
 x_i^0=pj+\left\lfloor
       \frac{c+dr+(qd-Dp)j}{D}\right\rfloor .
\]
The remaining floor is monotone. Split at each value change by
integer division. For a residue with \(m\) indices the number of
pieces is at most \(2+(m-1)/Q\), hence at most \(2q+h/Q\le3Q\)
in total.

On a piece \(x=x_0+pj,\ v=v_0+qj\), write
\[
 F(x,v)-t=aj^2+\ell j+c_0,\quad
 a=2p^2+9q^2,\quad \ell=p(4x_0+1)+q(18v_0-2).
\]
For odd \(p\) the derivative is odd. Each of at most two roots
modulo 2 has a unique lift at every bit. For even \(p\), \(q\)
and \(a\) are odd and \(\ell\) is even. Set
\(\gamma=(\ell/2)a^{-1}\pmod A\). Then
\[
 (j+\gamma)^2=\gamma^2-c_0a^{-1}\pmod A.
\]
A zero right side gives one class modulo \(2^{\lceil k/2\rceil}\).
An odd valuation below \(k\) is impossible. For valuation \(2u<k\)
lift the at most four odd roots after dividing by \(2^{2u}\), then
rescale and shift to get classes modulo \(2^{k-u}\).
All spacings exceed \(h\) at the physical parameters. Check
the full \(K\) on at most four candidates per piece.

The leading factor per block is \(\sqrt h=2^{27682733}\).
The resulting upper bound on this arc is
\(O(2^{138413664}\operatorname{polylog} T)\).

## Filtering by the full step before testing equality

Set
\[
 B=2^{\lfloor(\lfloor\log_2 K\rfloor-13)/3\rfloor},\qquad
 R=32B^2,\qquad K\ge8192 B^3.
\]
Then \(2^{52949000}\le B\le2^{53282334}\) and \(B\mid h\).
At subblock start \(i_0\) take \(x=x^0_{i_0}\),
\(r_0=c+di_0-Dx,\ v=v_*+i_0,\ a=4x+1,\ e=18v-2\)
and \(c_0=t-F(x,v)\). List the integer triples \((j,w,z)\)
satisfying
\[
 0\le j<B,\quad 0\le r_0+dj-Dw<D,\quad
 0\le c_0+Kz-ej-aw\le R.
\]
The second condition forces \(x+w=x^0_{i_0+j}\) and
\(|w|\le2B\). At equality the third slack is
\(2w^2+9j^2\le17B^2\). Every triple listed has
\(|F(x+w,v+j)-t-Kz|\le R\). There is at most one possible \(z\)
per column because \(K>R\). Check equality before retaining a hit.

### A single plane and exact enumeration

Divide the three left sides by \(B,D,R\), respectively. The
resulting affine image has lattice determinant
\(\Delta=K/(BR)\ge256\). The rows of a dual basis scaled by
\(KD\) are
\[
 \begin{pmatrix}
 BKD&0&0\\ BdK&-KD&0\\ B(da+De)&-Da&DR
 \end{pmatrix}.
\]
Minkowski's cube bound gives a shortest Euclidean length at most
\(\sqrt3 KD\Delta^{-1/3}\). With the standard dimension-three
LLL factor at most two, the first reduced row has one-norm at
most \(6KD\Delta^{-1/3}<KD\). The replay checks the unimodular
transformation, the row identity and the strict width directly.

If that row uses coefficients \((m,n,l)\) in the displayed basis,
its dot product with the normalized point is
\[
 KD(mj+nw+lz) -(Kn+al)r_0+Dl c_0 .
\]
Bound its range on the closed unit cube by summing negative and
positive row entries separately. After subtracting the offset and
dividing by \(KD\), the interval contains at most one integer.
If it exists, two Bézout steps parameterize the entire plane by
two free integers \(s,t'\). Substitute into the strips with exact
upper endpoints \(B-1,D-1,R\).

Eliminate \(s\) by requiring each real lower bound to lie below
each upper bound. Split the remaining \(t'\) interval at the floors
of pairwise crossings among the lower bounds and among the upper
bounds, including each successor to handle ties. On each piece the
active bounds \(L(t'),U(t')\) are affine. The integer count is the
sum of \(1+\lfloor U(t')\rfloor+\lfloor-L(t')\rfloor\).
Use two [Euclidean floor sums](pell.py) and bisect only occupied
pieces. The cost per subblock is polynomial in bit length times
one plus the number of relaxed triples, including empty subblocks.

### Mean list length under the high-word law

Fix the low word, translate and column \(v\) before drawing \(u\).
Every baseline value lies within two of \(y(t,v)\). Since
\(2/T\le\partial y/\partial t\le4/T\), over the \(Y\) high words
the possible baseline values lie in an interval of at most
\(5KY/T\) consecutive integers. A given value occurs for at
most \(3T/K\) words. Both bounds use \(Y\gg T\gg K\).

For each error \(c'\in[-R,R]\) require
\(F(x,v)\equiv t_{\rm first}+c'\pmod K\).
The residue of \(x\) modulo \(A\) is unique since
\(f(x)-f(x')=(x-x')(2(x+x')+1)\) has an odd cofactor.
Over any complete period of \(M_0\) errors the total number
of odd-part roots is exactly \(M_0\), as each \(x\bmod M_0\)
contributes once. By CRT the total number of classes with
multiplicity is at most \(2R+1+M_0\le66B^2\), including
nonunit labels. A class contributes at most \(6Y/T\) possible
integer \(x\) values. Multiplying and dividing by \(Y\) gives
\[
 \mathbb E[\text{relaxed triples at }v]
 \le 1188B^2/K\le (1188/8192)/B .
\]
Thus the expected relaxed list per fixed block is below
\(.146h/B\). Linearity suffices for the entire fixed scan.
Adaptive selection of a block after seeing \(u\) needs a
separate bound. The single correction progression is priced
by the deterministic calculation above.

## Replay and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_secant_lines.py
~~~

The [replay](prime_norm_window_secant_lines.py) checked 2,706 signed
line cases at \(k=1,\ldots,11\), including 1,353 even \(p\).
Seed 270 gave 144 blocks at
\(\log_2 T=19,21,25,27,31,33\), \(h=2^{\lfloor(\log_2 T-4)/3\rfloor}\),
\(A=4h^2\), odd factors 5, 7 and 25. The four plants use an
exact point, an offset \(K\), an offset \(A\), and a near-rational
slope with \(x=9v-1\) near \(v=T/104\). These miniature laws
differ from the physical high-word draw.

* All 32,256 rounded columns agreed with direct integer square
  roots. Six blocks contained multiple corrections.
* The 1,479 line pieces and 6,912 subblocks gave the same 73
  baseline hits. The plane filter returned 935 candidate planes
  and 118 relaxed triples, at most four per subblock. Direct
  division at each column reproduced every triple, including
  rejected ones.
* After correction all 108 full-step hits agreed, 72 away from
  the top level. Omitting corrections missed 35. Dropping the
  odd factor added 36 spurious baseline hits.

The final offline M4 replay used .54 user and .04 system CPU
seconds, .61 wall seconds and 63,782,912 bytes peak RSS. Two
earlier runs during development used .57 and .59 CPU seconds,
.59 and .72 wall seconds. Peak RSS across the three was
63,963,136 bytes. Rechecking the earlier secant replay with
the relaxed size condition took another .81 CPU seconds and
.93 wall seconds. All work used one low-priority thread.
Validation used direct enumeration and two arithmetic paths
on the same panels. Independent physical-scale validation remains
open. There was no training, inference, production labeling,
GPU or Colab use.

The second filter traverses \(2^{2083132}\) to \(2^{2416466}\)
subblocks per \(h\)-block and \(2^{112814063}\) to
\(2^{113147397}\) on this arc. Restricting the rank interval at
the outset already gives a [joint scan](prime_norm_window_annuli.md)
with \(2^{110730949}\) segments across the charts and signs,
and the [shared cubic](prime_norm_window_hulls.md) has
\(2^{97703782}\) addresses on this arc. The unrestricted filter
admits rank displacements of order \(T/K\). Its subblock visits
alone rule it out for the [23-bit schedule](prime_norm_window_thinning.md).
That schedule leaves 19,018,314 seconds for acquisition and
remaining work after projected primary proof and independent
replay of 2,444,125.94 and 2,555,016.36 T4 seconds, other costs
and 75 reserve days. Its .500027405556 odds require timely exact
answers. The [direct estimate](prime_norm_window_reciprocal.md)
remains about 138,222 years for 50% on one T4 with a concurrent
M4 thread. The next decisive test is to generate only contributing
addresses while imposing the actual rank band from the start.
