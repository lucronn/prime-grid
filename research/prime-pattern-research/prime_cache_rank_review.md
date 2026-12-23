# Dense rank bounds with different periods and geometry

## A mixed-period identity minor

Let \(W\) be the odd wheel, \(n\) the common target class,
and
\[
 {\cal A}=\{r\bmod W:r=4x^2,\ n-r=3y^2\bmod W
                       \text{ for some }x,y\},\qquad
 \delta=|{\cal A}|/W .
\]
These are **matched values**, counting a class once regardless
of its number of coordinate roots. Write \(U_d=32L_d\) for
the physical period of group \(d\). Price \(q_d\) separable
products at this period by \(q_dL_d\) normalized dense
positions. The following bounds permit cancellation between
groups, including groups at unrelated periods.

First take the [full formal difference test](prime_cache_period.md)
with no geometric variation of the weights. For all
\(r,s\in{\cal A}\) and all integers \(z\) with
\(|32z|<G,\ r-s=32z\bmod W\), require
\[
 \sum_d [L_d\mid z]F_d(r,s)=[z=0],
 \qquad \operatorname{rank} F_d\le q_d .                     \tag{1}
\]
Choose one first-coordinate root and one complementary
second-coordinate root for each value if the weights see
the roots separately. Requiring every matching pair to pass
includes this choice. The sum is over the binary field.

Set \(M=\lceil G/32\rceil\). For each \(r_0\bmod W\) retain
the indices \(0\le i<M\) with \(r_i=r_0+32i\bmod W\) in
\({\cal A}\). On these indices, (1) with \(z=i-j\) is the
identity matrix, even if some **values** repeat. Each
summand has rank at most \(q_dL_d\), since on each of the
\(L_d\) disjoint residue blocks the sampled matrix is of
rank at most \(q_d\). Thus
\[
 \sum_d q_dL_d\ \ge\ \max_{r_0}\#\{i:r_i\in{\cal A}\}
                       \ \ge\ \lceil \delta M\rceil .
\]
The last step averages over the starting residue. With a
single period a repeated value at distinct indices in the
same block contradicts (1). For mixed periods the argument
needs no separate exclusion of such repeats. It works also
with an arbitrary periodic kernel \(C_{d,t}(z\bmod L_d)\)
for each separable term \(t\) in place of the divisibility
test. The kernel on the sampled indices has at most \(L_d\)
different rows, and multiplying rows and columns by the two
unary weights preserves this rank bound.

For an upper comparison, take
\(L\ge G/(32W)\) coprime to \(W\) and form one product per
matched value, retaining only \(r=s\). Then both \(W\) and
\(L\) divide any accepted \(z\). The gap excludes every
nonzero one. Taking \(L=1\bmod 2W\) adds less than \(2W\)
to the real threshold. This approaches the lower bound
up to an additive \(2W|{\cal A}|\), negligible on the
physical scale. It may already require prohibitively many
separate products. The cost here is a count of dense
positions, before input generation and multiplication.

## The full geometric factor with only two targets

Use physical units \(u=4x^2,\ v=3y^2\) and the open clip
\(0<u,v<B\). Let the two extreme target values be
\(0<A<B\), and put \(V=B-A\). In the
[continuous displacement model](prime_cache_rect.md)
the coordinates are formal real positions paired with
projected CRT values. In the formal integer version below
they are integer positions satisfying all the local unary
tests. Neither model requires the positions themselves
to be integer squares times their coefficients.

Allow each unary weight to depend arbitrarily on its own
position and CRT input. Use the same products at both
targets, with output kernels translated to the target,
so a term has the form
\[
 f(u,r)g(v,s)\ C((u+v-T)/32\bmod L)
\]
when \(u+v-T\) belongs to \(32\mathbb Z\). Require their
sum to be the exact equality test on each formally
compatible input at \(T=A,B\). This includes arbitrary
geometric subdivisions and overlaps. The following
triangular minor recovers the **entire** \(B+V\) gap,
even when the two targets are the only ones queried.

Set \(M=\lceil (B+V)/32\rceil\) and choose
\(s_i'=\epsilon+32i\) for \(0\le i<M\), with
\(0<s_i'<B+V\) and \(s_i'\ne B\). Such an \(\epsilon>0\)
exists. Fold the last \(V\) units of this interval by
\[
 e_i=[s_i'>B],\qquad u_i=s_i'-Ve_i,\qquad v_i=B-u_i .
\]
All positions are strictly inside their clips. Choose
the matched values \(r_i=r_0+32i\bmod W\) and retain
admitted indices as before. For \(i\ge j\) set
\(T_{ij}=B-V(e_i-e_j)\). Within either block this is \(B\),
and across the blocks it is \(A\). In both cases
\[
 u_i+v_j-T_{ij}=32(i-j).
\]
Form the matrix on **all** pairs using the unary weights
at \(u_i,v_j\) and each term's kernel at \(i-j\bmod L\).
Only its lower triangle needs interpretation. Its diagonal
is one and its strict lower triangle is zero. Its rank
therefore gives the same bound as (1) with \(G=B+V\).
This proof allows arbitrary cancellation inside and across
periods. It uses translation of a common kernel at the two
targets, including the same unary weights. An independent
redesign for each target requires a different cost model.

On the broad open band take extrema approaching \(3X/4\)
and \(7X/8\). Then \(G\) approaches \(X\). On the physical
arm use the sampled extrema themselves. They satisfy
\(B=31\bmod32\) and \(V=0\bmod m\), \(m=2DW\). In the
formal integer version take \(\epsilon=4,\ r_0=4\bmod W\).
This gives exactly \(M\) indices before filtering and
\(u_i=r_i\bmod W,\ B-v_i=r_i\bmod W\). All \(u_i\) are
\(4\bmod32\), and \(v_i/3\) is an odd square modulo the
dyadic factor in the sense of modular division. Thus we
can choose consistent local roots at every prime power.
The fixed starting residue costs at most one incomplete
cycle. The lower bound in this version is
\[
                 |{\cal A}|\left\lfloor M/W\right\rfloor ,
\]
since 32 is invertible modulo \(W\). The same full
splitting upper comparison works with \(G=B+V\).

## A single aggregate mask

Suppose only the final parity kernel of a set of labels
is required, allowing cancellation across labels as well
as periods. Require pointwise equality on the formal
integer coordinates with
\(\sum_{T\in{\cal T}}[u+v=T]\) over the binary field,
and let \(B\) be the largest label of odd multiplicity.
One may use completely arbitrary periodic output masks per
product. Take just \(u_i=4+32i<B,\ v_i=B-u_i\), retaining
the local matches. For \(i>j\) the sum \(u_i+v_j\) exceeds
every contributing target, and on the diagonal it equals
\(B\). The aggregate matrix is triangular. Each summand
again has rank at most its normalized period. The bound
is therefore
\[
          \sum_d q_dL_d\ \ge\
        |{\cal A}|\left\lfloor \lceil B/32\rceil/W\right\rfloor .
\]
No per-target correctness was used here. In fact the
unrounded count of admitted \(u_i\)'s is sharp if arbitrary
aggregate-dependent unary weights are free. Use one
period-one product per admitted \(u_i\), with first weight
\([u=u_i]\) and second weight \(\sum_{T\in{\cal T}}[v=T-u_i]\).
Every true pair lies on an admitted row. This construction
charges exponentially many products and can move much
of the work into the weights. A method that only returns
the correct **sum over actual representations** by
cancellation between different coordinate pairs would need
a separate analysis.

## Numerical scale

For \(p\ge5\) let \(\chi\) be the quadratic character
modulo \(p\). In the [local conic count](prime_cache_compat.md)
each matched value contributes four points, except the
two possible axes, each contributing two if present.
Consequently
\[
 |{\cal A}_p|=\frac{p-\chi(-3)+2+\chi(n_p)+\chi(n_p/3)}4 .
\]
At three there is one matched value. At \(\chi(3)=1\)
a nonsquare target minimizes this cardinality. For
\(\chi(3)=-1\) it is independent of the unit target.
Every factor at \(p\ge5\) is at least \((p-1)/4\).
At 5, 7 and 11 the lower improvements relative to
\((p-1)/4\) are respectively \(2,4/3,6/5\).
The [wheel ratio](prime_cube_wheel.md) \(R=m/\varphi(m)<25\)
therefore gives
\[
 \delta\ \ge\ (16/5)\,4^{-82023}/R\ >\ 2^{-164049}.
\]
Even the last, aggregate-only bound exceeds
\(2^{332028753}\) positions, since \(B>3X/4\) and the
incomplete cycle removes at most \(W<2^{1510927}\)
of them. This is a paper bound on the stated formal
dense model. It leaves open direct implicit coefficient
evaluation and cancellation specific to the actual norms.

