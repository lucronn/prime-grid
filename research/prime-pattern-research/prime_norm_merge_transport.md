# Sharing an inverse by changing the row parameter

At precision \(N=2^e,\ e\ge3\), write two
[mixed row permutations](prime_norm_fan_permutation.md) as
\[
 f(t)=at^2+bt+c,\qquad g(t)=At^2+Bt+C_g,
 \qquad 4\mid a,A,\qquad b,B\ \text{odd}.
\]
The target \(s\bmod N\) is shared. A reference inverse gives
\(x=g^{-1}(s)\). A row contributes if \(x\) is in the image
of its clip under \(h=g^{-1}\circ f\). All inverses here
are of permutations on the dyadic residues. The maps preserve
the dyadic valuation of differences by their odd difference
quotients.

A clip of \(L\) consecutive integers contributes
\(\lfloor L/N\rfloor\) unconditionally. Its residual cyclic
interval has length \(L\bmod N\). If longer than half a
period, add one to the baseline and subtract its complement.
We can therefore work with a signed interval \(I\) of length
\(r=\min(L\bmod N,(-L)\bmod N)\le N/2\). Skip \(r=0\).
All the counts below also give parities by reduction.

## Exactly which changes are affine?

Put
\[
 \Delta_f=b^2-4ac,\quad \Delta_g=B^2-4AC_g,\qquad
 q_f=a/\Delta_f\bmod N/2 .
\]
The discriminants are odd. **An odd affine change is possible
exactly when \(q_f=q_g\)**. For translation or reflection alone
the complete pair of invariants is
\[
                   (a\bmod N/2,\ \Delta_f+2a\bmod 2N).
\]
Indeed take \(v=g^{-1}(c)\), \(B_v=B+2Av\). The identity
\(f(t)=g(ut+v)\) as functions modulo \(N\) requires and
suffices that
\[
       a-Au^2=0\bmod N/2,\qquad b+a=B_vu+Au^2\bmod N .
\]
These are the second and first finite differences after
matching the constant. In particular \(u=b/B_v\bmod N/2\).
Substitution in the first condition gives \(a\Delta_g=
A\Delta_f\bmod N/2\) since \(B_v^2=\Delta_g+4Ac\bmod 2N\).
Of the two lifts of \(u\), exactly one matches the first
difference, since adding \(N/2\) toggles its top bit.

For \(u=\pm1\) the tests become \(a=A\bmod N/2\) and
\(b+a-A=\pm B_v\bmod N\). Odd integers agree up to sign
modulo \(N\) exactly when their squares agree modulo \(2N\).
Here \((a-A)^2=0\bmod 2N\), which gives the stated pair.
The correction \(2a\) matters for the top-bit ambiguity.

There are at most \(N/8\) odd-affine classes, represented
by \(g(t)=t+q_f t^2\), and at most \(N^2/32\) classes up
to sign and translation since \(\Delta_f+2a=1\bmod8\).
Both numbers count the ambient polynomial family. A specific
cohort may use fewer. For a known affine change, \(h(I)=uI+v\)
has exactly
\[
                  \min(r,|u^{-1}|_N)
\]
cyclic runs, where \(|d|_N\) denotes distance to zero on
the cycle. Count the \(t\in I\) with \(t+u^{-1}\notin I\).
Thus even a large multiplier can be cheap if its inverse is
small. Only \(\pm1\) keeps every nontrivial interval of
length at least two and at most \(N/2\) in one run.

## Exact law of a nonlinear change

Write \(m=\min(e,v_2(A\Delta_f-a\Delta_g))\), allowing
\(v_2(0)=\infty\). For any step \(d\) in reference order set
\[
           \delta_d(t)=h^{-1}(h(t)+d)-t\bmod N .
\]
With valuations truncated at \(e\) one has
\[
 v_2(\delta_d(y)-\delta_d(x))
       =\min(e,m+1+v_2(d)+v_2(y-x)).                       \tag{1}
\]
In particular, high enough dyadic steps have an identical
effect at every starting position.

To prove (1) let
\[
 R_{xy}=\frac{b+a(x+y)}{B+A(h(x)+h(y))},\qquad
 R_0=\frac{b+2ax}{B+2Ah(x)} .
\]
These fractions have odd denominators and
\(h(y)-h(x)=(y-x)R_{xy}\). Direct substitution gives
\[
 R_{xy}-R_0=\frac{(a-A R_{xy}^2)(y-x)}{B+2Ah(x)},\qquad
 A R_0^2-a=\frac{A\Delta_f-a\Delta_g}{(B+2Ah(x))^2}.
\]
Subtracting the expressions \(A R_{xy}^2-a\) and
\(A R_0^2-a\) shows they differ by a multiple of the
former times an even number. They thus have the same
valuation \(m\), and \(R_{xy}=R_0\bmod 2^m\). Consequently
\(A R_{xy}R_{xz}-a\) has valuation \(m\) for every \(z\),
since \(A\) is even.

Put \(z=x+\delta_d(x)\). Then \(\delta_d(x)R_{xz}=d\).
The defining relation for the step is
\[
 \delta_d(x)(b+2ax+a\delta_d(x))=d(B+2Ah(x)+Ad).
\]
Subtract it at \(x,y\). The difference of the two steps
times an odd number is
\[
 2(y-x)\big(d A R_{xy}-a\delta_d(x)\big)
      =2(y-x)d(A R_{xy}R_{xz}-a)/R_{xz}.
\]
This proves (1) without dividing by a nonunit. Interchanging
the two polynomials gives the same law for \(h(t+d)-h(t)\).

## A precision tradeoff that preserves exact endpoints

Keep \(p\) bits of \(q_f\), \(2\le p\le e-1\), and group
rows by these bits. For each group take \(g(t)=t+qt^2\)
with \(q\) the common least residue modulo \(2^p\). Then
\(m\ge p\). Set \(P=N/2^{p+1}\). By (1) with the roles
interchanged there is an odd \(u\bmod N/P\) such that
\[
                        h(t+P)=h(t)+Pu\bmod N .             \tag{2}
\]
Find \(u\) by subtracting \(h(0)\) from \(h(P)\) and
dividing by \(P\). Split \(I\) by residue modulo \(P\).
There are at most \(\min(r,P)\) nonempty progressions.
On each, compute \(h\) at the first parameter only. The
whole image is a consecutive interval on a cycle of step
\(Pu\), by (2). Use either sign of \(u\) and reverse the
interval as needed.

Store sorted signed endpoint changes for each reference,
stride up to sign and cycle. In a query, after computing
\(x=g^{-1}(s)\), the cycle key and ordered position are
\[
          j=x\bmod P,\qquad u^{-1}(x-j)/P\bmod N/P ,
\]
where the exact division precedes modular multiplication.
Only one cycle is queried for each stride. Splitting a
wrap into two ordinary intervals costs at most four
endpoint updates. Merge coincident changes and store
prefix sums. The answer is the baseline plus one prefix
lookup per occupied reference and stride pair.

For \(M\) residual clips, preprocessing takes
\(O(M+\sum_i\min(r_i,P))\) permutation solves and endpoint
records before sorting. Each solve costs \(O(\log e)\)
precision doublings. Charge sorting, cycle arithmetic and
storage, as well as the original enumeration of rows and
clips. Per target the bounds are
\[
  \min(M,2^{p-2})\ \text{reference inversions},\qquad
  \min(M,2^{2p-3})\ \text{endpoint-list lookups}.
\]
There are \(2^{p-1}\) odd strides up to sign modulo \(N/P\).
Each lookup uses a modular multiplication and a binary
search, including the cycle key. At \(p=e-1\) this is
ordinary affine transport. At \(p=2\) all rows share the
identity reference but the clip can require \(N/8\)
progressions. The amortization applies to repeated targets
in the same prepared cohort.

An alternative within one exact affine class permits any
budget \(1\le K<N\) of common strides. For a scale \(u\)
choose \(1\le k\le K\) with \(d=|ku^{-1}|_N\le N/(K+1)\)
by two neighboring points among the \(K+1\) cyclic
multiples of \(u^{-1}\), or by continued fractions.
Set \(c_k=(k,N)\le d\). Advancing by \(k\) on the reference
cycle advances by \(\pm d\) on the original parameter.
Across its \(c_k\) cycles there are \(\min(r,d)\) entrances,
and at most \(c_k\) extra intervals from the cuts at cycle
starts, including full cycles. The entrance and exit
parameters are the two interval differences with the
translate by \(\pm d\). Enumerate those endpoints and
check each cycle start, in \(O(d)\) operations, ordering
by the same formula with \(P=c_k,\ u=k/c_k\).
This trades \(O(MN/(K+1))\) records for at most \(K\)
lookups per affine class. One can use a continued-fraction
convergent of \(u^{-1}/N\) with the largest denominator
at most \(K\), since the next denominator is at least
\(K+1\).

## Cost of insisting on one ordinary order

If \(m\le e-2\), the change is genuinely nonlinear.
**Every** cyclic interval of length \(r\le N/2\) then maps
to at least \(r/4\) cyclic runs in ordinary reference order.
More generally choose any nonzero stride \(k\bmod N\)
for this clip. Count exits over all the cycles of this
stride, namely the \(t\in I\) with
\(T(t)=t+\delta_k(t)\) outside \(I\).

Put \(P_0=N/2^{m+1}\). If \(P_0\mid k\), (1) makes
\(\delta_k\) constant. It has the valuation of \(k\) and
therefore circular magnitude at least \(P_0\). This costs
at least \(\min(r,P_0)\) exits. Equality is attained by
taking the constant step \(k=h(t+P_0)-h(t)\) from (2).

Otherwise put \(P=P_0/2^{v_2(k)}\), so \(2\le P\le N/8\).
By (1), \(\delta_k\) visits a whole residue class modulo
\(N/P\) on every block of \(P\) consecutive inputs.
For \(2\le r<P\) at most \(\lceil r/4\rceil\)
possible displacements have circular length below \(r\),
by spacing at least eight. A singleton gives one run.

For \(r\ge P\), pair positions \(P/2\) apart within blocks
of length \(P\), doing the same in the final partial block.
At most \(P/2\) positions are unpaired. The two images by
\(T\) differ by \(P/2+N/2\bmod N\) by (1). Since \(T\)
is bijective, at most \(\max(0,r-N/2+P/2)\) of the pairs
can have both images in \(I\). Thus the run count is at
least
\[
       (r-P/2)/2-\max(0,r-N/2+P/2)\ \ge\ r/4 .
\]

For the physical minimum-spacing cohort of \(n\) labels
and \(C\) positive points, take \(g(t)=t\) and
\(e=\lceil\log_2 n\rceil\ge111070928\). A chosen
direction \((\alpha,\beta)\) belongs to a basis of
determinant \(F/8\), so its dyadic content exponent is
\(j\le55535036-3\). After removing the content the
valuation of \(\alpha'^2+12\beta'^2\) is \(0,2\) or \(4\)
by the odd square residues modulo eight. Therefore
\[
        m=v_2(4(\alpha^2+12\beta^2))\le111070072<e-1.
\]
The direction has sup length \(V\ge 2^j\), hence every clip
on it has length at most
\[
  1+\sqrt X/(FV)<1+2^{55535493-j}<2^{111070921-2j}
                    \le P_0 ,
\]
using \(m\le2j+6\). These clips are also shorter than
\(N/2\). Thus even allowing one arbitrary nonzero stride
per clip, the mixed count \(C>1.115n\) forces more than
\(.278n\) runs before combining different clips in the
label order. This includes the long directions. It bounds
explicit per-clip expansion, leaving cancellations across
different clips open.

## A list of references chosen after seeing the rows

At full precision in the same cohort, allow an arbitrary
list of \(R\) quadratic references of the indicated type.
Each clip can choose any one reference and any one nonzero
stride, including an even stride. The total number of exits
before combining clips is at least
\[
             \frac C4\left(1-2^{-658}-R\,2^{-254964}\right).
                                                               \tag{3}
\]
In particular even \(2^{254700}\) references leave more than
\((1-2^{-263})C/4\) exits. This counts the interval updates
in explicit expansions in those orders. It allows an
algorithm that cancels whole collections before expansion
to have a different cost.

### Curvature separation inside a coarse class

Use \(F=2^{55535036}W,\ D=F/8\) and write \(\lambda\) for
the sup minimum of the homogeneous lattice modulo \(D\).
Call a coarse class good when
\[
 \lambda\ge2^{-500}\sqrt D,\qquad
 \lambda_z\ge2^{-500}\sqrt z,\qquad z=W/3,
\]
where \(\lambda_z\) is the minimum using just the modulus
\(z\). On the uniform coarse conic the fraction discarded
is below \(2^{-659}\). Indeed the [odd minimum estimate](prime_norm_direction.md)
at \(s=500\) gives less than \(2^{-660}\) for the second
failure. The [mixed minimum estimate](prime_norm_fan_mixed.md)
at \(2^{-500}\sqrt D\) gives at most
\(16\cdot2^{-1000}+4\cdot55535036\cdot2^{-500}
\sqrt{W/2^{55535033}}<2^{-995}\) for the first.
The forced low translation preserves both kernels.

In a good class the chosen basis direction
\((\alpha,\beta)\) satisfies
\[
 2^{55279962}\le\lambda\le V\le3D/(2\lambda)<2^{55280964}.
\]
Dividing out its dyadic content \(2^j\) preserves membership
in the odd kernel. Thus \(V/2^j\ge\lambda_z\), giving
\(j\le27768519\). Since \(j<55535033\) and both dyadic
linear coefficients are odd, both reduced components are
odd. Every clip has length at most
\(1+\sqrt X/(FV)<2^{255532}\). The distance \(|d|\)
in row indices between any two occupied parallel lines is
less than \(2(2+1/\sqrt3)V\sqrt X/F^2<2^{255533}\) by
the projection spacing.

Let \(A_0=\alpha^2+12\beta^2\), and put
\(p_i=4\beta x_i-\alpha y_i\) at a row origin. Substitution
in the row polynomial gives
\[
 a_i=4A_0,\quad \Delta_i=16(A_0 Z_0-3p_i^2)/F^2,\qquad
 p_{i+d}=p_i+dF^2/2
\]
after orienting the rows. Since \(v_2(p_i)=j\) and
\(v_2(F^2/4)>j\), the difference of discriminants is
\(-48d(p_i+dF^2/4)\) of valuation \(4+j+v_2(d)\).
For distinct occupied rows this proves
\[
          v_2(q_i-q_{i+d})=6+3j+v_2(d)<84000000
\]
with \(q_i=a_i/\Delta_i\bmod N/2\). A given reference
can therefore match through 84,000,000 bits on at most
one occupied row in this class. For every other row,
\(m<84000000\), so \(P_0=2^{e-m-1}\) exceeds its clip
length. The stride bound above costs at least \(r/4\)
exits there.

### Charging exceptional and matching rows

The [mixed discrepancy proof](prime_norm_fan_mixed.md)
bounds the **sum of absolute errors** of the coarse counts
from their equal area terms by
\(5F+520\sqrt{X/F}<2^{110815966}\). This follows by
adding the absolute grid variation and rounding bounds
before averaging. A coarse count is independent of the
basis, so the shortest direction can be used for this
estimate even when a different basis member supplies
the permutation. The discarded fraction of points is
therefore at most
\((2^{-659}\mu n+2^{110815966})/C<2^{-658}\).

One chosen row per class contains at most
\(1+\sqrt X/(F\lambda)\) points per class, even counting
the whole outer chord. Summing over all classes with
\(\mathbb E(1/\lambda)<18/\sqrt D\) costs at most
\[
      2.5F+45\sqrt8\sqrt{X/F}<2^{110815964}<2^{-254964}C .
\]
This bound is independent of how the rows were chosen.
Charging it once per reference proves (3).

## An arbitrary common order, averaged over translations

Even a cyclic ordering of the \(N\) labels chosen without
the quadratic restriction has a tradeoff. For two rows with
\(m\le e-2\), at most
\[
       E_L=4L^2+2^{m+2}L(1+\log_2 L)
\]
of its directed consecutive edges can have circular distance
at most \(L\) in **both** parameter orders, for
\(1\le L<N/2\). For a prescribed signed step \(d\) in the
second order, the step in the first is \(\delta_d(t)\).
By (1) its values occupy one coset with spacing
\(c=\min(N,2^{m+1+v_2(d)})\), each attained \(c\) times.
At most \(2L+c\) starts have short output step. Sum over
\(0<|d|\le L\), using
\(\sum_{d=1}^L2^{v_2(d)}\le L(1+\log_2 L)\).

Each edge of parameter distance \(d_0\) contributes exactly
\(\min(r,d_0)\) exits over all translates of an interval of
length \(r\le N/2\). The sum of the two mean run counts
is therefore at least \((1-E_L/N)\min(r,L)\). For example,
when \(m\le e/2-\log_2 e-6\), one can take
\(L=\lfloor\sqrt N/8\rfloor\) at physical precision and
obtain \(E_L<N/8\). This last result averages over translates.
It does not assume that the physical endpoints are random.
