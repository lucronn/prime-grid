# Two plane projections for a whole signed row

## Protocol · 2026-12-19

Take the [natural three-row masks](prime_norm_half_quotient.md)
and their exact signed box. Fix the first coordinate, then try
fixing only its low bits. Use at most two plane congruences
per class, recovering their first and last **indices** by
floor sums. Predict that strict rectangle-area tests on both
projections suffice for exact recovery with one quadratic,
including wraps, tied residues and even slopes. Bound the
number of classes failing the test on a complete low graph.
Charge refinement and a per-slot fallback to get a deterministic
whole-batch bound. Compare with the [per-slot line](prime_norm_lines.md)
and [three-dimensional construction](prime_norm_half_batch.md).
Count all visits, even on empty classes. Give no elapsed-time
credit from a count of arithmetic operations alone.

* Exhaust small strips at dyadic moduli through 16, signed
  shifts, strides of every parity, repeated periods and
  constant images. Check the sharp area boundary. Plant
  two interior roots on a fixed horizontal line.
* For \(k=8,9,10\) and \(t=k-4,k-3\), take
  \(A_i=A_0+3\cdot 2^t j i\), \(1\le j\le4\), four slots,
  four origins near each end of the legal interval and
  both directions. Start at two low bits. Compare the
  adaptive procedure with direct signed scans, the fixed
  first-coordinate procedure and independent positive
  counts. Count failures from dropping the quadratic
  correction in the congruence or skipping exceptional
  classes. Verify shortest-vector reduction and multiplicities
  on complete dyadic graphs through 64.
* For \(k=8,t=4\), check the three natural masks together
  with widths eight, four, four on all \(4^3\) origins
  \(A_0=3a,\ 0\le a<4\) and the same four strides.
  Reject on any mismatch. These are exact finite arithmetic
  checks, with no fitted parameters or prime-label training.
  Include the candidate supply, proof, replay and remaining
  time budget from the same wheel law.

## Result

One signed row at fixed \(r\) takes one modular strip and
at most one quadratic. With only \(p\) bits of \(r\) fixed,
**two plane strips suffice except on a deterministically
bounded set of classes**. An adaptive scan of all three
progressions takes fewer than \(3\cdot2^{110730961}\)
class visits plus fewer than \(2^{97149313}\) fixed-slot
fallbacks. A lower bound for this particular scan already
exceeds \(.8\cdot2^{110730959}\) visits on A alone, even
if it starts pruning much earlier. The [joint lattice
bound](prime_norm_half_batch.md) has a smaller exponent.
The two-strip argument also gives an exact census of
possible projection directions at every depth.

### Lifting and solving a strip

Use the [signed coordinates](prime_norm_half_quotient.md)
\(G(r)=2r^2+r,\ H(s)=24s^2+9s,\ A_i=(N_i-31)/32=A_0+iD\),
\(0\le i<n,\ D\ne0\). Take \(k=166096420\),
\(1\le p\le t=117521795\), \(T=2^p,\ M=4T\).
The common stride \(D\) is divisible by \(2^t\).
For each \(r_0\bmod T\), the low graph has a unique
\(s_0\bmod T\) with \(G(r_0)+H(s_0)=A_0\bmod T\).
Both polynomials have odd difference quotient, so
\(v_2(\Delta r_0)=v_2(\Delta s_0)\) on distinct classes.
Use representatives at the lower end of the signed box.
Then \(r=r_0+Tu,\ s=s_0+Tv\) with
\(0\le u<U=2^{k-p-2},\ 0\le v<V=2^{k-p-3}\).

Write \(X=4r_0+1,\ Y=48s_0+9,\ X'=X+2T\),
\(C=(A_0-G(r_0)-H(s_0))/T,\ \delta=D/T\).
The exact residual and its necessary congruence are
\[
 Xu+Yv+T(2u^2+24v^2)=C+\delta i,\qquad
 X'u+Yv=C+\delta i\pmod M.                                  \tag{1}
\]
The extra \(2T\) uses \(u^2=u\bmod2\).
With \(r\) fixed take \(r_0=r,\ u=0,\ p=t\).
This gives a single strip \(v=Y^{-1}(C+\delta i)\bmod M\).

In general let \(L\le w\le R,\ w=B+Ai\bmod M\).
Require \(R-L<M\) and \((n-1)(R-L)<M\).
There is at most one \(w\) per index. Every triangle
of solutions has doubled area divisible by \(M\),
and bounded by \((n-1)(R-L)\) from the rectangle.
The latter follows by moving each vertex in turn to
a corner maximizing the absolute determinant.
All solutions are collinear. Strictness matters.
At \(M=16,\ A=4,\ B=0,\ 0\le i,w\le4\), the points
\((0,0),(1,4),(4,0)\) span a triangle.

Sum the difference of the floors of
\((B+Ai-L)/M\) and \((B+Ai-R-1)/M\) on a prefix,
then bisect for the first and last successful indices.
Two endpoints determine \(w(i)\). A singleton also
admits a constant extension, since a final exact
substitution checks every reported slot. If \(A=0\bmod M\)
the same ordinate can occur at every index.

There is a second implementation without bisection.
Take \(g=\gcd(A,M)\), \(b=L+(B-L\bmod g)\), and
\(P=M/g\). If \(b>R\) the strip is empty. Otherwise
write \(w=b+gz\) throughout the allowed range. Then
\[
  i=(A/g)^{-1}((b-B)/g+z)\pmod P .
\]
Take the [modular minimum](prime_norm_extrema.py) of
this expression over \(z\), and the modular minimum
after subtracting it from \(n-1\). The first minimum
is the least possible index. If it is below \(n\),
subtract the second from \(n-1\) for the last index.
This handles repeated periods, including \(P=1\).

### Two projections and one quadratic

Reduce the lattice of vectors \((2a,b)\) with
\(aY=bX'\bmod M\), initially generated by
\((2,Y/X'\bmod M),(0,M)\). Its determinant is \(2M\).
For each reduced row use the exact interval of
\(w=au+bv\) and the strip
\[
            w=a(X')^{-1}(C+\delta i)\pmod M .
\]
Even one safe empty strip discards the class. If both
are safe, invert the two independent rational lines
for \(u(i),v(i)\) and substitute in (1) over the
integers, clearing denominators. Any nonconstant
coordinate gives a positive quadratic coefficient.
When both are constant the nonzero stride gives a
linear equation. Check the at most two integral
roots against both coordinates, the signed box,
the slot range and the original norm. This last
check handles strips attained at disjoint indices
and rational points between the endpoints.

Let \(\lambda\) be the shortest Euclidean length.
Gauss reduction gives both row lengths at most
\(4M/(\sqrt3\lambda)\) from the sine of the angle.
The span of \(w\) is at most
\(V(2|a|+|b|)\le\sqrt2V\|(2a,b)\|\).
Thus \(\lambda\ge Q=4nV\) suffices for both strips,
since \(\sqrt{2/3}<1\). Split any unresolved class
into its two children and retry. At \(p=t\) instead
fix each slot and use one strip in \((v,u)\).
Here \(U<M,\ (U-1)(V-1)<M\), so this fallback
always applies. There is no heuristic omission.

### Exact orientation counts

On any fixed low graph put \(R=Y/X'\bmod4T\).
This runs once through **every** residue \(1\bmod4\).
Cross multiplication gives
\(v_2(\Delta R)=2+v_2(\Delta r_0)\) since the change
of \(Y\) has two additional powers of two.
A specific ratio is invertible by substituting
\[
 r_0=R^{-1}\big(12s_0+(9-R-2TR)/4\big)\pmod T
\]
into the low norm. The result is a quadratic in \(s_0\)
with odd derivative. Lift it from the unique root
modulo two. At the next precision the two child ratios
are the two lifts of \(R+2T\bmod 4T\), accounting for
the change in \(X'\). Neither the unlabeled orientation
tree nor its census depends on the anchor.

For \(0<a<T,\ |b|<T\), a permitted direction must have
\(v_2(a)=v_2(b)=j\), and, after dividing out \(2^j\),
the odd parts must agree modulo four. These conditions
are sufficient. The equation \(aR=b\bmod M\) now fixes
the ratio modulo \(M/2^j\), giving exactly \(2^j\)
addresses. Opposite vectors are identified by \(a>0\).

For dyadic \(4\le Q\le T\), the square
\(2a<Q,\ |b|<Q\) thus has fewer than \(Q^2/4\)
address-direction pairs. Indeed at \(j\) there are
\(Q/2^{j+2}\) choices of positive odd part for \(a\)
and \(Q/2^{j+1}\) signed choices for \(b\), weighted
by \(2^j\). Any shortest row of length below \(Q\)
is included up to sign. A zero component would force
the other to be a multiple of \(M\).
For the diamond \(2a+|b|<Q\) the count is exactly
\[
 \sum_{j=0}^{\log_2 Q-2}2^j\left(\frac Q{2^{j+2}}\right)^2
      = Q^2/8-Q/4 .                                           \tag{2}
\]
At level \(j\) put \(h=Q/2^{j+2}\). An odd first part
\(2l+1\) gives \(2h-2l-1\) choices of second part,
summing to \(h^2\). These counts include multiplicity
when a class has several short directions.

### Upper and lower work bounds

Take A of length \(2^{22}\), and two B rows of length
\(2^{21}\) each. The square bound at \(Q=4nV\) gives
fewer than \(2^{2(k-p)+c}\) unresolved classes per
progression, with \(c=40\) for A and 38 for B.
Starting at precision \(p_0\) costs fewer than
\[
       2^{p_0}+\tfrac83\,2^{2(k-p_0)+c}
\]
visits by summing the two children at each subsequent
level. Use \(p_0=110730961\) for A and one less for B.
In units of \(2^{110730961}\) the costs are bounded by
\(4/3,5/6,5/6\). At depth \(t\) the additional fixed-slot
fallbacks cost less than \(2^{2(k-t)+40+23}\).
Every visit includes an address lift and a reduction.
There are at most four modular minima per visit,
or two floor sums per prefix with at most 45 prefixes
per strip on these slot widths. Charge the additional
linear or quadratic intersection whenever necessary.
Depth-first traversal can use a current prefix and
recompute its address as needed.

For comparison, if one dropped the final unresolved
classes, the [per-key shell bound](prime_norm_half_occupied.md)
would bound the probability of losing any genuine point
by \(2^{2k-3t+40+24}=2^{-20372481}\). Conditional on
slope, common translation and slot, the low graph is
fixed across the anchor interval. Each key restricts
the positive first coordinate to two opposite classes
modulo \(4T\), still inside the dyadic part of the anchor
step. The same tile count gives mean below \(2/T\).
This estimate concerns the set with \(\lambda<Q\)
defined by the common low graph, so it needs no
independence between pruning decisions and occupancy.
The deterministic scan above pays the fallback.

A converse holds for scans that eliminate a prefix
only after at least one such strip passes the area test.
Take A and \(p\le p_*=110730958\). A passing nonzero
direction implies
\[
 2|a|+|b| < \frac M{(n-1)(V-1)}
 < (1+2^{-20})W,\quad W=\frac M{nV}=2^{2p-k-17},
\]
using \(U=2V,\ V\ge2^{30}\). For all \(p<p_*\)
use (2) at \(2W\), or zero if \(2W<4\). This gives
a fraction below \(2^{3p-2k-35}\), summing to at
most \(1/14\) over these levels. At \(p_*\) put
\(h=\log_2 W=55365479\). Through \(j=h-22\) use
the exact triangular count at \((1+2^{-20})W\)
since it remains divisible by \(2^{j+2}\). For
larger \(j\) bound the tail using \(2W\). In units
of \(W^2/8\) the resulting bound is
\((1+2^{-20})^2+4\cdot2^{21-h}<1+2^{-18}\).
The last fraction is therefore below
\((1+2^{-18})/8\). Each earlier class covers precisely
its own proportion of descendants. The union covers
less than \(1/5\), even granting immediate pruning on
every passing direction. Over four fifths of the
\(2^{110730959}\) classes at the next depth still
require inspection in this model. This lower bound
does not cover arbitrary ways of summing the masks.

### Checks and cost

Run [prime_norm_half_rows.py](prime_norm_half_rows.py)
with the [single-thread settings](prime_norm_half_jump.md).
The 14,043 strips matched both endpoint procedures
and direct enumeration, including 298 collinear ties.
An equality-area example failed collinearity. With
\(T=32,\ r=0,\ A_i=24T^2-18T+9Ti\), the five-index
strip gave two interior hits at 1 and 3. A constant
image gave just one exact hit. All 5,456 reduced bases,
inverse keys and child pairs passed. The 199,640
observed direction multiplicities attained the formula,
with 516 square bounds and 516 diamond counts checked.
The diamond census and the explicit inverse were
follow-up checks after observing the multiplicities.

The 384 progressions contain 1,422 tagged signed
points. Fixed first coordinates, adaptive strips,
direct signed scans and independent positive counts
agreed. The adaptive run visited 27,596 classes,
split 13,030, rejected 10,234 by an empty strip
and reached both lines on 3,500. The 3,328 fallback
slots recovered 318 points that skipping would miss.
Omitting the \(2T\) correction loses 750 points at
the terminal precision. All 256 mixed words matched.
Three low-priority M4 runs used 2.78 CPU seconds,
3.05 summed wall seconds and 55,771,136 bytes
peak RSS. No cloud, GPU, training or full-size tests.
The finite comparisons check exact arithmetic.
They give no measured prime enrichment or full-size
throughput.

In the [fixed sampler](prime_norm_half_quotient.md)
the \(2^{23}\) slots have over \(2^{k+377}\) eligible
prime anchors per slot per slope under Dirichlet GRH
and zero prior exclusions. Its conditional net floor
.5024741660 assumes the mask computation fits
16,196,707–17,719,841 seconds after setup, input,
per-slot work, 75 reserve days, a T4 primary and
independent signed replay, with .002002 execution
loss. Even streaming one bit per necessary visit at
320 GB/s would take over \(2^{110730891}\) years.
The [direct extrapolation](prime_near_precision.md)
remains 139,017–159,354 years for 50% on one M4
thread and one T4. A decisive improvement would
need a way to combine classes before the strip
test. The orientation permutation can share a basis
schedule across origins, but the strip intercepts
still depend on the high parts of the labels.
