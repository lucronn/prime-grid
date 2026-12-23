# A cyclic mask and its boundary values on one additive progression

## Frozen check · 2026-12-18

Use a single additive slot \(k=i+nv\), period \(Q>Y\)
and signed odd arguments \(y=1+2j\), \(j=a+bk\bmod Q\).
Predict one cyclic coefficient with two geometric
factors, at most 22 binary factors on each needed
query, and two prefix values per leaf. Require exact
agreement with signed enumeration on the following
controls before considering any cost advantage.

* Take \(X=2^{2k+1}\) at \((k,L,Q)=(4,1,31),(5,1,61)\),
  \((5,7,7),(4,1,25),(4,1,323)\). Include periods too
  small for slot injectivity and an inadmissible
  period at which the inner inverse fails. Compare
  every residue in the signed fold with positive
  point counting and the [common section](quadratic_line_radius_bilateral.md).
* Use \(n=4\), four and three leaves, a norm-one
  generator of order five over the field of 16
  elements and every nonzero outer weight. Use starts
  \(0,1,Q-1,\lfloor Q/2\rfloor\) and both neighbors of
  the last, with steps \(0,1,-1,3,5,17,19\bmod Q\).
  Check every dyadic interval of the four leaves.
  Compare binary factors, the short difference and
  the prefix formula wherever defined. Require a
  failure on dropping the negative signs and on
  returning zero at every singular inverse.
* Test recovery with known and unknown parent totals
  and the last right leaf empty in the latter case.
  Require a mark on every nonzero total when all
  supports have at most two slots. Include repeated
  labels, zero step, arbitrary nonzero outer weights
  and selected eight-tag windows at both endpoints
  and the middle of the actual 32-bit field.
  One local low-priority thread, aiming below one
  CPU second, no target powers or new prime labels.

## One folded theta coefficient

Keep the [strip geometry](quadratic_line_radius_pool_geometry.md)
with \(X=2^{166096417},\ A=X-1\), the 755,450-bit
wheel \(L\), and \(Y=A/(L\sqrt X)\). This variant uses
one progression through **all** \(n=65536\) slots in
each of the \(m\) leaves, with \(m=64\) or 63. Take
\(Q>Y\) congruent to one modulo the product of the
primes through \(2^{22}\). Work in
\[
  \mathcal R=\mathbb F_{2^{32}}[z,z^{-1}]/(z^Q-1).
\]
For \(F=\Delta^9\) or \(\Delta^{17}\) let
\[
 C(z)=[x^{A^2}]F(x)\sum_{j\in\mathbb Z}
           x^{XL^2(1+2j)^2}z^j,\qquad c(a)=[z^a]C(z).
\]
The inner sum is an ordinary bilateral theta. With
\(u=x^{XL^2}\) its exact Jacobi product is
\[
 u(1+z^{-1})\prod_{j\ge1}
 (1+u^{8j})(1+zu^{8j})(1+z^{-1}u^{8j}).
\]
Indeed successive exponents above the leading one are
\(4j(j+1)\) for signed \(j\). At any fixed \(x\)-degree
the Laurent sum is finite. No quotient twist appears
when reducing negative or large powers modulo \(Q\).

In residue \(a\) choose the unique odd representative
\(y=1+2a\bmod 2Q\) in \([-Q,Q)\). Other lifts have
absolute value at least \(Q\), so only this one can
give a positive label. For \(|y|<Y\) use
\(c(a)=[x^{A^2-XL^2y^2}]F(x)\), zero otherwise.
All positive labels enter, including any outside
the prize cutoff. Their status is charged in the
probability analysis. The substitution \(j\mapsto-1-j\)
gives \(C(z)=z^{-1}C(z^{-1})\). In particular the
self-opposite residue \((Q-1)/2\) is empty. The
two signs occupy **different** residues at every
positive label. Evaluating the whole Laurent sum
at \(z=1\) would cancel all of them.

## Mask for any interval

An array uses uniform independent \(a,b\bmod Q\).
Choose the order-65,537 element \(\alpha\) of the
[norm-one field decoder](quadratic_line_radius_code.md)
and a uniform nonzero \(\beta\) from the entire field,
shared throughout that array. Write
\(G_t(u)=\sum_{j=0}^{t-1}u^j\). For
\(0\le v_0<v_0+h\le m\), the exact requested word is
\[
 \boxed{\ \beta^{v_0}[z^{a+nbv_0}] C(z)
       G_n(\alpha z^{-b})G_h(\beta z^{-nb})\ }.
\]
Multiplying out selects \(c(a+b(i+nv))\) with
weight \(\alpha^i\beta^v\), \(0\le i<n\),
\(v_0\le v<v_0+h\). Keeping \(v_0\) in the coefficient
index and in the field prefactor matters for a
noninitial interval. This formula is polynomial
even when a geometric denominator vanishes.

For \(h=2^d\), use the two products of binomials
\[
 \prod_{j=0}^{15}(1+\alpha^{2^j}z^{-b2^j})
 \quad\text{and}\quad
 \prod_{j=0}^{d-1}(1+\beta^{2^j}z^{-nb2^j}).
\]
They follow by binary expansion of the two indices.
All actual questions have this shape, at most 22
binomials each. Except for zero step, the \(nh\)
expanded positions are distinct. In fact
\(w=Q/\gcd(Q,b)\) is the step order. A nontrivial
divisor of \(Q\) exceeds \(2^{22}\), while the largest
array has \(2^{22}\) slots. Opposite signs can still
give the same label at two positions \(k,k'\) exactly
when \(2a+1+b(k+k')=0\bmod Q\) and the corresponding
label is positive. The positions remain separate
in the masked sum. At \(b=0\) the word reduces to
\(\beta^{v_0} G_h(\beta)\alpha^{-1}c(a)\), since
the inner tags omit just \(\alpha^{-1}\) from the
full norm-one group, whose sum is zero. A fully
marked repeated leaf then produces the omitted tag.

## Four differences or two prefix values per leaf

Let \(S f(a)=f(a+b)\) and
\(U_h=G_n(\alpha S)G_h(\beta S^n)c\), leaving the
outer shift and scalar for the end. Multiplying
finite sums gives the exact difference equation
\[
 (1+\alpha S)(1+\beta S^n)U_h
  =(1+\alpha^n S^n)(1+\beta^h S^{nh})c .
\]
The right side costs at most four unweighted bit
lookups. It gives a difference of answers and
requires a boundary condition to extract \(U_h(a)\).

The multiplicative group order \(2^{32}-1=3\cdot5\cdot17\cdot257
\cdot65537\) is coprime to \(Q\). Consequently
\(\alpha^w\ne1\) on every orbit. One cyclic prefix
is well defined by
\[
 R(a)=(1+\alpha S)^{-1}c(a)=
       \frac{\sum_{j=0}^{w-1}\alpha^j c(a+jb)}
            {1+\alpha^w}.
\]
For \(R_v=R(a+nbv)\) the leaf word before its outer weight is
\(R_v+\alpha^nR_{v+1}\), where \(\alpha^n=\alpha^{-1}\).
For an interval beginning at zero this gives
\[
 U_h(a)=R_0+(\beta+\alpha^n)
            \sum_{v=1}^{h-1}\beta^{v-1}R_v
             +\alpha^n\beta^{h-1}R_h .
\]
For any other interval shift the start and multiply
by \(\beta^{v_0}\) as above. When \(\beta=\alpha^n\)
all interior terms vanish, equivalently the two masks
give \(G_{nh}(\alpha S)\). This special value has
probability \(1/(2^{32}-1)\).

Since \(w\) is odd, \(S^n\) has the same orbit length.
The outer denominator is singular precisely when
\(\beta^w=1\), hence at \(\beta=1\) in production.
The finite factors and the \(R_v\) formula remain
valid there. For even dyadic \(h\) the operator
\(G_h(S^n)=(1+S^n)^{h-1}\) kills exactly the
orbit-constant vectors, since \(x^w-1\) has simple
roots. For \(h=1\) that operator is the identity.
At the deliberately bad toy modulus an inner
singularity also occurs. The finite polynomial
calculation still gives the correct answer.

## Recovery and explicit work

Ask the first array's length-64 total. For a nonzero
answer descend its tree. Otherwise enter the second
array without its total, padding position 63 with
zero. In either case ask one left child of length
32, 16, 8, 4, 2 and 1 successively. Retain left
when the answer is nonzero. On zero retain right
with the previous word when known. If the second
total was nonzero the unknown path must leave the
right spine before the empty final leaf. As in
the [pooled decoder](quadratic_line_radius_pool.md)
this gives a nonzero leaf in at most **seven** calls
whenever either root is nonzero.

At leaf \(v\) divide by \(\beta^v\). To reuse the
signed table indexed by \(i-n/2\), also multiply
by \(\alpha^{-32768}\). Distinct tags have unique
unordered pair sums by norm-one conjugation. A
pair cannot imitate a singleton because the group
has no nontrivial cube root of unity. Larger supports
can lead to a wrong report and must be charged.
For a returned \(i\) recover the signed \(y\) above,
check the eligible range, then apply the deterministic
quarter-power proof and independent replay.

The binary masks along one full path have 133
binomial factors in total. Explicitly expanding
all seven queries visits up to
\(65536(64+32+16+8+4+2+1)=8,323,072\) slots,
including repeated work. The two arrays could
store all 127 supplied words in 508 bytes or all
129 supplied prefix values in 516 bytes.
These sizes omit acquisition. For instance,
at fixed \(b\) one can form the prefixes along a
finite progression by starting at its far end
with zero and applying \(R_j=c(a+jb)+\alpha R_{j+1}\)
backwards. Any terminal value gives the same leaf
differences. This still visits every slot of that
interval. In particular the short recurrence by
itself earns no timing credit.

The complete cyclic sum can be much longer. From
the wheel length, \(Q>Y>2^{82292758}\). For uniform
\(b\), the probability that \(w\le D=2^{41146000}\)
is at most \(\sum_{j\le D}j/Q<2^{-758}\), by counting
elements of each order. Except with probability
below \(2^{-757}\) over both arrays, one full orbit
would cost over \(2^{41145933}\) years even at one
bit per position and 320 decimal GB/s. This rules
out a full orbit scan. The remaining problem is to
compute a masked coefficient or its boundary values
directly. The algebra uses no training or ranking.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_mask.py
~~~

The [control](quadratic_line_radius_strip_mask.py)
used .17 user and .02 system seconds, .22 wall
seconds and 33,701,888 bytes peak RSS on the M4.
Every one of 447 signed residues matched. All
20,790 interval queries, 140,175 difference
coefficients and 17,010 defined prefix answers
agreed. The queries included 3,150 at zero step
and 4,500 with a repeated slot. Ignoring negative
arguments changed 7,966 answers. There were
3,356 nonzero answers at singular inner denominators
and 1,626 at singular outer denominators, counting
overlaps. The 4,068 tested trees recovered 3,148
leaves, including 1,615 on the unknown-parent path.
All 48 production-field subset checks agreed.
