# Sharing rotations across several prime-test frequencies

The [paired square bound](prime_norm_window_wheel_quarticshears.md) applies to a single pair.
Here a thread can mix its four independent frequency pairs with
arbitrary fixed linear maps, including butterflies, and use arbitrary
tabulated functions of their common phase. There are two distinct
questions. How cheaply can it apply the rotation to several results?
Can it improve on that by moving variable coefficients inside the
quadratic circuit?

## Three phases suffice for the linear lower bound

Let \(k=\mathbb F_p\) for an odd prime \(p\equiv3\bmod4\),
\(K=k[i]\), \(i^2=-1\). Linear means k-linear. A variable gate
multiplies one scalar by a supplied element of k indexed by the
phase. Allow free fixed linear maps, arbitrary wiring fixed across
phases, bypasses and serial dependence between variable gates.

Consider \(m\) independent Gaussian inputs. At slot j the desired
multiplier is \(a_j+b_jq\) or \(a_j+b_j\bar q\) with fixed
\(a_j,b_j\in K,\ b_j\ne0\). Three noncollinear q suffice. In
particular any three distinct norm-one points work. Multiplication
by these values **requires exactly \(3m\) variable gates**, even
if every gate mixes the different slots and the tables can depend
arbitrarily on q. Fixed invertible changes of input and output
coordinates preserve the conclusion.

**Proof.** Take phases \(q_0,q_1,q_2\). Fold any gates with identical
coefficients at all three phases into the fixed maps. Let r gates
remain and write their evaluated outputs as \(G_jx\), with
\[
 G_j=D_j(E+W G_j), \qquad T_j=V+U G_j .
\]
The diagonal \(D_j\) holds the r gate coefficients for \(q_j\),
and W is strictly lower triangular in gate order. Subtract the
equations at zero index. For \(j=1,2\) we get
\[
 \Delta_j=T_j-T_0=U R_j X,\qquad
 R_j=(I-D_jW)^{-1}(D_j-D_0),\qquad X=E+WG_0 .
\]
The diagonal of \(R_j\) is exactly that of \(D_j-D_0\). For any
\(\lambda\in K\setminus k\), \(R_2-\lambda R_1\) is lower
triangular with nonzero diagonal. Its entries at a gate cannot
both vanish on the diagonal by the folding step. Extending
scalars from k to K preserves ranks. Sylvester's inequality gives
\[
 r\ \ge\ \operatorname{rank}X+\operatorname{rank}U
       -\operatorname{rank}(\Delta_2-\lambda\Delta_1).             \tag{1}
\]
This applies equally to rectangular maps. If a fixed larger
list includes t gates that are constant on these phases, the
middle matrix has rank at least \(r-t\), and the right side of (1)
needs a debit of at most t.

Now choose \(\lambda=(q_2-q_0)/(q_1-q_0)\), which is outside k.
Both X and U have rank \(2m\) since \(\Delta_1\) is invertible.
Over K the two eigenvalues of multiplication by z are z and
\(\bar z\). The pencil \(\Delta_2-\lambda\Delta_1\) has exactly
one zero eigenvalue per slot. Its other eigenvalue is nonzero
because \(\bar\lambda\ne\lambda\). Conjugating a phase exchanges
the two branches. Thus (1) gives \(r\ge3m\). Three scalar
products per Gaussian multiplication attain equality by the
ordinary Gauss formula. The bound depends on a common ratio
up to conjugation. Distinct phase progressions need their
own analysis.

## Application to the large square

- In the [fused bridge](prime_norm_window_wheel_quarticouter.cuh) twelve planes use
  the same factor at each address in each field and direction.
  A uniform twelve-plane computation needs 36 coefficient
  multiplications. This also holds when the inverse direction
  uses the conjugate. The new shears achieve that count in the
  existing separate planes.
- For the [center](prime_norm_window_wheel_quarticinner.cuh), one thread visits
  \(x=t+128j\) with \(j=0,1,2,3\), so the multipliers of
  squared differences are \((1+i^jq)/4\). The four corrected
  values take twelve coefficient products, even with arbitrary
  mixing of the squared differences. To justify treating the
  squares as independent for this linear statement, the k-span
  of Gaussian squares is K, using \(1^2=1\) and \((1+i)^2=2i\).
  Each input can be varied with all others zero.
- The same calculation covers repeated copies with a common
  q across the four evaluation roots. A completely independent
  self-pair model can overcount at exceptional self-conjugate
  addresses. The generic distinct-row calculation already has
  independent inputs.

## Joint homogeneous circuits

Use the same [quadratic circuit rules](prime_norm_window_wheel_quarticshearspost.md)
as in the individual case. There are m pairs of independent
Gaussian inputs \(A_j,B_j\). Fixed invertible maps give the targets
\[
 F_j=B_j^2-\alpha_j q A_j^2,\qquad G_j=2A_jB_j ,
\]
where all \(\alpha_j\in K^\times\) are fixed. Count f pre-gates
on linear forms, r products of two linear forms, and s post-gates
on quadratic forms. Take at least 512 distinct norm-one phases.
The existing computation attains \(r=6m,\ f=0,\ s=3m\) by
three Gaussian squares and one three-product multiplication
per pair. The following lower bounds permit different nonlinear
products and unrestricted mixing among slots.

### No pre-gate

The fixed product span must contain both coordinates of each
\(B_j^2,A_j^2,A_jB_j\) by taking phase differences. These
\(6m\) forms are independent, so \(r\ge6m\). For a derivative
at all \(A_j=1,\ B_j=0\), varying only A, every product
differential is a fixed linear form. The F derivative is the
linear rotation family with multipliers \(-2\alpha_jq\).
Thus \(s\ge3m\) and the minimum is \(9m\).

### One pre-gate, arbitrary number of post-gates

Let the one gate multiply a nonzero fixed form \(\ell\) by a
phase scalar. Restrict the inputs to \(\ell=0\). Products
become fixed and span the restrictions of the preceding \(6m\)
forms. This restriction loses at most one dimension. In fact
each form Q in their span satisfies \(Q(iX)=-Q(X)\) with i
acting simultaneously on all inputs. If Q vanishes on the
hyperplane, it is divisible by \(\ell\) and also by
\(\ell\circ i\). These linear factors are independent as
\(-1\) is a nonsquare. Thus any loss is from a multiple of
\(\ell(\ell\circ i)\). This product has mixed terms between
slots whenever \(\ell\) is supported on more than one slot.
Indeed on two nonzero components one can set the first
component's values under the two forms to \((1,0)\), and the
second's to \((0,1)\). The original span has no such terms.

Choose a point with \(B=0\) and all \(A_j\ne0\) annihilating
\(\ell\), by killing its component in each A slot separately.
At this point all linear forms used as factors have fixed values
since the pre-gate output vanishes. Differentiation therefore
produces a fixed linear circuit with at most \(1+s\) variable
multiplications. Restricting variations to A and projecting to F
gives the same pencil with an additional nonzero multiplier
\(A_j\) in each slot. Hence \(1+s\ge3m\). If \(\ell\) has a B
component, one can choose B variations linearly to enforce
\(\ell=0\) on the perturbation while varying A arbitrarily.
The B derivative of F vanishes there, and the pre-gate derivative
also vanishes, so \(s\ge3m\).

Any saving would therefore require \(r=6m-1\) and \(\ell\)
supported on one A slot. On the hyperplane, the restricted
products form a basis of the restricted span. Every nonzero
ordinary-slot component has rank at least two, by the
nondegenerate real-part pairing applied to a Gaussian quadratic.
The affected slot contributes rank at least one when nonzero.
Ranks add across disjoint variables. Since every product has
rank at most two, every restricted product belongs to exactly
one slot. Five form a basis on the affected slot, six on each
other slot. For each phase the circuit outputs are scalar
combinations of the products. Restriction determines these
combinations uniquely. The affected-slot outputs have zero
coefficients on all other products, and this still holds off
the hyperplane. Set the other slots to zero. We would obtain
the affected pair from five products with one pre-gate on A.
The [one-pre proof](prime_norm_window_wheel_quarticshearspost.md#five-products-one-pre-and-two-post)
excludes this. After establishing the pre-gate is on A,
that proof uses only uniqueness on the hyperplane and permits
arbitrary phase-dependent output combinations. Thus a single
variable input scaling shared across any number of pairs
cannot reduce the \(9m\) count.

### Derivative bound with more pre-gates

For any three phases fold gates constant on the triple into
the fixed wiring. Restrict the remaining pre-gate input matrix
to A variations, and let H be its kernel. Here the input matrix
uses the fixed direct inputs of gates, with dependencies on
earlier gate outputs recorded separately as in W. Let T be the
set of coordinates that are ever nonzero on H and \(t=|T|\).
When \(p>m\), a union of at most m proper subspaces cannot
cover H. Choose \(v\in H\) simultaneously nonzero in T, and
take \(B=0\). The zero subspace case uses \(v=0\).

Differentiate at v. All pre-gate values vanish there, making
the derivatives of quadratic products fixed linear combinations
of the input and pre-gate differentials. In (1) the matrix X
has rank \(2m\). Its pre-gate rows span the annihilator of H
by triangular substitution, including every missing coordinate.
The other required directions occur in the rows of \(\Delta_1\)
from the \(2t\) supported coordinates. The pencil has rank t.
The image of U contains all \(2t\) supported F directions.
Let d be the dimension contributed by direct post-gate output
directions modulo those coordinates, including G directions.
Then
\[
 f+s\ \ge\ 2m+t+d .
\]
This recovers \(3m\) whenever T has full support, and gives
the additional cost of independent post corrections outside F.
Folding is done anew for the chosen triple, so the inequality
on remaining gates also bounds the original count.

### A bound using the full quadratic restriction

Now take the common kernel \(H_*\) of the fixed direct input
forms of **all** pre-gates on the full input \((B,A)\). Set
\(P=\operatorname{proj}_A H_*\). For a k-subspace \(S\subset K^m\)
write \(d(S)=\dim_k S,\ e(S)=\dim_K\operatorname{span}_K S\).
Using coordinatewise multiplication define
\[
 W_2=\operatorname{span}_k\{x\odot y:x,y\in P\}.
\]
Then the post-gates alone must satisfy
\[
 s\ \ge\ d(W_2)+e(W_2)\ \ge\ d(P)+e(P).
\]

Indeed the pre-gates vanish on \(H_*\) at every phase. Regard
quadratic forms on \(H_*\) as linear functions on its symmetric
square, using polarization in odd characteristic. All product
rows are fixed there. After projecting to F and removing the
fixed nonzero diagonal factors, the two difference maps are
\((q_\nu-q_0)D\), where D maps onto \(W_2\) by multiplying
the A coordinates. Thus the common input rank in (1) is at least
\(d(W_2)\). The joined image has dimension \(2e(W_2)\) since
\(W_2+\lambda W_2\) is its K-span, with a common nonzero factor
removed. Over K the pencil kills one Gaussian component, projecting
the other onto the conjugate span of \(W_2\) up to a nonzero
factor. Its rank is exactly \(e(W_2)\). Applying (1) to the
post circuit proves the first inequality.

For \(p>m\), choose \(x\in P\) nonzero on every supported
coordinate. Multiplication by x is injective on the K-span of P
and \(x\odot P\subset W_2\), proving the second inequality.
For example take \(P=\{(x,y,x+y,x+iy): x,y\in k\}\). Both
dimensions of P are two. The two squares of the basis vectors
and their product are independent over K by the first three
coordinates, so both dimensions of \(W_2\) are three. The bound
increases from four to six.

### Remaining cases for the center

At least \(2m+1\) coefficient gates are necessary for \(p>m\).
If the earlier A-only derivative has \(t>0\), its bound suffices.
Otherwise at least \(2m\) pre-gates are needed. Equality in total
would leave only those pre-gates and no post-gates. Set B to zero
and choose a nonzero A killing the first \(2m-1\) direct gate
inputs. For this input all outputs are polynomials of degree at
most two in the final gate scalar. On a nonzero A slot, F traces
at least 512 distinct values of fixed nonzero norm. A polynomial
in one k-scalar of degree one or two with coefficients in K has
norm polynomial of degree two or four, with nonzero leading term.
It cannot have the same norm at more than four distinct scalars.
Constant outputs also fail.

The [four-slot proof](prime_norm_window_wheel_quarticpencilfour.md) gives at least
12 pre-gates and 8 post-gates for \(m=4,r=16\), even allowing
phase-dependent changes of the product assignments. It also
covers eight slots at \(r=32\) under the stated phase conditions.
For four slots any saving over 36 must therefore use
\(17\le r\le26\), at least two pre-gates, and pass the derivative
and quadratic restrictions above. These are necessary conditions.
The mixed cases in that interval remain open.

## Experimental checks

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 /usr/bin/python3 -B prime_norm_window_wheel_quarticpencil.py
~~~

The [check](prime_norm_window_wheel_quarticpencil.py) tested 128 pencils at widths
four and twelve across the four production fields. All 128
real-ratio substitutions gave full rank as expected. Over
\(\mathbb F_7\) all 2,850 two-planes were considered for one
slope triple. The two signs restricted invertibly at all three
phases for 1,036 planes. The remaining 1,814 had at least one
singular restriction. Of the eligible planes, 42 had joined
rank two and pencil rank one, and 994 had joined rank four and
pencil rank two. For one representative per rank class all
27 aligned sign triples passed, including the changing partitions.

A separate check took every nonzero k-subspace P of
\(\mathbb F_9^2\) over \(k=\mathbb F_3\). All 211 met the
predicted restricted ranks for a fixed triple. The quadratic
bound strictly improved on \(d(P)+e(P)\) for 128 of them.
This small-field comparison probes the inequalities, without
estimating how often a circuit realizes those subspaces. One
low-priority M4 run used .21 CPU seconds, .24 elapsed and
19,480,576 bytes peak. The results have no timing credit on
the GPU.
