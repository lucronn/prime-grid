# Volume of higher-degree lifts of the signed norm equation

## Protocol · 2026-12-19

Take the [eleven-column construction](quadratic_line_radius_strip_singular_grid_cmspinoddeiscolumn.md)
and fix a signed slot. Multiply its real quadratic equation
by every monomial through degree \(n-2\). Check the rank,
integer saturation and normalized kernel covolume after
relaxing all monomials of degrees one through \(n\).
Test the nominal transition \(l>2(n+1)P/(n-1)\), including
the possible loss from a dyadic determinant and the
subspaces supported only in high degrees. Then retain the
signed slot as one integer variable of weighted degree
two and repeat the calculation, including the widths of
its powers. This is a paper calculation with no fitted
distribution of reduced bases or production timing.

## Result and scope

For a fixed slot the expression
\[
               {n(n-1)\over2}l-n(n+1)P
\]
is half the base-two logarithm of the normalized kernel
covolume, within \(2000\binom n2\) bits under the checked
input bounds below. Thus \(2(n+1)P/(n-1)\) is the nominal
transition for **volume**. At degree three one can include
all signed slots in one system of 23 integer variables,
six scalar equations and kernel rank 17. Its nominal
transition is \(l>(14/3)P+(5/6)(s+1)\). The bound concerns
the volume of all independent kernel directions together.
A large volume can coexist with short directions moving
the unknown linear coordinates. Success requires a separate
rank or recovery check.

### Coefficients and the two scales

Use the [unmasked shell](quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole.md)
with \(K=166490646,\ T=2^K,\ q=2^s,\ 0\le s\le24\),
\(m=2^l,\ P=(K-3l)/2+500,\ L=2^P\). Use \(2l\le d\),
\(K-3l\ge620\) and the even low widths in the accompanying
calculations. This ensures the checked bound on \(w\)
is at most \(\sqrt T/8\). Write \(J=2q\) for the slot bound. Set
\(R=\mathbb Z[\sqrt2]=\mathbb Z[\epsilon]\),
\(\epsilon=1+\sqrt2,\ F=\mathbb Q(\sqrt2)\), and
\(\omega^2+\omega+1=0\). The tuple basis is
\(1,\omega,\epsilon,\epsilon\omega\). Bar conjugates
\(\omega\) alone. Use \(N(a)=a\bar a,\ B(a,b)=a\bar b+\bar a b\)
and \([a,b]=(a\bar b-\bar a b)/\sqrt{-3}\), where
\(\sqrt{-3}=1+2\omega\).

For the low unit \(r_0\bmod m\), choose independent
directions \(u,v\) over \(F\) in the relative tangent
\(B(r_0,\cdot)=0\bmod m\). The reduced origin \(w\) obeys
the two low relative equations modulo \(m^2\).
Assume the checked bounds
\[
 \|u\|_\infty,\|v\|_\infty\le 2^{307}\sqrt m,\quad
 \|w\|_\infty\le 2^{307}m^{3/2},\quad
 b=[u,v]/m\in R\setminus\{0\},\quad \|b\|_\infty\le2^{617}.
\]
The actual lift is \(\gamma=w+(m/b)(uz+vt)\). In the
notation of the earlier construction, the linear
coordinates \(z,t\in R\) have sup norm less than
\(2^{P-180}\): the alternating determinant formula gives
\(8\cdot 2^{P-498}\sqrt m\cdot 2^{307}\sqrt m/m\).
Consequently all products of \(k\ge1\) linear entries
have coefficient norm at most \(L^k\), since multiplying
two real elements costs at most a factor four in the
basis \(1,\epsilon\). These are sufficient input weights.

The exact equation has the form
\[
 \begin{aligned}
 Q(z,t,i)&=A z^2+B_0zt+Ct^2+D_1z+D_2t+E_0-G i=0,\\
 A&=N(u),\quad B_0=B(u,v),\quad C=N(v),\\
 D_1&=b B(w,u)/m,\quad D_2=b B(w,v)/m,\\
 E_0&=b^2\big(N(w)-\epsilon(x_0+y\sqrt2)\big)/m^2,\qquad
 G=b^2\epsilon T/(qm^2).
 \end{aligned}                                                     \tag{1}
\]
All coefficients belong to \(R\). For the fixed-slot
calculation replace \(E_0-G i\) by its known value,
with \(|i|\le J\). Put \(Q_2=A z^2+B_0zt+Ct^2\).

For clarity, bounds far wider than the input constants
suffice:
\[
 \begin{aligned}
 \|A\|_\infty,\|B_0\|_\infty,\|C\|_\infty&\le2^{620}m,\\
 \|D_a\|_\infty&\le2^{1239}m,\\
 \|E_0\|_\infty+J\|G\|_\infty &\le 2^{1900}mL^2 .
 \end{aligned}                                                     \tag{2}
\]
Indeed multiplication in the tuple basis costs at most
twelve times the sup norm product, and bar costs two.
Thus \(N\) and \(B\) cost at most 24 and 48 times
the corresponding products. Use \(T/m^2=mL^2/2^{1000}\)
and \(\epsilon(x_0+y\sqrt2)=y+\epsilon(x_0+y)\) in the
last line. We will also use \(\|C\|_\infty\le2^{619}m\).

## Two determinant checks

### The archimedean pivot

The exact determinant identity in \(R\) is
\[
                         4AC-B_0^2=3m^2 b^2.                     \tag{3}
\]
At both real embeddings \(A,C>0\), and the right
side is positive. Write \(\mathcal N\) for the
absolute ideal norm, or the absolute value of the
field norm on elements of \(R\). Then
\[
 \mathcal N(C)\le4\|C\|_\infty^2\le2^{1240}m^2,\qquad
 \mathcal N(A)\ge\frac{9m^4\mathcal N(b)^2}{16\mathcal N(C)}
                                       >2^{-1241}m^2 .          \tag{4}
\]
In particular using \(A\) as the repeated pivot works
even if the two embeddings have different sizes.

### The integral content

Let \(\mathfrak h=(A,B_0,C)\) be the coefficient ideal of
the quadratic part. At odd prime ideals (3) bounds the
norm of its odd part by \(3\mathcal N(b_{\rm odd})\),
where the subscript denotes the odd part of the
principal ideal. The large factor \(m^2\) needs a
separate check at \(\pi=\sqrt2\).

At \(\pi\), \(\omega\) generates the unramified quadratic
extension since its reduction is irreducible and separable.
Write \(a=\min(\nu_\pi u,\nu_\pi v)\), with
\(\nu_\pi(\pi)=1\). If \(a<2l\), divide both tangent
vectors by \(\pi^a\). They are tangent modulo
\(\pi^{2l-a}\). After division by the unit \(r_0\),
both have trace zero modulo that modulus, hence are
\(\sqrt{-3}\) times real elements there. Their alternating
determinant is divisible by \(\pi^{2l-a}\).
Restoring the powers shows
\(\nu_\pi([u,v])\ge2l+a\). If \(a\ge2l\) the same
inequality follows from \(2a\ge2l+a\). Therefore
\(a\le\nu_\pi b\). Since the two relative norms
have valuations \(2\nu_\pi u,2\nu_\pi v\), we obtain
\[
       \nu_\pi\mathfrak h\le2\nu_\pi b,\qquad
       \mathcal N(\mathfrak h)\le3\mathcal N(b)^2<2^{2474}.       \tag{5}
\]
This prevents an apparently large dyadic saturation
loss from (3).

## The integer lattice after multiplying the equation

Use \(n\ge2\). For the fixed slot take just the slice
\(j=0,\ n_0=n\). For joint acquisition use
\[
       0\le j\le k_0=\lfloor n/2\rfloor,\qquad n_j=n-2j .
\]
Thus \(z,t\) have weighted degree one and the slot \(i\)
has weighted degree two. Include each relation
\[
            z^a t^c i^j Q=0,\qquad a+c\le n_j-2 .
\]
Put every monomial \(z^a t^c i^j\) through weighted
degree \(n\) in its own column over \(R\). Fix the
constant monomial to one and move its contribution
to the right-hand side. In particular the constant
coefficient of \(Q\) is retained in every shifted
equation. In the joint system each pure \(i^j,\ j\ge1\),
is a **single ordinary integer** column. Its products
with nonconstant \(z,t\) monomials are full real pairs.
The box scale is \(L^{a+c}J^j\) for each scalar coordinate.
Denote the diagonal matrix of those scales by \(S\).

Let \(M\) be the integer coefficient matrix, with two
scalar output rows per multiplier. Write
\[
             r_j=n_j(n_j-1)/2,\qquad r=\sum_j r_j .
\]
The matrix has rank \(2r\). Indeed select for each
multiplier the two scalar columns belonging to its
product with \(z^2\). Order by descending ordinary
degree in \(z,t\), and within a degree by slice and
descending \(z\) exponent. Terms involving \(i\)
alone in (1) lower the ordinary degree relative to
the pivot. The selected square submatrix is block
triangular with multiplication by \(A\) on each
diagonal block. Its absolute determinant is
\(\mathcal N(A)^r\). All selected columns have
positive ordinary degree, so no pure integer
restriction affects this argument.

The index \(g=[\mathbb Z^{2r}:M\mathbb Z^{\#\mathrm{columns}}]\)
satisfies
\[
                             1\le g\le\mathcal N(\mathfrak h)^r. \tag{6}
\]
To verify the upper, first restrict the input columns
to ordinary degree at least two. They are full \(R\)
entries. For each prime ideal separately, the block
from shifts of a given ordinary degree \(d_0\) and
slice to columns of degree \(d_0+2\) is the coefficient
matrix of multiplication by \(Q_2\) on homogeneous
forms. Divide this block by the local content. Over
the residue field a nonzero polynomial times a nonzero
polynomial is nonzero. Hence the block has a maximal
minor of valuation \((d_0+1)\nu_{\mathfrak p}\mathfrak h\)
before division. Choose such columns in each block.
All other terms of (1) go to strictly lower ordinary
degrees, giving a full minor of valuation
\(r\nu_{\mathfrak p}\mathfrak h\). Over the local
discrete valuation ring this bounds the length of the
image cokernel by that valuation. Taking norms gives
the asserted index bound for the restricted columns,
and adding the other columns can only lower the index.
This step allows the useful local pivot to differ from
the archimedean pivot.

### Explicit two-sided covolume

For the integer kernel in normalized coordinates
\(\mathcal L=S^{-1}\ker_{\mathbb Z}M\), in its real span,
\[
        \operatorname{covol}(\mathcal L)
              =\frac{\sqrt{\det(MS^2 M^\top)}}{g\det S}.       \tag{7}
\]
Indeed the full scaled integer lattice has covolume
\(1/\det S\). Projecting it orthogonally off the kernel
gives the quotient lattice. On the orthogonal complement
the linear map \(MS\) multiplies volumes by the numerator
in (7), and its image has index \(g\).

For a multiplier of ordinary degree \(d_0\) and slice
\(j\), put \(W=L^{d_0+2}J^j\). Write
\(\Pi=\prod_{\rm multipliers}W^2\). By Cauchy–Binet,
the pivot minor and (4) give
\[
       \sqrt{\det(MS^2M^\top)}\ge
                \mathcal N(A)^r\Pi>2^{-1241r}m^{2r}\Pi .
\]
For the upper, there are at most seven terms per real
equation and at most fourteen entries per scalar row.
The matrix of multiplication by a real coefficient has
largest entry at most three times its sup norm. By (2)
each scaled row has length at most \(2^{1910}mW\).
Here the \(i\)-term uses \(J\|G\|_\infty\), even when
its column is a pure integer power. Hadamard gives
the upper \(2^{3820r}m^{2r}\Pi\). With (5)–(7),
\[
  \boxed{\displaystyle
   2^{-4000r}\frac{m^{2r}\Pi}{\det S}
   <\operatorname{covol}(\mathcal L)<
   2^{4000r}\frac{m^{2r}\Pi}{\det S}.}                         \tag{8}
\]
The calculation uses the homogeneous kernel of differences.
Existence of an integer particular solution to the
inhomogeneous equations is a separate test.

## The fixed-slot and joint thresholds

In a slice of width \(N=n_j\), the difference of the
unscaled degree sums for the \(L\) powers, per real
entry, is
\[
    \sum_{a=1}^{N}a(a+1)-
          \sum_{a=0}^{N-2}(a+1)(a+2)=N(N+1).
\]
For the \(J\) powers, the slice has
\((N+1)(N+2)/2-r_j=2N+1\) excess real entries before
the constant and pure-slot adjustments. Replacing each
positive pure power by one integer instead of a pair
subtracts \(1/2\) in this half-logarithm. The constant
has zero log weight. Consequently (8) becomes
\[
 \left|\frac12\log_2\operatorname{covol}(\mathcal L)
        -\left(r l-P\sum_j n_j(n_j+1)
              -(s+1)\sum_{j\ge1} j(2n_j+\tfrac12)\right)\right|
                       <2000r.                               \tag{9}
\]
At a fixed slot the kernel has integer rank \(4n\).
Using all slices gives rank \(4\sum_j n_j+k_0\).
The following nominal cutoffs set the center of (9)
to zero. The displayed joint cutoff includes all
\(i\)-power terms. The fixed cutoff is always
\(2(n+1)P/(n-1)\).

| \(n\) | Fixed cutoff \(l\) | Joint real rows \(r\) | Joint integer kernel rank | Joint cutoff \(l\) |
|---:|---:|---:|---:|---:|
| 2 | \(6P\) | 1 | 9 | \(6P+(s+1)/2\) |
| 3 | \(4P\) | 3 | 17 | \((14P+5(s+1)/2)/3\) |
| 4 | \(10P/3\) | 7 | 26 | \((26P+11(s+1)/2)/7\) |
| 5 | \(3P\) | 13 | 38 | \((44P+23(s+1)/2)/13\) |
| 6 | \(14P/5\) | 22 | 51 | \((68P+19(s+1))/22\) |

At the [doubled gap](quadratic_line_radius_strip_singular_grid_cmspinoddeisonetrace.md)
\(l=49858882,\ P=8457500\), one has \(l-6P=-886118\).
For the cubic lift \(l-4P=16028882\), and
\(l-(14P+5(s+1)/2)/3>10390527\) at \(s\le24\).
These signs are resolved even with the error in (9).
Both nominal coefficients of \(P\) tend to two as
\(n\) increases. The dimension and the cost of reduction
also increase. This limit is for the displayed relaxation.

### Subspaces and interpretation

For a fixed slot, impose zero on all differences below
degree \(h,\ 1\le h\le n\). Only shifts with top degree
at least \(h\) survive. The same pivot and local-content
proof applies to these columns. The real nullity is
\(2(n-h+1)\), the real row count is
\((n-h+1)(n+h-2)/2\), and the \(P\) coefficient in the
half-log is \((n-h+1)(n+h)\). Their nominal ratio
\(2(n+h)/(n+h-2)\) is largest at \(h=1\).
In particular the pure top-degree block has two free
real entries, but such vectors alone leave the linear
coordinates unchanged for \(n\ge2\).

The fixed-slot kernel is an \(R\)-module, so a vector
moving linear coordinates has a companion under
multiplication by \(\sqrt2\) at a constant factor in
length. If a checked short-vector span projects to one
line over \(F\), substituting that line into (1) gives
one quadratic over \(F\) and at most two candidates,
since the relative norm of a nonzero direction is nonzero.
In the joint model, ordinary integer slot powers
restrict that module action. A rank test must include
the actual slot dependence, as in the
[plane calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeisplane.md).

Large covolume alone supplies neither a bound on short
linear projections nor a probability of recovery. For
a simple warning, the two-dimensional lattice with
basis \((2^{-a},0),(0,2^{2a})\) has covolume \(2^a\)
and a vector of length \(2^{-a}\). Conversely small
covolume may arise from directions changing only the
relaxed products. Apply an exact reduced-basis test
in the weighted norm and validate recovered coordinates
against (1) and the original shell. Charge integer
elimination, reduction, every reached prefix and any
remaining per-slot work inside the existing acquisition
budget. The algebra entails no new prime-count or
wall-time estimate.
