# Can the horizontal modular root share a short relation?

## Protocol · 2026-12-20

Use the widest [draw](prime_norm_window_wheel_extension.md)
and the exact quadratic and cubic precisions in the
[vertical-word test](prime_norm_window_wheel_multijump.md).
Allow both leading coefficients of the highest spatial
pair to be arbitrary rational polynomials of total
degree at most 128 in the vertical word and its actual
modular horizontal root. Allow arbitrary lower
coefficients and word-specific integral representatives.
Test domains selected after seeing all inputs.

Predict no nonzero shared row on a fraction \(2^{-256}\)
of the words, even disconnected. Split the modular graph
at the square root of the modulus. Force affine dependence
on long lines of three directions, then use two different
base classes to control denominators. Verify the exact
two-adic change of the slope and the geometric bounds
separately. Reject on a failure of any required inequality.

As a positive alternative, test fixed leading pairs on
large scattered domains. Try one short planar lattice
vector for each class of the vertical word at a much
smaller power of two. Predict a top-weight cost below
one tenth, an integral completion before imposing lower
coefficient sizes, and an explicit class count within
32 bits of a necessary bound for constant leading pairs.
Charge every class, the modular roots used, and all
remaining work. Check a lower-term obstruction directly
on a small example before extrapolating.

Use dyadic grids of 4, 8 and 12 bits with
\(9t=-2\bmod S\), both spatial degrees and the linear
control. Check all words, adjacent and dyadic shifts,
the affine lifting law, Gauss directions and the parity
of their vertical components. Include singular and
nonprimitive choices. Compare small constant covers with
direct slope congruences and look for a false extension
to a neighboring class. Test exact margins at both
physical cutoffs. Use one low-priority M4 thread and
small integers, no production draws, training, predictive
holdouts, GPU or cloud.

### Lower-term control before replay

For degree two take \(S=4096,\ H=96,\ C=1024\).
Build the integral top pair using powers of the original
linear digit and choose one representative by solving
the two-by-two leading system modulo \(S^2\). Enumerate
all linear corrections that could have weighted norm
below one. Look for a case whose top alone costs below
one tenth yet for which even the linear terms preclude
strict smallness. Keep the exact witness and test the
leading system with both signs. Include the linear
correction lattice for all integral representatives.

### Independent witness check after the first replay

The truncated linear search rejected 286 of 672 top
weights below one tenth. At its first rejection,
\((j,x,t,\alpha,\beta)=(769,21,910,-128,0)\), use the
unscaled vertical variable instead. Construct the top
and linear coefficients independently, then minimize
over all 4,096 paired correction classes. Check the
global minimum and the absolute smallness threshold.

## Result

At the quadratic and cubic cutoffs a nonzero shared
short row with leading pair of total degree at most 128
in the word **and** its modular horizontal root covers
less than \(2^{-256}\) of all words. The input set can
be chosen after seeing the start. The proof needs only
one fixed rank.

A constructive partial alternative shares a constant
cubic top pair over **\(2^{78163115}\) words** per class.
It also gives an integral representative. Its
\(2^{19540661}\) classes are within a factor \(2^{29}\)
of a necessary count for constant cubic top pairs.
The remaining coefficients can still be too large.
In the miniature quadratic replay, linear terms alone
excluded 286 of 672 pairs costing less than one tenth
at the top degree.

### Fixed-rank constraints

Use \(r=166096404,\ T=2^r,\ S=2^s,\ H=T/(8S)\)
at either \((p,s)=(2,102213180),(3,97703776)\).
Let \(t\) be any physical level. At \(0\le j<S\)
write \(x_j\) for the unique horizontal root in
\([0,S)\) with \(F(x_j,j)=t\bmod S\), where
\(F(x,z)=2x^2+x+9z^2-2z\). Set
\[
 x=x_j+Su,\qquad z=j+Sv,\qquad V=9v,\qquad
 \ell=9(4x_j+1),\quad B=18j-2,\quad
 c=9(t-F(x_j,j))/S.
\]
The exact conic is
\(S(18u^2+V^2)+\ell u+BV-c=0\).
Keep the [integral representative and strict norm
conditions](prime_norm_window_wheel_multijump.md).
Thus a normal form of degree at most \(p\) has
\(V\)-degree at most one and weighted one-norm below
one for weights \(H,9H\). It agrees modulo the conic
with a polynomial integral in \(u,v\), which may
differ across the entire domain.

Let \(k\ge1\) be the maximum actual spatial degree
on the domain. The terms of that degree are
\(a u^k+b u^{k-1}V\). Assume \(a,b\) are rational
polynomials of total degree at most 128 in \(x_j,j\),
including any zero specializations. Lower terms may
depend arbitrarily on the word. Spatially constant
normal forms are integers, hence zero when strict.
With \(\omega^2=-18\), put
\[
   A_k+B_k\omega=(\ell+B\omega)^k,\qquad
   R_k(j)=B_k/A_k\bmod S,\qquad
   \lambda=1+v_2(k).
\]
Here \(A_k\) is odd. The local bases in the
[leading-pair proof](prime_norm_window_wheel_multijump.md)
give two polynomials \(P=9^k S^k a,\ Q=9^k S^k b\)
that satisfy (1) at all covered words.
\[
 P,Q\in\mathbb Z,\qquad Q=R_k P\bmod S,\qquad
 |P|,|Q|< E=2^{p(2s-r+7)}\le 2^{s-9770311}.         \tag{1}
\]

### The root graph and its tangents

The horizontal difference quotient is odd, so
\(x_j-x_{j'}\) is divisible by \(2^{v_2(j-j')}\).
Consequently \(B'\ell-B\ell'\) has valuation exactly
\(1+v_2(j-j')\). The term from \(B'-B\) has this
valuation and the term from \(\ell'-\ell\) has at
least two more factors of two. The product
\((\ell'+B'\omega)(\ell-B\omega)\) has odd real
part and this coefficient of \(\omega\). Raising it
to power \(k=1,2,3\) increases the valuation of that
coefficient by \(v_2(k)\), by direct expansion.
Dividing by the odd real denominators yields
\[
 v_2(R_k(j)-R_k(j'))=\lambda+v_2(j-j')              \tag{2}
\]
with both sides capped at \(s\).

Write \(D=\sqrt S,\ J=\sqrt D\), both integers.
Partition the graph by \(a_0=j\bmod D\). For
\(x_0=x_{a_0}\bmod D\), all \(D\) points in that part
are
\[
  j=a_0+D y,\quad x_j=x_0+D w,\quad 0\le w,y<D,
  \qquad w=\tau+\sigma y\bmod D,
\]
\[
  \sigma=-(18a_0-2)/(4x_0+1),\qquad
  \tau=\frac{t-F(x_0,a_0)}D(4x_0+1)^{-1}\pmod D.
\]
The quadratic terms in \(D\) disappear modulo \(S\).
Along any line of this lattice with direction
\(e=(e_x,e_y)\) and odd \(e_y\), (2) and expansion of
the odd denominator give
\[
    R_k(j_0+D e_y z)=r_0+D r_1 z\bmod S,\qquad
    v_2(r_1)=\lambda.                              \tag{3}
\]
One can use the modular line outside the real box
for this identity. The measured clipping conditions
are imposed on the actual points.

### Three well-populated directions

Suppose at least \(S2^{-256}\) words are covered.
The direction lattice has determinant \(D\). As
\(\sigma=-9R_1\bmod D\), (2) shows each even slope
occurs exactly twice. Fewer than \(12D2^{-512}\)
base classes have shortest Euclidean length below
\(U=J2^{-256}\). Indeed for each nonzero \(|y|\le U\)
let \(d=\gcd(y,D)\). Only multiples of \(d\) occur
as the corresponding first coordinate in \([-U,U]\).
There are at most \(3U/d\) choices and each equation
has at most \(2d\) base classes. A horizontal vector
in this box is zero.

After removing those classes and those with fewer than
\(D2^{-258}\) covered words, at least \(D2^{-257}\)
classes remain. Select two with distinct residues
modulo \(2^{260}\). In each, Gauss reduction gives a
basis with both lengths at most \(2D/U=2^{257}J\).
Write it \(e,f\) with \(e_y\) odd. If \(f_y\) is even
take \(e,e+f,e-f\). For odd \(f_y\) take \(e,f,e+2f\).
These are three different primitive lattice directions
with odd vertical coordinate and lengths at most
\(2^{259}J\). The first two are a basis.

For each direction the square intersects at most
\(2^{261}J\) lines of the coset. The determinant
against the direction changes by multiples of \(D\)
and ranges over less than \(2D\|e\|_\infty\).
Each line has integer parameter length at most
\(2^{258}J\) by the shortest length. Lines with
fewer than \(M=J2^{-522}\) covered points together
contain at most \(D2^{-261}\) covered points.
More than 128 lines in each direction therefore
have at least \(M\) covered points.

### Interpolation on a single long line

Restrict \(P,Q\) to the integer parameter \(z\) and
let \(d\) be their maximum degree on the line. When
\(d\ge1\), choose \(d+2\) covered nodes within an
interval of length \(2^{800}\). This is possible by
partitioning the line into intervals of that size,
using its length and the lower count \(M\).
The valuations of the coefficients of \(P,Q\) are
at least \(-800d\) by interpolation on \(d+1\)
of these nodes. By (1) and (3), all coefficients of
\[
             Q-(r_0+D r_1z)P
\]
have valuation at least \(s-800(d+1)\). Compare the
coefficients at degrees \(d+1,d\) in that order.
The first gives the bound for \(P_d\), the second
uses it and the estimate for \(P_{d-1}\) to give
the bound for \(Q_d\). Both have valuation at least
\(s/2-\lambda-800(d+1)\).

Their ordinary denominators divide a Vandermonde
determinant bounded by \(2^{800\binom{d+1}{2}}\).
A nonzero leading coefficient thus has absolute
value at least
\[
     2^{s/2-2-800(d+1)-800\binom{d+1}{2}}.
\]
Instead using \(d+1\) covered points spaced at least
\(M/256\) apart gives the real upper bound
\(2^8 E(2^{530}/J)^d\) by interpolation. The lower
bound exceeds the upper at every \(2\le d\le128\),
by at least 9,764,441 bits across the cutoffs.
Thus both polynomials restrict to affine functions.
Their second directional derivatives vanish identically
on more than 128 parallel lines in each direction,
so vanish as polynomials. Three distinct directions
force the entire Hessian to vanish. Both \(P,Q\)
are affine in the original coordinates.

### Removing the affine part

Write \(g\) for either gradient. On a populated line
the coefficient of \(z\) is \(D g\cdot e\). Two far
nodes give
\[
       |g\cdot e|\le 4E/(DM)=2^{524}E/(DJ).
\]
Inverting the first two directions of determinant
\(\pm D\) gives \(|g_i|\le2^{784}E/S\).
Two close nodes with integral values bound the odd
part of the denominator of \(g\cdot e\) by \(2^{800}\).
Inverting that same basis bounds each odd denominator
by \(2^{1600}\).

For the two-part, the degree-one interpolation above
gives \(v_2(g\cdot e)\ge-1602\), also true for zero
coefficients. Choose one odd-vertical direction in each
of the two base classes. Their determinant has valuation
at most 260, since modulo \(D\) it is the difference
of slopes times an odd product. This uses the separation
of the base classes and (2) for \(k=1\). Inverting
these two vectors gives \(v_2(g_i)\ge-1862\).
Hence any nonzero \(g_i\) would be at least
\(2^{-3462}\) in magnitude, contradicting its real
bound. Both gradients vanish.

Finally the two base classes give two covered points
whose slopes differ at valuation at most 261 by (2).
The constant \(P\) is divisible by \(2^{s-261}\)
and must be zero by (1). That also forces \(Q=0\),
contradicting the definition of the leading degree.
This proves the density obstruction.

### Sharing a constant top pair constructively

Now use \(k=p\) at the corresponding cutoff. Set
\[
    g=s-k(2s-r+3),\qquad b=2g+16,\qquad C=2^b.
\]
For each residue of \(j\) modulo \(2^{b-\lambda}\)
one modular root to precision \(b\) supplies the same
\(R_k\bmod C\) for its entire class by (2). Gauss
reduce the plane \(v=R_k u\bmod C\). A shortest
nonzero \((u,v)\) has length at most \(\sqrt{2C}\).
Take
\[
       (\alpha,\beta)=(S/C)(u,v),\qquad
       (a,b_{\rm top})=(\alpha,\beta)/S^k .
\]
Then \(\beta=R_k\alpha\bmod S\), and the weighted
top norm is bounded by
\[
      (|\alpha|+9|\beta|)H^k/S^k
      \le\sqrt{164}\,2^{-8}<.1.
\]
The [intact triangular rows](prime_norm_window_liftfamilies.md)
have leading columns \((1,w)/S^k,(0,S)/S^k\)
with \(w=R_k\bmod S\). The integer combination
\(\alpha,(\beta-w\alpha)/S\) therefore gives an
integral representative for this pair at every word.
The resulting lower coefficients can vary by word.

For a converse allow even the rational top pairs
arising from arbitrary integral representatives.
At odd primes reduce first in the \(u\) coordinate.
At degree two the leading basis \(v^2,uv\) becomes
\(-2u^2/9,uV/9\). At degree three \(v^3,uv^2\)
becomes \(-2u^2V/81,-2u^3/9\). Thus the integers
\[
   A'=9S^k a,\qquad B'=9^{k-1}S^k b_{\rm top}
\]
are bounded in magnitude by \(9\cdot2^{s-g}\) under
strict smallness. They satisfy
\(B'=9^{k-2}R_k A'\bmod S\). For a nonzero pair set
\(h=s-\min(v_2(A'),v_2(B'))\). After removing the
common power of two, the first entry is odd and the
second even. The reduced pair determines \(R_k\bmod
2^h\). By (2) its domain has fraction at most
\(2^{\lambda-h}\).

There are at most \(324\cdot 2^{2(h-g)}\) reduced
pairs at that \(h\), by the two magnitude bounds
and parities. A union bound over \(h\le2g-13\)
gives fraction at most \(324\cdot 2^{\lambda-12}<1/2\).
On the remaining words any constant pair covers
fraction at most \(2^{\lambda-2g+12}\). This proves
the lower count for a cover by nonzero constant
pairs of the specified degree.

| Degree | Log base two of constructed class count | Free bits per class | Log base two of required count exceeds |
| ---: | ---: | ---: | ---: |
| 2 | 51,106,538 | 51,106,642 | 51,106,509 |
| 3 | 19,540,661 | 78,163,115 | 19,540,632 |

### Checking that the lower terms matter

In the degree-two replay set
\((S,H,j,x_j,t)=(4096,96,769,21,910)\). The
construction at \(C=1024\) gives \((\alpha,\beta)
=(-128,0)\) with top weight **.0703125**.
To check every completion, write \(q=(\ell u+BV-c)/S\).
Take the normal forms of \(q^2,Vq\), integral on the
conic. On multiplying leading coefficients by \(S^2\)
their matrix has columns
\[
    (\ell^2-18B^2,2\ell B),\qquad (-18SB,S\ell).
\]
Solve modulo \(S^2\) for the desired pair and subtract
integer top monomials. This gives one reference normal
form. Differences between all completions have degree
at most one. In \(u,v\) coordinates their linear
coefficients are \((m,n)/S\), with integers
\(n=B(4x_j+1)^{-1}m\bmod S\), by the same local
bases at degree one. Each such correction is available
by the linear digit and integral monomials.

The search over \(m\) first tries all corrections where
the horizontal linear term by itself could be below
one. At each choose the nearest allowed vertical term.
For the specified example a separate unscaled calculation
uses \(q'=((4x_j+1)u+Bv-c/9)/S\) and the two forms
\(9(q')^2,9v q'\). Full searches in both coordinates
over all 4,096 correction residues agree on minimum
linear weight
\[
        107190681600/68719476736=1.5598297119140625 .
\]
The first clipped search reported a larger value since
it had already discarded every horizontal weight above
one. Both searches rule out a strict short completion
before including its constant term.

### Cost and scope

For the cubic construction even a single rank needs
\(2^{19540661}\) class reductions and root inputs
at 19,540,662 bits of precision in the explicit loop.
The low target can be shared across all ranks and
starts. Completing and checking the remaining coefficients
still requires an algorithm. Even the more general
degree-128 polynomial collection needs more than
\(2^{256}\) rows to cover the low words of one rank.
At \(10^{18}\) fully processed rows per second this
last count alone exceeds \(2^{171}\) years before
the [50% schedule](prime_norm_window_wheel_sitecost.md)
charges preparation, the primary proof, independent
replay and execution risk. There is no end-to-end
saving on this route. The next test is whether the
linear correction test itself can be summed over
the scattered words using its exact residual carries.
The density argument leaves open computations on an
implicit collection or a direct rank statistic.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_window_wheel_rootshare.py
~~~

The [replay](prime_norm_window_wheel_rootshare.py)
checked 4,368 root words, 153,792 slope changes,
4,032 line evaluations and 8,736 top matches in 819
classes. Dropping the carry lost 4,284 roots.
Replacing a direction by its double changed the
expected valuation in 252 cases. The wrong sign
failed 736 classes and extending to a neighboring
word failed 817. The three offline M4 runs used
.50 CPU seconds, 1.01 summed wall seconds and
17,956,864 bytes peak RSS. These are arithmetic
checks on small grids. Independent proof review
and production timing remain open.
