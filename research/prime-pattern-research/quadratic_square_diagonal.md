# Square radii and the missing quaternion factors

## Protocol · 2026-12-18

Use the [square fallback protocol](quadratic_dyadic_choice.md) and
the [small Gram conventions](quadratic_small_gram.md). At
\(T=8,16,32,64\) take \(S=T/2\), \(C=S\) or \(3S/4\) and
\(A=C^2-1\). Require \(2T\mid A+1\). The second ratio needs
\(64\mid S\), so record the four skips and add its first
eligible size, \(T=128\), before measurements.

Enumerate the reduced hyperplane cosets independently of the
four-square oracle. Require exact division in both directions of
the diagonal map and both orders of the odd norm factorization.
Reconstruct the complete signed label distribution, including zero
and collisions, with the coordinate content and the content of the
resulting pair. Check every recovered four-square point against
direct enumeration. As a negative control evaluate the very same
determinant on the rational norm coordinate before factor recovery.
Compare both possible magnitudes as an unordered pair so that a
sign or unit convention alone cannot cause a failure. One mismatch
rejects the pointwise replacement. Test the dependence on a fixed
number of quadratic branches separately. No prime labels or
large candidate tests enter this experiment.

## The rational norm coordinate

Write \(H(v,r)=\left(\begin{smallmatrix}v&r\\\bar r&-v\end{smallmatrix}\right)\)
for a real scalar and a Hamilton quaternion. Use the rows \(P,Q\)
and five-vectors \(V,Z,L,U\) from the [Gram inverse](quadratic_small_gram.md).
Put \(M_1=S/\gcd(S,b)\), \(c=b/\gcd(S,b)\), \(b=(S^2-C^2)/(2S)\).
For a square radius,
\[
 K=|L|,\quad C=SK/M_1,\quad L=M_1Z+cV,\quad
 U=(M_1-2c)V+L,\quad |U|^2=K^2A,\quad U\cdot L=0.
\]
At \(C=S\) use \(M_1=K=1,\ c=0,\ L=(1,0,0,0,0)\),
so \(V=(-1,r_V),\ U=(0,r_V)\). At \(C=3S/4\) the constants
are \(M_1=32,\ c=7,\ K=24\). The coset becomes
\[
 U\equiv18\cdot7^{-1}(L-32e_0)+L \pmod {1152},
\]
using the inverse modulo 64. Take positive odd \(L_0\), and take
the four remaining entries positive with the twice-odd coordinate
first. The unit permutations act transitively on its position,
the unit signs allow every even sign change and the quarter-turn
reverses their sign product. This gives exactly 800 directions by
direct counting. At the boundary impose the same quaternion
normalization on \(r_V\) itself.

For \(L=(l_0,\ell)\), set
\[
 B=\begin{pmatrix}K+l_0&-\ell\\ \bar\ell&K+l_0\end{pmatrix},
 \qquad h=2K(K+l_0),\quad \kappa=hM_1/K.
\]
Then \(B^*B=hI\) and \(H(L)B=B\,\mathrm{diag}(K,-K)\).
The orthogonality of \(U,L\) makes the diagonal of \(B^*H(U)B\)
zero. This gives an invertible rational map
\[
 x=\frac{(B^*H(U)B)_{12}}{hK},\qquad
 H(U)=\frac K h B\begin{pmatrix}0&x\\\bar x&0\end{pmatrix}B^*,
 \qquad Nx=A .
\]
Here \(N\) denotes squared length. To recover the signed labels
from \(x\), invert to \(U\), hence to \(V\) and \(Z\). Factor the
quaternion part of \(V\) and its negative in the two complementary
norm orders \(S+V_0,S-V_0\), as in the Gram inverse. They are
coprime odd numbers since \(V_0\) is odd and their sum is dyadic.
This gives \(P,Q\) up to independent left units.

## Both orders of the neighboring factors

Put \((a,b_1)=PB,\ (f,d)=QB,\ r=C-1,\ s=C+1\). From
\(P^*P=SI+H(V)\), \(Q^*Q=SI-H(V)\) and \(V\cdot L=-M_1\),
\[
 Na=Nd=\kappa r,\quad Nb_1=Nf=\kappa s,\qquad
 \kappa x=\bar a b_1=-\bar f d .
\]
Also \(QH(V)P^*=0\) and \(2M_1\lambda=-QH(L)P^*\).
Consequently
\[
             \kappa\lambda=-f\bar a=d\bar b_1.
\]
In the integer Hamilton order factor
\(\lambda=-q\bar p=q'\bar p'\), with \(Np=Nq'=r\) and
\(Nq=Np'=s\). Existence and uniqueness up to right units
on each pair follow from the
[coprime norm count](quadratic_fraction.md), including imprimitive
elements. Because \(\lambda a=-rf\), the invertibility of \(q\)
modulo \(r\) implies \(\bar p a\equiv0\bmod r\).
The other order gives \(\bar p'b_1\equiv0\bmod s\).
Thus for integral \(\delta,\delta'\) of norm \(\kappa\)
\[
 a=p\delta,\quad f=q\delta,\quad b_1=p'\delta',\quad d=q'\delta',
 \qquad x=\bar\delta w\delta'/\kappa,\qquad
 w=\bar p p'=-\bar q q'.
\]
The rotations are bounded at each fixed ratio. At the boundary
\(B=2I,\ \kappa=4\), so \(x=w\) for compatible units.
At \(9/16\), \(\kappa=64(24+l_0)\le3008\).
For a given twist one can invert \(w=\delta x\bar\delta'/\kappa\),
factor \(w,-w\) in the two orders, and recover \(P,Q\) by right
multiplication of the diagonal rows by \(B^*/h\). The replay
checks these exact divisions using twists derived from the
independent \(V\) inverse. A search starting from a trial twist
would need to check integrality and the original coset as well.

Coordinate content splits multiplicatively in each coprime norm
product. At an odd prime power the factor of coprime norm is
invertible, so every common coordinate divisor belongs to the
other factor. We also record the content of the resulting integer
pair. For \(\lambda j\bar\lambda=2I i+X_0 j+2J k\),
the four formal labels are \(z=eI+fJ\) with independent signs
\(e,f\in\{-1,1\}\). Use \(Y_0=(eI-fJ)/2\), giving
\(X_0^2+8Y_0^2+2z^2=A^2\). Each sign choice carries weight
16 under the [unit and quarter-turn action](quadratic_small_gram.md),
including repeats at zero. The direct oracle uses the scalar
formula \(D(a,b,c,d)=a(b-d)+c(b+d)\) on four squares.

## A limit on quadratic recovery

For a fixed square dyadic ratio, a bounded number of real
quadratic formulas in \(U\) cannot give a correct signed value
on every reduced point along an unbounded sequence of dyadic
sizes. This includes affine terms, arbitrary choices between
the formulas and coefficients depending on the size. The result
concerns pointwise recovery. At the boundary, simply summing
over all \(x\) of norm \(A\) reproduces the original four-square
problem by reindexing.

Indeed \(x=\bar\delta w\delta'/\kappa\) gives only finitely many
linear changes for fixed ratio, including the two unit choices,
column swap and quarter-turn. The signed values on the output
are among \(\pm I\pm J\). It suffices to produce pairs
\((w,\lambda)/\sqrt A\) from the opposite factorizations with a
limiting distribution of full support on two independent unit
three-spheres. The following argument uses the classical ternary
theta estimates. Its threshold in \(C\) is ineffective.

### A family of integral factorizations

Take distinct auxiliary primes \(l\equiv b_0\equiv1\bmod8\). Choose
integer quaternions \(\pi,\beta\) of norm \(l\) and \(\rho,\gamma\)
of norm \(b_0\). For this construction set
\[
 d_0=1+i,\quad h_0=\pi d_0\bar\rho,\quad t=b_0-l,\quad
 k_0=h_0/b_0,\quad \eta=\beta\bar\pi/l,\quad
 \theta=\rho\bar\gamma/b_0 .
\]
Choose \(p\) of norm \(r\) with \(\langle p,h_0\rangle=t\).
Define
\[
 \begin{split}
 p'&=(p+k_0)\theta=(p\rho+\pi d_0)\bar\gamma/b_0,\\
 q&=\eta(p-(b_0/l)k_0)=\beta(\bar\pi p-d_0\bar\rho)/l,\\
 q'&=-\eta(p+(1-b_0/l)k_0)\theta .
 \end{split}
\]
If \(p',q\) are integral then so is \(q'\), by the two expressions
\(-q\theta-\beta d_0\bar\gamma/b_0\) and
\(-\eta p'+\beta d_0\bar\gamma/l\) with coprime denominators.
Now \(2\langle p,k_0\rangle=2-Nk_0\) gives
\(Np'=Nq=s,\ Nq'=r,\ -q\bar p=q'\bar p'\) by expansion.
For fixed auxiliary primes and growing \(C\),
\[
                w/\sqrt A\longrightarrow\theta,\qquad
                \lambda/\sqrt A\longrightarrow-\eta .
\]

At \(l\) work in the split matrix order
\(M_2(\mathbb Z_l)\). Modulo \(l\) the matrix
\(\bar\pi p(d_0\bar\rho)^{-1}\) must have trace \(t/b_0=1\bmod l\)
and image \(\operatorname{im}\bar\pi\). Choose the rank-one
projection with this image and kernel \(\ker\beta\).
It gives \(q\) integral unless the two specified lines coincide,
the eight excluded choices with \(\beta\bar\pi=0\bmod l\).
At \(b_0\) use the projection
\(-(\pi d_0)^{-1}p\rho\) of trace \(-t/l=1\bmod b_0\), kernel
\(\ker\rho\) and image \(\operatorname{im}\bar\gamma\).
This gives integral \(p'\) after excluding the eight choices
with \(\rho\bar\gamma=0\bmod b_0\). In either case the projection
prescribes one nonzero row or column of \(p\) in suitable bases.
The free row or column sets the determinant to \(r\) and has a
nonzero determinant derivative. The trace condition involves
only the prescribed row or column and has nonzero derivative
there. The two equations therefore lift simultaneously.

At two take \(p=\pi v\bar\rho\) with
\(v=(1,t/(lb_0)-1,y,2)\). The required square
\(y^2=r/(lb_0)-5-(t/(lb_0)-1)^2\) is \(1\bmod8\).
These local choices suffice for an integral solution for all
sufficiently large \(C=0\bmod8\), as follows.

### The ternary estimate and the varying square factors

Write \(z=\bar h_0p-t\) as a pure quaternion. The equation is
\[
  |z|^2/2=n_0=lb_0 r-t^2/2,\qquad p=h_0(t+z)/(2lb_0).
\]
Fix \(z\) in the residue class of the local solutions modulo
\(D_0=2l^2b_0^2\), sufficient for integrality and the chosen
residues of \(p\). Only finitely many classes occur at fixed
auxiliary primes. At other odd primes the unimodular ternary
form represents every value primitively, by isotropy and lifting.
The index \(n_0\) is seven modulo eight and prime to \(2lb_0\).

Use the lattice-coset theta decomposition of Kane and Kim,
*Theta series of ternary quadratic lattice cosets*. The even
lattice \(D_0\mathbb Z^3\) with quadratic form \(|z|^2/2\)
has level \(2D_0^2\), and the chosen shift has integral value.
The genus contribution is
\(\gg_{D_0,\epsilon} n_0^{1/2-\epsilon}\).
Indeed the bad-prime densities are bounded below by the lifted
solutions. At two one may fix the solution modulo four and vary
an odd coordinate by \(4x\). At good primes \(p_0\nmid n_0\)
the density is \(1+(-2n_0/p_0)/p_0\), and at good divisors of
\(n_0\) the primitive density alone is \(1-p_0^{-2}\).
The lower bound follows from Siegel's bound on the quadratic
\(L\)-value, allowing \(n_0^{-\epsilon}\) for omitted Euler
factors with a rescaled \(\epsilon\).

The unary theta terms vanish. Their square classes are supported
on primes of the level and \(n_0\) is a nonsquare prime to it.
For the remaining weight \(3/2\) cusp space use a fixed basis of
eigenforms at the good primes, separating characters first.
Write \(n_0=d f^2\) with \(d\) squarefree. Duke's squarefree
coefficient bound gives \(a(d)\ll d^{13/28+\epsilon}\).
The good-prime Shimura recurrence and Deligne's bound on the
cuspidal weight-two lift give
\(\lvert a(df^2)\rvert\ll\lvert a(d)\rvert f^{1/2+\epsilon}\).
Thus the error is \(O_{D_0,\epsilon}(n_0^{13/28+\epsilon})\),
even for large square parts. The genus term wins. The argument
needs no squarefreeness assumption on \(C-1\).

### Why a bounded list fails

Let the two auxiliary primes tend to infinity, fixing one
\(\pi,\rho\) per pair. For every pair take all allowed
\(\beta,\gamma\) independently. The norm-prime four-square
shells divided by their radii tend to Haar measure on the unit
three-sphere. Indeed a spherical harmonic of degree \(j>0\)
gives a weight \(j+2\) cusp theta series. Deligne bounds its
normalized prime average by \(O_j(p^{-1/2})\) for each fixed
harmonic. Rotations and removing eight points preserve the limit.
For each prime pair take \(C\) from the asserted unbounded
sequence large enough for all finitely many local choices and
the two displayed limits. The resulting sample tends to product
Haar measure.

On the two unit spheres write each proposed equation as a
quadratic in the first point minus a scalar times one of the
four label forms on the second. Include all finite twists and
signs in the list. Restrict these functions to the spheres,
normalize in that finite-dimensional space and extract a
convergent subsequence for each equation. The original functions
are nonzero because the second label varies. Each limit has
unit norm. Their product would vanish on the limiting support
by uniform convergence, contradicting the fact that the zero
set of each nonzero real analytic function has measure zero.
This leaves open formula counts growing with the size, Boolean
tests on selected residues, and identities for sums over a shell.

## Replay and cost

Run [quadratic_square_diagonal.py](quadratic_square_diagonal.py)
with the [one-core command](quadratic_prefix.md).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_square_diagonal.py
~~~

| \(T\) | \(C\) | \(A\) | Reduced points | Signed bins | Joint content bins | Wrong magnitude pairs |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 4 | 15 | 3 | 9 | 9 | 0 |
| 16 | 8 | 63 | 13 | 32 | 36 | 12 |
| 32 | 16 | 255 | 54 | 107 | 116 | 52 |
| 64 | 32 | 1,023 | 192 | 382 | 384 | 192 |
| 128 | 48 | 2,303 | 342 | 898 | 910 | 340 |

All 38,656 four-square points agreed, including 448 with
nontrivial coordinate content and 3,072 with nontrivial pair
content. The weighted recovery matched all 1,428 signed and
1,455 joint bins. The 800 pilot directions cost 25,600 coordinate
lifts, of which 342 passed. The four boundary shells supplied
another 262 reduced points. The direct trial implementation used
87,054 potential left factors across the controls. At the pilot,
333 of 342 rational \(x\)'s had nontrivial denominators.
On 596 of all 604 reduced points, applying the determinant to
\(x\) changed the unordered magnitude pair. Already at \(T=16\),
\(x=(2,1,3,7)\) gives \(12,34\), whereas the recovered
\(\lambda=(-2,-3,-1,-7)\) gives \(2,24\).
The final low-priority M4 run used 0.50 CPU seconds, 0.52 wall
seconds and 63,488,000 bytes peak. The earlier pilot was extra.

At the [original projected step costs](quadratic_single.md),
charge two proof paths, 75 reserve days and 1 ms per slot for
\(2^{24}\) slots. This leaves 20,151,610 seconds through selection
or 25,189.5 seconds per direction at \(9/16\). The allowance must
cover acquisition, rejected inputs, factor recovery, orientation
and coefficient extraction. The target \(9/16\) pilot at \(d=1\)
also needs the [4969 adjustment](quadratic_dyadic_choice.md)
before any search. Even after the symmetry quotient there are
\(\sigma(A)/8\ge A/8\) points to price for literal enumeration.
The finite inverse and the asymptotic obstruction supply no
affordable coefficient algorithm or measured search improvement.
