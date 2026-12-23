# Odd residues of the aligned norm product

## Result and scope

Fix a [guarded physical row](prime_scalar_bands.md) and any
[exponent node](prime_norm_tree.md) through level 64. Use the
[signed branches and legal trims](prime_norm_blocks.md). Write
\[
 H=332192840=2k,\quad \ell=2^{21}-1,\quad w=v_2(s),\quad
 L=2^{b-1},\quad R=s/96,\quad R'=R/L=UV,\qquad
 U=2^{w-5}/L,\quad V=s/(3\cdot2^w).
\]
Here \(1\le b\le64\), \(V\) is odd, \(s>2^{H-22}\),
\(\ell s<2^H\), and we use
\[
             111070072\le w\le111070199.                    \tag{1}
\]
The upper cut excludes a single slope event of probability at
most \(2^{-128}+8/J\) under the shared step-seven sampler.
All the following counts are deterministic on (1).

Fixing one residue of the shortened first exponent modulo \(U\)
forces one residue of the second. Call this pair of classes a
fiber. There are \(U\) fibers per node. In all but a fraction
less than \(2^{-508500}\), **every ordered pair of retained unary
coordinates occupies a distinct odd sum residue modulo \(V\)**.
The assertion includes both signed first branches together.
It holds also before trimming the clips. The fraction refers to
the full set of fibers. A separate shell count below bounds the
chance of a genuine point in an exceptional fiber by
\(2^{-508615}\) per accepted read at every slope in (1).

Each such fiber has at least \(2^{110052436}\) occupied product
residues and more than \(2^{111070040}\) nonzero Fourier entries
even after reducing the counts modulo two. These are support
bounds for the full residual convolution. A requested read only
uses one residue per fiber, with its turn weights. The estimates
do not give a lower bound on evaluating those selected entries
collectively.

## The residual sequence and the turn

Use
\[
 e=(x^2-1)/24,\quad f=(y^2-9)/32,\quad r=(A-31)/96,\quad
 c=(r-a)\bmod L,\quad r'=(r-a-c)/L
\]
with \(0\le a,c<L\). Thus \(u=(e-a)/L,\ v=(f-c)/L\)
belong to \([0,\ell R')\) and the match is \(u+v=r'+iR'\).
The full upper guard through \(2\ell-1\) removes every match
with \(i\ge\ell\). The legal inward trims discard only entries
whose original exponent exceeds \((\ell-1)R+r\), preserving
the true count, first moment and second moment.

For \(\xi\in[0,U)\) set \(\eta=(r'-\xi)\bmod U\). Each
quadratic branch \(P(n)=\alpha n^2+\beta n+\gamma\) has
one parameter \(0\le n_0<U\) for its prescribed residue
\(\xi\) or \(\eta\), since its leading coefficient is even
and linear coefficient odd. On the first side
\((\alpha,\beta)=(6L,x_j)\) with \(0\le x_j<12L\), on the
second \((8L,y_0)\) with \(0\le y_0<16L\). Write
\[
 q(z)=\frac{P(n_0+Uz)-P(n_0)}U
     =\lambda z+\alpha U z^2,\qquad
 \lambda=\beta+2\alpha n_0.
\]
For a chosen pair of branches use their respective \(n_0,m_0\).
For all integral \(z,t\), including negative parameters, put
\[
 F=\frac{P_x(n_0)+P_y(m_0)-r'}U+q_x(z)+q_y(t).
\]
The first term is integral. It includes both address carries,
from \(a+c\) and from \(\xi+\eta\). A match requires
\(F=0\bmod V\), and then \(i=F/V\). In particular the constant
can vary between the two first branches.

Modulo \(2^{62}\) each \(q(z)\) is just \(\lambda z\). At
selected pairs recover the turn by multiplying the whole
\(F\) by \(V^{-1}\) modulo \(2^{62}\). This suffices for
\(\binom i2\bmod2^{61}\), and 61 bits suffice for \(i,i^2\)
themselves. The weights therefore repeat at each fixed offset
when the residual parameter advances by \(B=2^{62}h\),
\(h\mid V\). Selection modulo \(V\) still has to be performed.
In fact \(q\) has exact period \(V\) there. A period \(T\)
requires \(V\mid2\alpha UT\) and \(V\mid T(\lambda+\alpha UT)\).
As \(2U\) is a unit and \((\alpha,\lambda)=1\), these imply
\(V\mid T\). The coprimality uses \(3\nmid x_j\) on the first
side. This argument allows repeated prime factors in \(V\).

## Counting exceptional fibers

### A necessary linear relation from any collision

The signed coordinates in a fixed fiber have a common \(x\)
residue modulo \(2^{w-3}\) and a common \(y\) residue modulo
\(2^{w-1}\). Indeed differences of the corresponding squares
are multiples of \(24LU\) and \(32LU\). The sums of two
signed first coordinates, or of two signed second coordinates,
have valuation one since the orientations are \(1\bmod4\)
and \(3\bmod16\), respectively. This covers transitions
between the two first branches. Signed representatives preserve
every positive coordinate once, and opposite signs cannot occur
in the same orientation.

Take one of the two first branches once and for all. The
representatives \(x=x_j+12Ln_0,\ y=y_0+16Lm_0\) satisfy
\[
 4x^2+3y^2=A\bmod 2^w,\qquad
 0\le x<12LU=6M_0,\qquad M_0=2^{w-4}.                     \tag{2}
\]
The congruence follows from \(96LU=3\cdot2^w\).
The map from fibers to this representative \(x\) is injective
as an integer, by the permutation on that branch.

Two different ordered pairs in the fiber at equal odd sum
residue have an actual norm difference \(js\) with
\(|j|<2\ell\) by the two ordinary clips. This includes \(j=0\).
Their signed coordinate differences are
\(2^{w-3}d,\ 2^{w-1}e_0\) for integers \(d,e_0\), not both zero.
Dividing the difference of norms by \(2^w\) gives the linear
terms \(d x+3e_0 y\) and quadratic terms
\(2^{w-4}d^2+3\cdot2^{w-2}e_0^2\), initially using the actual
coordinates of the first pair. We may replace those by (2)
modulo \(M_0\). Thus
\[
 d x+3e_0y=3jV\bmod M_0,\qquad
 |d|,|3e_0|<T=2^{k-w+4},\qquad |3j|<2^{24}.               \tag{3}
\]
The bounds use \(|x|,|y|<2^k\) on the actual clips. The term
in \(d^2\) fixes the modulus used in (3).

### All discriminants, including zero

Let \(2^\nu\) be the common two-part of \(d,3e_0\), using
the nonzero coordinate when the other vanishes. Then
\(2^\nu<T\le\sqrt{M_0}\) by (1). Necessarily \(2^\nu\mid3j\).
Write
\[
 (d,3e_0)=2^\nu(a_1,b_1),\quad M=M_0/2^\nu,\quad
 T_0=T/2^\nu,\quad Z=(3j/2^\nu)V .
\]
At least one of \(a_1,b_1\) is odd, both have magnitude
below \(T_0\), and \(a_1x+b_1y=Z\bmod M\). The identity
\[
 (4b_1x-3a_1y)^2+12(a_1x+b_1y)^2
           =(3a_1^2+4b_1^2)(4x^2+3y^2)
\]
requires a square root modulo \(M\) of
\(\Delta=(3a_1^2+4b_1^2)A-12Z^2\).
For each root the two linear equations have at most 16 solutions
modulo \(M\). Eliminate the variable with odd coefficient in
the first equation. The remaining coefficient is a unit times
\(3a_1^2+4b_1^2\). It is odd if \(a_1\) is odd. Otherwise
\(b_1\) is odd and \(3(a_1/2)^2+b_1^2\) is odd or \(4\bmod8\).
Hence the coefficient has valuation at most four.
Each solution gives at most \(6\cdot2^\nu\) fibers by the
integer range of \(x\) in (2).

For \(M=2^m\) the number of square roots is bounded by
\[
       4\sum_{0\le2t\le m}2^t[2^{2t}\mid\Delta].            \tag{4}
\]
For valuation \(2t<m\) divide out \(2^{2t}\), leaving at
most four odd roots and \(2^t\) lifts per root. Odd valuation
below \(m\) gives none. If \(\Delta=0\bmod M\), the exact
count is \(2^{\lfloor m/2\rfloor}\), also covered by (4).

Choose an odd coefficient \(u_0\) from \(a_1,b_1\) and hold the
other fixed. The condition \(2^{2t}\mid\Delta\) fixes the square
of \(u_0\) modulo at least \(2^{2t-2}\) for \(t\ge1\), whenever
soluble, since \(A\) is odd and the coefficient is \(3A\) or
\(4A\). Thus at most \(32T_0\,2^{-2t}+4\) choices in
\((-T_0,T_0)\) occur, by the bound of four odd roots. The
same estimate is trivial at \(t=0,1\). Summing (4) over \(u_0\)
therefore gives at most
\[
                     256T_0+32\sqrt M .
\]
This estimate allows arbitrarily highly divisible discriminants.
There are two choices for which coefficient is odd and fewer
than \(2T_0\) choices for the other. Including the linear
solutions and integer lifts, at fixed \(j\) the number of
exceptional fibers is at most
\[
 \begin{aligned}
 \sum_{\nu}96\cdot2^\nu\,4T_0(256T_0+32\sqrt M)
 &\le196608 T^2+
       \frac{12288}{1-2^{-1/2}}T\sqrt{M_0}\\
 &<2^{19}T\sqrt{M_0}.
 \end{aligned}
\]
Use \(T\le\sqrt{M_0}\) in the last step. Summing over fewer
than \(2^{25}\) possible values of \(3j\) and dividing by
the number \(U\) of fibers gives the fraction
\[
 \frac{2^{44}T\sqrt{M_0}}{U}
    =2^{51+k-3w/2+\log_2 L}\le 2^{-508574}.                 \tag{5}
\]
This argument counts every possible pair collision at the
given node before summing over any other fiber. It uses the
gap between \(3w\) and \(H\) and does not assume a random
distribution of the odd stride.

## Genuine points in the exceptional set

The actual anchor law supplies a further estimate. At the root
\(L=1\), let \(U_{\rm root}=2^{w-5}\) and mark every fiber for which the
necessary condition (3) holds for any allowed nonzero difference
vector and any allowed \(j\). The proof of (5) counts this
superset directly, so its fraction is below \(2^{-508637}\)
at the root. For every deeper node the original \(e\) residue
is \(a+L\xi\bmod U_{\rm root}\), and the complementary \(f\) residue
is \(c+L\eta\bmod U_{\rm root}\). Thus a collision in any node already
occurs in that full untrimmed root fiber. One root set covers
the entire adaptive tree.

Fix the actual \(s\) throughout. Use the [anchor law](prime_norm_budget.md)
\(A=A_0+m a_{\rm raw}\) with \(0\le a_{\rm raw}<K=2^{k+400}\),
\(v_2(m)=111070072\), \(2^{k-457}\le m<2^{k-456}\).
Set \(g=w-111070072\), so \(0\le g\le127\).
First condition the **raw** index on one class modulo \(2^g\).
The step becomes \(m'=2^gm\), the length \(K'=K/2^g\), and
\(m'K'=mK\). This fixes \(A\bmod2^w\) and \(r\bmod U_{\rm root}\),
since \(3\mid m'\) and \(96U_{\rm root}=3\cdot2^w\). Consequently the
representatives in (2), the congruence (3) and the entire
marked superset are fixed throughout the class. The unknown
high bits of the anchor can affect actual hits inside that set.

For each slot \(0\le i<\ell\) the raw labels in this class
form a progression of step \(m'\), reduced at every prime of
\(m'\). On the positive quadrant of \(4x^2+3y^2\), use the
half-open shell between the first label and the first label
plus \(m'K'\), imposing that label's congruence modulo \(m'\).
The shell area is \(\pi mK/(8\sqrt3)>2^{2k-60}\). At the
two-part \(2^w\), every odd \(x\) allows four \(y\)'s because
the target is seven modulo eight. A prescribed \(e\bmod U_{\rm root}\)
selects \(x^2\bmod2^{w-2}\), hence two opposite odd classes
modulo \(2^{w-3}\). Its exact fraction of the odd \(x\)'s is
\(1/U_{\rm root}\). The odd local conditions are unchanged by CRT.
As in the [ellipse count](prime_cache_edges.md), there are
six solutions modulo three and \(p-\chi_{-3}(p)\) at the
other odd wheel primes. Thus the main count per raw label
for this fiber is
\[
 \frac{\mu}{U_{\rm root}},\qquad
 \mu=\frac{\pi}{2\sqrt3}\prod_{p\mid m,\ p\ge5}
             (1-\chi_{-3}(p)/p)<1.174727 .
\]

For an explicit finite-size bound, use tiles of side
\(2^{k-200}\). Since \(m'<2^{k-329}\), each permitted residue
pair has multiplicity within relative \(4\cdot2^{-129}\)
of the area ratio in every whole tile. The outer endpoint is
below \(2^H\) by the original \(511\cdot2^H/512\) label bound
and the extra step \(m'\). The two monotone arcs
and axes touch fewer than \(64\cdot2^{200}\) tiles in the
box of side \(2^k\). Their total tile area is less than
\(2^{2k-194}\), below \(2^{-134}\) of the shell area.
Counting all boundary tiles for an upper bound gives relative
error below \(2^{-120}\). The tile estimate is uniform even
for a single specified \(e\) residue because each tile uses
the identical set of allowed local classes.

Sum over the fixed marked fibers and all slots, then average
over the raw index classes. The nonnegative count on passing
draws is bounded by the raw count before division by the
fixed-slope acceptance probability, which exceeds .803 for
the two-band law. Thus at every slope in (1),
\[
 \Pr(\text{any genuine point in a marked fiber}\mid
          s,\text{ accepted})
 \le \frac{\ell\mu(1+2^{-120})}{.803}\,2^{-508637}
 <2^{-508615}.                                               \tag{6}
\]
This includes all positive representations of all low labels,
even if their aggregate parity is zero. The argument uses
neither a lower bound on acceptance inside individual raw
classes nor a prime-density hypothesis. Across six draws
with the same slope a union bound costs less than
\(2^{-508612}\) in addition to the single slope exception.
The estimate concerns the accepted draws before any workload
stopping rule. It supplies no efficient test for membership
in the marked superset.

## Surviving support with the true endpoints

On every branch all parameters \(n=n_0+Uz\) with
\[
                  0\le z<N=2^{k-w-3}
\]
give coordinates below \(16LUN=2^{k-4}\) in absolute value.
Their original individual exponents are below
\((\ell-1)R\), since \(s>2^{H-22}\). They are therefore
present for every legal alignment. On (1) we have
\(N\ge2^{55026218}\).

For clarity, the odd residue on the first side is
\((u-\xi)/U\bmod V\), and on the second it is
\((v-\eta)/U\bmod V\). At the product add the common offset
\((\xi+\eta-r')/U\). This gives the same \(F\bmod V\)
as the branch formula. In each fiber outside (5) all
residues of the resulting pair sums are distinct. Thus the
support of the product count reduced modulo two is at least
\(N^2\), already using just one first branch. Both first
branches together and the second branch separately have
fewer than \(2^{k-w+4}\) entries per side. The signed
coordinate interval has width below \(2^{k+1}\) and each
branch step is at least \(12LU=(3/8)2^w\). Hence the
product support is below \(2^{2k-2w+8}\).

An independent bound covers the individual sides even in
exceptional fibers. Equal full unary residues for distinct
coordinates require a positive difference of squares
\(js/4\) or \(js/3\), with \(1\le j<\ell\). For each
difference \(c_0\) there are at most \(\tau(c_0)\)
possibilities for the two absolute coordinates by taking
their sum and difference. As in the [earlier coordinate
count](prime_cache_edges.md), for \(0<c_0<2^H\) we have
\[
 \tau(c_0)\le (H+1)^{54}c_0^{1/8}<2^{41525671}.
\]
There are 54 primes below 256 and for every larger prime
\(p\) and exponent \(j_0\), \(j_0+1\le p^{j_0/8}\).
Thus fewer than \(2^{41525692}\) unordered collisions occur
globally per side. Removing both members of every collision
still leaves more than \(2^{55026217}\) singletons in each
fiber on each side, including when both first branches are
added.

### Fourier support

For a nonzero binary vector on \(\mathbb Z/V\) with support
size \(s_0\), the translates span a space of dimension at
least \(V/s_0\). Indeed a basis chosen among the translates
must cover every position because the full translate family
does. Over an algebraic closure of the binary field, \(V\)
is odd so the Fourier transform diagonalizes cyclic convolution.
The translate dimension equals the number of nonzero Fourier
entries. This applies to the actual counts after reduction
modulo two, a necessary component of the three-moment read.

Since \(V>2^{H-w-24}\), both unary transforms have more than
\(2^{k-28}\) surviving entries in every fiber. For every
fiber outside (5) the product has more than
\(2^{w-32}\ge2^{111070040}\) surviving frequencies. This
last statement concerns the intersection of the two supports
and follows from the product's own translate dimension.
It remains valid when the aligned blocks cancel completely
at the shorter periods in the [block calculation](prime_norm_blocks.md).

## A single phase across aligned blocks

At a root \(\omega\) of exact order \(V\) over
\(\overline{\mathbb F}_2\), consider one fixed branch in a
fiber. Use blocks of \(B=2^{62}h\) consecutive \(z\)'s with
\(h\mid V,\ h\le2^{k-w-88}\), corresponding to parameter
blocks \(UB\). For consecutive block indices \(j\) and
offsets \(r_0\), the array
\[
                        \omega^{q(z_0+Bj+r_0)}
\]
has rank the minimum of the two side lengths and
\(V/(2\alpha UB,V)\). Expanding the quadratic and removing
nonzero row and column factors gives
\((\omega^{2\alpha UB})^{jr_0}\), a Vandermonde array.
Its order is at least \(V/(3h)\), since the odd part of
\(\alpha\) divides three. On replacing \(r_0\) by \(Bj'\)
the corresponding order is at least \(V/(3h^2)>2^{w+150}\).
Thus the cross term persists even between aligned blocks.

There is also a test for **whole block sums**. Start at
\(z_0=0\), using the zero alignment. There are at least
\(\lfloor N/B\rfloor\ge2^{23}\) complete blocks in the
certified positive interval. With the odd base primorial
divided by three, \(h=W_0/3<2^{3023361}\), there are at
least \(2^{52002795}\) such blocks, using the
[wheel census](prime_row_shared.md). Define
\[
 S_j=\sum_{0\le r_0<B}\omega^{q(Bj+r_0)},\qquad
 T_j=\omega^{-q(Bj)}S_j
     =\sum_{0\le r_0<B}\omega^{q(r_0)}
                   (\omega^{2\alpha UBr_0})^j .
\]
All \(B\) bases are distinct since \(V/(3h)>B\).
Whenever \(2B-1\) complete blocks fit, as for \(W_0/3\),
the \(B\)-square Hankel matrix \((T_{i+j})_{0\le i,j<B}\)
is an invertible Vandermonde times an invertible diagonal
times the transposed Vandermonde. The normalized block sums
therefore require order at least \(B\) in a constant-coefficient
linear recurrence even on that finite interval. Any \(B\)
consecutive complete block sums there contain a nonzero one.
The recurrence statement concerns \(T_j\) at the specified
phase. It places no restriction on nonlinear evaluation.

## Cost and limitations

Explicitly visiting the occupied sum residues in a single
fiber outside (5) takes more than \(2^{110052369}\) years
at one bit per entry and 320 decimal GB/s. The corresponding
full Fourier support costs more than \(2^{111069973}\) years
at the same rate. These prices use fewer than \(2^{67}\)
bits per year and already exceed the [conditional budget](prime_norm_budget.md)
of 168.22–184.41 ms per query. An injective fiber can have
no hit at the requested address. Directly selecting that
address or aggregating many fibers by another identity remains
open. This proof gives no new prime, ranking gain or acquisition
time for such a method.
