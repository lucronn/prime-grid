# Joint tangent selector and collision-free signed addresses

## Protocol · 2026-12-20

Use the [rational chart](prime_norm_window_slope.md)
on the [signed blocks](prime_norm_window_bilateral.md).
Retain both real clips and the complete rank weight.
No prior exclusions. Use one offline low-priority M4
thread, toy counts, exact arithmetic and analytical
cost bounds. No predictive holdouts or production work.

1. Test the prime-researcher's tangent polynomial
   \(G=az^2-2Cz+b\) and the linear condition \(az-C\).
   Reduce the address to \(r+7-w\) bits for \(w=0,1\).
   Require an exact coefficient for all ranks, including
   signs, endpoints and multiplicity. Compare to the
   direct norm test and a second calculation with a
   single signed difference of tangent counts. Test the
   common shear substitutions, premature truncation,
   and removal of the derivative condition.
2. Prove that distinct true sites in one block cannot
   share the shortened address. Try one three-dimensional
   integer calculation at that address for every rank
   together. Use the norm equation one digit deeper
   than the direction and enforce the two coordinate
   classes modulo three and nine. Require at most two
   candidate lines before the final integer equality.
   Test the complete decoder on small and randomly
   planted exact instances, deliberate empty addresses,
   boundaries and all 131,063 signed ranks in arithmetic
   controls. Minimize basis and final root precision.
3. Compare the ordinary parity mark with primitive
   coordinates selected after recovery. Recalculate
   the conditional 255- and 256-block floors for exact
   prime marks. Require a priced acquisition path
   before crediting any benefit to discovery time.
4. Price literal evaluation, intermediate expansion
   after the shears, and the joint transform after
   rank and coordinate cancellation. A lower bound
   on one intermediate does not establish a lower
   bound on the contracted scalar.

### Refinement after the decoder replay

The address tests passed after enforcing exact size
reduction on the second basis vector. To bound the
cost of a separate sparse-output reader, estimate the
expected **true** number of ordinary sites per position,
including the wheel. Use the area of the norm annulus,
the unique dyadic root and Bonferroni orders 15 and 16
for the split and inert prime restrictions. Require a
bracket narrower than one part per million and verify
the local counts by an independent finite sum. Compare
the expected list size with a one-sided Markov cap
charging .0004 of success probability. Treat generation
of the list and its consumption as separate costs.

## Result

Each exact site has a **unique address within its block**,
including across all 65,535 or 65,528 ranks. The address
has \(r+7\) or \(r+6\) bits. The previous rational
parameter had \(2r+80\). One three-dimensional reduction
at a proposed address gives at most two lines, each with
a small final quadratic. This bound has no exceptional
rows. A gcd at the recovered site allows an exact prime
mark on these families.

The expected number of occupied addresses lies between
16,701,129 and 16,701,130 for the one-proof draw and
between 16,699,345 and 16,699,346 for the eight-proof
draw. These are representations across **all** slots,
including composites. The count uses no prime heuristic.
Finding the occupied addresses is open. Visiting the
whole address space is more expensive than the
[previous low-row search](prime_norm_window_joint.md).

## A single count for both real limits

Keep \(r=166096404,\ T=2^r,\ h=2^{r-1428}\),
\(W=\prod_{5\le \ell\le1024}\ell\) over primes, and
\(Q=3Wh\). Set \(w=0,1\) in the 16- and 13-bit
plans, \(b=4,2\), \(P=bQ=hp,\ p=3bW\).
For the [same positions and uniform draws](prime_norm_window_bilateral.md)
the central rank \(N_c=N(0)\) gives
\[
 N_j=N_c-12Pj(1+2Q+Pj)=72\nu_j+17,\qquad
 N_j<2^{19}T_w^2,\qquad T_w=T/2^w.
\]
All labels are 1 modulo \(8h\), and the ranges are
\([-32767,32767]\) or \([-32764,32763]\).
Put \(U=-3(4x+1),\ C=9v-1\).
For \(\|V\|^2=U^2+8C^2,\ V=(U,C)\),
\[
 \|V\|^2=72F(x,v)+17,\quad F(x,v)=2x^2+x+9v^2-2v .
\]
Keep \(|x|<61T_w,\ |v|<29T_w\). Each solution of
\(F=\nu_j\) contributes one site. Weights are 1 for
parity, \(\gamma^{j+w}\) for recovery, in the two
[original binary fields](prime_norm_window_bilateral.md).
Write
\[
 B=T_w/h,\quad m=128B,\quad D=hm=128T_w,\quad L=D^2.
\]
Both \(F\) and \(\nu_j\) are nonnegative below \(L\)
on these real limits. In particular \(F<15012T_w^2\).

### Tangent and derivative

Use \(R_j=1+(N_j-1)/2-(N_j-1)^2/8\bmod4L\).
It satisfies \(R_j^2=N_j\bmod8L\) and \(R_j=1\bmod4\).
Define
\[
 a=(R_j+U)/2,\quad d=(R_j-U)/4,\quad
 G(z)=az^2-2Cz+d,\qquad H(z)=az-C .
\]
Then \(a\) is odd and
\[
 aG(z)=H(z)^2-9(F(x,v)-\nu_j)\pmod L.                \tag{1}
\]
For a site there is one \(0\le z<D\) with
\(H(z)=0\bmod D\), and \(G(z)=0\bmod L\) there.
Conversely the two tests force the exact integer
equality. Thus there is no need to divide a count
by an even multiplicity. This address is the reduction
of the [rational parameter](prime_norm_window_slope.md)
since \(z=2C/(R_j+U)\), dividing out two first.

For a second integer check use a width \(D'\) with
\(|F-\nu_j|<(D')^2/4\), for instance \(D'=2D\) on
the physical clips. Work at \(L'=(D')^2\), recomputing
the root to that precision. For each \(z\bmod D'\)
sum the indicator of \(G=0\) minus that of \(G=L'/2\)
over \(z+D'i,\ i\bmod D'\). The lift adds
\(2D'iH(z)\bmod L'\). The signs cancel unless
\(D'/2\mid H\). At valuation exactly \(\log_2 D'-1\),
(1) would force \(F-\nu_j=L'/4\bmod L'/2\), outside
the range. At \(D'\mid H\), the only surviving case
is equality with the correct address and total \(D'\).
The signed identity therefore holds inside each class.

### A common shear

Start a polynomial in the three cyclic variables
\(q,y,t\), all of period \(L\), with monomial for
each \(j,x,v\) equal to
\[
 \omega_j q^d y^{-C}t^a.
\]
This is a product of two finite geometric sums and
one quadratic rank sum. For example, with
\(d_j=(R_j+3)/4\) the rank factor is
\(t^{-3}\sum_j\omega_j(qt^2)^{d_j}\); the other factors
are \(\sum_x(q^3t^{-6})^x\) and \(y\sum_v y^{-9v}\).
Cubic and higher rank terms vanish at this precision
by the powers of \(h\) in \(N_j\).

Apply the substitution
\(\tau(q,y,t)=(q,q^2y,qyt)\). It sends exponent
triples \((g,e,a)\) to \((g+2e+a,e+a,a)\).
Thus \(\tau^z\) applied to an initial term gives
\((G(z),H(z),a)\). The exact answer is the constant
coefficient in \(q,y\) after
\[
 \prod_{i=0}^{\log_2 D-1}(1+\tau^{2^i}),
 \qquad t\mapsto1,\qquad y^D\mapsto1 .                 \tag{2}
\]
Keep \(y\) at period \(L\) during the substitutions.
The product in (2) is a short description using shared
subexpressions. A coefficient algorithm must still
price their evaluation.

## A decoder for the entire signed rank range

At a proposed \(z<D\), first compute
\[
 (U_*,C_*)=(1+(N_c-1)/2)(1-2z^2,z)/(1+2z^2)
                           \pmod D .
\]
Only the linear approximation to the square root
is needed here since \(D\mid h^2\).
Let \(V_0=(U_0,C_0)\) be centered modulo \(h\)
from this pair and put
\(s_0=((U_*,C_*)-V_0)/h\bmod m\).
Every true site at this address satisfies
\[
 V=V_0+h(u,v'),\qquad
 (u,v')=s_0-6p j V_0\bmod m.                           \tag{3}
\]
Indeed \(R_j/R_0=1-6Pj\bmod D\), where \(R_0\)
denotes the root at rank zero. The rational chart
gives both residues in (3). Conversely, for a true
norm and the canonical signs, (3) identifies the
address by the unit \(a\) in (1). In that last step
the division by two in \(a\) deserves care: knowing
\(U\bmod D\) alone only fixes \(a\bmod D/2\).
The canonical \(C\) residue fixes the parameter
directly because \(z\mapsto R_j z/(1+2z^2)\) is
a permutation modulo \(D\). For each \(C\) and
true norm, \(U=1\bmod4\) fixes its square-root branch.

Let \(M=512m^2\), which divides \(h/2\). Use the
inner product for the norm above. Exact equality
also forces
\[
 U_0 u+8 C_0 v'+6p j=
   \eta=(N_c-\|V_0\|^2)/(2h) \pmod M .                \tag{4}
\]
The right side is integral because
\(\|V_0\|^2=N_c\bmod2h\). Impose the second component
of (3), (4), \(U=0\bmod3,\ C=-1\bmod9\).
They imply the first component of (3) by reduction
of (4) modulo \(m\) and \(\|V_0\|^2=1\bmod m\).
Also \(U=1\bmod4\) automatically. These are a single
affine lattice in the coordinates
\[
 (u,3v',6p j).
\]
For each \(j\), \(v'\) occupies one class modulo \(9m\).
Given these two, \(u\) occupies one class modulo
\(3M\). The determinant is \(486mMp\). The lattice
uses bounded-size coefficients, independent of the
full exponent once the right sides have been computed.

Every physical solution is within Euclidean radius
\(R=1536B\). The unshifted squared norm of the first
two scaled coordinates is bounded by \(9N_j/(8h^2)\)
before centering. The shift adds less than two to
the length. The third coordinate has magnitude at
most \(1152B\), since \(W<2^{1417}\) and
\(|j|\le2^{15}\). In particular
\((9/8)2^{19}+1152^2<1535^2\).

### Short displacements are on one cone

Let \((u,3v',6p k)\) be a homogeneous displacement
of Euclidean length at most \(2R\), and put
\(W_1=(u,v')\). Then
\[
 \langle V_0,W_1\rangle=-6pk\bmod M,\quad
 m\mid\det(V_0,W_1),\quad 3\mid u,\quad 9\mid v'.
\]
The norm identity
\(\|V_0\|^2\|W_1\|^2=\langle V_0,W_1\rangle^2+
8\det(V_0,W_1)^2\) and \(\|V_0\|^2=1\bmod M\)
give
\[
 n=\frac{\|W_1\|^2-36p^2 k^2}{72m^2}\in\mathbb Z,
 \qquad 9n=(\det(V_0,W_1)/m)^2\bmod64.
\]
Divisibility by nine uses the coordinate classes and
\(3\mid p\). Also \(8n\) is a square modulo three,
since \(8m^2 n=(u/3)^2\bmod3\).
We have \(|n|\le4R^2/(72m^2)=8\).
Testing squares modulo 16 and three leaves only
\(-7,0\). In the first case \(7\mid p\) would give
\(u^2+8(v')^2=0\bmod7\), hence both components
divisible by seven. The numerator would be divisible
by 49, impossible for \(n=-7\). Thus
\[
              \|W_1\|^2=36p^2 k^2 .                   \tag{5}
\]

Two independent homogeneous vectors of length at most
\(\sqrt2 R\) cannot exist. The shorter of their sum
and difference has length at most \(2R\), so all
three satisfy (5). Polarization gives equality in
Cauchy–Schwarz for the two coordinate pairs, with
the rank components in the same ratio. This forces
dependence. In particular the second successive minimum
exceeds \(\sqrt2 R\).

### At most two lines and one site

Let \(g_1,g_2,g_3\) be squared Gram–Schmidt lengths
of a reduced basis with \(g_i\le2g_{i+1}\), reducing
the second vector along the first to absolute coefficient
at most \(1/2\). The first two vectors both have squared
norm at most \(2g_2\). Hence \(g_2>R^2\). The determinant
exceeds \(32R^3\) in both schedules. If \(g_3\le4R^2\),
the adjacent bounds would give determinant at most
\(16\sqrt2 R^3\). Thus the last coefficient is fixed
by rounding. There are at most two second coefficients
meeting the ball. Along either line solve the integer
norm equality, a quadratic with positive leading term.

For a small final calculation, restrict the line to
its ball interval and reduce the difference of the
two norms divided by \(h\) modulo \(h\). The residual
is affine there. Solve this congruence once, then
divide the residual by \(h^2\) on its progression.
For two or more consecutive allowed points, the
first three evaluations on this progression determine
the quadratic, extrapolating one step if necessary.
The third point has length at most \(3R\), so after
division all coefficients have fewer than 2,900 bits.
A singleton needs only its exact equality. The basis
uses products of small entries with intermediate size
dependent on reduction; its triangular input can be
centered with entries under 2,900 bits. A constant
number of large products and odd inversions on the
label and address remain necessary for this procedure.

Finally suppose two exact sites occur at the address.
Their difference lies on (5). Equal ranks force
equal coordinates. Otherwise take \(k=j-j'\ne0\),
\(e=-W_1/(6pk)\). Then \(\|e\|^2=1\) and
\(V_j=V_{j'}-6Pk e\). Subtracting norms gives
\[
 \langle V_{j'},e\rangle=1+2Q+P(j+j')+3Pk=1\bmod3 .
\]
But \(N_{j'}-\langle V_{j'},e\rangle^2=
8\det(V_{j'},e)^2\) is an integer equal to one
modulo three. Eight times a rational square can be
integral only with denominator dividing two for
the rational number. Its residue is then zero or
two modulo three, a contradiction. This establishes
injectivity for every exact site, without assuming
primality or random input.

## Prime parity and sparse output

For a recovered site keep it only when
\(\gcd(U,C)=1\). This implements a primitive count
directly on the shortened addresses. In the Euclidean
ring \(\mathbb Z[\sqrt{-2}]\) this counts representations
by \(U^2+2(2C)^2\). Rounding both coefficients to
nearest gives norm error at most \(3/4\), proving the
Euclidean property. For a label \(17\bmod72\), the
first coordinate is odd, the other even, the first
is divisible by three and \(C^2=1\bmod9\).
A unique choice of independent signs puts
\(U=9\bmod12,\ C=-1\bmod9\). Neither coordinate
vanishes. A primitive representation permits only
split prime factors, with the full power of each
on just one of its two conjugate factors. Thus the
count is zero with any inert prime, and otherwise
\(2^{\omega(N_j)-1}\) after the signs. Split primes
are one or three modulo eight.

The parity can be odd only at a prime power. An even
power is impossible modulo three. For an odd power
\(p_0^e=N_j\), \(p_0=1\bmod8h\) since the other
factor of \(p_0^e-1\) is odd. Already \((8h)^3\)
exceeds the maximum label. Every prime in the draw
is split. Thus the primitive parity is exactly the
prime indicator. The shear (2) without a gcd uses
ordinary sites; obtaining the primitive version by
enumerating the surviving list requires charging
both list generation and each gcd.

Set the false mean to zero in the [signed decision tree](prime_norm_window_bilateral.md).
The previous combined pair coefficient 32.06 still
upper bounds the prime part. With
\(z=n(W/\varphi(W))(1-2^{-80})3/((2r+19-2w)\log2)\)
and \(t=z-32.06 z^2\), the same monotonicity argument
gives net floor
\[
 1-\prod_{d\in\mathcal D}\frac{1+(1-2t)^d}{2}
       -.002002-2^{-260}-2^{-78}.
\]
Use \(\mathcal D=(128,64,32,16,8,4,2,1,1)\) or
replace 128 by 127. This still charges incorrect
selection from several prime marks.

| Rank word | 255 blocks | 256 blocks | Primaries |
| --- | ---: | ---: | ---: |
| 16 bits | .499605059327 | .500573955809 | 1 |
| 13 bits | .499577279101 | .500546189094 | 8 |

These figures assume Dirichlet GRH, no pre-existing
exclusions and timely exact acquisition. Each position
has over \(2^{166096547}\) prime choices. The verified
base-3 and base-6 proof criteria, residual discriminant,
random inputs, positions, reserves and replay charges
are those of the signed calculation. The slight
improvement over ordinary marks does not save a block.

### Number of genuine addresses before the gcd

Use \(D_0=2^{r-175},\ A=D_0/4\) and
\(Y=W2^{r+172-1417-2}>.957\cdot2^{r+170}\).
At fixed \(j\) the targets run through
\(\nu_*+A y,\ 0\le y<Y\) with \(y\) conditioned on
the label being coprime to \(W\). In this paragraph
\(y\) is the whole start including its wheel residue.
There are exactly \(Y/B_W\) passing starts, where
\(B_W=W/\varphi(W)\). Each site determines its start
and lies in the half-open annulus
\[
 \nu_*+17/72 \le
 2(x+1/4)^2+9(v-1/9)^2 < \nu_*+17/72+AY.
\]
The area is \(\pi AY/\sqrt{18}\). The low
congruence modulo \(A\) gives exactly \(A\) classes
of pairs by the permutation in \(x\).

For a wheel prime \(\ell\) let \(g_\ell\) be the
number of pairs giving zero norm modulo \(\ell\).
It is \(2\ell-1\) when \(-2\) is a square, and
one otherwise. For squarefree \(d\mid W\) write
\(g_d=\prod_{\ell\mid d}g_\ell\). By CRT there are
\(A g_d\) classes of step \(Ad\) in both coordinates
with the low congruence and all exclusions at \(d\).
The area contribution is \(\pi Yg_d/(\sqrt{18}d^2)\).

For at most 16 wheel factors, \(Ad\le2^{-17}T\).
Cover each class by centered square cells of side
\(Ad\). The radial change within a cell is below
\(2Ad\); both annular radii are below \(86T\).
The two boundary bands therefore have total area
below \(2^{11}TAd\). Dividing by the cell area bounds
the discrepancy per class by \(2^{11}T/(Ad)\).
After all classes, dividing by \(Y/B_W\) and using
\(g_d/d\le2^{\omega(d)}\), the total error through
order 16 is bounded by
\[
 E=2^{-155}\sum_{i=0}^{16}\binom{170}i 2^i
    <1.70\cdot10^{-20}.
\]
Let \(c_i\) be the coefficients of
\(\prod_{\ell\mid W}(1-zg_\ell/\ell^2)\).
By Bonferroni, the mean number of sites at **each**
position is between
\[
 \frac{\pi B_W}{\sqrt{18}}\sum_{i=0}^{15}c_i-E
 \quad\text{and}\quad
 \frac{\pi B_W}{\sqrt{18}}\sum_{i=0}^{16}c_i+E.
\]
The interval lies inside
**(.99548008205130, .99548008205132)**.
By injectivity these sites occupy distinct addresses
within each block. Across blocks charge
each block separately even on repeated starts.
No independence or GRH enters this estimate.

### Cost of a hypothetical output-sensitive evaluator

| Word | Mean sites, enclosing integers | Cap at .0004 loss | µs per site at cap |
| --- | ---: | ---: | ---: |
| 16 | 16,701,129 to 16,701,130 | 41,752,823,794 | 454.988 |
| 13 | 16,699,345 to 16,699,346 | 41,748,364,043 | 54.519 |

These caps use Markov's inequality on the total.
Deducting .0004 leaves net floors above .50017395
and .50014618. At .0066899224 seconds per T4 square,
.001 per linear action and 75 reserve days, the
[previous proof budget](prime_norm_window_bilateral.md)
leaves 18,997,023 or 2,276,072 seconds. The last
column gives this entire time to generation, filtering,
recovery and all omitted costs divided by the cap.
A plain address has over 20 million bytes. At 320 GB/s
even reading one such uncompressed address costs
at least 64 µs, exceeding the second cap price.
This tests a particular worst-case schedule. It does
not price a stream of already accumulated rank weights.

## Why explicit transformations remain too large

### After sharing the shear substitutions

Before projecting in (2), the substitution preserves
\(a\) and \(ag-e^2\bmod L\). Fix one rank and one
\(x\). For every other rank there is at most one \(x'\)
in its real range with matching \(a\), since
\[
 3(x'-x)=(R_{j'}-R_j)/4\bmod L/2 .
\]
Then the initial \(d'-d\) is
\((R_{j'}-R_j)/2\bmod L/2\), nonzero by the label
gap valuation. Matching the other invariant requires
\(C^2-(C')^2\) to equal one fixed nonzero residue
modulo \(L\). This difference is divisible by nine
and has absolute value below \(262^2 T_w^2\).
Its full interval has length less than \(9L\), so
there is at most one possible integer. The elementary
[divisor bound](prime_norm_window_bilateral.md)
\(2\tau(|n|)\le2^{17}|n|^{1/4}\) on differences of
squares removes fewer than \(2^{r/2+22}\) choices
per rival. At equal rank, \(x'=x,\ C'=C\) by the
same bound on the interval and the prescribed sign
modulo nine. Then \(H\) fixes the shift \(z\).

Consequently for each fixed \(j,x\) at least \(T\)
values of \(v\) stay private, even across all ranks.
After the first \(i\) doublings the explicit polynomial
has more than \(2^i T^2\) nonzero monomials. This
does not price computing just its selected coefficient.

### A fully contracted Fourier bin

As a separate control lift the weights to complex
roots of unity of the corresponding odd orders.
Write \(e_L(t)=\exp(2\pi i t/L)\).
For each rank let \(x_j(v)\) be the unique solution
of \(F(x,v)=\nu_j\bmod L\). With \(\alpha\) odd and
\(\beta\) even, choose
\(\lambda=-\beta/(2\alpha)\bmod L/2\). At that slope
let \(v_*,x_*\) be the lifted pair from the
[slope formula](prime_norm_window_slope.md) with
label \(N_j\), and \(Y_j=x_*-2\lambda v_*\).
Then
\[
 \sum_{v\bmod L} e_L(\alpha x_j(v)+\beta v)
        = D(1+i^{-\alpha})e_L(\alpha Y_j).             \tag{6}
\]
Indeed splitting \(v=v_0+Dt\) leaves only slopes
\(\lambda\bmod D/2\) after summing the high digit.
There are two such residues modulo \(D\) separated
by \(D/2\). At the stationary lift the linear term
vanishes, the quadratic coefficient of \(x_j\) is
\(-(9+8\lambda^2)/(4x_*+1)=-1\bmod4\), and higher
terms at displacement \(D/2\) vanish modulo \(L\).
This gives the two phases in (6).

Both centered intervals have odd length, hence
their finite Fourier sums at these frequencies are
nonzero. Also
\(36Y_j+9+8\lambda=(9+8\lambda^2)(4x_*+1)\)
on each branch. Thus
\(\nu_2(Y_j-Y_k)=\nu_2(N_j-N_k)-3\) for distinct
ranks, far below \(\log_2 L-1\).
The phases are distinct modulo \(L/2\).
The first \(L/2\) powers of a primitive \(L\)-th
root are linearly independent over the odd-order
weight field, by the cyclotomic degree formula for
coprime orders. None of the \(L^2/4\) bins with
these parities vanish even after combining all ranks
and both interval transforms. This is an obstruction
to summing the individual nonzero complex bins.
It does not transfer as a lower bound on binary-field
circuits.

## Reproduction and next calculation

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_selector.py
~~~

The [parent replay](prime_norm_window_selector.py)
passed 1,680 tangent cases, 40,320 signed classes
and 40 doubling stages in ten joint blocks with 26
sites. Omitting \(H\) failed 60 cases. Reducing its
exponent early failed 18. Primitive counts on 8,192
labels included 1,997 primes and two higher-power
controls. All 512 in the restricted class gave exact
prime parity. All 170 local wheel counts matched
independent square histograms. Scalar size checks
covered 131,063 physical signed ranks.

The address decoder passed 270 queries with 81 hits.
Direct enumeration checked 7,940 ranks, with 18
additional cases engineered to require the last
quadratic. Two toy basis reductions needed explicit
size reduction beyond the library tolerance. The
first run caught this. The first larger planted
control used \(r=5524\) and failed the start
congruence. With \(r=5526\) matching the actual
exponent modulo six, all eight planted sites were
recovered. These used the real wheel, full rank
ranges, both signed endpoints and the two central
ranks, with no loop over ranks in the decoder.
They are algebraic controls, not draws for estimating
discovery probability.

Independent prime-researcher work checked 896
queries against 27,776 ranks with a separate
two-coordinate progression solver, including 32
multiple-rank preliminary intersections. Further
controls covered 1,680 selectors, 40,320 signed
classes, 252 Fourier bins to \(1.19\cdot10^{-13}\),
12,288 rotation lifts, 4,096 dual incidences and
128 shared odd modes. Six measured parent invocations
including the two failures used 4.57 CPU seconds,
4.87 summed wall seconds and 67,305,472 bytes peak
RSS on one low-priority M4 thread. Independent timed
controls added about .44 CPU seconds plus small
scalar work. No GPU, cloud, production labels or
predictive confirmation sets.

The [independent direct projection](prime_norm_window_reciprocal.md)
remains about 138,222 years for 50% on a T4 and one
concurrent M4 thread. The [dense GRH calculation](prime_norm_window_affine.md)
gives 153,668–165,077 years at the projected 10 µs
setup. No qualifying prime under the December 20
[EFF award listing](https://www.eff.org/awards/coop)
and [rules](https://www.eff.org/awards/coop/rules).

Next push the final projection through the shear
before evaluating the intermediate polynomial.
In characteristic two the entire operator is
\((1+\tau)^{D-1}\). Write its adjoint on the two
coefficient tests in the variables centered at one.
Test whether its contraction with the actual three
interval and rank factors can be computed from few
dyadic sections. Price the initial transformation,
intermediate support after cancellation, the last
scalar and the independent proof.
