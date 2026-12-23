# All 62 grid rows from one random start

The [saved screen](grid_radial_seed.md) specified only small remainders of
the 62 multipliers. A **27,656,715-byte draw** now specifies the missing
parts of every one of them. The earlier independent construction would
use 1,714,655,818 bytes to record 62 uniform coordinates in the same
fixed-width format. Both counts exclude the existing factor certificates
and 728,748 bytes of screen data.

Every one of the 57,074,844 addresses now determines a number with
100,000,001 through 100,000,014 decimal digits. The remainders ruled out
**47,099,140** addresses through 262,144, leaving **9,975,704**. Primality
of the survivors remains open. Even a free screen through 100 million
leaves [about 6.76 million positions on average](grid_radial_forecast.md)
for fresh completions of the recorded 65,536 screen.

[Walk](grid_radial_walk.py) · [Saved draw](grid_radial_walk.draw) ·
[Probability replay](grid_radial_walk_bounds.py) · [Extended screen](grid_radial_walk_extend.py) ·
[Survivor bits](grid_radial_walk_extend.mask) · [Power timing](grid_radial_walk_powers.py) ·
[Time and selection bounds](grid_radial_walk_budget.md)

The [second grid](grid_radial_theta.md) changes the numbers at these
positions to share one binary coefficient rule. Both grids use the
same screen through 262,144.

The [extended screen](grid_radial_chi8.md) reaches 1,048,576 on the
original walk and leaves **8,979,609** positions. A third construction
shares those flags and groups the survivors into 6,944 windows.

## One large random input

Use \(X=2^{332192810}\), the certified product q, \(K=\lceil X/(2q)\rceil\)
and \(D=\prod_{3\le p\le65536}p\) over primes. Shorten the k interval as
in the [original sampling rule](grid_radial_seed.md#drawing-the-batches).
Its length is
\[
 R'=2qD\left\lfloor\frac{255K}{2qD}\right\rfloor,\qquad M=R'/D.
\]
Each recorded even residue \(u_i=2qk_i\bmod 2D\) fixes
\(c_i=(u_i/2)q^{-1}-K\bmod D\) in \([0,D)\). A fresh experiment draws
the \(c_i\) independently and uniformly. Draw one uniform \(Z_0\bmod M\).
For each of 61 moves choose a fresh uniform prime \(2^{63}\le v<2^{64}\)
coprime to M and uniform \(0\le t<v\). Use
\[
 Z_i=(Z_{i-1}+t_i v_i^{-1})\bmod M,\qquad
 k_i=K+c_i+DZ_i,\qquad n_{i,a}=1+2qak_i.
\]
Here \(a\le2^{35}\) divides \(W=\operatorname{lcm}(1,\ldots,70)\).
The walk stays stationary, so each individual row has the original
unconditioned marginal on its progression. For bounds comparing to
the unit-conditioned draws, charge any \(k_i\) sharing a prime with q
as a loss. Since \(q\mid M\), this costs at most
\(62\cdot216697/2^{511}<2^{-487}\). The arithmetic and screen are
valid on those inputs too.

### Why these short moves preserve the chance of a hit

Let T act by averaging over one move on the cyclic group of order M.
For a nonzero signed frequency h with \(|h|\le M/2\), take the signed
representative \(j=hv^{-1}\bmod M\). Write \(vj=h+\ell M\).
For fixed v the corresponding average over t has magnitude
\[
 \left|\frac{1-e^{2\pi i h/M}}{v(1-e^{2\pi i j/M})}\right|
 \le \min(1,M/(2v|j|)).
\]
For \(\ell\ne0\) this is at most \(1/(2|\ell|-1)\).
For each \(|\ell|\le2^{63}\), only primes dividing \(h+\ell M\ne0\)
can occur. Since \(M<2^{222000000}\), there are at most
\(222000064/63\) such 64-bit primes per wrap. The
[dyadic prime estimate](grid_circle_vaughan.md) and rejection of primes
dividing M leave over \(2.058\cdot10^{17}\) eligible choices. Summing
the harmonic weights with \(1+2\sum_{\ell=1}^L1/(2\ell-1)\le3+\log(2L-1)\)
gives
\[
 \|T-\Pi\|_{2\to2}\le\lambda<8.109\cdot10^{-10},
\]
where \(\Pi\) averages over the entire group. This follows by the discrete
Fourier basis, without a symmetry assumption on T.

For fixed q and fixed screen residues let \(p_i\) denote the probability
of a hit in row i under an independent completion. If functions f and g
are supported on the corresponding miss sets, then
\[
 |\langle f,Tg\rangle|
 \le |\bar f\,\bar g|+\lambda\|f-\bar f\|_2\|g-\bar g\|_2
 \le\sqrt{(1-(1-\lambda)p_i)(1-(1-\lambda)p_j)}
       \|f\|_2\|g\|_2.
\]
For the second step use Cauchy–Schwarz and
\(|\bar f|^2\le(1-p_i)\|f\|_2^2\). Multiply these operator bounds between
successive miss-set projections. The two endpoints contribute the
square roots of their miss probabilities. The chance of missing
everywhere is at most \(\prod_i(1-(1-\lambda)p_i)\).
This is the miss probability with independent draws and independent
erasure of each hit with probability \(\lambda\). Given any hits, losing
all costs at most \(\lambda\). With independent unit-conditioned hit
probabilities use the smaller sets “unit and miss” and subtract the
nonunit risk once.

Thus for the **fixed saved q and residues**, before drawing the walk,
the chance of a hit is at least 0.999999999189 times the probability
for independent unit-conditioned completions, less the nonunit risk.
The absolute probability at this fixed screen is unknown. The control
checked the Fourier formula and the no-hit bounds on four small groups.

For a fresh draw of everything the transition also refreshes c
independently. This projects out every component varying in c, so the
same norm estimate holds. The good-step prime probability per row
exceeds \(p=0.01120327\) after accounting for truncation and units.
With the unrounded replay values the miss bound
\((1-p)(1-(1-\lambda)p)^{61}\), the step errors and the detector errors
below give **over 50.26807781%** for selection with the exact group
test and completed proof. This averages over steps, residues, walks
and witnesses. For the [fractional method](grid_radial_multinomial.md)
the prime count Y per row, set to zero on nonunits, has lag-j covariance
at most \(\lambda^j\mathbb E Y^2\). Thus the total ordered pair bound
increases by less than \(5.2\cdot10^{-9}\). The success lower bound
with 27 accurate reads exceeds **50.21384249%**.

## Two shared exponents

Put \(V=\prod_{j=1}^{61}v_j\). Lift each move to
\((t_j+\ell_jM)/v_j\), using \(0\le\ell_j<v_j\) to make it integral.
Define \(s_i=\sum_{j\le i}t_j V/v_j<61V\). Then
\[
 VZ_i=VZ_0+M g_i+s_i,\quad
 d_i=Vc_i+Ds_i,\quad Vk_i=A+h_iR'+d_i ,
\]
where \(g_i\) is integral, \(h_i=g_i-\min_j g_j\), and
\(A=VK+DVZ_0+R'\min_jg_j\). The difference of two g values is
strictly below \(V+61V/M<V+1\) in magnitude. Thus \(0\le h_i\le V\).
At a minimizing row \(A=Vk_i-d_i>0\) since \(d_i<62DV\).
All corrections are nonnegative. The program computes every wrap using
one division of \(VZ_0\) by M followed by short arithmetic.

The actual q, K and M have 110,852,886, 221,339,924 and 221,245,907
bits respectively. A and \(R'\) have 221,343,806 and 221,339,932 bits.
The largest \(h_i\) and \(d_i\) need 3,879 and 97,910 bits. Direct
iteration on small and medium groups agreed at 3,720 positions.

### What shares work

For any common modulus L coprime to V, reduce \(2q/V\), A and \(R'\)
once. The 62 coefficients are then short linear combinations modulo L.
For \(L=\prod_{65536<p\le262144}p\) this took 1.46 CPU seconds and
splitting the results into single-prime residues took 0.49 seconds.
Recovering the shared parameters from the stored inputs took another
6.69 CPU seconds on this run.

The [factor split](grid_radial_walk_screen.cpp) writes \(a=bc\) with
b supported on 2, 3, 5 and 7 and c supported on the other wheel primes.
There are 252 possible b and 13,163 possible c. For each new p, group
the c values by remainder. For coefficient \(u=2qk_i\bmod p\ne0\)
and each b look up the list \(c=-(ub)^{-1}\bmod p\), stopping at
\(bc>2^{35}\). This uses 13,163 insertions and 15,624 lookups per prime
plus actual collisions and table initialization. Scanning the entire
scale axis took 920,562 residue lookups per prime in the older method.

| Screen | Total survivors | With \(231\mid a\) |
|---|---:|---:|
| Through 65,536 | 11,220,215 | 1,557,230 |
| Forecast through 262,144 | 9,974,893 | 1,384,394 |
| Actual through 262,144 | 9,975,704 | 1,385,209 |

The forecast multiplies each count by the finite product
\(\prod_{65536<p\le262144}(1-1/p)\). The walk keeps the same individual
row law before the unit check. The [forecast proof](grid_radial_forecast.md)
bounds the effect of the last incomplete residue cycle. The new filter
eliminated 1,244,511 positions in 0.63 seconds of wall time excluding
table preparation, compilation, reconstruction of the earlier mask
and independent checks.

On a second pass through the same 16,458 primes, the split sieve took
0.707 seconds versus 12.659 seconds for the original direct scan with
its input words widened to 32 bits. That is **17.9×** for this stage.
The comparison excludes the direct scan's 0.320 seconds of inversion
preparation. All 920,562 mask words matched. A separate reconstruction
used 144 leading bits to enclose every wrap, modular division for the
coefficients and a different partition of the scale factors. Moving
11 into the first factor gave 504 by 7,495 possible factors. The
independent replay agreed at every one of the 57,074,844 positions.

Full integer arithmetic on rows 1, 32 and 62 reproduced both the old
and new residues. Among six full labels, three excluded labels had
gcds 158,617, 87,541 and 15,802,286,447 with the whole screen.
The other three had gcd one. The mask has one 64-bit little-endian
word per increasing a with bit zero for row 1.

### What still costs too much

For the [single-factor test](grid_radial_subset.md) take a **fresh
independent common base** b uniform in \([0,2^{N+44})\), with
\(N=332192810\). The adjacent-row base from the independent design
would require a new justification here. For a prime p in the grid each
residue has probability at most \(2/p\). For each 512-bit factor r of q
the chance of a zero or a missed order is at most \(2/p+2/r\). A uniform
base in \([1,2^{N-110948864}]\) also works by the incomplete-character
bound there. The composite exception uses only the single-row marginal.
Together these losses are below \(2^{-458}\) over all positions and
witness factors before the draw. Replacing b by \(b^V\) preserves
the sign and order tests at primes because V is coprime to \(2q\).

For a product of labels in row i, form the residue
\[
 (b^W)^{Vk_i}=(b^W)^A\big((b^W)^{R'}\big)^{h_i}(b^W)^{d_i}.
\]
The first two long powers can serve every row if taken modulo the
combined product. Reduce to each row, apply the short powers and then
the q-order calculation. At a prime the square of this residue can be
used for the final certificate. A deterministic verification remains
necessary for every proposed hit.

The timing control compared the row computations with this combined
product. On 744 labels derived from the grid steps 859 and 919 the
two approaches both proved all 67 primes. On eight larger composites
they agreed with separate Fermat witnesses. Times are medians of
three runs in milliseconds. The auxiliary control evaluates only the
initial powers at the same 1,279-bit modulus for every row.

| Inputs | Separate rows | Combined product | Separate at one modulus | Shared at one modulus |
|---|---:|---:|---:|---:|
| 62 rows, 744 labels | 0.758 | 21.674 | 3.769 | 8.556 |
| 8 rows, 8 larger labels | 29.962 | 119.845 | 3.415 | 0.946 |

The larger case saved time at the common auxiliary modulus and lost
time on the actual label products. One dense residue modulo the product
of all current survivors would exceed **414 TB**. The
[budget calculation](grid_radial_walk_budget.md) also covers smaller
batches and lcm storage under explicit bandwidth assumptions.
Efficiently detecting a prime in the surviving positions remains open.

## Replay

The walk file holds the unsigned big-endian starting coordinate followed
by 61 pairs of big-endian 64-bit integers in denominator, numerator
order. SHA-256 values for the walk and extended mask are below.

~~~text
walk  9a127cb9541d5a28c9deffc4ff26932887354e48638bc5c8018bdb52968b9155
mask  7dd2ff722f2a0c28da39768a6438154bf745b5896a15fe3776630a404d2e2199
~~~

Run each script from this folder with the environment used for the
[seed replay](grid_radial_seed.md#replaying-the-saved-draw). The
extension script verifies the original digests, rebuilds the new screen
and compares with the saved mask.
