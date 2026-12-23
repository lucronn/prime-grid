# What survives compressing 6,291,456 square counts?

The 44-bit cyclic calculation highlighted **71,844 positions**. Widening it to 67 bits highlighted zero. I constructed a second grid with the same two results and a divisor of every label. Even combining all the cyclic counts described below, choosing 14 positions on a fresh grid has prime discovery probability below **0.005212%**.

The exact square counts carry a different signal. If the two exact 23-bit sums and the final certificate can be computed, the fresh construction gives a success lower bound of **50.611%**. Computing those sums at prize size remains open. The cyclic calculation on the fixed grid took part in a 10.48 CPU-second replay. The primality of its original labels remains unknown.

[Replay](grid_parallel_pellrows.py) · [Previous symmetry test](grid_parallel_sqeven.md) · [Saved certified step](grid_radial_seed.md#full-size-run)

## Labels and exact marks

Put \(b=166096405,\ R=2^b,\ X=R^2\). Use
\[
 n=2Y^2-z^2,\qquad 0<z<Y,\qquad X<n\le2X,\qquad
 Y\text{ odd},\ z=\pm3\bmod8 .
\]
Every label has 100,000,001 digits and is 9 modulo 16. In a row of constant Y set d to 16 when \(Y=1\bmod4\), and 8 when \(Y=3\bmod4\). Use the parity of positive odd solutions \(x^2+d y^2=n\). With
\(\Delta_L(Z)=\sum_{0\le i<L}Z^{(2i+1)^2}\)
this is the coefficient of \(Z^n\) in
\[
 F_d(Z)=\Delta_{2^b}(Z)\Delta_{2^{b-2}}(Z^d)
\]
over the binary field. Both cutoffs suffice throughout the interval.

**Every prime gives one solution.** At a prime p the root \(z/Y\) of two has Legendre symbol
\((z/p)(Y/p)=(2/z)(-1/Y)=-(-1/Y)\) by reciprocity. Both square roots have the same symbol. The norm-Euclidean rings of discriminants −4 and −8 each give one positive representation with odd real part, by splitting and unique factorization.

* In \(p=u^2+16v^2\), take \(i=u/(4v)\bmod p\). A square root of i has symbol \((-1)^{(p-1)/8}=-1=(2/u)\). A root of two is \((1+i)/\sqrt i\). Since \((v/p)=1\) and \(p=32v^2\bmod(u+4v)\), its symbol equals \((2/(u+4v))(2/u)=(-1)^v\).
* In \(p=u^2+8v^2\), a root of −2 is \(u/(2v)\). Dividing by i leaves its symbol unchanged, giving \((p/u)=(2/u)=-(-1)^v\) since \(p=9\bmod16\).

Thus the selected form has v odd. The complementary form has v even.

**Composite marks.** Divide Y,z by their common divisor. Any prime occurring to odd exponent in n must occur in the resulting primitive norm and is 1 or 7 modulo eight. A 7 modulo eight prime is inert in both imaginary rings, excluding any representation if its exponent is odd. If two distinct primes 1 modulo eight have odd exponents, exchange the conjugate factors at just one of them. This has no fixed point even modulo conjugation, because both exponents are odd. It preserves the odd-y condition. Indeed the conjugate generators with odd real part are congruent modulo eight in the Gaussian case and modulo four in the other, since their imaginary coefficients are multiples of four and two respectively. The odd real coordinate in the Gaussian case leaves only the sign choice. Hence every mark is a square or \(p s^2\) for p prime, including when the initial pair was imprimitive.

**From marks to an address.** Number the grid from one in row order. XOR \(\xi^i\) and separately \(\xi^{3i}\) at the marked addresses i using the field with \(\xi^{23}+\xi^5+1=0\). These two words uniquely locate up to two marked positions by the [binary decoder](grid_reciprocal_binary.md#geometric-masks). For example with \(s=u+v,\ t=u^3+v^3\) one has \(uv=(s^3+t)/s\), allowing one zero padding element. Three or more hits can imitate a pair. A proposed candidate must pass the [order proof](grid_radial_order_tree.md#certificate).

## What the fast calculation measures

In each row let \(z_j=z_0+8qPKj\) for \(0\le j<4096\), with q and P as below. Reducing \(F_d\) modulo \(Z^m-1\) mixes every exponent congruent to n modulo m. For \(m=2^r(2^h-1),\ r\ge3\), the odd squares have period \(2^{r-2}(2^h-1)\) in i. The shift adds \(m/2\) to the odd coordinate. On a full period, negation of the odd coordinate modulo \(m/2\) pairs equal squares with no fixed points. For \(2^\ell\) terms with \(\ell\ge r-2\) the reduced series therefore needs only
\[
                   2^{r-2+((\ell-r+2)\bmod h)}
\]
terms. For the second factor replace r by \(r-\log_2 d\). The replay compared full and shortened tables on every residue for \(b=11,r=8,h=5\).

For \(r=21\) and either \(h=23\) or \(46\), the exact cyclic answer uses only \(x<2^{20}, y<2^{18}\). All shortened sums are below \(2^{41}\). For the fixed control take q from the saved draw, \(Q=qP,\ K=2^{30000000}+1\), and for \(0\le i<1536\)
\[
 Y_i=1+2Q(\lfloor9R/(20Q)\rfloor+i),\qquad
 z_{ij}=1+4Q+8Q(\lfloor R/(16Q)\rfloor+i+jK).
\]
All labels equal one modulo \(W=2^{23}-1\) since \(W\mid P\). Sort the odd x squares by residue modulo W and match them against each \(1-dy^2\). A shortened match has value \(1+vW,\ 0\le v<2^{18}\) at the allowed residue 9 modulo 16. Recover v by \(v=1-n\bmod 2^{21}\). At h = 46 also require \(n=1-2v\bmod(2^{23}+1)\), which failed everywhere.

| d | Short pairs with permitted residues | Odd short bins | Grid positions with a pair at h = 23 | Odd grid positions |
|---:|---:|---:|---:|---:|
| 8 | 4,172 | 1,418 | 55,461 | 34,061 |
| 16 | 4,263 | 1,581 | 61,016 | 37,783 |

A separate FLINT calculation reconstructed the short representations at all 16,384 possible values by prime decomposition and the Euclidean norm algorithms. The two row-major masks, packed low bit first, had SHA-256 430efd72fa87cd34d5788134c692492099441532fc991292837c97ab908053fc. The 71,844 marks give field words 8,195,346 and 1,053,181, the same as just addresses 383,457 and 4,906,994. This collision illustrates why the decoder needs a sparse exact input.

In a separate 256-by-4 control with \(R=2^{17},q=3271\), direct square counting found all 132 primes and 27 other marks. FLINT and the order proof agreed on every prime. The decoder recovered all marks on the 252 rows having at most two. Compression at \(r=9,h=10\) kept only **four of the 132 primes** in its 46 positive positions. The exact Python square loop took 63.6 ms against 0.203 ms for direct FLINT primality checks in one run.

## An all-composite copy

Let
\[
 E=2^{400000}\prod_{h=1}^{1000}(2^h-1).
\]
This integer has 900,499 bits. Every cyclic modulus above with \(0\le r\le400000,\ 1\le h\le1000\) divides E. Preserving \(Y_i,z_{ij}\bmod E\) preserves every one of these observations and the form choice.

Take \(p=33554503,\ u=1070562321361963\). The replay verifies p prime, \(p=7\bmod8,\ u^2=2\bmod p^2,\ p\nmid QE\). Add multiples of \(8QE\) to the starting Y, starting z and row increment of z, and a multiple of E to K. Choose the least nonnegative multipliers modulo \(p^2\) giving
\[
 Y'_i=2Q(i+1)\bmod p^2,\qquad
 z'_{i0}=uY'_i+p\bmod p^2,\qquad K'=0\bmod p^2 .
\]
For z this means matching the constant and slope separately. All corrections fit inside the original bounds. Thus \(p\nmid Y'_i\) and every label equals \(-2upY'_i\bmod p^2\), with p occurring exactly once. This makes every true mark zero. The replay checked all 1,536 rows and the vanishing column step, as well as the full-size endpoints. The two grids share the 71,844 highlights.

## Fresh sampling and the 50% calculation

These bounds use random choices. Neither fixed grid has an assigned probability of containing a prime.

Draw the 216,697 certified 512-bit primes for q by the [573-seed construction](grid_radial_seed.md#distribution-of-the-product), aborting on duplicates. Then \(q^3>2X,\ q<2^{110948864}\). Set \(B=2^{25},C=2^{20}\). P is the product of the 1,031,727 odd primes with \((2/p)=1\) through B and 41,021 odd primes with \((2/p)=-1\) through C. For each row draw an independent uniform pair in the stated cone with \(n=1\bmod q,\ (n,P)=1\). Choose one independent common K uniformly in \([2^{30000000},2^{30000001})\). Use the indicated 4,096 translations per row. Abort if a translated position leaves the cone.

The area of the cone is \(A X\) with \(A=\log(1+\sqrt2)/(2\sqrt2)\), by \(Y=\sqrt{n/2}\cosh t,z=\sqrt n\sinh t,\ 0<t<\log(1+\sqrt2)\). The odd and signed conditions at two retain 1/8 of residue pairs. At the primes of P the fraction of pairs retained is
\[
 D=\prod_{\rm split}(1-1/p)^2\prod_{\rm inert}(1-1/p^2)
   =0.10397440968582214136\ldots .
\]
At each \(\ell\mid q\) there are \(\ell-(2/\ell)\) pairs, by the split or nonsplit norm map. One exact sampler enumerates local residue choices conceptually, choosing a uniform allowed pair at each prime, then independent uniform lifts in a common square of side a multiple of \(8qP\) covering the cone. Reject the whole proposal if outside the cone. At \(\ell\mid q\) a uniform parameter \(t\in\mathbf P^1(\mathbf F_\ell)\) excluding poles gives
\(z+Y\sqrt2=(1+\sqrt2)(1+t\sqrt2)/(1-t\sqrt2)\), using ratio −1 at infinity. This parametrizes the norm −1 points once by the inverse fractional transformation.

For each allowed residue pair modulo \(M=8qP\) the count differs from \(A X/M^2\) by at most \(100(R/M+1)\). Cover the boundary by grid squares, using monotonicity of each of the two hyperbola arcs and two line segments inside the box of side \(2R\). The maximum translation is below \(2^{-190000}R\). Adding bands of that width to the boundary costs below \(2^{-180000}\) in relative mass, even after summing over all positions. Thus translating the uniform measure to any column changes it by at most this much. The full number of eligible anchors equals \(A X D/(8q)\) up to relative error below \(2^{-480}\), including all q factors.

Each prime \(9\bmod16\) occurs exactly once before imposing q. In the Euclidean ring \(\mathbf Z[\sqrt2]\) it splits, with a negative norm generator obtained using \(1+\sqrt2\). Multiplication by \(3+2\sqrt2\) shifts t by \(2\log(1+\sqrt2)\). Conjugation and signs give exactly the stated half-interval. Endpoints would require a square or twice a square. The residue 9 forces Y odd and \(z=\pm3\bmod8\).

The [discrepancy bound at modulus 16](grid_radial_seed.md#discrepancy-on-the-920562-scales) costs less than \(2^{-38}\) including abort. The [small modulus estimate](grid_radial_smooth_pnt.md) and two endpoint errors of at most \(2^{-100}2^{44}X\) on the normalized prime log sum give marginal bounds
\[
 l=\frac{0.99999}{AD\log(2X)},\qquad u=\frac{1.00001}{AD\log X}.
\]
They apply uniformly for fixed K on good q, including the negligible displacement loss. Numerically \(l>1.3404124\cdot10^{-7}\), \(u<1.3404394\cdot10^{-7}\).

### A second position on the same row

Move the first column to the anchor, paying the boundary error. Condition on that anchor being prime and vary K. For the other column z varies on a progression of length \(2^{30000000}\) with step \(8qP(j-i)\). At each split prime above B outside q there are two forbidden classes, reduced to one when the prime divides Y. The nonzero index difference is smaller than B. We give a bound also for a progression whose step has at most e extra bits of odd factors.

At length \(2^L\) use \(T=2^{L/2-100}\). With \(\nu(p)\) the indicated root count on usable split primes and zero elsewhere, the [Selberg calculation](grid_circle_windows.md#probability-that-a-window-works) gives an upper bound
\[
 \frac1G+2^{-200}(1+\log T)^2,\qquad
 G=\sum_{m\le T\text{ squarefree}}\prod_{p\mid m}\frac{\nu(p)}{p-\nu(p)} .
\]
To bound G, let \(\chi=(2/\cdot)\) modulo eight, \(a=1*\chi\) and \(L_1=2A=\sum\chi(n)/n\). The last equality follows by integrating \((1-x^2)/(1+x^4)\) from zero to one. Partial sums of \(\chi\) have magnitude at most one. Splitting the convolution at \(\lfloor\sqrt t\rfloor\), the floor errors and complementary sums each cost at most \(\sqrt t\), and the omitted character tail costs at most \(2\sqrt t\). Hence \(\sum_{n\le t}a(n)\ge L_1t-5\sqrt t\). Partial summation gives \(\sum_{n\le T}a(n)/n\ge L_1\log T-10\).

The nonnegative Euler factors are geometric at two, double geometric at split primes and geometric in \(p^{-2}\) at inert primes. Remove all factors at two, P, q and inert primes, plus one geometric factor at each remaining prime dividing Y and both at extra step divisors. Restoring a removed factor costs at most its infinite sum. Group the remaining sum by radicals, using \((1-1/p)^{-2}-1\le2/(p-2)\) or \(1/(p-1)\) for one series. Thus
\[
 G\ge (L_1\log T-10)\frac{D(1-2^{-490})(1-1/C)}{2}
    \exp\left(-\frac{b+1+2e}{25B}\right).
\]
Here the inert tail costs at most \(\sum_{n>C}n^{-2}\le1/C\). All additional split primes exceed B, so each costs at most \(1/B\) in log and consumes over 25 bits. At \(L=30000000,e=0\) the conditional upper bound is \(v<3.618571\cdot10^{-6}\).

With \(m=4096,\ a_0=1536\), put \(s=ml-m(m-1)uv-2^{-1000}\), \(w=1-mu\). The probability of a singleton row averaged over K is at least s by subtracting ordered pairs. The probability of an empty row is at least w for each K. Conditional on K and q the rows are independent. Jensen's inequality for the square of the conditional singleton probability gives
\[
 a_0 s w^{a_0-1}+\binom{a_0}{2}s^2 w^{a_0-2}>0.50612597
\]
for one or two singleton rows with all others empty.

### Composite marks and verification

For \(n=p s^2\) the number of cone representatives is at most \(\tau(s^2)\) by distributing the prime powers between the conjugates, pairing by conjugation and using \((2v_p(s)+2)/2\le2v_p(s)+1\). The same upper bound holds for \(s^2\). For \(1<s\le2^{100}\) all prime factors of s exceed C. The prime p lies in one reduced class modulo \(16q\) on an interval of length \(X/s^2\). Relative to \(X/(8\varphi(q)\log(2X))\), [Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708) bounds this loss by
\[
 \frac{2\log(2X)}{\log X-(110948864+204)\log 2}(\exp(3/C)-1).
\]
Indeed \(\prod_{\ell>C}(1+\ell^{-2})/(1-\ell^{-2})^2\le\exp(3/C)\) over primes, using \(\log(1+x)-2\log(1-x)\le3x/(1-x)\) and summing \(1/(n(n-1))\).

For larger s use \(X/(qs^2)+1\) possibilities and \(\tau(s^2)\le\tau_3(s)\), the ordered triple count. Its summatory function is at most \(t(1+\log t)^2\). Partial summation above \(V=2^{100}\) gives a weighted tail at most \(2((1+\log V)^2+2(1+\log V)+2)/V\). The unweighted sum through \(\sqrt{2X}\) covers the rounding term and a second copy covers all squares. The replay bounds the combined large-s and square loss below \(2^{-50}\) on the same relative scale. The chance of any composite mark across the whole grid is below 0.000007246.

For a returned position use the [order and discriminant proof](grid_circle_certified.md#an-order-test-from-the-spacing) with the known complete factorization of q. At a prime a random nonzero base misses with probability at most \(216697/2^{511}\). Charging all losses leaves probability above 0.50611 for an exact search. The [four-way implementation estimate](grid_radial_order_tree.md) is 1,510,882,765 modular products for the final witness in this size range. It excludes the cost of producing the two exact words.

## How much can a predictor use?

Allow both the entire collection of cyclic counts for \(m\mid E\) and all q, K, Y values, plus every row's starting z modulo \(8qPE\). The residues already determine the cyclic counts. This describes a selector limited to these observations on the fresh draw.

For a fixed Y the cone in z is an interval. The mass where its length is below \(2^{-100}R\) is less than \(2^{-80}\) across all rows. Indeed each anchor residue pair modulo \(8qP\) has at most \((2R/M+1)(2^{-100}R/M+1)\) such lifts, versus \(A X/M^2\) up to the boundary error. Else, after conditioning, each starting z still has at least \(2^{29200000}\) consecutive lifts on the specified progression. At each selected position the same upper sieve works with \(L=29200000,\ e=500500\). The prime probability is below \(3.72215\cdot10^{-6}\). Summing over 14 picks gives **less than 0.005212%**, also allowing previous pass/fail answers by following the all-failure sequence up to a first success. No assumption about the computation time of the predictor enters this limit. Other observations of the full coordinates need separate analysis.

## Replay

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pellrows.py
~~~
