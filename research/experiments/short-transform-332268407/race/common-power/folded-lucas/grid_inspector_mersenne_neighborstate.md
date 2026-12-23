# A three-state address weight and an exponential square-input rank

A product of bit weights replaces the [neighbor sum](grid_inspector_mersenne_neighbors.md)
with three field registers after reading the address's low three bits.
For the selected 2,032,620 candidates, **2,392 random bits** suffice for
a campaign false-pass probability below \(3.45\cdot10^{-8}\). All primes
pass. This bound assumes the recorded trial depths and uniform seeds.

The same state count cannot carry over to the square input. At exponent
334,424,399, a digit-matrix product reading x from either end and
computing the signed-pair contribution needs **more than
\(2^{83606093}\) states** except with probability below
\(3.39\cdot10^{-14}\) for those seeds. A separate block algorithm skips
individual squares but still processes \(2^{306555696}\) block and bin
pairs. These are limits of specific methods for the sum. [Replay](grid_inspector_mersenne_neighborstate.py)

## Remove the degree cap

Use \(M=2^p-1,\ h=\lceil p/4\rceil,\ K=2^h,\ m=h-3,\ L=2^m\).
Keep every term in
\[
 G(z)=\sum_{1\le j<L} A_j\prod_{i:j_i=1} z_i,\qquad
 A_j=[Y^{8j-1}]R(1+Y)+[Y]R(1+Y),
\]
with R the [subset row](grid_inspector_mersenne_subset.md) folded
modulo M before combining low h bits. All \(A_j\) vanish at a prime.
The [sparse support argument](grid_inspector_mersenne_neighbors.md#why-only-small-subsets-of-coordinates-suffice)
guarantees at least one nonzero monomial of degree at most 22 at each
selected composite. A zero is a pass, pending confirmation.

For \(w_i=1+z_i\), set \(P(u)=\prod_{i:u_i=1}w_i\). The sum of all
nonconstant submask products is \(1+P(u)\) in characteristic two.
On address r with \(u=\lfloor r/8\rfloor\bmod L\), Pascal's identity
and Lucas' theorem give the weight
\[
 [r=7\bmod8]\big(P(u)+P((u+1)\bmod L)\big)
               +[r\text{ odd}]\big(1+P(L-1)\big).
\]
For the first term, initialize \(a=b=[r=7\bmod8]\). Read the m bits
of u from low to high and update both registers simultaneously.
\[
 \begin{array}{c|cc}
 u_i&a'&b'\\\hline
 0&a+w_i b&0\\
 1&w_i a&b
 \end{array}
\]
Register a includes the original product and any successor product
whose carry has stopped. Register b carries the pending successor.
Adding both after the last bit handles wraparound. A third register
holds the odd correction, computed once for each choice of weights.
All three registers update linearly. The transition matrices can vary
with the bit position.

### Two choices of randomness

There are at most \(m_*=125000027\) variables. Independent uniform
\(z_i\) in \(\mathbf F_{2^{72}}\) give total degree at most \(m_*\).
For smaller random input choose T and \(t_1,\ldots,t_{22}\)
independently and uniformly in \(\mathbf F_{2^{104}}\), and set
\[
 z_i=T\prod_{k=1}^{22} t_k^{(i+1)^k\bmod 125000077},\qquad 0\le i<m.
\]
The power of T records the exact subset size. Thus larger subsets
cannot cancel the degree-at-most-22 witness. For the smaller subsets,
equality of the other exponents implies equality of the first 22
power sums in the prime field of size 125000077. Newton's identities
on the indices padded with zeros reconstruct the multiset because
1 through 22 are invertible. Every unpadded index is positive and
below that prime. Hence the substituted polynomial remains nonzero.

For each fixed composite, Schwartz–Zippel bounds the chance of a zero
by \(\delta/Q\), where Q is field size and \(\delta\) the degree
bound below. The same random input can serve the entire fixed list by
a union bound. The state count excludes the storage or generation of
the transition weights.

| Construction | Field bits | Degree bound \(\delta\) | Campaign bound |
|---|---:|---:|---:|
| Original capped sum | 50 | 22 | \(3.98\cdot10^{-8}\) |
| Independent product | 72 | 125,000,027 | \(5.39\cdot10^{-8}\) |
| Product from 23 seeds | 104 | \(m_*(1+22\cdot125000076)=343750283375045171\) | \(3.45\cdot10^{-8}\) |

## Folding the square forces a large matrix

For \(1\le x\le(M-1)/2\), define F(x) as the sum of the two weights
at \([x^2]_M\) and \([-x^2]_M\). Only the odd address contributes
in a nonzero pair, and a zero pair contributes nothing.
A matrix product on the digits of x with inner dimension s at a
cut gives a matrix of rank at most s between low and high digits.
This follows by factoring every entry through that cut. Fixing digits
to constants and taking a submatrix preserves the bound.

Assume \(h\ge6\). Use \(N=2^{m-2}\), and choose A and B from the
least positive residues of \(5^i\bmod L,\ 0\le i<N\). Set
\[
 x=2^h A+2^{p-h+2}B .
\]
The two digit blocks lie on opposite sides of the middle cut of the
\(p-1\) input bits, and \(x<2^{p-1}\). The canonical square is exactly
\[
             [x^2]_M=2^{2h}A^2+8AB+2^{p-2h+4}B^2.
\]
Indeed \(2^p=1\bmod M\), and the three summands are respectively
below \(2^{4h-6}\), \(2^{2h-3}\), \(2^{p-2}\). Their sum is below M
because \(p\ge4h-3\). The two outer terms are divisible by K. The odd
address has low bits 111 and
\(u=L-1-[AB]_L\) is even. Only bit zero changes on increment.
The unrestricted product gives
\[
       F(x)=1+P(L-1)+z_0 P(u).
\]

First set \(z_0=z_{m-1}=1\) and every other variable to zero. This
specialization also applies to the original degree-22 rule. The matrix
becomes \(H_{A,B}=[[AB]_L<L/2]\). Its rows are the cyclic shifts of a
binary word of length N. Successive squaring gives
\(5^{N/2}=1+L/2\bmod L\), so a half-turn complements that word.
If U is the polynomial of its first half, the word polynomial is
\[
 (1+X^{N/2})U + X^{N/2}(1+X)^{N/2-1}.
\]
Its order at one is exactly \(N/2-1\). The span of all shifts is
the ideal it generates modulo \((1+X)^N\), of dimension \(N/2+1\).
Adding the first row to every row leaves rank exactly \(r=N/2\).
The rank drops by at most one, and all differences have period \(N/2\).

### A lower bound for random weights, including the 23-seed choice

Take an invertible r by r minor of the binary difference matrix.
Use the same minor of the symbolic row differences of F. Its determinant
is nonzero for independent variables by the specialization. The
specialization need not be available from compressed seeds, so an
additional argument is needed.

Before substitution, subtracting the first row kills the common
correction and the constant-in-u term \(z_0\). The differences
start in degree at least two. Their \(z_0z_{m-1}\) coefficients form
the binary difference matrix since bit \(m-1\) of u is the complement
of the top bit of \([AB]_L\). After substitution, among terms with
T-degree two, \(z_0 z_{m-1}\) has uniquely largest \(t_1\) exponent
\(m+1\). In the determinant, terms with \(T^{2r}t_1^{(m+1)r}\) must use
this choice in every factor. Their coefficient is the nonzero binary
determinant times a common monomial in the other seeds.

For all three constructions this determinant has degree at most
\(r\delta\). At points where the signed-pair matrix has rank at most
\(r/2\), the minor loses at least \(r/2\) dimensions. By constant row
operations that many rows vanish at the point. Every determinant term
then vanishes to order at least \(r/2\).

The mean order of vanishing of a nonzero polynomial of degree D at
uniform field points is at most \(D/Q\). To see this, take the last
variable of degree e with leading coefficient C. At the chosen other
coordinates, take a lowest-order nonzero term of C after translation.
The same translated coefficient in the full polynomial has degree e
in the last variable. The total order is at most the order in C plus
the root multiplicity of that univariate coefficient. Induction and
the univariate root bound give \((D-e)/Q+e/Q\).

Thus with probability at least \(1-2\delta/Q\) the rank is greater
than \(r/2=2^{h-7}\). This applies to a matrix product computing each
summand in digit order. It leaves open a shortcut for the aggregate.

## An exact block calculation

For \(0<b<K\), the prefix through bins \(0,\ldots,b-1\) equals one
plus the parity of all nonzero signed square addresses below \(bM/K\).
Multiplication by K permutes every subgroup of the row, and
\([Ka]_M\bmod K=\lfloor Ka/M\rfloor\). The one is the constant at
zero. Zero square pairs cancel. Set the full prefix to one.

Use the [quadratic block routine](principal_mersenne_parity_blocks.py)
on the two endpoints of each bin \(8u+7\). The odd correction is the
full prefix plus the prefix at \(K/2\), already an endpoint. There
are \(2L-1\) distinct interior endpoints and \(4L\) floor offsets
including the zero corrections. Each block covers
\(2^{\lfloor p/3\rfloor}\) consecutive x. The total number of block
and bin pairs is
\[
                   2^{p-1-\lfloor p/3\rfloor+h-3}.
\]
The replay shares each block's slope across the endpoints, storing
\(O(L)\) counters of \(O(p)\) bits. Streaming a bin at a time can
instead repeat the slope calculation. Both approaches need
\(2^{11p/12+O(1)}\) pairs for \(h=\lceil p/4\rceil\), with polynomial
work per pair. Direct streaming uses \(2^{p-1}-1\) nonzero input x.

The offline replay compared direct streaming, the blocked result and
literal folded moments for both fields at every odd p from 9 through
19. The smaller controls used the [general depth](grid_inspector_mersenne_dyadic.md)
when needed. All 12 comparisons matched FLINT and Lucas–Lehmer.
At p = 19 the blocked bins took 96.36 ms and the seeded direct sum
140.09 ms. The carry update also agreed with all 4,640 neighboring
products at m = 5, 9 and 12. Across 174,760 signed-pair entries the
observed binary ranks agreed with the formula, reaching 129 on
256 by 256 matrices. Total replay CPU time was 0.78 seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_mersenne_neighborstate.py
~~~
