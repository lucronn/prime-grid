# Counting prime labels with roots of one

The [scalar grid](grid_gaussian_scalar.md) has an exact prime counter using seven moments of root counts. A single weighted sum also works. The formula passed 20 reduced cases. Computing the sum cheaply remains open. Generating its full diagonal by a binary linear recurrence would require over \(0.4\sum_N N\) state bits, even after screening. [Replay](grid_gaussian_scalar_analytic.py)

## The count

Write \(F=2^{235387244}\). Every label has \(1<N<F^2\), \(N=1\bmod F\) and \(N=5\bmod12\). Squares are excluded modulo three. If \(N=p^a\) for odd \(a>1\), then \((p^a-1)/(p-1)\) is odd, forcing \(p=1\bmod F\) and \(p^a>F^2\). Thus a label with just one distinct prime divisor is prime.

Let \(R_N(x)\) be one when the least nonnegative residue of x is in \([1,(N-1)/2]\) and \(x^2=1\bmod N\), zero otherwise. Write \(z_N=\sum_{x\bmod N}R_N(x)\). Each odd prime power has two roots of one. The Chinese remainder theorem and pairing opposite roots give \(z_N=2^{\omega(N)-1}\), where \(\omega\) counts distinct prime divisors.

Define
\[
 P(z)=z\prod_{i=1}^{6}(z-2^i),\qquad C=P(1).
\]
The odd constant C has a modular inverse. For any selection of the grid the exact prime count is
\[
 C^{-1}\sum_N P(z_N)\pmod {2^{24}}.
\]
For \(z_N=2^k,\ 1\le k\le6\), the contribution vanishes. For \(k\ge7\), its two-adic valuation is \(k+1+2+\dots+6\ge28\). The remaining labels each contribute one and their total is at most \(2^{23}\).

For the 8,388,394 positions left by the [214 certified composites](grid_gaussian_scalar_sieve.py), 23 bits suffice. In degrees one through seven the coefficient valuations are \(21,15,10,6,3,1,0\). The lowest valuation in each elementary symmetric sum comes from a unique product of the smallest powers of two. Thus the moments \(\sum_N z_N^j\) need only \(2,8,13,17,20,22,23\) bits respectively, 105 in total. Add one bit per moment for the unscreened grid.

The following integer sum has the same residue as \(\sum_N P(z_N)\) modulo \(2^{24}\).
\[
 \sum_N\ \sum_{x_0,\ldots,x_6\bmod N}
 R_N(x_0)\prod_{i=1}^6\left(R_N(x_i)-2^i\right)
 =\sum_N z_N\prod_{i=1}^6 (z_N-2^i N).
\]
Indeed \(N=1\bmod 2^{24}\). The identity also holds modulo this power if all coordinates range over a common period \(M=\prod_N N\), since each repetition factor \(M/N\) is one modulo \(2^{24}\).

## A limit for low moments

Take the coefficients of \(A(X)=\prod_{j=0}^6(X-2^j)\). Split them into their positive and negative parts, making two histograms with the coefficient at degree k specifying the multiplicity of \(z=2^k\). Their moments agree for degrees zero through six because \(A(2^j)=0\). Each histogram has \(|A(-1)|/2=4,922,775\) labels, but the number at \(z=1\) differs by \(|A(0)|=2,097,152\). Padding both with identical entries at \(z=2\) gives the desired grid size. Thus even six exact ordinary moments and the cardinality can leave the count ambiguous for unrestricted histograms. This argument concerns moment data alone. The actual grid imposes additional arithmetic constraints.

## A limit for generating the stream

Setting all seven coordinates equal to x in the summand gives \(C\sum_N R_N(x)\). Consider this periodic sequence modulo two over an algebraic closure of the binary field. All periods divide odd M, so the Fourier modes are distinct. The full indicator \(R_N(x)+R_N(-x)\) has a nonzero coefficient at every primitive Nth root of unity. Indeed the character splits by the Chinese remainder theorem into primitive characters at the odd prime powers dividing N. Summing over the two local roots gives a factor \(\eta+\eta^{-1}\ne0\) for a root \(\eta\) of odd order greater than one. The coefficient of the full indicator is the product of these factors.

The full coefficient is also the sum of the coefficients of the half indicator at a mode and its inverse. Thus at least \(\phi(N)/2\) primitive modes survive for \(R_N\). No distinct label is a multiple of N, since its quotient would be greater than one and congruent to one modulo F, forcing a product above \(F^2\). Hence these modes survive in the aggregate. A linear recurrence generating the diagonal must have every surviving mode as a root of its characteristic polynomial.

Every prime divisor exceeds \(2^{26}\), and \(N<2^{343000000}\). Consequently
\[
 \frac{\phi(N)}N\ge 1-\frac{\omega(N)}{2^{26}}
 >1-\frac{343000000}{26\cdot 2^{26}}>0.8.
\]
This proves the stated state bound for a binary linear realization of the full diagonal. A method computing only the sum can bypass the stream entirely.

## Numerical checks

For the tiny version of the coefficient formula, take \(W=1\), two columns with seeds 13 and 25, row multipliers 1 and 25, and \(N=1+2^s\cdot\mathrm{seed}\cdot\mathrm{multiplier}\). Direct enumeration tested 10,622,976 canonical residues. FLINT primality and the base-three Proth test agreed with both counters. For these small s, the weighted sum used modulus \(2^s\), while the moment calculation used both 23 and 24 bits.

| s | Canonical root counts in column order | Primes |
|---:|---|---:|
| 10 | 1, 2, 1, 2 | 2 |
| 12 | 2, 2, 2, 2 | 0 |
| 14 | 4, 1, 2, 4 | 1 |

For periods 13,313, 25,601 and 53,249, polynomial gcds against \(X^N-1\) gave binary recurrence degrees 13,313, 25,601 and 45,642. The primitive-mode lower bounds were 6,656, 12,800 and 22,818.

Eight additional constructed Proth controls at \(s=111\) shared \(W=\operatorname{primorial}(19)/6\) and \(v=1\bmod 3\cdot 2^{24}\) in \(N=1+2^sWv\). Enumerating all CRT sign choices produced \(1,2,4,8,16,32,64,128\) canonical roots. Both 24-bit counts recovered one prime. These controls use known prime components and cover the first power above all six exact polynomial zeros. No additional prize-size label was classified.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_gaussian_scalar_analytic.py
~~~
