# A shared calculation for Mersenne primes from two power series

Two integer coefficients at a repeated base-four digit give an exact primality test. A single auxiliary polynomial can recover solutions across a finite range of exponents that share specified low bits of a coordinate. I implemented the calculation and checked it exhaustively in four small ranges. The number of low-bit cases at prize size is still exponential.

For the **37,801 odd exponents** from 332,192,807 through 332,268,407, a sufficient parameter choice reduces the exponent in the count of cases from about 166 million for direct coordinate enumeration to **88,335,604**. This still requires \(2^{88335604}\) lattices. Even using the exact lattice determinant in this particular LLL guarantee leaves an exponent above 83 million. This eliminates that approach as a practical improvement over Lucas–Lehmer. A new way to evaluate the coefficients or the parity of the solution set would change the cost.

[Reproduction and checks](principal_eta_seven.py) · [Related eta identities for Proth inputs](proth_eta.md) · [Independent small-factor sweep at prize size](principal_quintic.md)

## The two coefficients

Let \(E_j=\prod_{r\ge1}(1-q^{jr})\). For odd \(p\ge3\), put \(N=2^p-1\) and

\[
 n=\frac{N-7}{24}=\frac{4^{(p-3)/2}-1}{3}.
\]

The base-four digits of n are all ones, with the empty string representing zero. Define

\[
 C=[q^n]\frac{E_2^2 E_8 E_{12}^2}{E_1 E_4 E_{24}},
 \qquad
 S=[q^n]\frac{E_2^2 E_4^5}{E_1 E_8^2}.
\]

Then
\[
 N\text{ is prime}\ \Longleftrightarrow\ C=1\quad\text{and}\quad \gcd(S,N)=1 .
\]

In fact this holds for every \(N=24n+7\). Take all representations
\(4a^2+3b^2=N\), choosing signs by \(a\equiv1\bmod3,\ b\equiv1\bmod4\).
Reduction modulo 8 and 3 forces both coordinates odd and \(3\nmid a\).
Write \(a=6j+1\), \(|b|=2v+1\), so \(n=6j^2+2j+v(v+1)/2\).
The sum over v gives \(E_2^2/E_1\) by the triangular number identity. The sum over j gives \(E_8 E_{12}^2/(E_4 E_{24})\) by the triple product. Weighting by \(6j+1\) gives \(E_4^5/E_8^2\) by the [differentiated quintuple product](proth_eta.md). Thus C counts the representations and S sums their signed a coordinates.

In the Eisenstein integers, which have class number one, each ideal of norm N has a generator \(x+y\sqrt{-3}\) unique up to sign in this integral-coordinate form. Indeed, reduction modulo the inert prime 2 gives the three nonzero elements of the field with four elements, and exactly two of the six unit multiples reduce to 1. Those two have integer coordinates. The congruence modulo 8 forces x twice an odd integer and y odd. Conjugate ideals are distinct, since a self-conjugate ideal prime to 3 would have square norm. This gives one normalized representation per conjugate pair.

An inert prime dividing N must occur to even exponent for any representation to exist, and then divides both coordinates. With no inert divisors, the representation count is half the product of \(e+1\) over the split prime powers of exponent e. Thus a prime gives one primitive solution, while a single solution with \(\gcd(a,N)=1\) forces one split prime to exponent one and no inert primes. The GCD matters, as \(175=7\cdot5^2\) gives \(C=1\), \(S=-5\).

Modulo two, both series reduce to \(E_1^7\) by \(E_j^2=E_{2j}\). If inert primes of odd exponent occur, there are at least two because \(N\equiv1\bmod3\), making \(\tau(N)/2\) even. All inert primes of even exponent have odd divisor count. Hence the common parity equals \(\tau(N)/2\bmod2\). It retains primes and some numbers of the form prime times a square. The exact test uses both integer coefficients.

## Sharing the calculation across exponents

Fix odd endpoints \(A\le T\), with \(A\ge3\), and put \(z=2^{p-A}\) for odd p in the window. For each odd residue \(a_0\bmod2^s\), \(s\ge1\), the goal is to find all solutions with \(u=a-a_0\) divisible by \(2^s\). In the 2-adic integers the branch of b congruent to 1 modulo 4 is

\[
 b=b_0\left(1+\frac{8a_0 u+4u^2-2^A z}{1+4a_0^2}\right)^{1/2},
 \qquad b_0^2=-\frac{1+4a_0^2}{3}.
\]

The constant square is 1 modulo 8, so the specified root exists and is unique. The perturbation is divisible by 8 on these arguments. The coefficient of \(u^r z^t\) is divisible by \(2^{(A-2)t}\). This follows by expanding the square root, since the denominator of the jth binomial coefficient loses at most \(2j\) binary digits and every term of the perturbation supplies at least two. The implementation uses the recurrence from squaring the series, with extra precision for the divisions by two.

Choose \(d\ge1,\ k\ge0,\ L=(2d+1)(k+1),\ M=2ds\). Seek a nonzero integer polynomial
\[
 F=P(a,z)+bQ(a,z),\qquad
 \deg_a P\le d,\quad \deg_a Q\le d-1,\quad
 \deg_z P,\deg_z Q\le k .
\]
Require its expansion on this branch to have coefficient of \(u^r z^t\) zero modulo \(2^{M-sr}\) whenever \(sr<M\). These conditions give an integer lattice with binary logarithm of its index at most
\[
 I=\sum_{r,t\ge0}\max(0,M-sr-\max(0,t-k)(A-2)).
\]
Only finitely many pairs contribute. This upper bound adds the possible index of each linear congruence. The code builds the exact lattice by Hermite normal form. The congruences imply \(F=0\bmod2^M\) at every solution in the cell, for all p simultaneously.

The scale for the coefficient of \(a^j b^h z^i\) is \(2^{(j+h)(T-1)/2+i(T-A)}\). Both \(|a|,|b|\) are below \(2^{(T-1)/2}\). Therefore the absolute value of F at a solution is bounded by the sum of absolute scaled coefficients. The logarithm of the scaled determinant is at most

\[
 D=I+d(d+1)(k+1)(T-1)/2+(T-A)kL/2.
\]

The usual LLL first-vector bound and Cauchy–Schwarz give a sufficient condition for exact vanishing,

\[
 M>D/L+(L-1)/4+\tfrac12\log_2 L .
\]

The replay rounds the logarithm upwards and checks the actual short vector and every congruence. For a fixed exponent substitute z and solve the integer polynomial \(3P^2+(4a^2-N)Q^2=0\). Its degree is at most \(2d\) and its leading term is positive unless both polynomials vanish identically. Check each root against the original form and the congruences. At most k values of z annul every coefficient, since some coefficient polynomial is nonzero. For these cases use the fixed-p branch with N substituted before expanding and \(k=0\). The same s suffices because the mean cost of the initial t blocks is unchanged, the tail drops out, and the scales and dimension can only decrease.

## Limit of this determinant guarantee

For the first \(k+1\) powers of z consider Taylor rows \(0\le r\le 2d\). Their coefficient map is block lower triangular, with the same diagonal block at \(z=0\). In the latter block use powers of u instead of a by integral translation. Eliminate the rows \(0,\ldots,d\) using the coefficients of P. Reversing the remaining columns gives the matrix
\((b_{i+j+2})_{0\le i,j<d}\), where \(b_j=[u^j]b(u,0)\).

Its determinant has 2-adic valuation exactly d. To see this, write
\[
 b(u,0)/b_0=\sqrt{1+Vu+Wu^2}=1+Vu/2+u^2 J,
 \quad V=\frac{8a_0}{1+4a_0^2},\quad W=\frac4{1+4a_0^2}.
\]
Then \(\Delta=W-V^2/4=4/(1+4a_0^2)^2\), and
\(G=2J/\Delta\) satisfies \(G(1+Vu/2)+(\Delta/4)u^2 G^2=1\).
Modulo two this gives \(G=1+u^2G^2\), supported at the indices \(2^e-2,\ e\ge1\). Dividing each matrix row by two therefore gives, modulo two, the matrix indexed from 1 through d whose entry is one precisely when the sum of its indices is a power of two. For B the largest power of two at most d, rows and columns with indices at least B force the anti-diagonal of sum \(2B\). Removing their forced pairs leaves the same problem of size \(2B-d-1\). Induction gives an odd determinant.

The unscaled index thus has logarithm at least
\[
 (k+1)\left(\sum_{r=0}^{2d}\max(0,M-rs)-d\right)
 \ \ge\ L(M-ds)-(k+1)d .
\]
The defect of d per block bounds the loss when pulling the modular constraints back through this integral linear map. At \(M=2ds\) the constrained high rows are even and each contributes exactly one bit of defect, giving \(d-1\) instead of d for these first blocks. Later blocks only add constraints. Even with arbitrary M, using the actual determinant in the same LLL inequality requires
\[
 s > \frac{(d+1)(T-1)}{2(2d+1)}
       +\frac{k(T-A)}{2d}+\frac{L-1}{4d}
       +\frac{\log_2 L}{2d}-\frac1{2d+1}.
\]
This concerns a sufficient short-vector guarantee. Exceptionally short vectors, other choices of polynomial space, and direct parity computation are outside its scope.

## Measurements

Independent truncated products, direct conic enumeration and FLINT primality agreed on 513 consecutive \(N=24n+7\). The code checked 160 Taylor determinants at degrees through 20.

| Odd p range | All low-bit cases | Counts in order | Lattice CPU seconds | Direct enumeration CPU seconds |
|---|---:|---|---:|---:|
| 17–19 | 128 | 1, 1 | 0.0090 | 0.0002 |
| 21–25 | 512 | 6, 0, 4 | 0.0329 | 0.0004 |
| 23–29 | 2,048 | 0, 4, 4, 0 | 0.1194 | 0.0014 |
| 27–33 | 4,096 | 4, 0, 1, 0 | 0.2820 | 0.0105 |

At the known Mersenne primes with exponents 521 and 1279, Cornacchia's algorithm supplied the reference solutions and their low-bit cases. At 521 the shared 509–525 polynomial of dimension 10 recovered the solution using 174 low bits in 0.0241 CPU seconds. At 1279 the 1269–1283 polynomial of dimension 15 recovered the solution using 407 low bits in 0.2591 seconds. Both are targeted checks.

| d | k | Dimension | Sufficient s for 332,192,807–332,268,407 |
|---:|---:|---:|---:|
| 1 | 0 | 3 | 110,756,137 |
| 2 | 2 | 15 | 102,282,959 |
| 8 | 23 | 408 | 92,141,274 |
| 25 | 100 | 5,151 | 88,335,605 |

Each row gives \(2^{s-1}\) distinct odd residues. These are cost calculations only. A positive candidate would still undergo an independent Lucas–Lehmer proof.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_eta_seven.py
~~~
