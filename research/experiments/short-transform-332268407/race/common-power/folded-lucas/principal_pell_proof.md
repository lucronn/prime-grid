# Certifying the small Pell primes with partial factors

The [Pell screen](principal_pell_family.md) led to 14 prime proofs at smaller indices. For \(p=971\) the integer \(N=N_p\) has 1,843 bits. A **474-bit** part of \(N-1\) and a **359-bit** part of \(N+1\) suffice together. The missing factors on both sides can be left unresolved. Ordinary powers and a quadratic recurrence fix the residue classes of every possible prime divisor. Two three-dimensional lattices then exclude all small divisors.

[Deterministic replay](principal_pell_proof.py) · [Scaling calculation](principal_pell_blocks.py)

## Where the input factors come from

Put \(a=(p-1)/2,\ b=(p+1)/2\), with \(X_j+Y_j\sqrt3=(2+\sqrt3)^j\). The addition laws give
\[
 N-1=3Y_aY_b,\quad N+1=X_aX_b,\qquad
 Y_{p-1}Y_{p+1}=4(N-1)(N+1)/3 .
\]
For \(d\mid p-1\) or \(d\mid p+1\), divide \(Y_d\) by all earlier blocks indexed by proper divisors of d to get \(C_d\). The code uses bounded small-factor searches on these blocks, verifies the primality of each factor with FLINT, then extracts full powers of known primes from the two neighboring integers. A missing factor reduces the available order. Every order claim below is checked separately.

## Two order tests

For every prime r in the selected minus part \(F_-\) of \(N-1\), verify with some integer g that
\[
 g^{N-1}=1\bmod N,\qquad \gcd(g^{(N-1)/r}-1,N)=1.
\]
At every prime \(q\mid N\) the order contains the full power of r in \(N-1\). Thus \(F_-\mid q-1\). If \(F_->\sqrt N\) this proves primality.

Otherwise choose one D with Jacobi symbol \((D/N)=-1\). Work with \(z=(c+\sqrt D)/(c-\sqrt D)\), checking \(\gcd(c^2-D,N)=1\). Modulo q the order of z divides \(q-(D/q)\) by the action of Frobenius. For each r in the plus part \(F_+\) of \(N+1\), verify with some c
\[
 V_{N+1}=2\bmod N,\qquad \gcd(V_{(N+1)/r}-2,N)=1,
 \qquad V_j=z^j+z^{-j}.
\]
Here \(V_1=2(c^2+D)/(c^2-D)\) is rational modulo N. The trace condition modulo a prime is exact because \(V_j-2=(z^j-1)^2/z^j\). Each order contains the full power of r in \(N+1\), hence \(F_+\mid q-(D/q)\). Fixing D across all witnesses keeps the sign common at q.

Put \(m=\operatorname{lcm}(F_-,F_+)\). According to that sign, every prime factor is congruent to 1 or N modulo m. This last assertion uses \(N=1\bmod F_-\) and \(N=-1\bmod F_+\), including the shared power of two.

## Short integer polynomials

For each residue \(0<c<m\) first test c itself if \(c>1\). A remaining divisor \(q\le\sqrt N\) has the form \(q=c+mt\) with \(1\le t\le U=\lfloor(\sqrt N-c)/m\rfloor\). For positive U let \(h=c/m\bmod N\). Reduce the lattice with rows
\[
 (N,0,0),\quad(h,1,0),\quad(0,h,U).
\]
A row \((a,b,Ue)\) gives \(g(T)=a+bT+eT^2\) with \(g(-h)=0\bmod N\). Thus \(q\mid g(t)\). Check the reduced row satisfies
\[
 0< |a|+|b|+U|e|<m.
\]
Then \(|g(t)|<mt\le q\), so g vanishes over the integers. Checking every integral root is sufficient. The proof uses the measured row norm. A sufficient bound from the LLL theorem is \(\sqrt6(NU)^{1/3}<m\), which follows from \(m^8>216N^3\).

The code also constructed three composite inputs with known small divisors in the specified residue classes, recovering the intended divisor in all three cases. The exact matrix power with rows \((2,3),(1,2)\) independently reproduced \(2N\) at every tested exponent.

| Prime indices p | Result |
|---|---|
| 5, 7, 11, 13, 17, 19, 79, 151, 199, 233 | Full minus factorization sufficed |
| 251, 317, 863 | Minus parts of 339, 470, 842 bits respectively sufficed |
| 971 | Combined modulus of 831 bits, both residue classes excluded |

The 14 proofs and three controls took 1.69 CPU seconds in one low-priority run.

## How much known factorization is needed at prize size?

For \(174841209\le p\le249999999\), even **340,200 known bits in every block** leave this source of orders below the fourth-root threshold. Here known bits means the binary logarithm of the known divisor in each block. Grant their entire product, also crediting 3 and the automatic \(12p\) from the Pell divisibility argument. This addresses the available order size. A short vector can still occur below the general LLL guarantee.

Let \(L=\log_2(2+\sqrt3)\), so \(1.89<L<1.90\). For \(d>1\),
\[
 C_d=\varepsilon^{-\varphi(d)}\Phi_d(\varepsilon^2),\qquad
 \log_2 C_d\le L\varphi(d)+1 .
\]
The expression is an algebraic integer invariant under conjugation by reciprocity of the cyclotomic polynomial, hence an integer. The logarithmic error is bounded by \(\sum_{j\ge1}-\log_2(1-\varepsilon^{-2j})<1\) by the geometric series. \(C_1=1\).

For a bit cap \(B=\lfloor1.89t\rfloor\), the contribution of one block is at most \(1+1.90\min(\varphi(d),t)\). For \(m=p\pm1\), the normalized divisor weights \(\varphi(d)/m\) are the products of the prime-power weights
\[
 1-1/r,\quad (1-1/r)/r,\quad\ldots,\quad
 (1-1/r)/r^{e-1},\quad r^{-e}
 \qquad (r^e\parallel m).
\]
Their sum is one. Replacing r by a smaller prime makes this vector less concentrated. Indeed each prefix of length j through e has sum \(1-r^{-j}\), which decreases. Thus, for any fixed weight from all other primes, the sum after clipping at a common threshold can only increase. This follows directly by subtracting the excess over the threshold, which is the maximum of the prefix sums minus j times the threshold.

Use the common threshold \(t/174841208\), which is at least \(t/m\) for either neighbor. The two neighbors share no odd prime and exactly one has 2-adic valuation one. Assign 3, 5, 7 and 11 between the two sides in all 16 ways, with an unused prime available to either side. On each side replace the prime support by the smallest permitted primes in order, retaining the corresponding exponents. This decreases m and upper-bounds the clipped sum. The replay enumerates each compressed product up to 250,000,000, preserving the two different conditions at 2. It verifies at most 1,008 divisors on either side.

Let S be the largest combined normalized clipped sum from this calculation. The ratio of the credited log order to \(\log_2 N\) is at most
\[
 \frac{1.90(p+1)S+2016+2+32}{1.89p-2}.
\]
This decreases with p. Rational arithmetic gives these upper bounds at the smallest index.

| Bit cap per block | Upper bound on fraction of target log size |
|---:|---:|
| 1,935 | 0.00501 |
| 247,726 | 0.18955 |
| 340,200 | 0.22870 |
| 495,452 | 0.28118 |

Thus the proof method scales poorly even if extensive partial factorizations are supplied for free.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_pell_proof.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_pell_blocks.py
~~~
