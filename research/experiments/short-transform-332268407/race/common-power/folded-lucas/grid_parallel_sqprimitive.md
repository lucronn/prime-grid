# Early decisions on the constant-root grid

The [balanced grid](grid_parallel_sqgenerate.md) has 52,397,582
labels. An exponent test proved **9,925,710 composite**, including
**292,456** that passed trial division through one million. The two
screens together leave **8,930,928** open labels. The exponent screen
used 0.0133 CPU seconds and the trial screen 1.8955 on one thread.
These timings include preparing the strip and small primes in the
first stage and exclude compilation, writing the mask, and Python
rechecks. No prize-size modular power was evaluated.

[Replay and independent checks](grid_parallel_sqprimitive.py) · [Native strip sieve](grid_parallel_sqprimitive.cpp)

## One large factor without the final power

Set \(H=83048203,\ R=52397582,\ 1\le r\le R\). Take
\(v=H-\lfloor r\log_2 3\rfloor\), adding one if necessary so
\(r+v\) is odd. The labels
\[
 U=3^r 2^v,\quad I=6U^2=3^{2r+1}2^{2v+1},\quad N=1+I^2
\]
have 100,000,003 to 100,000,005 digits. At every prime label five
has order \(N-1\). The [exact test](grid_parallel_sqgenerate.md)
checks \(5^{(N-1)/12}\) against a known twelfth root.

Let \(d=\gcd(2r+1,2v+1)\). If \(d>1\), write
\(Z=3^{(2r+1)/d}2^{(2v+1)/d}\). Since d is odd,
\(1+Z^2\) is a proper divisor of \(N=1+Z^{2d}\).
At **r = 136**, \(v=83047989,\ d=7\), this gives the factor
\[
                     1+(3^{39}2^{23727997})^2.
\]
The replay checked N separately at every prime through one million.
None divides it. At \(r=9,\ v=83048190\), both screens pass and the
prime status is unknown.

| | Trial factor through one million | No such factor |
|---|---:|---:|
| \(d>1\) | 9,633,254 | 292,456 |
| \(d=1\) | 33,540,944 | 8,930,928 |

## Reducing the grid to 16,288 strips

Write \(\beta=(\log_2 3-1)/2,\ C=(H+1)/2\) and \(k=\lfloor\beta r\rfloor\).
Then \(v=H-r-2k\), so \(d=\gcd(2r+1,C-k)\).
Use \(Q=15601,\ P=4563\) and write \(r=Qx+y,\ 1\le y\le Q\).
For \(k_y=\lfloor\beta y\rfloor\),
\[
 k=Px+k_y-c,\qquad c=0\text{ or }1 .
\]
Indeed \(0\le x\le3358\) and
\(-0.0441<3358(Q\beta-P)<0\). In each row c starts at zero
and increases at most once. Binary search finds the first x with
\(c=1\). Every queried floor is certified by multiplying r by the
two endpoints of the interval
\[
 \frac{5395326771760153551}{2^{64}}<\beta<
 \frac{5395326771760153552}{2^{64}} .
\]
The program checks both integer parts agree. The 15,601 rows have
687 additional pieces after a change in c.

Within one strip d divides the determinant
\[
 D=2Q(C-k_y+c)+P(2y+1)
   =2Q(C-k)+P(2r+1).
\]
The 16,288 D values are precisely the consecutive odd numbers from
1,295,635,035,169 through 1,295,635,067,743. The replay checks their
range and distinctness. One interval sieve factors them all.
For each prime p dividing D, if \(p\nmid Q\), strike
\(x=-(2y+1)/(2Q)\bmod p\), which also gives \(C-k=0\bmod p\).
Otherwise strike \(x=(C-k_y+c)/P\bmod p\), using coprimality of
P and Q. Each hit then has \(p\mid d\), and every \(d>1\) is hit.

## Sharing trial powers across the strips

Every prime divisor p of N satisfies \(p=1\bmod12\), by the
twelfth-root construction. For each of the 19,564 such primes
through one million, use
\[
 A=3^{4Q}2^{-4Q-8P},\qquad
 B_y=-36^{-1}3^{-4y}2^{-4H+4y+8k_y}\pmod p .
\]
Substitution gives an exact trial condition
\[
                         A^x=B_y 2^{-8c}\pmod p .
\]
Tabulate \(A^x\) until it repeats or reaches 3,359 entries. A repeated
value gives the period, so each right side supplies one arithmetic
progression restricted to its strip. Advance \(B_y\) by multiplying
by \(16/81\) or \(4096/81\) as \(k_y\) stays put or increases. Thus
each prime takes at most 3,359 power entries and 16,288 lookups plus
the actual strikes.

For the mask store one byte per x in ascending y rows of length 3,359,
padding unused positions with zero. Bit zero records \(d>1\) and bit
one records a trial factor. Its SHA-256 is
~~~
74f942faf559472d3d9a1900e156a7892ac7a8ffdb367dcbff430144604bc3da
~~~
Independent high-precision rounding and direct gcd calculations
checked 16,385 grid positions. At 31 positions, substitution at
successive primes up to the first hit or the cutoff reproduced all
four outcomes, including the example at r = 136. For
\(1\le r\le31,\ 0\le v\le31,\ r+v\) odd, the replay checked 496
smaller labels, 96 explicit splits, and agreement of the endpoint
test with FLINT on every label including 22 primes.

## Can extracting a root of the monomial skip the last power?

For **all** labels with \(d=1\), write \(U=m X_0^k\) with arbitrary
positive rational m, positive integer \(X_0\), and \(k\ge1\).
Impose the label equation formally by working with a root of
\[
        1+36m^4 X^{4k}=0.
\]
The resulting number field has **exactly the twelfth roots of unity**.
In particular its rational expressions cannot furnish the preceding
square or cube root of the primitive twelfth-root endpoint.

To prove this let \(K=\mathbf Q(i,\sqrt3)=\mathbf Q(\zeta_{12})\),
\(\alpha=(1+i)/(2\sqrt3)\) and choose \(\theta^k=\alpha/m\).
Then \(K\subset L=\mathbf Q(\theta)\) since \(6\alpha^2=i\)
and \((1+i)/(2\alpha)=\sqrt3\). At \(q=2,3\), put
\(a_q=1+2v_q(m)\). The decomposition of U gives
\(\gcd(k,a_2,a_3)=1\) by \(d=1\).

By Capelli's binomial irreducibility criterion the displayed
polynomial is irreducible over the rationals. The number
\(-1/(36m^4)\) is negative and cannot be an odd p-th power for any
prime \(p\mid k\), because its valuations \(-2a_2,-2a_3\) cannot
both be divisible by p. The exceptional form \(-4z^4\) is excluded
by the valuation at three. Thus \([L:K]=k\).

Let \(t=|\theta|^2\). Then \(t^k=1/(6m^2)\), and
\([\,\mathbf Q(\sqrt3,t):\mathbf Q(\sqrt3)\,]=k\).
Indeed a square root of \(1/(6m^2)\) would give \(\sqrt6\) in
\(\mathbf Q(\sqrt3)\). An odd p-th power with \(p\mid k\) would,
after taking norms, force p to divide both \(a_2,a_3\).
The exceptional form is impossible over this real field.

Now suppose \(w=\sum_{j=0}^{k-1} b_j\theta^j,\ b_j\in K\)
has modulus one at every embedding fixing K. Averaging the squared
absolute values over the k substitutions
\(\theta\mapsto\zeta_k^\ell\theta\) cancels the cross terms and gives
\[
                     1=\sum_{j=0}^{k-1}|b_j|^2 t^j .
\]
Since \(|b_j|^2\in\mathbf Q(\sqrt3)\), the degree just proved
forces \(b_j=0\) for \(j>0\). Thus \(w\in K\). This covers every
root of unity. K has degree four and already contains all twelfth
roots, so it cannot contain any additional ones.

The same conclusion holds with several independent formal chunks
\(U=m\prod X_j^{k_j}\). A unimodular change of Laurent monomials
makes the product one variable to the power \(\gcd_j k_j\).
The other variables are transcendental and supply no new algebraic
constants. The replay also checks 270 small binomial cases. In the
irreducible cases it verifies the real-field degree by factoring the
product of the two translates by \(\pm\sqrt3\).

## One numerical label

A formula at a single N can evade a formal argument. Here is a
separate size bound. Suppose \(A(U)/B(U)\) is a quotient of integer
Laurent polynomials with B invertible modulo N. Assume each has sum
of absolute coefficients at most \(2^{64}\), and all exponents
together span width W. Shift both by the same power to put them in
\([-W,0]\).

Use the ring \(\mathbf Z[\zeta_{12}]=\mathbf Z[i,\zeta_3]\),
reducing i to I and \(\zeta_3\) to \((S-1)/2\) with
\(S=(I-1)/(2U)\). These satisfy the defining relations, giving a
homomorphism modulo N. The algebraic integer
\(Z=\sqrt3(1-i)\) reduces to \(U^{-1}\) and has absolute value
\(\sqrt6\) at all four embeddings. The shifted polynomials thus give
algebraic integers a and b of conjugate absolute values at most
\(M=2^{64}(\sqrt6)^W\).

Let \(\lambda=i(\epsilon\sqrt{-3}-1)/2\) be the algebraic endpoint,
with the sign from the [base-five rule](grid_parallel_sqgenerate.md).
If the quotient supplies a p-th root of this endpoint modulo N for
\(p=2\) or 3, \(a^p-\lambda b^p\) reduces to zero. It is nonzero in
K since \(\lambda\) is primitive of order twelve. Its integer norm
therefore gives
\[
                     N\le(2M^p)^4.
\]
Using \(N>36\cdot 2^{4H}\) forces width at least **32,127,382**
for a square root and **21,418,238** for a cube root. This excludes
short Laurent formulas of the stated height. Repeated squaring can
reach large width quickly, so the bound gives no comparable lower
bound on the runtime of arbitrary algorithms.

~~~sh
rtk proxy nice -n 19 env VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqprimitive.py
~~~
