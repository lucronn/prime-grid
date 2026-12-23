# Two archived primes suffice for every surviving product

Across the 939 [product candidates](grid_inspector_transfer.md) at
\(S=83{,}048{,}200\), a pass with one seed each takes **17.74% fewer
main squarings** by checking only two factors. Each row takes 332,192,811
main squarings. This is still one full-length test. The counts exclude
short products, inversions, gcds and seed retries. Primality of the 939
candidates remains open. [Replay](grid_inspector_change.py)

## Criterion

Take two distinct archived Mersenne primes \(B=2^b-1,\ P=2^p-1\)
with \(b<p\). Put \(T=BP,\ Q=TR,\ N=1+(8Q)^4,\ H=T^4\).
Require \(T>8R\), so \(H^2>N\). For the archived products
\(T>2^{p+b-2}, R\le2^{S-p-b}\), so \(2(p+b)\ge S+5\) suffices.
The two largest exponents on each surviving row have sums ranging
from 50,001,534 to 82,806,024.

Write \(A=y^{T^3}\bmod N\). Check

\[
 A^T=-1\bmod N,\qquad (A^P+1)(A^B+1)\ne0\bmod N.
\]

Some prime power \(q^e\parallel N\) sees a nonzero product. There
\(y^H=-1\) but neither \(y^{H/B}\) nor \(y^{H/P}\) equals minus one.
The order divides \(2H\) and is even. If it divided \(2H/B\), the
odd exponent \(H/B\) would give the unique element of order two
modulo the odd prime power. Likewise for P. Therefore the order is
\(2H\). Since \(q\nmid2H\), this forces \(H\mid q-1\). As
\(N=1\bmod H\), the complement \(N/q\) is also one modulo H.
If both were greater than one their product would exceed \(H^2\).

At prime N, choose \(a=3w^2\) with w a unit. Here \(N=17\bmod24\)
so a is a nonsquare. Let \(y=a^{2048R^4}\). Then
\(y^H=a^{(N-1)/2}=-1\). Uniform w makes y uniform on the H roots
of this sign equation, and the fraction passing both comparisons
is \((1-1/B)(1-1/P)\). A failed sign from this seed rejects N.
A missing order component can require a fresh seed.

## The checkpoint removes the second branch

Check \(\gcd(A,N)=1\) and compute
\(U=A^{2^b}, V=A^{2^p}, W=A^{2^{p+b}}\) in one squaring chain.
The cleared checks are exactly

\[
 WA+VU=0,\qquad (V+A)(U+A)\ne0\pmod N.
\]

The producer uses \(11+4(S-p-b)\) main squares, ranging from
968,715 to 132,186,675 for the two largest factors. Verification
uses \(3(p+b)\) for A and \(p+b\) more for the final checks.
Each Mersenne power of index j costs j squares and a division.
One may instead choose a smaller sufficient pair to shorten verification.
The sum \(4S+11\) stays fixed.

| One pass across all 939 rows | Main squares |
|---|---:|
| Previous fourth-root proposal and weighted tree | 379,197,522,842 |
| Two-prime proposal and single chain | 311,929,049,529 |

The previous count uses \(3S+8+3\) plus the weighted tree cost and
the minimum exponent per row, even granting its extra leaf squares free.

## Limit on changing the producer

At prime N there are exactly \(\varphi(H)\) accepting residues. Consider
a uniform field unit as input to a producer. Allow up to \(2^c\) possible
algebraic programs selected by any side information. A program may have
affine equations, products, valid divisions and arbitrary radical choices.
Charge each equation the logarithm base two of its total degree, so
products, divisions and square roots cost one each. Bound each program's
total charge by t. Assume the transcript has dimension at most one over
the algebraic closure, and that the output varies on every curve
component with varying input. Regular straight-line programs with
nonconstant output have these properties. Fixed proposals and branches
that already encode a constant witness fall outside the bound.

By affine Bézout, the sum of component degrees is at most \(2^t\) for
each program. Each output hyperplane cuts a varying component in at most
its degree many points. Each constant-input component contributes at
most one seed. Thus at most \(2^{t+c}\varphi(H)\) seeds can succeed.
For success on at least half the units this gives

\[
 2^{t+c}\ge\frac{N-1}{2\varphi(H)}
 >2048R^4>2^{10+4(S-p-b)} .
\]

The last inequality uses \(R/2^{S-p-b}\ge1-43/2^{61}\).
For ordinary arithmetic alone the integer charge therefore reaches
at least \(11+4(S-p-b)\). If the program also checks the sign by
a final affine equality after the arithmetic, the same argument counts
one hyperplane per program. The sign equation cannot hold identically
on a varying-output component. Thus \(2^{t+c}\ge (N-1)/2\) for the
combined program, requiring integer charge at least \(4S+11\).
This argument concerns seed-dependent algebraic proposals and explicit
sign checks. Changing the accepted set or using special fixed seeds
needs a separate analysis.

## Reduced checks

For pairs of Mersenne exponents from 5, 7, 13, 17, 19, 31 and
odd \(R\le309\) prime to three satisfying the size condition, FLINT
classified 82 primes and 1,463 composites. The checkpoint and direct
powers agreed. Seed one certified 81 primes and seed two certified
the other. Raising each passing witness to \(B^4\) or \(P^4\) kept
the sign but caused rejection in all 164 damaged controls.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B grid_inspector_change.py
~~~
