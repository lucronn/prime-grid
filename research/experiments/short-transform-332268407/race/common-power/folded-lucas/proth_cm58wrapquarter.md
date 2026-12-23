# A simultaneous quarter-power calculation

A single polynomial evaluated over an unfactored modulus gave
\((-58)^{(p+1)/4}\bmod p\) for each relevant prime \(p\).
One replay used a 612-bit product of 23 primes and a polynomial
covering 16,777,216 possible positions. Blocking needed 4,096
steps to build the transfer and 4,096 evaluation points. The
same calculation was much faster with tighter prior information
about the congruence of those primes. For both progressions tested
end to end, direct sieving was faster. [Replay](proth_cm58wrapquarter.py)

## Why the truncation is exact

Let \(A=-58\), \(4\mid m,\ a_0>0,\ D>0\). Supply an odd modulus
\(H\) coprime to \(mD!\). In the ring modulo \(H\), put
\[
 X=A^{m/4},\quad e=1/m-a_0,\qquad
 R=X^{a_0}\sum_{k=0}^{D-1}\binom ek (X-1)^k .
\]
For each prime factor \(p=m(a_0+j)-1\) of \(H\), \(0\le j<D\),
we have \(e=j\bmod p\). Its projected sum terminates at \(j\)
and equals \(X^j\), so
\[
 R=A^{(p+1)/4}\bmod p,\qquad R^2=A(A/p)\bmod p .
\]
For \(p\nmid A\) this recovers a root exactly when \((A/p)=1\).
On a squarefree product consisting of the indicated primes
coprime to \(A\), \(\gcd(H,R^2-A)\) extracts exactly those
with positive symbol. On arbitrary moduli the guarantee is
inclusion of the targeted positive primes. Other factors and
prime powers need their own checks.

The coefficient recurrence generalizes the
[return-probability transfer](proth_cm58wrapseries.md).
For \(c_0=1\) and \(s_0=0\) use
\[
 c_{k+1}=c_k(1-X)\frac{2k+2(a_0-1/m)}{2k+2},\quad
 s_{k+1}=s_k+c_k .
\]
As a function of the starting index, multiply the triangular
transfer matrices for one block of \(\lceil\sqrt D\rceil\)
steps, clearing each common denominator. Evaluate the three
nonzero polynomials at every block start. Compose their
values and divide by the final common denominator.
The polynomial evaluations use monic divisors, so no field
assumption on \(H\) is needed.

Substituting a scalar fractional power for the polynomial loses
a factor of \(X\). A formal evaluation \(X^{a_0}(X^e)\)
would have \(m\)-th power \(X\). The correct local power obeys
\(R^m=X^{p+1}=X^2\bmod p\). For nonzero \(X\) they agree
only when \(X=1\bmod p\). The replay checked both relations on
the 612-bit product at \(m=4\).

## Tests with and without a supplied prime product

Use \(B=2^{26}\), \(m=2^b\), \(D=B/m,\ a_0=D+1\).
Multiply every integer \(m(a_0+j)-1\) in the progression,
then strip all copies of primes up to \(D\) by repeated GCD
with the primorial. This produces a mixed modulus without a
primality test on the terms. Form the simultaneous power and
GCD. Compute the full prime list independently afterwards.
Both GCDs equalled the exact product of split primes.

| Quantity | \(b=18\) | \(b=16\) |
|---|---:|---:|
| Progression terms | 256 | 1,024 |
| Mixed modulus bits | 5,227 | 18,809 |
| Primes in the progression | 23 | 119 |
| Split primes | 12 | 65 |
| Verified index incidences | 20 | 92 |
| Product and purge CPU ms | 0.643 | 7.313 |
| Transfer and GCD CPU ms | 11.175 | 223.082 |
| Direct prime checks and roots CPU ms | 0.117 | 0.496 |

For \(G=\gcd(H,R^2-A)\), form both residues
\[
 i_\pm=\frac{\pm R/(58\cdot2^{166096403})-3073}{6}\pmod G .
\]
For verification, reduce those two residues at the individual
split primes and retain indices below \(B\). Every result matched
a separate Tonelli–Shanks computation and direct substitution in
\(1+29(3073+6i)^2 2^{332192807}\). The smaller progression is
contained in the larger one. Both are covered by the
[small odd part sieve](proth_cm58wrapplus.md), so they contribute
zero additional exclusions.

For the following comparison, supply the product of the 23
primes from the first progression. Every step divides \(2^{18}\).
All five evaluations gave the same residue on that product.

| \(b\) | Possible positions | Block length | CPU ms |
|---:|---:|---:|---:|
| 18 | 256 | 16 | 1.110 |
| 14 | 4,096 | 64 | 5.379 |
| 10 | 65,536 | 256 | 34.640 |
| 6 | 1,048,576 | 1,024 | 242.145 |
| 2 | 16,777,216 | 4,096 | 1,360.596 |

The wider progression controls the allowed position of a factor.
Only the 23 supplied primes participate in this comparison. Forming
the mixed modulus in the end-to-end method still visits every term.
At fixed \(m=4\), a dyadic interval ending at \(2^{166096435}\)
would have \(2^{166096432}\) positions and a block length of
\(2^{83048216}\). This method cannot reach that depth.

The replay also checked 288 literal binomial polynomials with
2,597 prime projections and an unrelated extra factor. The
earlier return-series replay reproduced its original digest.
One low-priority thread used 2.026 internal CPU seconds, 5.31
elapsed and 86,720,512 peak resident bytes in the final run.
Direct times are medians of seven runs. Pilot runs were additional.
GPU and Colab use was zero.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapquarter.py
~~~

