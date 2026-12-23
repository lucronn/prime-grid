# Computing the lifted root count by a divisor series

The [single-polynomial count](grid_sphere_shortlift.md) can be computed
from one sieve and a table of coprime divisor pairs. The calculation
works for repeated prime factors and for the exceptional cases where
a composite contributes to the count. It matched 56 literal root
enumerations and 10,741 independent checks by local factors.
[Replay](grid_sphere_liftseries.py)

On a dense test of **43,691** Proth inputs up to 36 bits, a shared
series pass took 14.96 ms versus 74.28 ms for separate Euler tests.
On the 11 admissible labels of a small rotation, extracting only the
selected coefficients took 41.26 ms versus 0.022 ms for Euler.
The projection still visits more than \(2^{166096377}\) prime rows
at prize size. This rules out a practical speedup from the explicit
series method on the sparse affine grid.

## From a count to two coefficient operations

Write \(T=2^k,\ Q=2T\) and let n be odd. Call a prime p marked
when \(p=1\bmod Q\). The lifted count is
\[
 F(n)=\#\{x\bmod n^2:x(x^T+1)^2=0\bmod n^2\}
     =\prod_{\substack{p^e\parallel n\\ p\ {\rm marked}}}(1+Tp^e).
\]
Define \(b(n)=1\) when every divisor of n is one modulo Q, zero
otherwise. This is equivalent to requiring every prime factor to
be marked. In particular \(b(1)=1\). Set \(A(n)=n b(n)\). Write
\[
 (f\star g)(n)=\sum_{\substack{de=n\\\gcd(d,e)=1}} f(d)g(e)
\]
for unitary Dirichlet convolution. In a coprime factorization into
T ordered factors each complete prime power must go into one slot.
Writing \(\omega(n)\) for the number of distinct prime divisors,
\[
 B(n)=A^{\star T}(n)=n b(n) T^{\omega(n)},\qquad
 F={\bf1}\star B,
\]
where \({\bf1}(n)=1\) for every n. In the last sum a marked prime
power can either contribute \(Tp^e\) or stay out. An unmarked prime
power can only stay out.

The T convolutions collapse to a single pair table. Work at the
indices \(n_j=1+Qj\). The table at j stores each unordered coprime
pair \(d,e>1\) with \(de=n_j\) and both d and e one modulo Q. Write
\(m_j\) for the number of stored pairs. At a supported \(j>0\)
every divisor is in the progression, so
\[
       2+2m_j=2^{\omega(n_j)}.
\]
This supplies the exponent for B. At an unsupported j set B to
zero. For \(j>0\), compute
\[
 F(n_j)=1+B(n_j)+\sum_{\{d,e\}\ {\rm stored\ at}\ j}(B(d)+B(e)).
\]
If one factor can contribute a nonzero B, its complement is also
one modulo Q. This explains why the restricted pair table suffices
even at unsupported indices. For example at \(Q=4,n=45\), the
unmarked prime three makes \(b(45)=0\), while the pair \(5,9\)
still contributes \(B(5)=10\), giving \(F(45)=11\).

## One Lambert sieve for the support

If a divisor of \(n_j\) differs from one modulo Q, its complementary
divisor does too. The smaller one has an unmarked prime factor
\(p\le\sqrt{n_j}\). Conversely any such factor disqualifies the index.
For each unmarked odd prime p let
\[
 e_p=p+\big((p^{-1}-p)\bmod Q\big),\qquad j_p=(pe_p-1)/Q .
\]
The inverse here is taken modulo Q. This gives the first index
with \(p\mid n_j\) and \(p^2\le n_j\). Thus \(b(n_j)\) is one
exactly when the following coefficient is zero over the integers,
\[
       [z^j]\sum_{p\ {\rm odd,\ unmarked}}\frac{z^{j_p}}{1-z^p}.
\]
The implementation clears the indicated arithmetic progressions in
a byte array. The affine variant starts with \(n_i=A+Di\equiv1\bmod Q\)
and clears only positions satisfying \(A+Di=0\bmod p\) and
\(A+Di\ge p^2\). It retains one byte per requested progression entry.

On the [shortlift grid](grid_sphere_shortlift.md), whenever all
composite labels avoid marked primes, \(b(N_a)\) is exactly the
prime flag. Then
\[
         F(P)=\prod_a(1+TN_a b(N_a))
\]
because each prime label occurs just once. On arbitrary inputs the
full table computes F for any requested index, including the index
of the product itself. Multiplying separate counts requires that
no marked prime divide two different inputs.

## Measured crossover

The dense control uses \(n=1+Qj,\ 1\le j<Q,\ j=1\bmod6\) at odd k.
Here \(n=17\bmod24\). A marked divisor of a composite forces its
cofactor to be one modulo Q too, contradicting \(n<(1+Q)^2\).
The support bit therefore gives the prime flag exactly. The second
control uses \(Q=2^{r+1}\) on all admissible coefficients C from the
[rotated family](grid_sphere_bandrotate.md) at \(b=2,j=-3\). Its
proper-divisor bound gives the same exactness. In both controls the
independent Euler test compares \(3^{(n-1)/2}\bmod n\) with \(n-1\).
Times are medians of three single-thread CPU measurements in ms.

| Dense k | Labels | Primes | Euler | Shared series |
|---:|---:|---:|---:|---:|
| 11 | 683 | 139 | 0.343 | 0.297 |
| 13 | 2,731 | 445 | 1.602 | 0.982 |
| 15 | 10,923 | 1,524 | 14.602 | 3.708 |
| 17 | 43,691 | 5,433 | 74.278 | 14.958 |

| Rotation r | Labels | Primes | Prefix entries | Euler | Shared series | Affine support |
|---:|---:|---:|---:|---:|---:|---:|
| 15 | 3 | 0 | 383,492 | 0.007 | 9.384 | 11.112 |
| 16 | 5 | 1 | 768,516 | 0.010 | 17.580 | 21.754 |
| 17 | 11 | 2 | 1,538,564 | 0.022 | 33.576 | 41.260 |

The timed series includes constructing the sieve and pair table.
The replay checks each rotation coefficient separately. The local
factor controls include 2,082 mixed cases with both marked and
unmarked prime factors.

## Why projecting the series still costs too much

At \(R=166096403,\ k=127\) even one requested label exceeds
\(2^{2R+4}\). A table through that label has more than
\(2^{332192682}\) entries. For \(d=1+Q\) alone, take
\(e=1+Qd\ell,\ \ell\ge1\). These are coprime to d and contribute
at \(j=1+d^2\ell\), giving more than \(2^{332192424}\) stored pairs.

Even after dropping this table and extracting only the support,
the explicit prime sieve reaches \(X=2^s,\ s=R+2=166096405\).
The central binomial coefficient satisfies
\[
   \frac{2^X}{X+1}\le \binom{X}{X/2}\le X^{\pi(X)} ,
\]
since each power of a prime contributes at most one to its valuation
in the binomial coefficient. Hence \(\pi(X)\ge(X-s-1)/s\).
Discarding every prime through 110 million and every integer one
modulo Q leaves more than
\[
      \frac{X-s-1}{s}-110000000-X/Q>2^{166096377}
\]
prime rows in this pass. Sharing those rows across the entire grid
still leaves this cost.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_liftseries.py
~~~
