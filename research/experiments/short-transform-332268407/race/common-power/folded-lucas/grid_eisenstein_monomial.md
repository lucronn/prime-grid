# A common base-two test on 21,235,644 labels

One common exponent and an ordinary gcd give the product of all primes
in any subset of this grid. An oriented gcd reduced modulo 2 gives the
prime count modulo 3. Computing either answer directly at full scale
remains expensive. Even after allowing every possible shared factor,
the whole grid needs **over 881 TB** for a dense residue.

[Replay](grid_eisenstein_monomial.py) · [Earlier grid](grid_eisenstein_slice.md)

## Why changing the base on the earlier grid loses primes

Write \(\omega^2+\omega+1=0\), \(h=1+2\omega=\sqrt{-3}\).
For \(N=1+4^j3^p\) with \(j\ge1\) and p prime above 3, put
\(t=2^j3^{(p-1)/2}\), \(\pi=1+th\). If N is prime, cubic reciprocity
for the primary elements 2 and \(-\pi\) gives
\[
 (2/(-\pi))_3= ((-\pi)/2)_3=1
\]
since t is even. Thus 2 is a cube. Moreover every prime divisor q of
N satisfies \((-3)^p2^{2j}=1\bmod q\). Comparing the factors of 3 in
the two orders gives
\[
 v_3(\operatorname{ord}_q3)=
 \max(0,v_3(\operatorname{ord}_q2)-v_3(j)).
\]
Every monomial in 2 and 3 has at most the 3-primary order of 2.

Over prime p from 5 to 399 and \(1\le j\le\min(p,80)\), the 77 prime
labels had deficits \(p-v_3(\operatorname{ord}_N 2)\) of 1, 2, 3 and
4 in 54, 15, 5 and 3 cases respectively. On rows \(P\le p\le Q\) and
columns \(1\le j\le J\), one can tolerate a loss of \(\ell<P\) at the
first row. For any subset product L compute
\[
 X=2^{4^J3^{P-\ell-1}},\quad Y=2^{4^J3^Q}\pmod L,\qquad
 \frac{\gcd(L,Y-1)}{\gcd(L,X-1)} .
\]
If \((1+3^{P-\ell})^2>\max N\), this quotient selects precisely
the prime labels with \(v_3(\operatorname{ord}_N2)\ge P-\ell\).
When \(X=1\bmod q\) the valuations cancel since the exponent ratio
is a power of 3 and \(q\ne3\). Otherwise a contributing prime q is 1
modulo \(3^{P-\ell}\), as is the complement \(N/q\), forcing \(N=q\).
On the row \(p=31,\ j=1,\ldots,8\) the quotient is 1 for \(\ell=1\).
For \(\ell=2\) it recovers the prime 39,531,097,362,172,609 at \(j=3\).
Its deficits for 2 and 3 are 2 and 3 respectively.

## Four positions per split-prime pair

Set
\[
 B=65536,\quad A=\operatorname{lcm}\{n\le2B:\gcd(n,6)=1\},\quad
 m=104556567,\quad U=3^m,\quad Z=UA^2 .
\]
A has 189,091 bits and \(U>4A^4+1\). Take each pair \(r<s\) among
the 3,259 primes up to B congruent to 1 modulo 3. For \(d=rs\)
use every positive odd pair \(a,b\) with
\[
 a^2+3b^2=4d,\qquad \gamma=(a+bh)/2.
\]
For \(r=7,s=13\) these are \((1,11),(11,9),(17,5),(19,1)\).

Unique factorization in the Eisenstein integers gives four choices
of prime factors above r and s, each with six unit associates. For
each choice, two associates reduce to each of the three nonzero
elements of \(\mathbb F_4\) modulo 2. The 16 elements reducing to
\(\omega\) or \(\omega^2\) have a and b odd. Conjugation and negation
reduce the 16 to four positive pairs. The replay generates them with
two products and rotations by \(\omega\).

Here \(3\nmid a\), and any prime dividing a and d would also divide
b and have its square dividing d. Thus \(a^2/d\) is reduced and
distinguishes all \(4\binom{3259}{2}=21,235,644\) positions. Both a
and d divide A. Define
\[
 \pi=1+Za/\gamma=1+(Za/d)\bar\gamma,\qquad
 N=\operatorname{Norm}\pi=1+Z(Z+1)a^2/d.
\]
Then \(4dN=a^2(1+2Z)^2+3b^2\). Each N is odd and 1 modulo \(UA\),
so every prime divisor exceeds 131,072. Since \(0<a^2/d<4\),
\[
 Z^2/B^2<N<9Z^2 .
\]
The binary precision of 128 bits used for interval logarithms gives
\(99999999.24289<\log_{10} N<100000009.83010\).
The grid spans a range within **100,000,000 to 100,000,010 digits**.

## Why one power works

Choose \(\epsilon=+1\) if \(a+b=0\bmod4\), and \(-1\) otherwise.
Replace b by \(\epsilon b\) in \(\gamma,\pi\) so that
\(\gamma\equiv\omega\bmod2\). Since \(Za/d\) is odd,
\(\pi\equiv1+\bar\gamma\equiv\omega\bmod2\).
Also \(\pi\equiv1\bmod3\). If N is prime, cubic reciprocity gives
\[
 2^{(N-1)/3}\equiv(2/(-\pi))_3= ((-\pi)/2)_3=\omega\pmod\pi .
\]
Thus 2 is always a noncube at a prime label. From
\(\pi\gamma=\gamma+Za\) the individual check with \(Y=2^{(N-1)/3}\)
is
\[
 \gcd(b,N)=1,\qquad b(2Y+1)+\epsilon a(1+2Z)=0\bmod N.
\]
Squaring gives \(Y^2+Y+1=0\bmod N\) using the formula for \(4dN\).

For any subset product L take
\[
 E=A^2 Z(Z+1)/3,\quad X=2^E\bmod L,\quad G=\gcd(L,X^2+X+1).
\]
The multiplier \(E/((N-1)/3)=d(A/a)^2\) equals 1 modulo 3.
Thus \(X=\omega\bmod\pi\) at every prime label.

Conversely, if a prime q divides N and \(X^2+X+1\), the order of
X modulo q is 3. Since \(v_3(E)=m-1\), this forces \(q=1\bmod U\).
If q is proper, \(N=(1+Uu)(1+Uv)\) for positive integers u and v.
With \(s=A^2a^2/d,\ R=A^4a^2/d\), expansion gives
\[
 u+v+Uuv=s+UR.
\]
Since \(s<4A^2<U\), we have \(uv\le R\) and
\(u+v\le uv+1\le R+1<U\). Hence \(u+v=s,\ uv=R\), impossible since
\[
 s^2-4R=A^4(a^2/d)(a^2/d-4)<0.
\]
The same proof works for Y. In particular a prime label cannot divide
any other label. G is precisely the product of all prime labels, even
when composites share factors. Writing \(V=2^{A^4 3^{m-1}}\bmod L\)
also gives \(X=V\cdot V^Z\bmod L\).

## Two output bits

For \(\Pi=\prod\pi\), normalize the Eisenstein gcd
\(D=\gcd(\Pi,X-\omega)\) by the unique unit making it 1 modulo 3.
Every contributing prime divides \(X^2+X+1\), so D is exactly the
product of the chosen \(\pi\) at prime labels. Consequently
\(D\bmod2=\omega^k\) for k hits. If this residue indicates a nonzero
count modulo 3, querying one half and inferring the other finds a
prime within 25 more queries. A multiple of three hits is invisible
to this first query.

The reduced checks used 128 batches with 512 label evaluations.
FLINT found 20 prime occurrences, 12 with positive sign and 8 with
negative sign. One batch contained multiple primes. The replay
compared both individual tests, the common gcd and the two ways of
forming X. It also computed the normalized gcd of \(\Pi\) with G,
verified its norm G, divisibility into \(X-\omega\), and its predicted
value modulo 2. The full-size checks covered parameters, the split
primes, A by two methods, and the size bounds. The full-size prime
count remains unknown.

## Scale under an illustrative density model

Assign independent probabilities
\(p_i=1/(\log N_i\prod_{q\le 2B}(1-1/q))\) with q prime.
The endpoint estimates give **85.57%** for at least one hit, or
7,603,006 trials for 50% and 4.15 seconds per trial over a year.
If \(p_*\) is the lower endpoint probability and n is the number
of positions, the roots-of-unity filter gives
\[
 \Pr(k\ne0\bmod3)=\tfrac23\left(1-\Re\prod_i(1-p_i+p_i\omega)\right)
 \ge\tfrac23\left(1-(1-3p_*(1-p_*))^{n/2}\right)>0.6301.
\]
These probabilities depend on unverified density and independence
assumptions for this family.

## How much sharing can the modulus gain?

For any prime q dividing two or more labels, the identity for \(4dN\)
makes \((b/a)^2\) constant modulo q. Choose the sign of each b so
all \(b/a\) agree modulo q. These signs are local to this argument.
The signed angles \(\theta_i=\arctan(\sqrt3 b_i/a_i)\) are distinct
because equal slopes would give equal \(a_i^2/d_i\). Every pair obeys
\[
 0<q\le |a_i b_j-a_j b_i|/2
 =\frac{2\sqrt{d_i d_j}}{\sqrt3}|\sin(\theta_i-\theta_j)|
 \le\frac{2 B^2}{\sqrt3}|\theta_i-\theta_j| .
\]
In particular \(q<2B^2=2^{33}\). Since \(q>2B\), the square
\(q^2>2^{34}\) cannot divide both labels. Otherwise the same signed
slopes would agree modulo \(q^2\) since their sum is nonzero modulo
q, contradicting the determinant bound.

Let \(n_q\) count labels divisible by q in any subset. Its loss in
passing from the product to the lcm is exactly \(n_q-1\) powers of
q when \(n_q\ge2\). The angles lie in an interval of length \(\pi\),
so \(n_q-1\le 2\pi B^2/(\sqrt3 q)\). For \(H=2^{33}\), using
\(\lfloor H/q\rfloor\ge H/(2q)\) in \(H!\) gives
\[
 \sum_{q\le H,\ q\ \mathrm{prime}}\frac{\log_2 q}{q}
 \le 2\log_2(H!)/H\le 66 .
\]
The total loss is below \(3.63 B^2\cdot66\), rounded up to
1,028,988,264,776 bits. Each label contributes over 332,192,806 bits
before this deduction. The lcm for **any** 7,603,006 labels therefore
exceeds 315.57 TB. For all labels it exceeds 881.66 TB.

An ordinary addition chain for E needs at least 332,192,804 products
since each multiplication can at most double the largest exponent.
Writing one dense residue per product at 320 GB/s costs over **10,388
years** for the modeled half-chance batch and **29,022 years** for
the whole grid. The same traffic lower bound applies in aggregate
to partitions all evaluating E this way, since the product of their
lcms is a multiple of the total lcm. Only the direct dense computation
is priced here. A faster way of computing the two output bits remains open.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_eisenstein_monomial.py
~~~
