# A seven-bit coefficient for quartic prime candidates

Let \(z\ge7\) be odd and coprime to three, \(w=z^2\), and
\(N=w^2-w+1\). Write \(A(n)=[q^n]\,q\prod_{j\ge1}(1-q^{6j})^4\).
The coefficient is even at these indices. Read
\[
        A(N)/2\equiv(w+1)/2\pmod{96}.
\]
Every prime passes. Any composite pass requires **at least 17 prime
factors with multiplicity**. A 938-bit example attains 17.

The [unweighted count modulo 30](grid_order_new_theta36_count.md)
raises the minimum to 19. An 830-bit composite passes that count
and fails the weighted test. A [separate linear family](grid_order_new_theta36_line.md)
uses at most 23 adaptive parity queries. The full-size cost of
computing even one answer remains unresolved.

For the fresh window below, the probability of any composite passing
among **67,108,864** positions is below **\(2.903\cdot10^{-40}\)**
over one shared random offset. The bound concerns false passes only.
It gives no prime-density estimate. The [existing grid](grid_order_new.md)
also meets the deterministic exponent condition with \(z=r^M\), but
the probability calculation requires the new distribution.

The direct sparse read fails early. The two visible contributions
already sum to the prime target for every candidate. They are the only
terms in two windows each spanning at least \(z-1\) units, or over
\(2^{83,048,204}\) odd indices apiece at the new full size. Efficient
coefficient extraction remains open. [Replay](grid_order_new_theta36.py)

## Exact expansion and the empty windows

Set \(E(t)=\prod_{j\ge1}(1-t^j)\). Euler's pentagonal theorem for
\(E(t)\) and Jacobi's triangular identity for \(E(t)^3\), at \(t=q^6\),
give
\[
 A(N)=\sum_{s^2+3d^2=4N}\chi_{12}(s)\chi_{-4}(d)d ,
\]
over positive odd s,d. Here \(\chi_{12}\) is \(+1,-1,-1,+1\) on
1,5,7,11 modulo 12. The two terms \((2w-1,1),(w-2,w)\) contribute
1 and w since \(w\equiv1\bmod24\).

* If \(d\le z\), any smaller odd s than \(2w-1\) requires
  \(3(d^2-1)\ge8w-8\), impossible.
* If \(d=w+e\) with \(|e|\le z/2\), e is even. Put \(T=w-2-3e\).
  Then \(T^2-s^2=12e(e+1)\). For nonzero e this lies strictly between
  zero and \(4T-4\), since \(12e(e+1)\le3(w-1)<4w-6z-6\le4T-4\).
  There is no odd square between \((T-2)^2\) and \(T^2\).

In particular any truncation to those windows would accept every
composite. A dense computation of \(E(t)^4\) needs the index
\((N-1)/6>2^{332,192,816}\) in the new window.

## From weights to the exponent restriction

Take \(s=x-3y,\ d=x+y\), allowing signs. Conversely choose relative
signs making \(s=d\bmod4\), then choose the common sign so \(x>0\).
Both signs of y together contribute \(2\chi_{-3}(x)x\) for
\(x^2+3y^2=N\), since \(\chi_{12}=\chi_{-3}\chi_{-4}\).
The axis \(y=0\) is absent as N lies strictly between successive
squares. Each prime \(p\mid N\) is 1 modulo 12 by the order of z.

In the Eisenstein integers, every ideal of norm N has one generator
\(x+y\sqrt{-3}\) with x odd, y even and \(x=1\bmod3\). Indeed reduction
of the units modulo 2 covers the three nonzero classes, so first choose
the generator equal to 1 modulo 2, unique up to sign. This puts both
coordinates in the integers. The norm modulo four forces x odd and y
even. Choose the sign by x modulo three. These choices multiply.
Consequently \(A(N)/2\) sums the normalized real coordinates x over
one representative from each conjugate pair. There are
\(C=\tau(N)/2\) pairs by unique factorization and splitting at all
prime divisors, where \(\tau\) denotes the divisor count.

The visible generator has
\[
 x_0=(w+1)/2,\qquad y_0=(w-1)/2 .
\]
Because \(x_0-y_0=1\), for every \(p_i^{e_i}\parallel N\) this generator
uses all \(e_i\) copies of one orientation
\(\alpha_i=a_i+b_i\sqrt{-3}\) above \(p_i\). In particular a prime gives
exactly \(A(N)=w+1\). Conjugating any subproduct \(\beta\) of the
visible generator \(\beta\gamma\) changes x by \(6b_\beta b_\gamma\),
where b denotes the coefficient of \(\sqrt{-3}\). Both b values are
even. Thus \(A(N)\equiv x_0\tau(N)\bmod48\), and the seven-bit test
requires \(\tau(N)=2\bmod48\) since \(x_0\) is coprime to six.

Exactly one exponent is then odd and it is 1 modulo four. No exponent
is 2 modulo three. For at most 18 factors with multiplicity, the
partitions with \(\prod_i(e_i+1)=2\bmod48\) are
\[
   (1),\quad (1,4,4),\quad(1,6,6),\quad(9,4),\quad(1,4,4,4,4).
\]
The replay checks the entire list. To distinguish the middle three
let \(u_i=(b_i/2)/a_i\bmod4\), \(T=\sum e_i u_i\),
\(t=\sum k_i u_i\), where \(k_i\) counts factors conjugated at \(p_i\).
The expansion of \(b_\beta/2\) modulo four keeps only its linear terms,
giving \(t\prod a_i^{k_i}\), and similarly for \(\gamma\). Also
\(\prod a_i^{e_i}=x_0\bmod4\), so the normalized term satisfies
\[
                  x/x_0=1+24t(T-t)\bmod96 .
\]
Here T is even because \(4\mid y_0\). Enumerate all \(u_i\bmod4\)
subject to that condition. For the odd exponent use \(0\le k_i< (e_i+1)/2\),
and elsewhere \(0\le k_i\le e_i\), selecting one allocation per pair.

| Exponents | Possible sums modulo 96 after dividing by \(x_0\) |
|---|---|
| 1, 4, 4 | 25, 73 |
| 1, 6, 6 | 25, 49, 73 |
| 9, 4 | 25, 73 |

None equals one. The last partition with 17 factors really can pass.
With \(z=11^{36}\cdot1113764709820390112400711691650367\),
\[
                 N=(13\cdot73\cdot97\cdot193)^4 p
\]
where FLINT certifies the remaining integer p prime. All 625 pairs
give the required sum modulo 96. The replay independently checks
the sum with the prime-power recurrence
\(U_0=0,\ U_1=1,\ U_{j+1}=2a U_j-p U_{j-1}\) at a prime
\(p=a^2+3b^2\). The factor \(U_{e+1}\) sums the allocations
\(\sum_{k=0}^e\alpha^k\bar\alpha^{e-k}\). This example uses small
primes excluded by the full wheel.

## A shared random window

Set \(K=83,048,205,\ Z=2^K,\ W=2^{25},\ a=12,003,158\).
Let B be the product of the 515,654 primes \(p=1\bmod12\) up to W.
Put \(L=11^a B,\ D=11^{2a}\) and choose \(0<b<90\) with
\(Lb=67\bmod90\). Take the least t satisfying \(L(b+90t)\ge Z\).
Draw one integer j uniformly from \(0\le j<R=2^{28,000,000}\). For
\(0\le i<J=2^{26}\) use
\[
             z_i=L\big(b+90(t+j+i)\big).
\]
Interval logarithms give \(41,524,104<\log_2(11^a)<41,524,105\).
Using \(B<2^{25\cdot515654}\) gives \(90L(R+J)<Z\).
All positions are distinct, \(Z\le z_i<2Z\), \(D>z_i+1\), and
the candidates have 100,000,003 to 100,000,005 digits. Each is
coprime to the wheel and all its prime divisors exceed W.

Set \(X=2^{10,000,000},\ Y=2^{27,682,736}\). A composite pass must
have at least one of these properties:

* \(p^4\mid N\) with \(X<p\le Y\).
* \(p^8\mid N\) with \(p\le X\).
* \((pq)^4\mid N\) with distinct primes \(p,q\le X\).

Indeed \(Y^{12}>(2Z)^4>N\), so at most 11 prime copies exceed Y.
Every repeated prime has exponent at least four by the divisor-count
restriction. Without any listed property, at most one small prime
repeats and its exponent is at most six, since seven violates the
restriction. There is at most one exponent equal to one. This gives at
most 18 prime copies. The sole remaining composite partition would be
\((1,4,4,4,4)\). At least two of those four repeated primes must be
small, a contradiction.

For each fixed i and \(p>W\), the step \(90L\) is invertible modulo
\(p^e\). The polynomial \(z^4-z^2+1\) has at most four roots there,
by simple lifting at primes greater than three. The two-prime product
allows at most 16 classes by CRT. Each class modulo m has probability
at most \(1/m+1/R\). Using
\[
       S_e=W^{-e}+\frac{W^{1-e}}{12(e-1)}
\]
to bound the reciprocal power sum over all integers above W that are
one modulo 12, a union bound over the entire window gives
\[
 J\left(\frac4{3X^3}+4S_8+8S_4^2+
                \frac{4Y+4X+8X^2}{R}\right)
       < 2.903\cdot10^{-40}<2^{-128}.
\]
The terms involving X,Y,R including the leading J sum to less than
\(2^{-256}\). Independence between positions is unnecessary.

## Deterministic certificate and checks

The [twist calculation](grid_order_new.md#producing-a-witness-on-the-correct-twist)
applies with \(r=z,\ M=1\): \(z=4\bmod9,\ z=2\bmod5\) and
\((N-1)/12=2\bmod3\). At prime N the curve
\(y^2=x^3+125z\) has rational group \(E[w]\). Use
\([w/D]R\) from a rational seed R and check exact order D with the
multiples \(D,D/11\) as in the original abscissa test. A uniform
nonidentity seed works except with probability at most \(1/121\).
At each prime divisor p a passing point and its cubic rotation form a
basis of \(E[D]\) since 11 is inert. Frobenius acts by a common sign
on these points. The curve or its quadratic twist thus has at least
\(D^2\) rational points. Hasse gives \(p\ge(D-1)^2>\sqrt N\), proving
primality. This path is needed only on selected positions.

The replay verified 131,072 Euler-product coefficients modulo 192
against independent norm sums, including the odd index classes where
x is even. Direct Jacobi enumeration on 83 quartics gave 16 primes,
17 passes modulo four and exactly 16 modulo 192. The two visible
windows accepted all 83. The order check agreed with FLINT on 178
smaller positions with ten primes. The replay took 0.80 CPU seconds
on a low-priority thread. It checked the parameter bounds without
drawing the full-size random j or computing any prize-size coefficient.

For a second sample I used every odd z coprime to three from 257
through 509. Scanning positive even y and checking \(N-3y^2=x^2\)
by integer equality reproduced the full weighted Jacobi sum on all
85 inputs. The test agreed with FLINT on 16 primes and 69 composites.
Together the two consecutive samples cover 168 inputs. The separate
938-bit example above shows why a successful read still needs a proof.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36.py
~~~
