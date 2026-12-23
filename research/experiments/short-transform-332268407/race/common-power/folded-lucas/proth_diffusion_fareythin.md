# A reciprocal bound for primes represented with a large power of two

For any \(1\le H\le42\), put \(R=2^H\) and \(Y=2^{166\,096\,435}\).
Let \(\mathcal P_R\) contain the primes represented by either of
\[
             F_g(b,c)=g b^2+(58/g)R^2 c^2,\qquad
             g\in\{1,29\},\quad b,c\in\mathbb Z_{>0}.
\]
Then
\[
           \boxed{\displaystyle
           \sum_{\substack{p\le Y\\p\in\mathcal P_R}}\frac1p
              <\frac{164}{R}<\frac{560}{R}.}
\]
These are the [pool forms](proth_diffusion_fareypool.md) with
second coordinate divisible by \(R\), corresponding to
[phase valuation](proth_diffusion_fareyphase.md) at least \(H\).
The bound is unconditional. It concerns a reciprocal sum over
primes. Converting it to a frequency for a finite list of candidate
integers requires a separate argument. [Replay](proth_diffusion_fareythin.py)

## The local counts

Let \(A(X)=\#\{p\le X:p\in\mathcal P_R\}\). Enclose the positive
lattice points for each \(g\) in the box
\[
        1\le b\le B_g=\sqrt{X/g},\qquad
        1\le c\le C_g=\sqrt{Xg/58}/R .
\]
In particular \(A(X)\le\sum_g B_g C_g=2X/(\sqrt{58}R)\).

Write \(\chi(n)=(-232/n)\) for the Kronecker symbol. This is a
character modulo 232 by \(\chi(n)=(-8/n)(n/29)\).
For a prime \(p\) the number of pairs of residues modulo \(p\)
with \(F_g(b,c)\equiv0\bmod p\) is
\[
             \rho(p)=1+(p-1)(1+\chi(p)).
\]
For \(p\nmid58\) the origin contributes one and for \(c\ne0\)
the ratio \(g b/(R c)\) must square to \(-58\).
At 29 one variable must vanish. At two the condition is \(b=0\bmod2\),
so \(\rho(2)=2\) independently of \(R\).
For squarefree \(q\) the counts multiply by the Chinese remainder
theorem. In particular \(\rho(q)\le q^{3/2}\), since
\(2p-1\le p^{3/2}\) for \(p\ge3\).

Put \(\alpha(q)=\rho(q)/q^2\) on squarefree integers and define
multiplicative \(h\) there by \(h(p)=\alpha(p)/(1-\alpha(p))\).
Use \(\alpha(1)=h(1)=1\). For each box write \(A_{g,q}\) for
the number of pairs with \(q\mid F_g(b,c)\). Each coordinate
count in one residue class differs from its length divided by
\(q\) by at most one. Consequently
\[
 \left|A_{g,q}-B_g C_g\alpha(q)\right|
       \le \rho(q)\left((B_g+C_g)/q+1\right).                    \tag{1}
\]

## A lower bound for the sieve denominator

All sums involving \(h,\alpha\) below use squarefree indices.
For real \(z\ge4096\) set \(G(z)=\sum_{d\le z}h(d)\).
With \(a(m)=\sum_{j\mid m}\chi(j)\), all \(a(m)\) are nonnegative
by multiplicativity and the geometric sums on prime powers.
In the split, inert and ramified cases respectively,
\[
    1+h(p) = \frac1{1-\alpha(p)}
            = \begin{cases}
                (1-1/p)^{-2} & \chi(p)=1,\\
                (1-1/p^2)^{-1} & \chi(p)=-1,\\
                (1-1/p)^{-1} & \chi(p)=0 .
              \end{cases}
\]
In particular \(h(2)=1\). Each value equals
\(\sum_{i\ge0}a(p^i)/p^i\). If \(\operatorname{rad}(m)\)
is the product of the distinct primes of \(m\), then
\[
 G(z)=\sum_{\operatorname{rad}(m)\le z}\frac{a(m)}m
 \ \ge\ T(z)=\sum_{m\le z}\frac{a(m)}m
       =\sum_{j\le z}\frac{\chi(j)}j H_{\lfloor z/j\rfloor}.
\]
Here \(H_n=\sum_{i=1}^n1/i\) denotes a harmonic number.

Let \(M=232\). One full period of \(\chi\) has sum zero and
prefix sums between \(-4\) and \(8\). The replay checks
\[
     A_0=\sum_{j=1}^M\frac{\chi(j)}j>\frac25,\qquad
     B_0=\sum_{j=1}^M\frac{\chi(j)\log j}j<-\frac35 .
\]
The weight \(H_{\lfloor z/j\rfloor}/j\) is decreasing, so summation
by parts bounds the tail beyond \(M\) below by
\(-4(1+\log z)/M\). For \(x\ge1\),
\(\left|H_{\lfloor x\rfloor}-\log x-\gamma\right|\le2/x\),
where \(\gamma\) is Euler's constant. Indeed \(H_n-\log n\)
decreases to \(\gamma\) and \(H_n-\log(n+1)\) increases to it.
Hence
\[
 \begin{aligned}
 T(z)&\ge A_0(\log z+\gamma)-B_0-2M/z-4(1+\log z)/M\\
     &>\left(\frac25-\frac4M\right)\log z
                 +\frac35-\frac{2M}{4096}-\frac4M
       >\frac38\log z .                                         \tag{2}
 \end{aligned}
\]

## Selberg upper bound in both boxes

For squarefree \(d\le z\), take the weights
\[
   \lambda_d=
   \frac{\mu(d) h(d)}{G(z)\alpha(d)}
   \sum_{\substack{j\le z/d\\(j,d)=1}}h(j).
\]
Here \(\mu\) is the Möbius function. Then \(\lambda_1=1\) and
\(|\lambda_d|\le1\) since \(h(d)/\alpha(d)=\sum_{r\mid d}h(r)\)
and the products \(rj\le z\) in the expanded numerator occur
only once. The identities
\[
 \alpha([d,e])=\alpha(d)\alpha(e)\sum_{r\mid(d,e)}\frac1{h(r)},
 \qquad
 \sum_{\substack{d\le z\\r\mid d}}\lambda_d\alpha(d)
                 =\frac{\mu(r)h(r)}{G(z)}
\]
give
\[
          \sum_{d,e\le z}\lambda_d\lambda_e\alpha([d,e])
                         =\frac1{G(z)} .
\]
The first identity follows prime by prime, with \([d,e]\) the
least common multiple. For the second, collect terms by \(m=dj\).
The inner sum of \(\mu(d)\) over \(r\mid d\mid m\) vanishes
unless \(m=r\), when it equals \(\mu(r)\).

Every occurrence of a prime value above \(z\) has weight
\((\sum_{d\le z,\ d\mid F_g(b,c)}\lambda_d)^2=1\).
All other values have nonnegative weight. Sum over both boxes,
expand, use (1), and add the crude \(A(z)\) for smaller primes.
There are at most \(z^2\) index pairs with \([d,e]\le z^2\),
and \(B_g+C_g\le2\sqrt X\). Thus
\[
 \begin{aligned}
 A(X)&\le \frac{2X}{\sqrt{58}R G(z)}+4\sqrt X\,z^3+2z^5+z .
 \end{aligned}
\]
Take \(X\ge X_0=2^{320}\), \(z=X^{1/10}\). The three error
terms sum to at most \(7X^{4/5}\). Using (2) and the fact that
\(X^{-1/5}\log X\) decreases for \(\log X>5\), we obtain
\[
 \frac{R\log X}{X} A(X)
       \le \frac{160}{3\sqrt{58}}+
              \frac{7\cdot2^{42}\cdot320\log2}{2^{64}}
       <7.004<8 .
\]

## Summing the reciprocals

Partial summation gives \(A(Y)/Y+\int_1^Y A(X)X^{-2}\,dX\).
Use the box areas below \(X_0\) and the sieve estimate from
\(X_0\) upwards. After multiplication by \(R\) the result is at most
\[
 \frac{2\cdot320\log2}{\sqrt{58}}
 +8\log\left(\frac{166\,096\,435}{320}\right)
 +\frac8{166\,096\,435\log2}
 <163.528 .
\]
This proves the stated bound simultaneously for all 42 choices.

## Verification

The replay uses exact rational arithmetic and 128-bit Arb balls.
The area and error coefficient before rounding to eight is
\(7.00337993305\ldots\), and the final reciprocal coefficient
is \(163.52746257887\ldots\). The checks include 296 modular
root counts, direct harmonic convolution through 4096 and exact
weight identities for \(z=13,29,64,128\). Six boxes at level
29 gave 624 remainder checks and 776 prime occurrences above
the level. Direct squared weights agreed with the expanded sums.

The low-priority one-thread M4 replay used 0.1032 internal CPU
seconds, 1.06 seconds elapsed, 0.25 user seconds, 0.11 system
seconds and 32,260,096 peak resident bytes. A character-period
pilot was additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareythin.py
~~~
