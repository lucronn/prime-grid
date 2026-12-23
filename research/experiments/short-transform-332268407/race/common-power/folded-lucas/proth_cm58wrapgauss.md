# Thirteen Gaussian binomials give the primitive projector

Take the [quadratic prize list](proth_diffusion_fareypool.md)
\[
 n=1+29\cdot 2^M (3073+6i)^2,\quad
 M=332192807,\quad 0\le i<2^{26}.
\]
On every [survivor through \(2^{25}\)](proth_cm58band25.md)
write \(k_j=(n-1)/2^j\) and
\[
 F(X)=\frac{1}{1+X^3}\prod_{j=25}^{37}{n-1\brack k_j}_X,\qquad
 L=\sum_{j=25}^{37}(k_j-k_{2j}).
\]
The polynomial \(F\) is ordinary over \(\mathbf F_2\). One bit
decides primality on these inputs,
\[
 \boxed{\displaystyle
 [n\text{ prime}]=\sum_{a=0}^{L-2}
       [X^{an+n-L/2-2}]F(X)\pmod2 .}
\]
The number of ordinary coefficients is more than \(2^{332192811}\)
and less than \(n/2^{24}\). This is below \(2^{-21}\) of the
[half-product count](proth_cm58wrapmove.md).
The cost per coefficient differs and the formula remains
exponential in the bit length. [Replay](proth_cm58wrapgauss.py)

Two surviving indices, **58,853,637 and 52,993,582**, have least
prime divisor **33,554,473**. They furnish a lower bound on the
maximum Gaussian index for constructions of this form.

## A binary test of the complementary divisor

Let \(T_k=k(k+1)/2\) and define
\[
 G_k(X)=X^{T_k}{n-1\brack k}_X
    =[w^k]\prod_{j=1}^{n-1}(1+wX^j).
\]
At a root \(z\) of order \(d\mid n\), put \(m=n/d\).
Group the indices into full periods and a final tail, as in
the [Rogers–Szegő calculation](cyclic_sign.md). The generating
polynomial is
\[
 (1+w^d)^{m-1}(1+w+\cdots+w^{d-1}).
\]
Consequently
\[
 G_k(z)=\binom{m-1}{\lfloor k/d\rfloor}\pmod2.
\]
In particular \(G_k\) always gives one at primitive roots.
For the central \(k=(n-1)/2\) it already gives zero at every
smaller order, by evenness of the central binomial coefficient.

At \(k_j=\lfloor n/2^j\rfloor\) we have
\(\lfloor k_j/d\rfloor=\lfloor(m-1)/2^j\rfloor\) since \(m\)
is odd. By Lucas' theorem the result is one exactly when every
set bit of \(m-1\) at position \(b\ge j\) also has a set bit
at \(b-j\). Position zero is never set.

For any \(n\) without prime divisors through \(2^w\), a general
construction is the product of the \(G_{k_j}\) for \(w\le j<2w\).
Every index at least \(w\) is a sum of these shifts. Repeated
application therefore rules out every set bit at or above \(w\).
This leaves only \(m=1\), since \(m>1\) would exceed \(2^w\).
Thus the product gives exactly the primitive projector \(P\)
in \(\mathbf F_2[X]/(X^n-1)\).

## Removing twelve of the shifts

Shifts 25 through 37 generate every position at least 50.
The intervals \([25a,37a]\) for \(a\ge2\) meet or are consecutive.
A surviving \(m>1\) must therefore have a set bit of \(m-1\)
in positions 38 through 49. The other possible positions are
1 through 24. For each nonempty high pattern \(H\), the low
pattern must contain the union of the thirteen right shifts of
\(H\). Every subset of the remaining low positions is allowed.

This enumerated exactly 92,160 possible \(m\), all between
\(2^{25}\) and \(2^{50}\). A composite there has a factor below
the existing sieve bound. FLINT found 5,815 primes among them.
For each prime \(m\), test
\[
   (3073+6i)^2\equiv -(29\cdot 2^M)^{-1}\pmod m.
\]
There were 2,956 quadratic residues. The replay checked each
square root by multiplication, then tested both signs against
the index range. The largest \(3073+6i\) is below every \(m\)
in this enumeration. No roots landed in the list. Thus the
thirteen-factor product still equals \(P\) on every survivor.

## Turning the projector into the displayed coefficient

At \(X=1\) each Gaussian factor vanishes. The low \(M\) bits
of \(n-1\) are zero whereas \(k_j\) has a set bit at \(M-j\).
At either primitive cube root, \(n-1=1\bmod3\) and \(k_j=2\bmod3\)
for odd \(j\). The full-period expansion for \(G_{k_j}\) then has
only one factor in its tail, so this coefficient vanishes too.
This proves divisibility by \(1+X^3\), with a zero left at one.

Put \(T=\sum_{j=25}^{37}T_{k_j}\). At all \(n\)-th roots other
than one we have \(X^{T+3}F=X^3P/(1+X^3)\). At one the left
side vanishes. Thus \(X^{T+3}F\) agrees in the cyclic ring with
the product of \(1+X^j\) over \(1\le j<n\) omitting \(j=n-3\).
The [cyclic decision proof](proth_cm58wrap.md) shows that its
coefficient at one is the prime-power bit. Proper powers are
excluded here since \(n=2\bmod3\) rules out even powers and an
odd geometric quotient forces the base to exceed \(\sqrt n\).

Since \(k_j^2=(n-1)k_{2j}\) and each \(k_{2j}\) is even,
\[
      T=L/2\bmod n,\qquad \deg F=L(n-1)-3 .
\]
The target residue of \(F\) is therefore \(n-L/2-2\), which
occurs \(L-1\) times through its degree. The upper bound follows
from the geometric series \(\sum_{j\ge25}2^{-j}=2^{-24}\).
For the lower bound,
\(29\cdot3073^2\sum_{j=25}^{37}(2^{-j}-2^{-2j})>16.3\),
so \(L-1>2^{M+4}\).

## How small can the individual indices be?

At a primitive root and at a root of order \(d=n/p\) for
a prime \(p\mid n\), every \(G_k\) with \(k<d\) takes the same
value one. No binary function of those values distinguishes
the two orders. Also \(G_k=G_{n-1-k}\) in the cyclic ring by
complementing subsets and replacing every index by its negative.
Thus indices can be measured by \(\min(k,n-1-k)\).

At each of the two stated indices, modular exponentiation
confirms divisibility by \(p=33\,554\,473\). An independent
Eratosthenes sieve and vectorized modular powers verified that
all 2,063,689 smaller odd primes miss each input. Any such
projector must use a normalized index at least \(n/p\).
The construction reaches \(k_{25}=(n-1)/2^{25}\), within
1.23 parts per million of that lower bound. This concerns
pointwise combinations of normalized Gaussian values which
must produce the full projector. It leaves open direct scalar
methods for the prime bit.

## Controls and cost

The replay constructed 30 ordinary products on small admissible
moduli with sieve widths two through four, including twelve
decisions with at least two distinct prime factors. Multiplying
the denominators back verified exact division. Cyclic reduction
recovered both the full primitive product and the omitted-factor
product, and all decisions matched independent factorization.
Three cases also had enough trailing zero bits for the simplified
fold count.

The final nice-19 single-thread run used 0.812178 internal CPU
seconds, 1.42 elapsed and 77,348,864 peak resident bytes.
Earlier exploratory checks were additional. GPU and Colab usage
was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint --with numpy --python 3.12 python -B proth_cm58wrapgauss.py
~~~
