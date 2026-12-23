# What the prime grid can read from a polynomial norm

A table of \(2^{28}\) signed 64-bit integers would settle primality at
**193,870,051** positions. The calculation below uses at most 48 entries
per position. A [shorter rule](grid_parallel_pellnormsingle.md) needs
just one at 4,235,304 screened positions. Obtaining these entries is
the unsolved step. The literal input has \(2^{332192833}\) coefficients.
Even its output normalization constant would have more than
\(2^{332192835}\) bits in an exact integer implementation.

The [integer replay](grid_parallel_pellnormread.py) tested nine small
grids. The 552 decisions included 155 prime occurrences and covered
367 distinct integers with 109 primes. Direct Proth and Lucas tests
and FLINT agreed on every decision. A [separate range](grid_parallel_pellnormsingle.py)
added 121 different integers and 25 primes for **488 distinct integers,
134 primes and zero disagreements**. The first nine grids took about
0.36 CPU seconds for the norm and decoding against about 0.001 seconds
for direct tests in one run. Those timings exclude validation and
describe small inputs. [Earlier norm calculation](proth_cm58wraplognorm.md)

## Positions and independent proofs

Put \(m=332192807,\ Q=2^m,\ A=2^{28},\ d=Q/4,\ f=2AQ,\ n=Ad=f/8\).
Use \(N_r=|1+rQ|\). Every position has at least 100 million digits.
The following four sets use \(v=|r|>0\).

| Sign of r | v modulo 3 | Range |
|---|---:|---|
| Positive | 2 | \(v\le 3A/4\) |
| Negative | 0 | \(v\le 3A/4\) |
| Positive | 0 | \(3v<A\) |
| Negative | 1 | \(3v<A\) |

The first row is the entire [original Proth grid](proth_eta.md).
Across signs a collision modulo A needs two magnitudes summing to A.
Since \(A=1\bmod 3\), only the two short rows could have the right
residues and their sum is too small. With \(L=\lfloor(A-1)/3\rfloor\)
the count is \(A/2+\lfloor L/3\rfloor+\lfloor(L+2)/3\rfloor\).

For positive r use a Jacobi-negative base g and check
\(g^{(N_r-1)/2}=-1\bmod N_r\). Every prime divisor p then satisfies
\(p=1\bmod Q\), forcing primality. Base 3 works throughout the first
row since \(N_r=17\bmod24\).

For negative r take \(D=g^2+4\) with \((D/N_r)=-1\) and use the
Lucas sequence \(V_0=2,\ V_1=g,\ V_{k+2}=gV_{k+1}+V_k\).
Check \(V_h=0\bmod N_r\) for \(h=(N_r+1)/2\). At a prime, Frobenius
interchanges the roots \(\alpha,\beta\) of \(x^2-gx-1\).
Then \(\alpha^{2h}=-1\) and \((\alpha\beta)^h=1\), proving the check.
Conversely at every prime divisor p the ratio \(\alpha/\beta\) has
h-th power \(-1\), so its order is divisible by Q and divides
\(p-(D/p)\). Thus \(p\ge Q-1>\sqrt{N_r}\). The small replay tries
g from 1 through 127. Exhaustion of the range is inconclusive.

## Integer construction

Use the ring with \(X^n=-1\) and let
\[
 P(X)=\sum_{i=0}^{n-1}
 \left(f/4-\operatorname{dist}(3^i,f\mathbb Z)\right)X^i .
\]
The order of 3 modulo f is \(2n\), and its powers and their negatives
cover the units once. Also \(3^n=1+f/2\bmod f\). Take the relative
norm V from \(X^d=Y\) into \(Y^A=-1\). Each step writes the current
polynomial as \(E(X^2)+X O(X^2)\) and multiplies the two values at
opposite square roots to get \(E(Y)^2-YO(Y)^2\). Set
\[
 W(Y)=-Y^3 V(Y)^3 V(Y^{-3}),\qquad U=2^{62},\qquad
 B_i=\operatorname{round}(UQW_i/W_0)\quad(1\le i<A).
\]
Store \(B_0=0\). A signed index uses \(B_{i+A}=-B_i\), also the
convention for extracting coefficients below. The full table would
use 2 GiB after rounding.

### Cancellation of the Gauss factors

Write \(\zeta_j=\exp(2\pi i/j)\). For odd j let the primitive even
character \(\chi_j\) satisfy \(\chi_j(3)=\zeta_{2n}^j\), and put
\(\tau(\chi)=\sum_{a\bmod f}\chi(a)\zeta_f^a\).
The Fourier expansion of \(B_2(x)=x^2-x+1/6\) gives
\[
 P(\zeta_{2n}^j)=\frac{f\,\tau(\chi_j)}{2\pi^2}L(2,\bar\chi_j).
\]
Indeed \(f\sum_a\chi_j(a)B_2(a/f)\) is twice P at this root.
Group \(a,-a,f/2+a,f/2-a\) and use
\(B_2(x)-B_2(1/2-x)=1/4-x\) for \(0\le x\le1/2\).

At \(Y=\zeta_{2A}^e\) for odd e use the d indices
\(j=e+2Ah,\ 0\le h<d\). Let \(g_e=\prod_j(\tau(\chi_j)/\sqrt f)\).
Each normalized Gauss sum is a root of unity. In the dyadic cyclotomic
field there is one prime above 2. The identity
\(\tau\bar\tau=f\) and complex conjugation fixing that prime give
integrality after dividing by \(\sqrt f\), an integer here.
All conjugates have absolute value one, so Kronecker's theorem applies.
The roots of unity in this field are powers of \(\zeta_f\).
The automorphism \(\sigma_3:\zeta_f\mapsto\zeta_f^3\) therefore gives
\[
 g_e^3=\sigma_3(g_e)
      =g_{3e}/\prod_j\chi_{3j}(3)=-Y^{-3}g_{3e}.
\]
The last sign uses \(\sum_j j=d(e+A(d-1))\) and even d.
Since \(g_{-3e}=\bar g_{3e}\), W cancels the factors exactly.

Let \(R(Y)=\sum_j\log L(2,\bar\chi_j)\) on the absolutely convergent
Euler branch, \(T H(Y)=H(Y^{-3})\), and \(S=(3I+T)R\). Then
\[
 W/C=\exp S,\qquad C=(f^3/(4\pi^4))^{Q/2}.
\]
A separate 180-bit interval computation used the periodized kernel
\[
 Z_i=(\pi/f)^2\big(\csc^2(\pi3^i/f)-\sec^2(\pi3^i/f)\big).
\]
The inverse-square partial fraction identity gives \(L(2,\chi_j)\)
at the roots. For its norm H the product
\(H(Y^{-1})^3 H(Y^3)\) reconstructs \(W/C\).
The intervals for the differences included zero with absolute upper
bounds below \(2^{-80}\) on all 768 small coefficients.

### Reading prime powers at signed indices

Let \(u_j=(3^{2^{j-2}}-1)/2^j\). Starting at \(u_3=1\), iterate
\(u_{j+1}=u_j+2^{j-1}u_j^2\bmod 2A\). The increment vanishes for
\(j\ge30\). Its final inverse is \(s=u_m^{-1}=146812181\bmod 2A\).
Because \(2A\mid Q\), \(3^{dsk}=1+kQ\bmod f\) even at negative k.

Averaging over the d characters selects precisely the two unit classes
\(\pm1\bmod Q\). For \(b(p^a)=1/a\) on prime powers and zero elsewhere,
the logarithmic Euler series gives
\[
 R(Y)=d\sum_{k\ne0}\frac{b(|1+kQ|)}{(1+kQ)^2}Y^{-sk}.
\]
A coefficient at \(-sr\), multiplied by \(4Qr^2\), thus receives terms
at \(k=r+iA\) with sign \((-1)^i\) and weight \(r^2/(k+1/Q)^2\).
Call terms with \(i\ne0\) aliases.

For \(0<|k|\le1025A\), \(|1+kQ|\) cannot be a proper power. An odd
power would have base \(\pm1\bmod Q\) by bijectivity on the units.
For a square the negative sign is impossible modulo four, and the
four roots of 1 modulo Q force a nontrivial positive root at least
\(Q/2-1\). Even its square exceeds \(1025AQ+1\). Thus b in this
range is the ordinary prime indicator.

## Rounding error for the 48 entries

The sum of absolute coefficients gives
\(\|R\|_1<1/Q\), by summing \(1/k^2\) over both signs with the tiny
denominator shift. A single index receives at most one term with
\(0<|k|<A/2\). Bounding the rest by the full tail on both sides gives
\(Q|R_i|<0.251\). Consequently \(\|S\|_1<4/Q,\ Q|S_i|<1.004\).
The exponential remainder has norm less than \(9/Q^2\), giving
\[
 |W_0/C-1|<5/Q,\qquad |W_i/W_0-S_i|<30/Q^2\quad(i\ne0).
\]
This proves signed 64-bit storage suffices. It also gives \(W_0>C/2\).
Since \((6(m+29)-20)d>2^{m+28}\), the literal constant alone exceeds
the bit budget stated above.

Invert \(3I+T\) by its geometric series. Round the following result to
the nearest integer.
\[
 \frac{4r^2}{U}\sum_{j=0}^{47}
       \frac{(-1)^j}{3^{j+1}}B_{-sr(-3)^{-j}} .
\]
Here \((-3)^{-j}\) uses arithmetic modulo \(2A\).
The omitted remainder is bounded by \(4A^2/3^{48}\).
The nonlinear error is at most \(60r^2/Q\le40A^2/Q\).
Rounding the table contributes at most \(r^2/U\le0.0087890625\).

In the long rows, reverse i for negative r. Now \(i=2\bmod3\) gives
a multiple of 3 among the near aliases. For the others, temporarily
drop the \(1/Q\) shift and maximize \(|r|/A\) at \(3/4\).
Sum \(9/(4i+3)^2\) for \(0<|i|\le64\), separately for even and odd i.
An integral bound on both tails adds
\((9/16)(4/253+4/259)\) to each side.
This gives errors below 0.480922 upward and 0.437448 downward.
For the two shorter rows sum all \(1/(3i+1)^2\) with the same limits
and add \((1/191+1/193)/3\), giving less than 0.463 on either side.
The replay accounts for the denominator shift using \(1/Q<2^{-200}\),
including the central term. **Total errors are below 0.489714 upward
and 0.470984 downward.** The worst observed error in the first nine
small controls was 0.342146. The small controls use direct checks
because the asymptotic error bounds require large Q.

## Why the fast overlap calculation loses the answer

The [projection replay](grid_parallel_pellnormskip.py) evaluated
eight actual target-width coefficients in about 0.0023 CPU seconds
and checked 738 reduced coefficients by explicit multiplication.
The normalized result is independent of Q. For \(A=64\) and
\(r=2,5,8,11\), the values are \(2720,372,160,76\) at both \(m=7\)
and \(m=9\). The first grid has primes at 2, 5 and 11. The second
has zero primes at these four positions.

To see why, write \(F(a)=f/4-\operatorname{dist}(a,f\mathbb Z)\).
For \(0<r<A\), the signed cyclic correlation obeys
\[
 C_r=[X^{dsr}]P(X)P(X^{-1})
    =\frac14\sum_{a\bmod f,\ a\ {\rm odd}}F(a)F((1+rQ)a).
\]
Set \(a=v+2Aj,\ x=v/(2A),\ L=rvQ/(2A)\) with odd \(0<v<2A\),
and \(b_0(u)=Q/4-\operatorname{dist}(u,Q\mathbb Z)\).
The factors are \(2A b_0(j+x)\) and \(2A b_0(j+x+L)\).
Since L is integral, the sum over j of the product of the two
\(b_0\) terms is quadratic in x on \([0,1]\), with equal endpoints.
The slopes give its quadratic coefficient and integration gives its
mean. It equals
\[
 \int_0^Q b_0(u)b_0(u+L)\,du+
 B_2(x)(Q-4\operatorname{dist}(L,Q\mathbb Z)).
\]
Shifting v by \(A/\gcd(A,r)\) permutes the odd residues, moving L
by an odd multiple of \(Q/2\). The integrals cancel. This leaves
\[
 \frac{C_r}{Q}=A^2\sum_{v\ {\rm odd},\ 0<v<2A}B_2(v/(2A))
        \left(1-\frac{2\operatorname{dist}(rv,2A\mathbb Z)}{A}\right).
\]
For \(M'=2A,\ D(z)=(z\bmod M')((z\bmod M')-M')\), the factor in
parentheses times \(A^2\) is \(D(rv)-D(rv+A)\). The code evaluates
the resulting polynomial and floor moments up to total degree four
by Euclidean recursion. After extracting whole parts of a and b in
\(\lfloor(ai+b)/M'\rfloor\), set \(h=\lfloor(a(n-1)+b)/M'\rfloor\)
and \(S_p(n)=\sum_{i<n}i^p\). For \(q>0\), switching summations gives
\[
 \sum_{i<n}i^p\lfloor(ai+b)/M'\rfloor^q=S_p(n)h^q-
 \sum_{j<h}((j+1)^q-j^q)S_p(\lfloor(M'j+M'+a-b-1)/a\rfloor).
\]
When h is zero the second sum is empty. This takes logarithmically
many recursion levels and computes only the correlation. Its identical
values on grids with different primes rule out using it alone as the
prime indicator.

## Replay

Run in this directory with the locally cached packages.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pellnormread.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pellnormskip.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pellnormsingle.py
~~~
