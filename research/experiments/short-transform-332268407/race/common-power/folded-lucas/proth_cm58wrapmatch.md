# Matching over sixteen million rows on Proth inputs

For **each** of the [13,332,059 survivors](proth_cm58band25.md)
one can construct two composite Proth numbers having the same

* decimal digit count and first seven million binary digits as
  the given input,
* residues modulo every positive odd integer through \(2^{24}+3\),
* absence of any prime divisor through \(2^{25}\),
* values of the [first \(2^{24}\) complete rational rows](proth_cm58wraprows.md).

The two constructed numbers have **opposite total rational sums**.
One also gives the same entire symmetric square profile as a prime.
This gives a limit on recovering the full sum or certifying a
prime by these observations across Proth inputs. The comparison
numbers use a different exponent and larger multipliers than the
original family. Selecting only members of the specified quadratic
list, or using additional information about them, falls outside
this limit. [Constants and reduced construction](proth_cm58wrapmatch.py)

## Matching all the stated rows

Write \(M=332192807,\ R=2^{24}\). Each original input is
\(n=1+k2^M\), with \(2^{28}<k<2^{63}\).
Put \(L=\operatorname{lcm}(1,3,\ldots,R+3)\).
Then \(L<2^{33554438}\). For example the lcm through \(t\)
is at most \(4^t\) by induction. The ratio to the lcm through
\(\lceil t/2\rceil\) divides \(\binom{t}{\lfloor t/2\rfloor}\)
by the factorial valuation formula at each new prime power.
For odd \(t\) this binomial is at most \(2^{t-1}\).

In any row \(r\le R\) the odd root orders divide \(L\).
The multiplicity of each order is at most
\[
       \sum_{j=1}^R2^{\nu_2(j)}+2R+3=15R+3<2^{28}.
\]
The two extra parts have sizes \(r,r+3\). The [period proof](proth_cm58wraprows.md)
therefore makes \(2^{31}L\) a common period in \(n\) for
all these complete rows, including their varying endpoints.

## Two choices of fixed factors

Use either product \(a\) below. Direct trial division verifies
all four primes. Both products are \(1\bmod8\) and below \(2^{52}\).

| Choice | Prime factors | Residues modulo 12 |
| --- | --- | --- |
| 0 | 33,554,473 and 33,554,593 | 1 and 1 |
| 1 | 33,554,503 and 33,554,519 | 7 and 11 |

We will form \(N=a(x^2+y^2)\) with \(x\) odd, \(y\) even,
\(\gcd(x,y)=1\). Every prime factor of the norm is then
1 modulo four, by the quadratic character of minus one.
Thus \(S(N)\) in the [square-grid formula](proth_cm58wrapsquare.md)
is respectively zero or one. Both inputs have at least two
distinct prime divisors. Their complete rational sums
\(1+S(N)+[\omega(N)=1]\) are respectively one and zero.
For choice 0 every symmetric square parity is zero, including
the zero coordinate since the square part has root 1 modulo four.

## Independent residue choices with a sparse binary gap

Take
\[
 E=166096448,\quad v=83048225,\quad j=41524112,\quad
 B=2^{E-v}.
\]
Choose odd \(1\le x_0<2^v\) with \(a x_0^2=1\bmod 2^{v+1}\),
possible since \(a=1\bmod8\) by lifting an odd square root
one bit at a time. Choose \(0\le A_0<B\) satisfying
\[
           x_0 A_0+x_0^2\equiv
   a^{-1}\frac{1+2^E-a x_0^2}{2^{v+1}}\pmod B.
\]
For arbitrary integers \(t,z\) set
\[
 \begin{aligned}
   x&=x_0+2^v(A_0-2^{j+1}t),\\
   y&=2^{(v+1)/2}(x_0+2^jt+Bz).
 \end{aligned}
\]
Expanding the norm gives \(N\equiv1+2^E\bmod2^{E+1}\).
The two linear terms in \(t\) cancel, \(2v>E\) and \(2j\ge E-v\).
Thus the exact power of two in \(N-1\) is fixed.

At each prime power dividing \(L\), solve
\(x^2+y^2=n/a\) with \(x\) a unit. The target is a unit by
screening. At odd \(p\) the norm has \(p-(-1/p)\ge4\) solutions
for any nonzero target, by the split product or finite-field
norm. At most two have \(x=0\). Lift the chosen \(x\) since
the derivative \(2x\) is a unit. Combine the residues by CRT.
The expression for \(x\) fixes \(t\bmod L\), then the expression
for \(y\) fixes \(z\bmod L\), since the two coefficients are
signed powers of two. This gives \(N=n\bmod 2^{31}L\).

## Choosing the size and excluding small factors

Choose the least possible \(x\) strictly above \(\sqrt{n/a}\)
in the progression just obtained. The step is
\(2^{v+j+1}L<2^{158126776}\), so \(x<2^E\) and
\(|t|<2^{E-v-j}\). Take \(z=z_0+Lk'\) for \(0\le z_0<L\) in
the chosen class and \(0\le k'<2^{26}\). Then
\(|y|<2^{158126860}\). With \(s=2^{158126776}\),
\[
       0<N-n < 2^{52}(2xs+s^2+y^2)
                    < 2^{324223279}<2^{M-7000000}.
\]
This keeps \(N<2^{2E}\), making \(N\) Proth. Since \(n-1\) has
\(M\) low zero bits and we move upward, the leading seven million
bits agree. For every possible digit count \(100000008\le d\le
100000018\), the fractional part of \(10^d/2^M\) exceeds 0.05
by 160-bit interval arithmetic, with minimum above 0.05564.
Hence the upward step also preserves the decimal digit count.

At primes dividing \(L\) the norm is a unit. For primes between
\(R+3\) and \(2^{25}\), the condition \(N=0\bmod p\) forbids
at most two residues of \(k'\) per prime, since the slope of
\(y\) is a unit there. This excludes at most eight positions
per prime and covers any common factor of \(x,y\) in that range.
There are at most \(R/3+2\) such primes by counting numbers
coprime to six. For \(p>2^{25}\) dividing \(x\), exclude \(p\mid y\)
at a cost of at most two positions each. The number of such
distinct primes is at most \(\lfloor E/25\rfloor\).
In total at most
\[
           8(\lfloor R/3\rfloor+2)+2\lfloor E/25\rfloor
                  =58\,026\,970<2^{26}
\]
positions are excluded, so a suitable \(k'\) exists.
The full-size conclusion is an existence proof.

## Reduced construction with equal exponents

The replay actually constructs both comparisons for the
2,029-bit prime
\[
         n=1+(2^{1004}+3+6\cdot709)2^{1024}.
\]
Base three proves primality by Proth. Use \(E=1024\) also for
both comparison numbers, \(v=513,\ j=256,\ R=112\). The odd
lcm has 164 bits. The first successful \(k'\) were zero and
one respectively. The two composites share 56 and 55 leading
bits with the prime. All three pass the full sieve through
\(2^{25}\), have the same 112 complete rows including 64 ones,
and have identical exponents of two in \(N-1\).

The following SHA-256 values cover the minimal unsigned big-endian
bytes of the two comparison numbers and the common 112-byte row
vector, in that order.

~~~text
48b865e6fb5c5fb91dcf4914c01f8517e2052412edb5bd6ca40a2c6b5a46a3e5
ebdfa254ae820e6846e465d21ceab9e554132796c8c797342167b801dc826927
5c38f023bbbf4408712df96076500f48f10d297f916c4c6bbe17ea8b3028df6e
~~~

The one-thread run used 0.666 internal CPU seconds, 1.12 elapsed
seconds and 60,882,944 peak resident bytes. No GPU or Colab use.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapmatch.py
~~~
