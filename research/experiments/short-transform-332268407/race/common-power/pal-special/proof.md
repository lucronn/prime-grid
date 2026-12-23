# A known Mersenne prime supplies a certificate for a quadratic family

The [word-reversal family](../palindrome/proof.md) contains a progression
with a deterministic one-power primality criterion. Its inputs admit a
small-factor sieve and a signed sparse exponent schedule. The criterion
saves a separate general-purpose proof step on a successful input. Finding
that input still costs millions of long tests under the usual heuristic.

## Construction and size

Assume \(M=2^r-1\) is a proven prime, \(r\ge13\). Put \(Z=2^r\),
\(p=6r+1\), \(h=3r-1\), \(F=M^2\), and take
\[
 s=8j+10,\quad j\ge0,\quad 13s<M,\qquad
 X=1+6M+sF,\qquad N=2^p-X^2=2Z^6-X^2 .
\]
Then \(X\equiv5\bmod8\), \(X<Z^3\), \(2^{p-1}<N<2^p\), and
\(N\equiv7\bmod16\).
Using the established [GIMPS prime \(M_{57885161}\)](https://www.mersenne.org/primes/?press=M57885161)
as the premise gives \(p=347310967\), \(h=173655482\) and
104,551,019 decimal digits at both bounds. The entire block
\(0\le j<2^{27}\) satisfies the constraint on \(s\).

## Criterion

For any integer \(a\), compute \(T=a^{(N-1)/M}\bmod N\). If
\[
 \gcd(T(T-1),N)=1,\qquad T^{2^r}\equiv T\bmod N ,
\]
then \(N\) is prime. For a prime input, exactly \(1/M\) of its nonzero
bases fail the criterion by cyclicity. The case \(T=1\) is inconclusive.

Indeed, expanding gives \(N-1=FR\), with
\[
 C=(12s-40)M+2s+6,\qquad
 R=2M^4+12M^3+(30-s^2)M^2-C .
\]
Here \(M\nmid R\) since \(0<2s+6<M\). Also \(C\) is even and
\(0<C<F-6M-17\), directly from \(13s<M\).
For each prime \(q\mid N\), the residue \(T\) has order \(M\).
Since \((N-1)/M=MR\), the order of \(a\) modulo \(q\) is divisible
by \(M^2\), so \(q\equiv1\bmod F\).

If \(N\) were composite, it would factor as \((1+uF)(1+vF)\) with
positive even \(u,v\), including the case of repeated factors.
Then \(u+v+uvF=R\), so \(u+v\equiv-C\bmod F\). Since \(C,u+v\)
are even and \(F\) odd, \(u+v\ge2F-C>F+6M+17\).
But \(uv<R/F<2F+12M+30\) and \((u-2)(v-2)\ge0\) imply
\(u+v\le uv/2+2<F+6M+17\). This contradiction proves the criterion.

## Long powering cost

Dividing \(2Z^6-[sZ^2+(6-2s)Z+s-5]^2-1\) by \(Z-1\) gives
\[
 \frac{N-1}{M}=2Z^5+2Z^4+(2-s^2)Z^3+(3s^2-12s+2)Z^2
       +(-3s^2+22s-34)Z+(s-5)^2+1 .
\]
The leading power is \(a^2\). Each of five Horner steps takes \(r\)
squarings then multiplication by \(a\) raised to a signed coefficient.
The final check takes \(r\) more squarings. All coefficients in the
block have magnitude below \(2^{63}\). One inverse of \(a\) when it
is a unit suffices for negative coefficients. Beyond \(6r\) squarings,
binary powering of the small coefficients costs under 700 modular
multiplications and squarings, plus the inverse and gcd work. These
are operation counts. Actual modular reduction and hardware time for
this progression have yet to be benchmarked.

## Exact screening, heuristic search cost

For an odd trial prime \(\ell<M\), let \(z=2^r\bmod\ell\), \(m=z-1\).
Then \(m\ne0\bmod\ell\). Only \(\ell\equiv\pm1\bmod8\) can divide
\(N\), and each such prime has exactly two forbidden progressions
\[
 j\equiv(\pm z^3\sqrt{2}-1-6m-10m^2)/(8m^2)\bmod\ell .
\]
The [sieve and certificate checks](check.py) evaluate these progressions
for all 82,024 odd primes through \(2^{20}\), verify every root directly
and check 11 masked positions independently using a primorial gcd.
They leave 20,111,181 of 134,217,728 positions. The product of the
local survival fractions predicts 20,109,666 after rounding.
On 2,126 smaller inputs, 81 primes and all composites agreed with
FLINT's independent primality test. [Recorded results](result.json)

Under a random-survivor heuristic, treating effects beyond the cutoff
as neutral, each survivor has probability approximately
\(e^\gamma\log(2^{20})/\log N\simeq1.03\times10^{-7}\). Independence
would give roughly 6.76 million full tests for 50% odds. The estimates
depend on unverified distribution assumptions. Individual prime
selection and a large discovery speedup remain open. The target-size
calculations used the sieve and the primorial cross-check only.

~~~sh
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B check.py
~~~
