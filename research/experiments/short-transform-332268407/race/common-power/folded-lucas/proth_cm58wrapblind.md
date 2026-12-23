# A split-prime product from one simultaneous Euler test

The [earlier polynomial lookup](proth_cm58wrapjump.md) used a modulus
chosen after finding factors. Here I fixed the interval first, formed
a modulus without enumerating its prime factors and ran that lookup
before checking the answers by ordinary sieving. The interval consists
of 256 consecutive odd integers, starting at \(2^{26}+2^{15}+1\).
Seven split primes supplied 14 matches. Index **38,492,712** was
still active and has prime divisor **67,141,861**. This leaves
12,824,673 unresolved labels before the [next two ranges](proth_cm58wrapcipolla.md).
[Source and replay](proth_cm58wrapblind.py)

## One shared interpolation

For odd \(L>\max(29,D)\), take \(r_j=L+2j,\ 0\le j<D\),
\(Y=r_{D-1},\,H=\prod_j r_j,\, A=-58\).
A prime \(p>29\) dividing \(n_i=1+58(2^{166096403}(3073+6i))^2\)
must have \((A/p)=1\), since \(58\cdot2^{166096403}(3073+6i)\)
is a square root of \(A\) modulo \(p\). The objective is to extract
the product of primes \(r_j\) with that symbol.

Set \(Q=2^D D!\). For any integer \(a\), define the integer
\[
 F(a)=Q\sum_{\ell=0}^{D-1}\binom{-L/2}{\ell}(a-1)^\ell .
\]
For \(p\mid r_j,\ p>\max(D,29)\), the index \(j\) is uniquely
determined modulo \(p\) and equals \(-L/2\bmod p\). All denominators
are units, so \(F(a)\equiv Q a^j\bmod p\). In particular
\[
             A^{(L-1)/2}F(A)\equiv Q A^{(r_j-1)/2}\pmod p.
\]
Form \(G=\gcd(H,A^{(L-1)/2}F(A)-Q)\) using one modular power.
Euler's criterion shows that every desired prime occurs in \(G\)
and every prime input with the other symbol is absent.

Remove all primes through \(C_0=\max(29,D)\) by dividing by
\(\gcd(G,(C_0!)^{1+\operatorname{bitlength}(Y)})\).
When \(D\ge29\), \(Q\) can replace \(C_0!\). Indeed, for odd \(p\)
there are at most \(1+\lfloor(D-1)/p^h\rfloor\) multiples of
\(p^h\) in the progression. Thus
\(v_p(H)\le v_p((D-1)!)+\lfloor\log_p Y\rfloor\).
This first screen keeps all eligible primes. A cofactor of a
composite \(r_j\) can also survive.

## Recovering the exact product

Let \(C=\max(C_0,\lfloor\sqrt Y\rfloor)\).
If necessary compute \(C!\) modulo the screened value by the
[blocked factorial](proth_eta_strassen.md), and saturate by
repeated GCD to remove primes through \(C\). The remaining product
\(R\) is squarefree because \(p^2>Y\) at every surviving prime.
No desired prime was lost since \(Y<L^2\).

If \(p\mid R\) occurs at a composite \(r_j=kp\), then \(k\) is
odd and \(3\le k\le K=\lfloor Y/(C+1)\rfloor<p\). The Euler
test squared and Fermat's theorem give \(A^{k-1}=1\bmod p\).
For \(U=\lfloor(K-1)/2\rfloor\), all such primes divide
\[
          E=\gcd\left(R,\prod_{U/2<h\le U}((A^2)^h-1)\right).
\]
Every integer in \([1,U]\) has a multiple by a power of two in
this upper half, proving coverage even at the endpoints.
For \(z=A^2\) use the polynomial with roots \(1,z,\ldots,z^{w-1}\)
at the points \(z^{\lfloor U/2\rfloor+jw}\) for positive \(j\),
plus the short tail. Each difference is a unit times \(z^h-1\).
The width \(w\) is the ceiling of the square root of the upper
interval length. Before any repair the two blocked operations
use \(\widetilde O(Y^{1/4})\) ring operations for \(D\le\sqrt Y\).

All factors outside \(E\) are certified. On \(E\), take successive
GCDs with \(a^{L-1}F(a^2)-Q\) at \(a=2,\ldots,K\), stopping at
one. A true prime always passes. A false prime would require
\(a^{k-1}=1\bmod p\) for every \(a=1,\ldots,K\), more roots
than the degree. This proves the repair exactly. Its worst case
adds up to \(K-1\) interpolations.

## Arithmetic and checks

For each \(\ell=0,\ldots,D-1\) put \(P_\ell=(1-a)(L+2\ell)\),
\(Q_\ell=2(\ell+1)\). Store triples \((P_\ell,Q_\ell,Q_\ell)\).
Merge successive segments by
\[
 (P_1,Q_1,T_1),(P_2,Q_2,T_2)\longmapsto
 (P_1P_2,Q_1Q_2,T_1 Q_2+P_1 T_2).
\]
The root gives \(((1-a)^D H,Q,F(a))\), since the normalized sum
is the series of prefix products of \(P_\ell/Q_\ell\).
This forms the full packet using a balanced product tree.

* Across 2,000 reduced intervals, 738 initial screens retained
  extra factors. The short-order GCD was nontrivial 432 times.
  The repair eliminated false factors in 394 cases and retained
  genuine ones in 38. Every exact product matched direct primality
  testing. A separate 600 checks compared the order calculation
  with literal products over squarefree moduli.
* At \(L=67141633,D=256\), the screened product had 183 bits, the
  short-order GCD was one, and all 14 marked blocks decoded by
  derivatives. Direct Tonelli–Shanks on the split primes agreed
  with every index and divisor. The whole-interval product was
  zero modulo the 183-bit product, so the derivative locations
  supplied information beyond that aggregate residue.
* At \(L=2^b+1,D=512\) for \(b=27,36,50,80,127\), the ratios of
  the first screen to the true product were respectively
  679057, 1940723, 1, 345838290241 and 673. These runs tested
  coverage and used independent primality checks. The next
  calculation can tolerate the excess directly.

The full mask run used 18.341 internal CPU seconds, 20.84 seconds
elapsed and 504,905,728 peak resident bytes on one low-priority
thread. The lookup took 0.169454 CPU seconds after 0.002187
seconds to construct and certify the modulus. A direct prime
scan and root calculation took 0.000097 seconds median.
The [replacement lookup](proth_cm58wrapcipolla.md) has a
same-process comparison. The unpacked mask SHA-256 is

~~~text
d2f331ac42c74264052fa319e0d65489bde17a43f29f8a2425a11678578b47f3
~~~

An explicit interval still takes at least \(D\log_2 L\) bits for
the first product. Applying the screen in packets through the
[shared square-root bound](proth_cm58wrapshared.md) retains
exponential total work. The short replay omits the final flag.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapblind.py --mask
~~~
