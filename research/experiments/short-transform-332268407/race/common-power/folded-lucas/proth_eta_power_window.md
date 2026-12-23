# How many ordinary powers can cover a common binomial window?

Write \(U=1+z\). Suppose a shared sum of \(r\) ordinary powers \(U^{E_j}\), with nonnegative integer exponents and scalar weights, must reproduce the first \(r+1\) coefficients of \(U^{n_t-1}\) modulo every selected candidate \(n_t\). Even allowing independent weights in each residue ring, the exponents satisfy
\[
 \boxed{\ \prod_t n_t \mid \prod_{j=1}^r(E_j+1)\ } .
\]
For exponents no wider than the inputs, this requires at least **4,798,678 powers** on the [34-bit selection](proth_eta_band34.md). The bound allows compressed exponent descriptions. It concerns consecutive coefficients. Algorithms computing a single [wide probe](proth_eta_wide.md), or only the outcome of a comparison, have more freedom.

The universal series \(U^{-1}\) supplies the alternating signs of the prime case for free. Even granting this series, **each composite needs its own affine power** if the common prefix extends through the square-root cutoff and all other powers have exponents from the original progression. This statement is conditional on which inputs are composite. It has an immediate application to the verified exclusions from the prior 31-bit selection.

## An operator bound for any consecutive window

Let
\[
 n_t=c+ht,\qquad c=1+2W,\quad h=3W,\quad W=2^{332192807},
 \qquad 0\le t<2^{26}.
\]
All surviving inputs have prime factors above \(2^{34}\). They are pairwise coprime because any shared prime would divide their difference \(h(t-s)\). The same argument applies to the previous 31-bit selection. Denote the product of the chosen inputs by \(P\).

Suppose
\[
 U^{n_t-1}\equiv\sum_{j=1}^r a_{tj}U^{E_j}\pmod{n_t}
\]
in coefficients from \(k\) through \(k+r\), with weights independent of the coefficient index. The operator \(D=U\,d/dz\) has eigenvectors \(U^e\) with eigenvalue \(e\). The coefficient of \(z^k\) in \(Df\) is \(k f_k+(k+1)f_{k+1}\), so \(Q(D)=\prod_j(D-E_j)\) needs only this window for the coefficient at \(k\). It annihilates the proposed sum. The target implies
\[
 n_t\mid\binom{n_t-1}{k}\prod_j(E_j+1).
\]
No division in a composite residue ring is required. At \(k=0\) the binomial is 1. The same product divisibility holds for any start \(k\) below all the trial depths in value, since those binomial coefficients are \((-1)^k\bmod n_t\). For a general start the binomial factor in the displayed formula matters.

Write \(N=4{,}798{,}678\) and \(m=332{,}192{,}807\). The combined logarithm of the \(E_j+1\) must exceed \(Nm=1{,}594{,}086{,}314{,}709{,}146\) bits. Literal binary integers \(E_j\) written separately require at least 199,260,789,338,644 bytes in total. With \(E_j<2^{m+28}\), one has \((N-1)(m+28)<Nm\), giving \(r\ge N\). In particular the short affine description saves storage for the powers' parameters, while the count still applies.

## Granting the entire inverse series

Allow another scalar term \(a_{t*}U^{-1}\) in every prefix through degree \(K\ge r\). Multiply by \(U\) and apply \(\prod_j(D-E_j-1)\). The extra term is now constant, so reading any positive degree \(i\le K-r\) gives
\[
 n_t\mid\binom{n_t}{i}\prod_j(E_j+1).
\]
For \(p^e\parallel n_t\), take the largest \(f\le e\) with \(p^f\le K-r\) if \(p\le K-r\). The identity
\[
 \binom{n_t}{p^f}=\frac{n_t}{p^f}\binom{n_t-1}{p^f-1}
\]
has valuation \(e-f\) because the second factor is 1 modulo \(p\) by Lucas' theorem. Thus
\[
 \gcd(P,\operatorname{lcm}(1,\ldots,K-r))\ \mid\ \prod_j(E_j+1).
\]
Use 1 for the empty lcm. This argument includes repeated prime factors and arbitrary ordinary exponents.

### Exact condition for the affine exponents

Now let the ordinary powers have \(E_j=n_{s_j}-1\) for distinct raw labels \(s_j\). The raw labels used as powers may include positions removed by the sieve. Consider a selected label \(t\) absent from this list. After multiplication by \(U\), apply \(D^i\) and read the constant term for \(1\le i\le r\). The right-hand weights solve the homogeneous system with matrix \((n_{s_j}^i)_{i,j}\) modulo \(n_t\), since the target constants \(n_t^i\) vanish. Its determinant
\[
 \prod_j n_{s_j}\prod_{j<k}(n_{s_k}-n_{s_j})
\]
is a unit modulo \(n_t\). Each difference has only small prime factors. A prime shared with an individual \(n_{s_j}\) would also divide \(h(s_j-t)\). Therefore all the ordinary weights vanish modulo \(n_t\), and degree zero forces the extra weight to equal 1.

The necessary and sufficient condition for omitting \(t\) is consequently
\[
 U^{n_t}=1\pmod{(n_t,z^{K+1})}
 \quad\Longleftrightarrow\quad n_t\text{ has no prime factor }\le K .
\]
For the forward implication take the least prime factor \(p\le K\) and use the preceding valuation with \(f=1\). Conversely \(i\binom{n_t}{i}=n_t\binom{n_t-1}{i-1}\) suffices for all \(1\le i\le K\) with \(i\) invertible. Present labels use their own power. All these weights can be combined by CRT. This removes the loss of \(r\) degrees in the affine case.

For \(K=2^{166096418}\), every eligible candidate is greater than \(K\) and less than \(K^2\). Hence the labels one can omit are precisely the primes. For the earlier 31-bit set at \(K=2^{34}\), the **463,838 distinct eligible labels** excluded by the next [factor interval](proth_eta_band34.py) each need their own power. The 440 unresolved special cases lie outside the present set.

## What the affine form does share

Choose any list \(S\) of selected inputs. The weights
\[
 w_s=\frac{\prod_{r\in S,\ r\ne s} n_r}{\prod_{r\in S,\ r\ne s}(n_r-n_s)}
\]
are defined modulo its product. They equal 1 modulo \(n_s\) and 0 modulo every other selected input. The sum \(\sum_{s\in S}w_s U^{n_s-1}\) therefore realizes all coefficients. For an arbitrary sublist of ordinary powers, use those same weights on the sublist and the remaining weight \(1-\sum w_s\) on \(U^{-1}\) whenever the omitted labels meet the roughness condition.

For consecutive labels \(0,\ldots,L-1\), put \(\alpha=-c/h\) and form
\[
 F(z)=U^c\sum_{j=0}^{L-1}\binom{\alpha}{j}(U^h-1)^j .
\]
For \(L\le2^{26}\) these rational coefficients have denominators invertible modulo each selected \(n_t\). Reducing at a selected \(t<L\) replaces \(\alpha\) by \(t\), so \(F(z)/U\) supplies the required binomial coefficients. The truncated sum has the exact derivative
\[
 F'(z)=
 \frac{(-1)^{L-1}\prod_{t=0}^{L-1}n_t}{h^{L-1}(L-1)!}
 \,U^{c-1}(U^h-1)^{L-1}.
\]
Indeed, the coefficient of each power \(j<L-1\) of \(U^h-1\) cancels by the binomial recurrence. In particular \(i[z^i]F=0\bmod P\) for selected positions within the interval. Recovering \([z^i]F\) by division works whenever \(i\) is a unit modulo \(P\). The remaining positions are precisely where such division needs additional information. This identity packages the progression but leaves the factorial or large-binomial GCD computation open.

## Offline replay

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_power_window.py
~~~

The [replay](proth_eta_power_window.py) checks 357 operator identities on shifted windows, 24 valuations, 110 omitted-label decisions and 256 explicit CRT comparisons. It independently expands the Newton derivative coefficient by coefficient. On 256 distinct labels with archived 31-to-34-bit factors \(p\), the replay verifies \(p\parallel n_t\) by powering modulo \(p^2\). For each one it tests eight alternative affine powers and obtains an invertible coefficient matrix by elimination modulo \(p\). The determinant agrees with the Vandermonde product divided by \(\prod_{i=1}^8 i!\). Lucas' theorem at degree \(p\) gives the nonzero obstruction \(n_t/p\bmod p\). These controls use known divisors for validation.
