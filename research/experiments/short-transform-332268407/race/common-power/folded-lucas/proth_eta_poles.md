# 700 full-size divisor sums modulo 257

The [replay](proth_eta_poles.py) proves 700 additional composites on
the [5,438,326 labels clean through \(2^{30}\)](proth_eta_band.md).
The same witnesses give exact values of
\(D(n)=\sigma_1(n)-n-1\bmod257\). There are 243 distinct values with
maximum frequency seven. One composite passes the zero test, at
\(t=15604441\) with prime factor \(1166251607\).

For \(n_t=1+2^{332192807}(2+3t)\), sieve only \(q=514k-1\) with
\(2^{30}<q<2^{31}\). Of 2,088,992 such integers, 198,531 are prime.
Since \(0<2+3t<q\), the only possible multiplier is the least positive
residue of \(-2^{-332192807}\bmod q\). There are 700 distinct hits on
the selected labels. The replay checks primality and exact valuation
one by positive powering modulo \(q^2\). Every divisor of \(n_t\) then
belongs to a pair \(d,qd\) with \(d\mid n_t/q\), so the entire sum
vanishes modulo 257. Thus \(D(n_t)=-n_t-1\bmod257\). The factors
themselves establish compositeness even at the alias. This leaves
5,437,626 labels after these exclusions.

The function coefficient_records() returns the 700 tuples
\((t,q,D(n_t))\) sorted by increasing \(q\). The SHA-256 of their
little-endian unsigned 32-, 32- and 16-bit fields is
cd5025a6e8f91b4f1aaa87ac04903fe85252c0d336468576495e8da6265e1dae.

## A degree bound from the observed values

Suppose the coefficients at these 700 indices of \(-xF'(x)/F(x)\)
give \(D(n_t)\) directly, where \(F\) is any finite product of integer
powers of cyclotomic polynomials over \(\mathbf F_{257}\). The reduced
denominator has degree at least **744,103,084,032**.

In characteristic \(p\), with \(p\nmid u\), one has
\(\Phi_{p^a u}=\Phi_u^{\varphi(p^a)}\) by Frobenius. Combine equal
indices and reduce the exponents modulo \(p\). Each surviving \(u\)
contributes \(\varphi(u)\) distinct simple poles at its primitive
roots, disjoint from the others. Its unweighted coefficient at \(n>0\)
is the Ramanujan sum
\[
 [x^n](-x\Phi'_u/\Phi_u)=
 \sum_{d\mid\gcd(u,n)}d\,\mu(u/d).
\]
This follows by expanding the binomials in the Möbius factorization,
including when \(p\mid n\). At inputs coprime to \(u\) the value is
always \(\mu(u)\).

The 700 inputs are pairwise coprime. A shared prime would divide
\(3(t-s)\), whose nonzero magnitude is below \(Z=2^{30}\), and all
input factors exceed \(Z\). For an index \(u\) meeting \(k>0\)
inputs by nontrivial gcd, \(k\) distinct such primes divide \(u\).
Hence \(\varphi(u)\ge Z^k\ge kZ\). All but at most seven inputs must
differ from the common coefficient at \(n=1\), so summing the pole
counts gives at least \(693Z\).

This bound applies to direct representation of the difference.
Allowing separate subtraction of \(n+1\) would fit these controls
with the zero series for \(\sigma_1\). Sparse implicit evaluation and
the remaining divisor sums are open. The replay checks the pole count
and the first 514 coefficients in characteristics 2, 3, 5 and 257.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_poles.py
~~~
