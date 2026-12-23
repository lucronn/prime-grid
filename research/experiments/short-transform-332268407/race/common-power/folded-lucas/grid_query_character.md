# A complete character sum for the three-bit query

The [census decoder](grid_census_detect.md) can use a single sum of unit tests per label. The direct method is exponential in the exponent. It gives an independent small check of the decoding logic and no practical reduction in discovery time.

## Exact identity

For odd \(p\ge5\), put \(N=2^p-1\) and define
\[
 S(N)=\sum_{x\bmod N}\left(\frac{x^5-x}{N}\right)^2
     =\#\{x\bmod N:\gcd(x^5-x,N)=1\}.
\]
The symbol is Jacobi. For \(q^e\parallel N\), the forbidden residues modulo \(q\) are zero and the \(\gcd(4,q-1)\) fourth roots of unity. The local contribution is
\(q^{e-1}(q-1-\gcd(4,q-1))\), a multiple of four for both odd prime classes modulo four. CRT multiplies these contributions.

A composite \(N\) has at least two distinct prime divisors. An even power is impossible modulo eight. For an odd power \(u^a\) with \(a>1\), the odd integer \((u^a+1)/(u+1)>1\) would divide \(2^p\). Therefore \(S(N)\) vanishes modulo 16 for composites, including those with repeated factors. For a prime \(N\), \(S(N)=N-3\equiv-4\bmod16\). Thus
\[
 [N\text{ prime}]\equiv -S(N)/4\pmod4.
\]
Sum \(S\) over the two exponent classes \(p=1,3\bmod4\), reducing modulo 8 and 16 respectively. Negate and divide the residues by four to obtain the two hit counts \(x\bmod2\) and \(y\bmod4\). Then \(G\equiv11^x7^y\bmod20\).

## Signed rotation variant

For prime \(p\ge5\), each \(q\mid N\) has \(\mathrm{ord}_q(2)=p\), so \(H=\langle-1,2\rangle\) has size \(2p\) and consists of all \(2p\)-th roots of unity modulo \(q\). Count residues \(x\bmod N\) passing the following test at every \(q\mid N\), and call the result \(T\).

* Exclude zero and the roots of \(x^{4p}=1\).
* If \(p=3\bmod4\), also exclude \(3H\) and \(3^{-1}H\).

The two extra cosets coincide exactly when \(3^2\in H\), equivalent to \(3^{4p}=1\). In this case both are already excluded. Otherwise they add \(4p\) exclusions. In either case \(q-1-\gcd(4p,q-1)\) minus the extra exclusions is divisible by four. The composite argument for \(S\) applies unchanged.

At a prime \(N\), \(\gcd(4p,N-1)=2p\). The residue 3 lies outside \(H\) because a signed power of two has binary weight one or \(p-1\). For \(c=p\bmod4\in\{1,3\}\), the count is \(T=N-1-2pc\). Consequently \(T/4\equiv(-1-pc)/2\bmod4\) is odd and self-inverse. In both cases
\[
 [N\text{ prime}]\equiv \frac{-1-pc}{2}\frac{T}{4}\pmod4.
\]

One gcd with \(N\) tests all primes at once. Put \(y=x^{2p}\), \(a=3^{2p}\) modulo \(N\). The gcd input is \(x(y^2-1)\), multiplied by \((y-a)(y-a^{-1})\) when \(c=3\). All exclusions are invariant under \(x\mapsto\pm 2^j x\). Each nonzero orbit contains \(2p\) points since a nonconstant binary word of prime length has full rotation period and its complement has different weight. Inversion pairs passing orbits because \(x^2\in H\) would imply \(x^{4p}=1\). This ensures \(4p\mid T\).

## Replay

Run [grid_query_character.py](grid_query_character.py) in the lab's Python environment with NumPy and python-flint. The checks use one CPU thread.

* The direct quintic gcd sum agreed with the CRT product at every odd exponent from 5 through 19. Literal squared Jacobi sums agreed through 15. CRT products agreed with FLINT primality through 31, including \(M_{21}=7^2\cdot127\cdot337\).
* The signed rotation enumeration agreed with its separate CRT product for the seven prime exponents from 5 through 23. At \(p=23\) it visited 182,361 representatives of 8,388,606 nonzero residues. The factor 46 is a reduction in visits. Each visit includes modular powering and a gcd.
* Using the CRT sums, all 512 subsets of the nine prime exponents from 5 through 31 matched direct products of FLINT-confirmed hits. All eight residues occurred. The existing decoder located a prime in all 480 nonidentity cases and returned inconclusive in 32 cases, including 24 with hits. The two largest exponents used only supplied factors for the sums.

The signed enumeration requires exactly \((2^p-2)/(2p)\) visits per label. For \(p\ge332,192,807\), this exceeds \(10^{99,999,990}\) visits. The CRT product route assumes the factorization is already known.
