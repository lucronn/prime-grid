# A fourth-root certificate from 23 proven Proth primes

The [23 inputs in the replay](grid_record_gfn.py) are distinct primes \(P_i=k_i2^{e_i}+1\) on the [PrimePages list](https://t5k.org/primes/lists/all.txt) of December 19, 2026 UTC. Their product R gives a candidate
\[
                  N=1+16R^4
\]
with **100,000,007 digits**. It has no prime divisor through 67,108,864. Its primality remains open. The result below takes the primality of the listed inputs as given.

Given one witness \(z_i\) per input, check
\[
            z_i^{P_i}=1\bmod N,\qquad \gcd(z_i-1,N)=1 .
\]
The checks take **83,048,343 modular products** plus gcds, with at most 3,688,870 products per independent check. For an e-bit shift and odd coefficient k, binary powering uses \(e+\operatorname{bitlength}(k)+\operatorname{popcount}(k)-1\) products. This counts squarings too.

The original [Mersenne descent](grid_reuse_proven.md) uses a long power of two. Here the product R alone forces the needed order, even though \(N-1\) has only four powers of two.

## Divisor argument

Suppose R is a nonempty squarefree product of primes \(1\bmod 2^T\), \(T\ge5\). Write \(F=2R\) and suppose \(\log_2 F<2^{T-3}\). The 23 primes satisfy this with \(T=31\). We show that no proper divisor greater than 1 of \(N=1+F^4\) is 1 modulo R. This proves the certificate, since the order of each witness at any prime divisor q is exactly \(P_i\), forcing \(R\mid q-1\).

Each prime divisor is 1 modulo 8 because F has order eight there. Both sides of any proposed split are 1 modulo \(8R\), so write
\[
 N=(1+aF)(1+bF),\qquad 4\mid a,b,\qquad 4\le a\le b.
\]
Comparison gives \(a+b=tF,\ ab+t=F^2\). Hence \(t=4\bmod16\), and \(b\ge tF/2\) implies \(at<2F\), so \(0<t<F\). Set
\[
 r=at-F=(a^2-t)/F,\qquad L=t^2-2.
\]
Then \(0\le r<F\) by integrality and \(F^2+r^2-LFr=t^3\).

For an ordered positive pair \(w>z>0\) satisfying this equation, \(w/z+z/w>L\) implies \(Lz-w<z\). Replacing the pair by \((z,Lz-w)\) preserves the equation. The descent ends with \((x,-y)\), \(x>0,\ y\ge0\), so
\[
 (x-y)^2+t^2xy=t^3,\qquad F=xU_j+yU_{j-1}
\]
for some \(j\ge1\), where the second identity reverses the steps using \(U_0=0,\ U_1=1,\ U_{j+1}=LU_j-U_{j-1}\).

* If \(y=0\), then \(x=d^3,\ t=d^2\). Since x divides the squarefree F, \(t=1\), contrary to \(t=4\bmod16\).
* Otherwise \(t\mid x-y\) and \(xy\le t\), hence \(x=y,\ t=x^2\). Write \(W_j=U_j+U_{j-1}\), so \(F=xW_j\). This multiplier is odd and divides R. Therefore \(W_j=1\bmod2^T\). Since \(L=-2\bmod4\), \(W_j=(-1)^{j-1}\bmod4\) and j is odd. At \(j=1\), \(t=F^2\) is impossible.

For \(j=2u+1\ge3\), the recurrence gives
\[
 W_j-1=(L+2)U_u(U_{u+1}-U_u).
\]
Indeed \(U_{2u+1}=U_{u+1}^2-U_u^2,\ U_{2u}=U_u(2U_{u+1}-LU_u)\) and \(U_{u+1}^2+U_u^2-LU_uU_{u+1}=1\). Consecutive terms have opposite parity. Also \(U_i=i\bmod4\) since \(L=2\bmod4\), so the second factor of the doubling identity is 2 modulo 4. Thus \(\nu_2(U_u)=\nu_2(u)\). Because \(L+2=t^2\),
\[
                  \nu_2(W_j-1)=4+\nu_2(u).
\]
But \(L\ge14\) gives \(2^{2u}\le W_j\le F\), so \(u<2^{T-4}\). This contradicts the required divisibility.

## Cost and controls

A direct base-three Fermat screen uses \(4+4\cdot83048343=332193376\) modular products. A candidate passing that screen can reuse \(X=3^{16R^3}\bmod N\) and form \(z_i=X^{R/P_i}\bmod N\). These additional powers cost extra. On a prime, a fresh uniform unit in place of three gives all witnesses with probability \(\prod_i(1-1/P_i)\) by cyclicity. A fixed base can yield trivial witnesses. No prize-size powering was performed.

The replay compares the base-three certificate with independent FLINT primality on 793 scaled candidates. The two agreed on all 29 primes and 764 composites. Changing individual witnesses triggered 92 rejections. The twelve one-factor examples gave another 34 direct prime-divisor checks. For the actual candidate the replay bounds its size by interval arithmetic and independently expands the fourth power for the 1,614 trial primes congruent to 1 modulo 8 through 65,536.

The extended check sieved all 3,957,809 primes through \(2^{26}\). For each of the 988,915 primes congruent to 1 modulo 8, the replay computed \(2R\) modulo that prime and squared twice. Every intermediate product of two reduced residues is below \(2^{52}\). The other primes are excluded by parity or the order-eight condition. Two independent checks agreed on all exclusions. For example, \(N\bmod 16777153=1994937\) and \(N\bmod 67108777=55485600\).

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_gfn.py
~~~
