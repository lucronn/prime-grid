# A deterministic test for a quartic family and the cost of sharing it

For the family below, an elliptic-curve equality decides primality without a factorization of a curve order. The [implementation](criterion.py) agreed with FLINT on 1,218 small inputs. Two sieves agreed on **15,205,247** surviving indices out of \(2^{27}\) at the target size. Their primality is open. The long computation costs **166,096,416 doublings per input**. Combining moduli to share that computation saves less than 0.01% of their total bit length at the modeled sample size.

## Construction

The [all-plus calculation](../plus-cm/proof.md) suggests the norm below. Here the second coordinate is a power of two, and the first is 1 modulo that power. Take \(k>0\) divisible by 12 and \(j\ge0\). Set
\[
 d=2^k,\qquad u=65(6j+1),\qquad c=1+ud,\qquad
 n=c^4+2c^2d^2+4d^4,\qquad d>32(u^2+3)^2 .
\]
Then \(n\) is \(1\bmod 8,\ 1\bmod 3,\ 2\bmod 5,\ 7\bmod 13\).
The residue \(w=c^2/(2d^2)\) satisfies \(w^2+w+1=0\bmod n\). Every prime divisor \(q\) exceeds 3 and is coprime to \(65cd\).

Use \(E:y^2=x^3+1\), the map \(\rho(x,y)=(wx,y)\), the point \(P=(4,\sqrt{65})\) and \(T=(-w,0)\). Computations use abscissas, so they require no choice of square root of 65. Define
\[
 V=[d]P,\quad B=[d^2/2]P,\quad Q=[d^2]P.
\]
Test whether the abscissa of \(\rho Q+T\) is a root of the homogeneous quadratic for the abscissas of \([u]V\pm[u^2]B\). A proper factor from a failed normalization proves compositeness. Otherwise this single quadratic vanishes modulo \(n\) **if and only if \(n\) is prime**.

## Why every prime passes

Suppose \(n\) is prime. Both 5 and 13 are nonsquares by reciprocity, hence \(P\) is rational. Write \(\omega\) for the Eisenstein cube root acting by \(\rho\). The endomorphism
\[
 \pi=c^2-2d^2\omega
\]
has degree \(n\) because its product with its dual is the norm \(n\). Its differential is zero by the definition of \(w\). An inseparable isogeny of prime degree \(n\) in characteristic \(n\) factors as the \(n\)-power Frobenius and an automorphism. The congruence \(\pi\equiv1\bmod 2\) gives the identity on \(E[2]\). Also \(3\mid c,\ d\equiv1\bmod3\) give \(\pi\equiv1\bmod(1-\omega)\), so it fixes \((0,\pm1)\). These points and all of \(E[2]\) are rational. Among the six automorphisms fixing the origin, only the identity fixes all these points. Thus \(\pi\) is Frobenius.

The three radical squares for halving \(P\) are \(5,4+w,4+w^2\). Put \(R=c^2+8d^2\). Then \(n\equiv52d^4\bmod R\), \(R\equiv9\bmod13\), and the Jacobi symbols satisfy
\[
 \left(\frac{4+w}{n}\right)=
 \left(\frac{R}{n}\right)=\left(\frac{n}{R}\right)=
 \left(\frac{52d^4}{R}\right)=\left(\frac{R}{13}\right)=1 .
\]
Here \(n\equiv1\bmod8\) and \(R\) is odd. Since \((4+w)(4+w^2)=13\), exactly the radical at \(-w\) is fixed.

For a half \(H\) of \(P\), choose signs of \(r_i^2=4-e_i\) at \(e_1=-w,e_2=-1,e_3=-w^2\) with \(r_1r_2r_3=-y(P)\). The halving formula gives
\(x(H)-e_1=(r_1+r_2)(r_1+r_3)\).
Changing the signs of \(r_2,r_3\) makes the product of the old and new differences \((e_1-e_2)(e_1-e_3)\). This is translation by \(T\) on abscissas. Both halves double to \(P\ne-P\), fixing the sign. Consequently
\[
 (\pi-1)H=T,\qquad
 [u]V+[u^2]B-\rho Q=\left[(\pi-1)/2\right]P=T .
\]
This proves the stronger signed equality for primes.

## Why a composite cannot pass

For each \(q\mid n\), work over \(\mathbf F_q\) on \(E\) if 65 is a square and on its quadratic twist otherwise. Equivalently use the subgroup on which Frobenius acts by the sign it takes on \(P\). It contains \(T\) and is stable under \(\rho\). A passing abscissa equation implies
\[
 [d]S=T,\qquad S=[\pm u]P+[\pm u^2d/2]P\pm[d]\rho P
\]
for some signs in this group. The ambiguity is harmless because \(T=-T\).

The point \(S\) has exact order \(F=2d\). The points \([d]S=T\) and \([d]\rho S=\rho T\) are distinct nonzero points of order two. Any relation between \(S,\rho S\) with some coefficient nonzero modulo \(F\) could be multiplied by a power of two to give a nontrivial relation between \(T,\rho T\). Thus \(F^2\) divides the group order \(m_q\).

Hasse gives \(q\ge(F-1)^2>d^2\). With \(A=u^2+3\), \(n<(Ad^2)^2<d^6\), so a composite would have exactly two prime factors \(q_1,q_2\), counted with multiplicity. Put \(M=m_{q_1}m_{q_2}\). By Hasse applied at each factor,
\[
 |M/n-1|\le (1+1/(2d-1))^4-1<4/d .
\]
Write \(L=u^4+2u^2+4\). Expansion gives
\[
 n-Ld^4=(4u^3+4u)d^3+(6u^2+2)d^2+4ud+1<4A^2d^3 .
\]
It follows that \(|M-Ld^4|<8A^2d^3<d^4\). Yet \(16d^4\mid M\) and \(L\equiv7\bmod16\), so the distance is at least \(7d^4\). This contradiction also excludes a prime square.

## Arithmetic and checks

Use projective abscissas \((x:z)\), with \((1:0)\) at infinity. Doubling uses four modular products, down from six by direct evaluation. Set \(g=x(x-2z), b=z(x+z)\). Then
\[
 (g(g+4b):4b(g+b))=(x(x^3-8z^3):4z(x^3+z^3)).
\]
The two outputs cannot vanish together over any residue field here. For the two inputs \((x:z),(y:v)\), set \(h=xv+yz\) and
\[
 a=(xv-yz)^2,\qquad t=2(xyh+2z^2v^2),\qquad s=x^2y^2-4zvh .
\]
The sum and difference have abscissas given by \(aX^2-tXZ+sZ^2=0\), by the chord formulas. For equal finite abscissas the roots are infinity and the double, including a double root at infinity for a point of order two. One infinity gives the other abscissa twice. Two infinities give \(sZ^2\) with \(s\ne0\).

A differential ladder maintains consecutive multiples of a fixed finite point with abscissa \(x_0\). The known root is the difference \(x_0\), so the other root is \((t-ax_0:a)\). When \(a=0\), the finite known root forces \(t\ne0\). The ladder handles an infinite base separately. The only inversions normalize the two starting abscissas. A nonzero nonunit denominator exposes a proper factor.

For \(Q=(X_Q:Z_Q)\) in abscissa notation the translated abscissa is
\[
 (X:Z)=\big(c^2(2Z_Q-X_Q):2d^2(X_Q+Z_Q)\big).
\]
This follows from the translation \(x\mapsto e+3e^2/(x-e)\) at \(e=-w\), after applying \(\rho\). The matrix determinant \(-6c^2d^2\) is a unit. Hence no inverse for \(w\), branch on the torsion root or exceptional pole handling is required.

The [initial 450 cases](criterion.json) and [768 held-out cases](validate.json) had 16 primes, 21 direct factors and 1,181 other composites. FLINT's proving test agreed in every case. [Affine verification](validate.py) checked the stronger signed equality on all 16 primes and compared 18,144 point pairs, 576 doublings and 4,608 ladder evaluations on curves and twists over 12 small fields.

## Full-size screening and cost

Use \(k=83{,}048{,}208\), \(0\le j<D=2^{27}\). From \(u^4d^4<n<(u+2)^4d^4\) and Arb interval logarithms, all inputs have 100,000,015 to 100,000,050 digits. The values increase strictly. The [sieve](screen.py) computes \(d\bmod q\), avoiding expansion of the integers.

For primes \(q>3\) dividing \(n\), the ratio \(c^2/(2d^2)\) must be a primitive cubic root. Such roots are squares, so 2 must also be a square. Thus \(q\equiv1,7\bmod24\). Conversely, for each such \(q\), the four roots are
\[
 j=(\pm\sqrt2\,w_q^i-d^{-1}-65)/390\bmod q,\qquad i=1,2 ,
\]
where \(w_q\) is either primitive cubic root. These primes are coprime to 390. The [run](screen.json) found 81,800 progressions at 20,450 primes and removed 119,012,481 indices through \(2^{20}\). A [separate implementation](verify_sieve.py) factored the polynomials directly, checked root counts by gcd with \(X^q-X\), and tested 11 samples by primorial gcd. Both masks have the [same SHA-256](verify_sieve.json).

Conditioning random integer density on the trial cutoff gives
\[
 p\simeq \frac{1}{\log n}\prod_{\ell\le 2^{20},\ \ell\ {\rm prime}}(1-1/\ell)^{-1}.
\]
Assuming independent successes and ignoring residual family effects, the size endpoints give 6,463,678 to 6,463,681 tests for 50% odds. This is a heuristic. Even granting a full 365 days for the chain alone, that leaves only **4.879 seconds per test**. Each chain has \(2k\) doublings and \(8k=664{,}385{,}664\) large modular products before the short ladders. This schedule would require over 136 million products per second on roughly 332-million-bit inputs. These are required rates. There is no measured full-size throughput for this test.

## What can be shared

The rational expressions for \(V,B,Q\) depend only on \(k\), and every index uses the same point. Two bounds limit direct reuse.

* **Exact fractions.** For coprime \(x,z\), set \(H=\max(|x|,|z|)\) and let \(f,g\) be the expanded doubling outputs above. Their gcd divides 36 by \(4zf-xg=-36xz^4\). A prime dividing \(z\) cannot divide \(f\), and for primes dividing \(x\) the second output has the valuation of 4. Also \(\max(|f|,|g|)\ge H^4/2\). When \(|z|=H\), use \(g\) unless \(|x^3+z^3|<H^3/2\), in which case \(f\) suffices. When \(|x|=H\), use \(f\) for opposite signs or \(|z|\le H/3\), and \(g\) otherwise. Thus \(\log_2 H\) grows by at least \(h\mapsto4h-7\) per step. The first double is \(56/65\), with \(h>6\). Materializing the exact shared fraction is infeasible.
* **One dense residue modulo the least common multiple.** For any 6,463,678 survivors, a general residue modulo their lcm takes over **268 TB** in dense binary representation. Factoring away shared divisors saves under 0.01% of the aggregate bit length. This bound applies to explicit joint residues, leaving open direct decisions about the endpoint or other compressed representations.

To prove the second bound, let \(r_{q,e}\) count selected indices divisible in value by \(q^e\). The loss in bits when replacing the product by the lcm is
\[
 \sum_{q,e\ge1}\max(0,r_{q,e}-1)\log_2 q .
\]
All \(q>2^{20}\). Each has at most four simple roots lifting uniquely to all powers. For \(q^e\le D\), use \(r_{q,e}\le4(D/q^e+1)\), \(\log_2 q\le27\), and bound the sum of reciprocals by \(\log(128)<5\) over all integers in that interval. This part costs at most \(4\cdot27D(5+1)\) bits.

For \(q^e>D\) there are at most four hits. For each \(q\) having such a repeated power, choose a pair at its highest repeated exponent and assign that prime to the positive gap \(h\) between the two indices. Modulo this power their ratios \(c/d\) must be distinct roots among \(\pm\sqrt2\,w_q,\pm\sqrt2\,w_q^2\) using the lifted roots. Their difference is \(t=390h\). Opposite roots give \(t^4+8t^2+64=0\), and the other distinct pairs give \(t^2=2\) or \(-6\). Hence the entire highest repeated power divides
\[
 R(h)=(t^4+8t^2+64)(t^2+6)(t^2-2),\qquad 0<R(h)<2^{288}.
\]
For one gap the assigned powers are pairwise coprime. Their contribution, including all lower repeated layers above \(D\), is at most \(3\log_2 R(h)\). Summing over gaps costs at most \(3\cdot288(D-1)\) bits. Each input contributes more than 332,192,855 bits to the log of the product. The [bound and collision checks](sharing.py) give the [numerical result](sharing.json).

## Replay

Run from this directory with Python 3.12 and python-flint. Each script recomputes and compares its saved result.

~~~sh
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B criterion.py
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B validate.py
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B screen.py
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B verify_sieve.py
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B sharing.py
~~~
