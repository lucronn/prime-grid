# Eight equal transfer coefficients at a time

At the actual cutoff 50,331,647, **the first and last groups of eight
are both active**. This determines two groups without expanding the full
series. The number of potential groups still grows linearly with \(H\),
and an active group uses eight different input coefficients.

## The groups

Work over \(\mathbf F_2\) with \(H=L^2\), \(L>0\), \((L,6)=1\), and
\(M=(H-1)/24\). The [inverse transfer](grid_run_inverse.py) uses
\[
 W=\sum_{s>0,\ 3\nmid s}q^{s^2},\qquad
 c_k=[q^H]W^k,\qquad d_k=c_k+c_{k+3}.
\]
Only \(k\equiv1\bmod3\) can contribute. There is a singleton \(d_1=1\).
For \(1\le j\le M\), the eight entries from \(k=24j-20\) to \(24j+1\)
in steps of three all equal
\[
 b_j=c_{24j+1}=[t^M]E_1(t)
       \left(t\,\frac{E_3(t)^9}{E_1(t)^3}\right)^j,\qquad
 E_r(t)=\prod_{i\ge1}(1-t^{ri}).
\]
Thus the active count is \(1+8\sum_{j=1}^M b_j\) as an integer.
For \(M>0\), \(b_M=1\) by the leading term of \(W^H\).

Indeed, \(H\) is odd, so even \(k\) gives \(d_k=d_{k+3}=c_{k+3}\).
The odd part \(D=W+W^4\) has support \(1\bmod24\). For \(m\ge1\),
\[
 c_{6m+1}+c_{6m+7}=[q^H]D^3 W^{6m-2}.
\]
Expanding \(D^3\) proves this since even powers of \(W\) drop out.
The second factor needs an exponent \(22\bmod24\). When \(m\) is
1, 2 or 3 modulo 4, this factor is respectively \(W^4,W^{10},W^{16}\)
times a power of \(W^{24}\). The first two have support in
\(\{4,16\}\) and \(\{10,16\}\) modulo 24, respectively, and the third
only at 16. This proves the three equalities that join four adjacent
pairs. Euler's pentagonal theorem gives \(D=qE_{24}(q)\).
Writing \(s=|3i+1|\) for \(i\in\mathbf Z\), the Jacobi triple product
gives \(W=qE_{18}^2 E_3/(E_6 E_9)=qE_9^3/E_3\) modulo two.
Extracting \(q^H\) from \(D(W^{24})^j\) with \(t=q^{24}\) gives the formula.

## The first group from the prime factorization

For \(L>1\), the common first bit is
\[
 b_1=c_7=\sum_{\substack{p^e\parallel L\\p\equiv5\bmod12}}
        \binom{e+1}{2}\pmod2 .
\]

To prove this, lift \(W\) to \(U=\eta(9z)^3/\eta(3z)\), \(q=e^{2\pi iz}\).
The eta quotient criterion gives weight one on \(\Gamma_0(9)\) with
character \(\chi_{-3}\). The two congruence sums are 24 and 0,
and the cusp orders for denominators 1, 3 and 9 are 0, 0 and 1.
The Eisenstein lattice theta series
\(A=\sum_{a,b\in\mathbf Z}q^{a^2+ab+b^2}\) has the same weight and
character at level 3 and reduces to 1 by sign pairing.

At weight seven, level 9, character \(\chi_{-3}\), the index is 12
and the Sturm bound is 7. Explicitly, the eight forms
\(A^{7-i}U^i\), \(0\le i\le7\), have integral expansions beginning
with \(q^i\). They span over \(\mathbf C\) by the valence bound
on vanishing at infinity, also obtained by squaring to remove the
character. Triangular elimination through \(q^7\) therefore expresses
every integral expansion in this space with integer coefficients.
After reduction, the zero-constant subspace has basis \(W,\ldots,W^7\).

Hecke operators preserve this lattice of expansions with zero constant
and commute, including \(U_3\) at the bad prime. Write \(T_n\) for
the usual normalized operators, so \([q]T_n f=[q^n]f\).
An operator \(T\) commuting with them on this subspace is determined
by its functional \([q]T\), since \([q^j]Tf=[q]T(T_j f)\) for \(1\le j\le7\).

For a prime \(p\ge5\) congruent to 1 modulo 3, only \(W^7\) can
contribute to \([q^p]\) on the basis. The other possibilities \(W,W^4\)
require a square or an even exponent. Consequently
\(T_p=([q^p]W^7)T_7\). For \(p\equiv2\bmod3\) only \(W^5\) can
contribute. Its coefficient counts \(p=x^2+4y^2\) with positive
\(x,y\) prime to 3. Both restrictions at 3 are automatic. The
two-square theorem gives a unique such pair exactly for \(p\equiv1\bmod4\).
Thus \(T_p=T_5\) at \(5\bmod12\) and zero at \(11\bmod12\).

Using \([q^n]T_p f=[q^{pn}]f+[q^{n/p}]f\) modulo two, with a
nonintegral index contributing zero, the only nonzero columns through
the Sturm bound are
\[
 T_5 W^5=W+W^4,\qquad T_5 W^7=W^2+W^5,\qquad T_7 W^7=W+W^4.
\]
Hence \(T_7^2=T_5^3=0\) and \(T_5^2 W^7=W+W^4\). The recurrence
\(T_{p^r}=T_pT_{p^{r-1}}+T_{p^{r-2}}\) gives
\(T_{p^{2e}}=I+\binom{e+1}{2}T_p^2\) modulo two.
Multiplying over prime powers and taking \([q]T_{L^2}W^7\) proves the claim.

## Cutoff and checks

In the [32 layers](grid_divisor_runs.md), \(L\) is the lcm of the
integers through \(N=50\,331\,647\) coprime to six. The parity of
\(\binom{e+1}{2}\) equals the parity of the number of odd positive
integers through \(e\). For odd \(r=1,3,5,7,9,11\), the counts of
primes \(5\bmod12\) with \(p^r\le N\) are respectively
754,986, 19, 3, 1, 1, 1. Their sum is odd. Thus \(d_4,d_7,\ldots,d_{25}\)
and \(d_{H-21},d_{H-18},\ldots,d_H\) are all one.

The [replay](grid_run_octets.py) checked 98 Hecke coefficients and
all 167 eligible \(L\le500\) against \(c_7\). Direct powers of \(W\)
agreed with the Euler-product formula for 4,488 groups at all eligible
\(L\le99\), including 1,978 active groups. The replay also sieved the
actual residue class and took 0.68 seconds elapsed on one thread.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_run_octets.py
~~~
