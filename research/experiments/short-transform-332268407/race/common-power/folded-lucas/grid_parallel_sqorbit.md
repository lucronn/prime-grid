# Primitive sums after elliptic Frobenius compression

For the [elliptic transfer](grid_parallel_sqbranch.md) with \(e=218103833\) or \(536870879\), take \(3\le a\le e,\ B=3^{a-1}\), and a primitive B-th root of unity \(\zeta\). Put
\[
 W=\{w\in\mathbb F_{3^e}: w,1-w\text{ both nonsquares}\},\quad
 k(w)=\log_4(-L(w)/2)\pmod B.
\]
The discrete log is on principal units modulo \(3^a\), where 4 has order B. The sought \(t=\pm1\bmod 3^a\) is exactly \(k(w)=0\), by \(L(w)=2\cdot3^e-2t^2\).

Both e are prime. Frobenius on W fixes only \(w=2\), and every other orbit has length e. At the fixed point the trace is \(V_e\), where \(V_0=2,V_1=4,V_{j+2}=4V_{j+1}-9V_j\), from the curve over \(\mathbb F_9\). The valuations \(v_3(V_e+2)\) are 3 and 2 respectively. The fixed point contributes zero at the target precision. Each remaining orbit can be counted once for parity because e is odd. At the first exponent this still leaves \((3^e-3)/(4e)>2^{345686365}\) orbits.

For the sum over these orbits define
\[
 S=\frac1e\sum_{w\in W\setminus\{2\}}\zeta^{k(w)},\qquad
 \overline S=S(\zeta^{-1}),\qquad D=\varphi(B)=2\cdot3^{a-2}.
\]
For either e and **every primitive character**, with \(v_3(3)=1\),
\[
 v_3(S)=v_3(S+\overline S)=2/D,\qquad
 v_3(S-\overline S)=5/D.
\]
Consequently S generates the full degree-D cyclotomic extension over both \(\mathbb Q_3\) and \(\mathbb Q\). Symmetrizing gives degree \(D/2\). At \(a=109051904\) the latter exceeds \(2^{172843175}\). This applies to the result after complete summation, including every cancellation between free orbits.

## Computing just the required digits

The [replay](grid_parallel_sqorbit.py) uses the four additive-character polynomials of the [modulo 27 calculation](grid_parallel_sqbranch.md) with coefficients in \(\mathbb F_3[Z]/(Z^9-1)\). In detail, let \(M_{ij}(X)\) sum over monic polynomials f over \(\mathbb F_3\) with roots b, counting repetitions. Use the weight
\[
 X^{\deg f}\,\chi\Big(\prod b\Big)^i
 \chi\Big(\prod(1-b)\Big)^j Z^{J(f)},\qquad i,j\in\{0,1\},
\]
where \(\chi\) is the quadratic character with \(\chi(0)=0\) and zeroth power one. For elementary symmetric values \(c_1,\ldots,c_4\) of the roots lifted to integers, use the power sums
\[
 p_2=c_1^2-2c_2,\qquad p_3=c_1^3-3c_1c_2+3c_3,\qquad
 p_4=c_1p_3-c_2p_2+c_1c_3-4c_4,\quad
 J=8p_3+6p_2+3p_4\bmod9.
\]
This is additive under multiplication of polynomials. On the multiset of e Frobenius conjugates of w, the elliptic character gives \(J=\ell(L(w))\) where \(\ell(1+3z)=z+3z^2\bmod9\). In particular \(\ell(-2)=2,\ell(4)=4\), and \(J=2+4k\bmod9\).

Each \(M_{ij}\) has degree at most five. At degree six and above the last two coefficients can vary the two character arguments independently without changing J. The total then vanishes modulo three. Substitution \(Z=1\) gives \(1+ijX\) by enumerating the first five degrees, hence the ninth power in characteristic three satisfies \(M_{ij}^9=1+ijX^9\). The Euler product logarithmic derivative counts all conjugates of each root, including orbits of degree dividing e. The W indicator is \((1-\chi(w))(1-\chi(1-w))/4\), with \(4=1\bmod3\). Thus the vector of counts indexed by J is
\[
 [X^e]\sum_{i,j=0}^1(-1)^{i+j}
 \frac{X M_{ij}' M_{ij}^8}{1+ijX^9}.
\]
The numerator degrees are at most 45. Beyond 45, only the double-character term survives and the vector is periodic modulo 18 in e. Remove \(Z^{e\bmod9}\) for the fixed point, since its Teichmüller representative is \(-1\), contributing \(8(-1)+6+3=1\) per conjugate. Reindex by k to obtain these counts **before** dividing by e.

| e | e mod 18 | Counts modulo three, k from 0 to 8 |
|---:|---:|:---|
| 218103833 | 11 | 1, 0, 0, 1, 0, 2, 0, 2, 0 |
| 536870879 | 17 | 1, 1, 0, 0, 0, 1, 1, 1, 1 |

## From the counts to field degrees

Write \(\pi=\zeta-1\). The shifted cyclotomic polynomial is Eisenstein at 3, so \(v_3(\pi)=1/D\). Since \(D\ge6\), terms through degree five in \(\pi\) can be computed in \(\mathbb F_3[Y]/(Y^6)\) via \(Y\mapsto\pi\). Here \((1+Y)^9=1\), so k modulo nine suffices. Write \(A(Y)=\sum c_k(1+Y)^k\) using either table row and \(A^*(Y)=\sum c_k(1+Y)^{-k}\). The leading orders of \(A,A+A^*,A-A^*\) are respectively \(2,2,5\) for both rows. The leading coefficient cannot cancel against a multiple of three at any of these orders. Division by e is a unit, and replacing \(\zeta\) by any primitive power preserves the orders.

If an algebraic approximation \(\alpha\) satisfies \(v_3(\alpha-S)>5/D\), the ramification index of \(F=\mathbb Q_3(\alpha)\) must be divisible by \(D/2\) from \(v_3(\alpha)=2/D\). If that index were odd, then \(F\cap K\) for \(K=\mathbb Q_3(\zeta)\) would have odd degree, since K is totally ramified. This subfield is fixed by inversion of \(\zeta\). The inversion therefore extends to \(FK\) fixing F, which would force \(v_3(S-\overline S)>5/D\), a contradiction. Thus the index is divisible by D. Taking \(\alpha=S\) proves the degree claim. For the symmetric sum, valuation forces degree at least \(D/2\) and inversion gives the matching upper bound.

This rules out evaluating even one such complete sum to one absolute ternary digit in a field of low ramification. A compact symbolic representation, computation directly modulo two, or direct contraction over all characters could still bypass this obstruction. For example the sum over all primitive twists of \(\zeta^k\) equals \(B[\,k=0\bmod B\,]-(B/3)[\,k=0\bmod(B/3)\,]\), an integer. The degree argument gives no general running time lower bound for computing the desired parity.

## Checks

The replay directly counted points on curves over \(\mathbb F_{729}\) and \(\mathbb F_{59049}\), one curve per Frobenius orbit. Counts by t agreed with reduced binary quadratic forms. For \(e=3,5,7,9,11\), the independent form counts also agreed with all nine residue counts modulo three. It checked both large exponents for primality, the fixed-point valuations by doubling, and the three leading orders under all six unit twists modulo nine. The entire replay took 4.39 CPU seconds on one low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqorbit.py
~~~
