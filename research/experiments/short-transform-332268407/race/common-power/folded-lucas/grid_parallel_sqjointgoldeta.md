# One exact theta coefficient for the ternary strip

Define
\[
 \theta(q)=\sum_{x\in\mathbb Z}q^{x^2},\qquad
 \psi(q)=\sum_{y\ge0}q^{y(y+1)/2},\qquad
 G_k=[q^k]\theta(q)\psi(q)^5 .
\]

For **every** \(m=8k+5\) with \(m\equiv1\bmod 3^a\) and \(m<3^{2a}\),
\[
 \boxed{m\text{ is prime}\quad\Longleftrightarrow\quad
 G_k=3^{a-1}\pmod{2\cdot3^{a-1}}.}
\]
Here a is a positive integer. On the **463,436** [surviving positions](grid_parallel_sqjointgoldcube.md), the exponent \(a-1=105852408\) in this congruence can be replaced by **48,441,766**. This saves 54.24% of the ternary precision. A separate randomized comparison uses a single 179-bit prime for the fixed list. All required *comparison targets* were computed. The unknowns are the coefficients at the large indices.

[Replay](grid_parallel_sqjointgoldeta.py) · [Progression and certificate](grid_parallel_sqjointgoldhold.md) · [Related order exclusion](grid_parallel_sqjointgoldrec.md)

## Experiments

The direct integer theta product agreed with the independent divisor formula on the first 65,536 indices. Among these, 120 numbers satisfied the size and congruence hypotheses for at least one a. Parity kept 30 primes and eight composites. The full criterion matched FLINT on all 120 decisions.

Using one polynomial multiplication and a truncated fifth power for each complete progression gave the following medians on one low-priority thread. The inputs were \(1+4\cdot3^a u\) for every odd \(0<u<3^a/4\).

| a | Positions | Primes | Shared series, ms | Direct primality, ms |
|---:|---:|---:|---:|---:|
| 4 | 10 | 4 | 0.090 | 0.001 |
| 5 | 30 | 8 | 0.806 | 0.003 |
| 6 | 91 | 19 | 8.685 | 0.010 |

At the prize scale the first requested index exceeds \(2^{335544190}\). Even storing the nonzero inputs of the single square series through that index would take over \(2^{167772095}\) signed terms. Reducing the required precision leaves the exponent range unchanged. The [projected conic sweep](grid_parallel_sqjointgoldtheta.md) computes the parity directly at reduced heights. Its cost also remains excessive.

## Coefficient identity

Write \(\chi(d)=(-8/d)\), equal to \(1,1,-1,-1\) on \(1,3,5,7\bmod8\) and zero on even d. Then
\[
 T(m)=\sum_{d\mid m}\chi(d)d^2,\qquad
 G_k=-T(8k+5)/24.
\]
Modulo two, the theta factor reduces to one and \(\psi^5=\psi(q)\psi(q^4)\). Thus its parity recovers exactly the positive odd representation count of \(m=x^2+4y^2\) modulo two. Jacobi's products also give
\[
 \theta(q)\psi(q)^5=\frac{E(q^2)^{15}}{E(q)^7 E(q^4)^2},
 \qquad E(q)=\prod_{j\ge1}(1-q^j).
\]

For a short proof of the divisor identity let \(F_{\alpha,\beta}\) denote the weight-three Eisenstein series with positive coefficient \(\sum_{d\mid n}\alpha(n/d)\beta(d)d^2\), for primitive characters with odd product. Write \(A=F_{1,\chi}, B=F_{\chi,1}\), and \(\chi_4=(-4/\cdot),\ \chi_8=(8/\cdot)\). Form
\[
 D(q)=A(q)-A(q^2)-B(q)+4B(q^2)
       +F_{\chi_4,\chi_8}(q)-F_{\chi_8,\chi_4}(q).
\]
The constant of A cancels and the other constants are zero. Even coefficients vanish by \(T(2n)=T(n)\), \([q^{2n}]B=4[q^n]B\) and support of the two twists. At odd n the coefficient is \((1-\chi(n))(1+\chi_4(n))T(n)\), equal to \(4T(n)\) at \(5\bmod8\) and zero elsewhere.

All terms have level dividing 32 and character \(\chi\) by the Eisenstein series construction and level raising. The theta series
\[
 q^5\theta(q^8)\psi(q^8)^5
  =\theta(q^8)(\theta(q)-\theta(q^4))^5/32
\]
also has weight three, level dividing 32 and character \(\chi\), by expanding into the diagonal integral forms with one weight 8 and five weights 1 or 4. Their Gram determinants are \(2^6\cdot8\) times squares. The Sturm bound is \(3[{\rm SL}_2(\mathbb Z):\Gamma_0(32)]/12=12\). Through degree 12 only degree five contributes, with values \(-96\) for D and one for the theta series. Hence D equals \(-96\) times that series, as required.

## Proof of the prime test

At a prime \(T=1-m^2\), so \(G_k=(m^2-1)/24\) is odd and divisible by \(3^{a-1}\). Conversely suppose \(G_k\) is odd. Thus \(\nu_2(T)=3\). Each local factor of T at \(\ell^e\parallel m\) is \(\sum_{i=0}^e(\chi(\ell)\ell^2)^i\). Even e gives an odd local factor. With e odd a positive character contributes valuation \(\nu_2(e+1)\), and a negative character contributes
\[
 \nu_2(\ell^2-1)+\nu_2(e+1)-1\ge3
\]
by lifting the exponent. Since \(\chi(m)=-1\), equality for the whole product forces exactly one odd exponent, at \(p\equiv5\bmod8\), and this exponent is 1 modulo 4. Write \(m=p h^2\) with h odd and \(\nu_p(h)=2k_0\). Also \(p=1\bmod3\), since \(m=1\bmod3\).

Put \(v=\nu_3(p-1)\). The same local geometric sums now give
\[
 \nu_3(T)=v+S,\qquad S=\nu_3(2k_0+1)+
  \sum_{\ell\mid h,\ \chi(\ell)=1}\nu_3(2\nu_\ell(h)+1).
\]
Indeed, negative-character even exponents contribute zero valuation. The distinguished negative-character factor contributes \(v+\nu_3(4k_0+2)\). For positive characters the denominator removes the valuation of \(\ell^2-1\).

At a composite \(h>1\). We have \(h^2=1\bmod 3^{\min(a,v)}\). The only roots are the two signs of one. Since h is odd and \(h<3^a\), this implies \(v<a\) and \(h\ge2\cdot3^v-1>3^v\). Also \(p>3^v\). Every positive-character prime in h is at least 11 since 3 is excluded. The estimate \(2j+1\le3^j\) and \(p^{2k_0}\ge9^{k_0}\) give \(9^S\le h\). Therefore
\[
 3^{\nu_3(T)}\le3^v\sqrt h<\sqrt p\,h=\sqrt m<3^a.
\]
This excludes every composite.

## A shorter exact comparison on the screened prefix

For \(a=105852409,\ P=3^a,\ b=167772092,\ 0\le i<2^{22}\) write
\[
 u_i=3\cdot2^b+1+2i,\quad z=4u_i,\quad m=1+Pz,\quad
 k=(P-1)/2+P(3\cdot2^{b-1}+i).
\]
Here \(z<P/8\). Suppose a composite with odd coefficient has \(v\ge r=42340964\). Set \(D=3^r,\ R=P/D^2\), so \(D=9R^2\). We can write
\[
 p=1+Dy,\qquad h=\epsilon+Dx,\qquad
 \epsilon\in\{-1,1\},\quad x,y>0.
\]
Then \(m-1>D^3yx^2/4\), so \(yx^2<DR^2/2=D^2/18\) and \(x<D/4\). Since \(D^2\mid m-1\), \(t=(2\epsilon x+y)/D\) is an integer. It is nonnegative. Expansion gives
\[
 Rz=t-3x^2+D(2\epsilon tx-2\epsilon x^3)+D^2tx^2 .
\]

If \(t\ge1\), then \(y>D/2,\ x^2<R^2,\ t<R^2\). Hence \(Rz\bmod D\) has distance less than \(D/3\) to zero. In fact the first \(z\bmod (D/R)\), divided by \(D/R=3^{21170483}\), is between 0.3681 and 0.3682. Exact integer arithmetic puts the entire prefix strictly between one third and two thirds. This rules out positive t.

If \(t=0\), then \(\epsilon=-1\) and \(m=(1+2Dx)(1-Dx)^2\). The replay lists the cubic image \((1+2w)(1-w)^2\) modulo each prime 5 through 163. Mapping the image back to possible indices i and intersecting eliminates every index. This excludes one factorization shape, not the labels themselves.

Thus \(v\le42340963\). The [extended sieve](grid_parallel_sqjointgoldcube.md) gives \(h\ge2^{22 S}\) on its survivors. Since \(p>3^v,\ m<2^{335544195}\),
\[
 \nu_3(T)<v+\frac{335544195-v\log_2 3}{44}
 \le 48441766.554559.
\]
Every composite with odd coefficient has \(\nu_3(G_k)\le48441765\). The promised shorter comparison follows.

## Two lower-precision searches

**Fixed prefix.** Draw one uniform 179-bit prime L after fixing the 463,436 survivors. Compare \(G_k\) with
\[
 (m^2-1)/24=(P/3)u_i(1+2Pu_i)\pmod L.
\]
The difference is a nonzero integer at a composite by the exact theorem. It has magnitude below \(m^2\) by \(|T(m)|\le m^2\zeta(2)\), so fewer than \(2\cdot335544195/178\) primes of this size can divide it. The Rosser–Schoenfeld bounds \(x/\log x<\pi(x)<1.25506x/\log x\) at the two endpoints give over \(2^{179}/(4\cdot179)\) available primes. A union bound gives probability below **\(1.633\cdot10^{-39}\)** of even one false pass. The replay uses a fixed prime to compare both target formulas at all survivors. This verifies the known side only. The probability requires uniform sampling.

**Fresh aligned window.** Use the [full progression](grid_parallel_sqjointgoldhold.md) and draw a uniform integer \(0\le j<2^{167772089-22}\). Take all \(i=2^{22}j+b_0\) for \(0\le b_0<2^{22}\). Remove factors below \(W=2^{22}\), then require \(G_k=3^{50}\bmod 2\cdot3^{50}\). The modulus has 81 bits. The probability of any composite surviving anywhere in the window is below **\(1.114\cdot10^{-39}\)** per draw.

To see this let \(s=\min(51,\Omega(h))\), counting primes with multiplicity. Then \(v+S\ge51,\ S\le\Omega(h)\) give
\[
 M_s=3^{51-s},\quad h=\pm1\bmod M_s,\quad
 h\ge H_s=\max(W^s,2M_s-1).
\]
For fixed \(h<2^{120000000}\) coprime to six, the condition \(h^2\mid m\) takes one residue of the common j modulo \(h^2\), since the step has only factors two and three. Its probability is at most \(h^{-2}+2^{22-167772089}\). Summing the first terms over both allowed progressions by integral comparison gives
\[
 2W\sum_{s=0}^{51}(H_s^{-2}+(H_sM_s)^{-1}).
\]
For larger h there are fewer than \(2^{335544195-240000000}\) choices for p. Each fixes at most two h since \(ph^2=1\bmod P,\ h<P\), and each pair fixes at most one index. The small-h rounding term and large-h tail each contribute below \(2^{-1000}\) including the union over W.

The replay also constructs a 146-digit composite \(p h^2\) with \(a=160\) matching parity and 64 ternary digits. It illustrates why the fresh-window guarantee depends on sampling. Both search bounds control false passes. The probability of finding a prime and the cost of retrieving the coefficients remain open. A candidate can use the [deterministic Lucas proof](grid_parallel_sqjointgoldcube.md).

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqjointgoldeta.py
~~~
