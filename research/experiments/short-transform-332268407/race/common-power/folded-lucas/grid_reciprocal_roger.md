# Four short products for the level-five strip

For every positive odd \(n=2,3\bmod5\), write \(n=20m+a\) with \(0\le a<20\). The [level-five mark](grid_reciprocal_series.md) has a product with two sparse factors and no denominator.
\[
 \boxed{\displaystyle \frac{\tau(n)}2\bmod2 =
         [Q^m]\psi(Q^w)T_r(Q)\bmod2 .}
\]
Here
\[
 \psi(Q)=\sum_{j\ge0}Q^{j(j+1)/2},\qquad
 T_r(Q)=\sum_{k\in\mathbf Z}(-1)^kQ^{5k(k-1)/2+rk}.
\]

| a | w | r | Marks in the first 10,000 coefficients |
|---:|---:|---:|---:|
| 3 | 1 | 2 | 2,916 |
| 7 | 1 | 1 | 2,905 |
| 13 | 5 | 2 | 2,872 |
| 17 | 5 | 1 | 2,862 |

The replay computed four individual coefficients above index \(2^{34}\) using 265,272 square tests in total and constant auxiliary storage. A weighted half-row has an exact rank obstruction for binary sections that keep the two indices separate. The bound reaches \(2^{166096401}\) at prize height. [Executable replay](grid_reciprocal_roger.py)

## What the quotient supplies

Let \(E(Q)=\prod_{d>0}(1-Q^d)\), \(\chi(d)=(d/5)\) and \(D=Q\,d/dQ\). The Rogers–Ramanujan continued fraction is \(Q^{1/5} T_1/T_2\). By Jacobi's triple product the logarithmic derivative of its integral-power quotient is
\[
 L=D\log(T_1/T_2)=-\sum_{d\ge1}\chi(d)d\,\frac{Q^d}{1-Q^d}.
\]
It satisfies the weight-two identity
\[
                 1+5L=E(Q)^5/E(Q^5).
\]
Indeed the eta quotient \(\eta(\tau)^5/\eta(5\tau)\) has weight two, character \(\chi\) and cusp orders 0 and 1 at infinity and zero. The right modular space is \(M_2(\Gamma_0(5),\chi)\). The Eisenstein series with coefficients \(\sum_{d\mid n}\chi(d)d\) has constant term \(L(-1,\chi)/2=-1/5\), using \(B_{2,\chi}=4/5\). Multiplying by \(-5\) gives the left side. The Sturm bound is one and both start \(1-5Q\).

For every label under consideration \(\chi(n)=-1\), so n is nonsquare. A pair \(u v=n\) contributes \(-\chi(u)(u-v)\) to L and \(-(u+v)\) to \(D\log E\). Both contributions vanish modulo two. Modulo four the two cases are
\[
 \begin{array}{c|cc}
     & [Q^n]L &[Q^n]D\log E\\ \hline
 n=3\bmod4 &2b(n)&0\\
 n=1\bmod4 &0&2b(n)
 \end{array}
 \qquad b(n)=\tau(n)/2\bmod2 .
\]
This explains the need to keep a second binary digit in a quotient calculation. The four products above go directly to the single output bit.

## Proof of the four products

Set \(s=5-2r\). With the parameters from the table, \(2a=s^2+5w\). Completing squares gives the equivalent equation
\[
                  2n=(10k-s)^2+5w(2j+1)^2.
\]
The first square is \(2n\bmod5\). Its positive odd root X has exactly one sign congruent to \(-s\bmod10\). Thus k ranges over the integers once for each admissible positive X. The signs on the series disappear modulo two.

For \(n=3,7\bmod20\), work in \(\mathbf Z[\sqrt{-5}]\) of discriminant \(-20\). Its ideal classes are the principal class and that of the unique prime ideal above two. The Minkowski bound \(2\sqrt{20}/\pi<3\) suffices, since no element has norm two. There are
\[
               I(n)=\sum_{d\mid n}\chi_{-20}(d)
\]
ideals of norm n by the split and inert prime rules. Every such ideal is nonprincipal since \(X^2+5Y^2\) cannot equal 3 modulo four. Multiplying by the ramified prime over two gives exactly the principal ideals of norm \(2n\). Each generator has both coordinates odd by reduction modulo four. The two units and conjugation give \(I(n)/2\) positive pairs \((X,Y)\). Here \(Y=2j+1\).

For \(n=13,17\bmod20\), use the Gaussian integers with \(I(n)=\sum_{d\mid n}\chi_{-4}(d)\). Multiplying by the ramified ideal over two gives all ideals of norm \(2n\). Choosing a generator in the positive quadrant gives \(I(n)\) ordered positive pairs \(X^2+Y^2=2n\), again both odd. Since \(2n=1,4\bmod5\), exactly one coordinate is divisible by five. Swapping the two coordinates shows that \(I(n)/2\) pairs have \(Y=5(2j+1)\).

In both cases the relevant character takes value 1 at n. Complementary divisors have equal signs, so \(I(n)/2=\tau(n)/2\bmod2\). This proves the table. It also gives \(\psi=E^3\bmod2\) as an optional substitution by Jacobi's triangular identity.

## Reading an isolated coefficient

For \(f(k)=5k(k-1)/2+rk\) only \(|k|\le\lfloor\sqrt{2m/5}\rfloor+2\) is needed. Since \(f(k)=rk\bmod5\) and triangular numbers modulo five take the values \(0,1,3\), the difference \(m-rk\) must occupy one of those three classes when \(w=1\). When \(w=5\) the only class is zero. For each surviving k with \(f(k)\le m\), test whether
\[
                      1+8(m-f(k))/w
\]
is an integer square. This computes an individual coefficient in \(O(\sqrt m)\) arithmetic operations with a fixed number of integers of \(O(\log m)\) bits.

At \(m=2^{34}+143\) the first two residue classes each used 99,477 tests and the last two each used 33,159. The first three coefficients were zero. The last had one representation and \(n=343597386557\) is prime by an independent FLINT check. All four coefficients took 117.78 CPU ms in one Python run. Four direct primality checks took 0.047 ms. The coefficient mark still allows composites of the form prime times a square.

## Binary sections for an entire geometric mask

The [single-label section argument at discriminant −52](grid_record_cartier13.md) concerns one fixed residue. Here the matrix includes all 2,500 labels of one parity of a level-five row with the actual geometric field weights. For \(R=qW\), the wheel contains exactly one factor each of two and five. Fix \(n=A+Rd\) and one of the two residues a taken by n modulo twenty. Then
\[
 d=d_0+2t,\quad m_t=m_0+Vt,\quad V=R/10\text{ odd},\qquad
   d_0\in\{1,2\},\quad 0\le t<2500.
\]
Apart from a nonzero common factor the [locator weights](grid_reciprocal_binary.md) are \(\beta^t\), where \(\beta=\xi^{2b}\) for \(b=1,3\), with \(\xi\) of order \(2^{23}-1\).

Let \(B=2^h\), \(h\ge3\). Keep the low h bits of the matching condition and restrict to \(k=2u\). The matrix with \(0\le u,j<B\) is
\[
 C_{u,j}=\sum_{t=0}^{2499}\beta^t
    [f(2u)+w j(j+1)/2=m_0+Vt\bmod B].
\]
The map \(u\mapsto f(2u)=10u^2+(2r-5)u\) is a permutation modulo B because a difference factors as \(u-v\) times an odd number. The triangular indices also permute modulo B. A collision would require \(2B\mid(j-j')(j+j'+1)\), with exactly one factor even and both smaller than \(2B\) in absolute value. Multiplication by w preserves this permutation.

Permuting rows and columns and reversing one axis identifies C with cyclic convolution by
\[
                  P(X)=X^{m_0}\sum_{t=0}^{2499}\beta^t X^{Vt}
                  \pmod{X^B-1}.
\]
In characteristic two \(X^B-1=(X+1)^B\). For either geometric weight, \(P(1)\ne0\) because \(\beta\) has order \(2^{23}-1>2500\). Thus P is invertible and C has **rank B**. Even the unweighted case has rank \(B-3\). Indeed \((1+X^{2500V})/(1+X^V)\) vanishes to order \(4-1=3\) at one, since V is odd.

For \(B=2^{166096401}\), \(20(f(2u)+w j(j+1)/2)+a<250B^2+17<2^{332192810}\). Thus the entire minor fits below the degree cutoff of the smallest prize-height label. An exact representation of this low-bit matrix as a sum of products of a function of u and a function of j needs at least B such products for the geometric masks. That bound applies before any higher-bit constraints and final coefficient cancellation. An algorithm operating directly on the combined index can exploit other structure.

## Checks

The replay checked the modular identity through degree 4,095, the two logarithmic rules at 819 positions and all four products on 40,000 labels. It also cross-checked 1,000 small isolated reads and eliminated 36 weighted or unweighted matrices over the locator field.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_reciprocal_roger.py
~~~
