# False matches after checking both ends of the norm

For the [chord search](principal_rotation.md), consider generating coprime coordinates \(X,Y\) and accepting them provisionally when \(Q=X^2+40Y^2\) agrees with the target N in leading binary bits and trailing ternary digits. At the smallest prize exponent this filter admits more than **\(2^{123274667}\)** false pairs even with **648,813 correct leading bits** and about **62.5% of the ternary digits** correct at the low end. The construction works for every larger exponent in the interval. It bounds the size of a list produced by these conditions alone. A method that uses exact geometric constraints, computes a parity directly or samples with stronger information could bypass the list.

[Exact arithmetic checks and two independent enumerations](principal_rotation_arc.py) · [Representation criterion](principal_shuffle.md)

## Construction

Take \(m=2j+3,\ j\ge166096402,\ R=2^j,\ N=1+40R^2\). Set
\[
 M=3^s,\quad R\le M\le R^{5/4},\quad L=\lfloor R^{255/256}\rfloor,\quad
 y_0=\lceil\sqrt{3/5}\,R\rceil.
\]
Use \(4R\le X<4R+L,\ y_0\le Y<y_0+L,\ X\equiv1\bmod10\). At this scale \(L/R\le2^{-648814}\). Thus \(X<5R,\ Y<R\), and expanding the squares gives
\[
 40R^2 < Q < 40R^2+100RL<41R^2 .
\]
In fact \(Q>N\) since \(X\ge4R+1\). With \(K=2j-\lfloor j/256\rfloor+7\), we have \(100RL<2^K\) and \(2^K\mid40R^2\). The top \(2j+6-K\) binary digits of Q and N coincide. The lower bound below counts coprime pairs in this box satisfying \(Q\equiv N\bmod M\). Taking \(s=\lfloor(5j/4)\log_3 2\rfloor\) retains a fraction approaching \(5/8\) of the ternary digits. Smaller s also retain these pairs.

## Congruence count with a common divisor

Let \(C_d\) count pairs in the box with \(d\mid X,Y\) and \(Q\equiv N\bmod M\). Any common divisor is coprime to 30 because of the progression for X and \(Q\equiv2\bmod3\). For \((d,30)=1\) we have
\[
 \left|C_d-\frac{2L^2}{15Md^2}\right|
 \le20\sqrt M(1+\log M)^2 ,
\]
where log is natural. Here are details of the bound.

* Divide both coordinates by d. The two progressions have lengths \(L/(10d)+O(1)\) and \(L/d+O(1)\), with rounding errors at most one. The conic with right hand side \(N/d^2\) has four solutions modulo 3. Each lifts in three ways per digit by nonsingularity, giving \(4M/3\) solutions. The zero Fourier mode gives the displayed main term with rounding error at most 2.
* At a nonzero frequency \((u,v)\bmod M\) let \(g=\gcd(u,v,M)\) and \(K'=M/g\). Reducing to \(K'\) multiplies the complete Fourier sum by g. After division of the frequency by g one component is a unit. Enforce the conic by additive orthogonality. The terms with nonunit multiplier vanish by shifting the coordinate with unit frequency by \(K'/3\). For unit multiplier h, completing the squares gives two quadratic Gauss sums whose product divided by \(K'\) has magnitude one and is independent of h. The remaining sum has phase \(Ah+B/h\) with \(A=-N/d^2,\ B=-((u/g)^2+(v/g)^2/40)/4\). Both are units since a sum of two squares vanishes modulo 3 only at \((0,0)\).
* The unit Kloosterman sum for \(K'=3^r\) has magnitude at most \(2\sqrt{K'}\). For \(r=1\) there are two terms. For \(r=2k\), sum over lifts of h modulo \(3^k\), leaving at most two stationary points \(Ah^2=B\bmod3^k\) of weight \(3^k\). For \(r=2k+1\ge3\), sum first over lifts from \(3^{k+1}\), imposing the same condition modulo \(3^k\). The remaining three lifts per stationary point give a quadratic Gauss sum of magnitude \(\sqrt3\) because \(B/h^3\) is a unit. This gives the complete Fourier bound \(2\sqrt{Mg}\).
* Write \(\ell=1+\log M\). For either progression the sum of absolute transforms over nonzero multiples of g is at most \((M/g)\ell\) by the geometric series bound \(K'/(2\min(a,K'-a))\). The steps 10 and 1 are units. For one zero coordinate the two possible zero transforms sum to at most \(1.1M+2\). Summing over powers of 3 for g and dividing by \(M^2\) bounds the nonzero terms by
\[
 2\sqrt M\left(\frac{\ell^2}{1-3^{-3/2}}+
                 \frac{(1.1+2/M)\ell}{1-3^{-1/2}}\right).
\]
Including the rounding error gives the asserted estimate.

## Removing common factors

Put \(B=\lfloor R^{1/9}\rfloor,\ D=\lfloor R^{16/25}\rfloor,\ H=R^2/M\).

1. Subtract \(C_d\) for eligible \(7\le d\le B\) from \(C_1\). As \(\sum_{d\ge7}d^{-2}\le1/6\), at least \(L^2/(9M)-20B\sqrt M(1+\log M)^2\) pairs remain.
2. For \(B<d\le D\), write \(Q=N+cM\). The condition \(d^2\mid Q\) restricts c to a single residue modulo \(d^2\), with at most \(41H/d^2+1\) possibilities. Each Q has at most \(2\tau(Q)\) representations by this form. In the maximal order \(\mathbb Z[\sqrt{-10}]\), \(X+2Y\sqrt{-10}\) generates an ideal of norm Q. There are at most \(\tau(Q)\) such ideals by prime ideal factorization and two units. The divisor bound below makes this loss at most \(2R^{1/10}(41H/B+D)\).
3. For \(d>D\), there are at most \(5R^2/D^2\) positive reduced pairs \((X/d,Y/d)\). Each fixes \(d^2\bmod M\) to a unit and hence gives at most two values of d since \(d\le Y<R\le M\). The loss is at most \(10R^2/D^2\).

For the divisor bound maximize \((e+1)p^{-e/21}\) at each prime p. Below \(2^{13}\) the maximum is at most 64, since for \(e\ge64\) the expression decreases even at 2. From \(2^{13}\) onward the maximum occurs at 0 or 1 by the ratio test. For \(2^h\le p<2^{h+1}\) with \(13\le h\le20\) the base-two log excess is at most \(1-h/21\), and above these levels it vanishes. Summing with at most \(2^h\) primes per level gives
\[
 \log_2\tau(Q)\le(2j+6)/21+6\cdot2^{13}+2^{22}/21<j/10 .
\]

Relative to \(L^2/M\), the four errors have decay exponents in R of \(7/1152,\ 19/5760,\ 7/3200,\ 71/3200\). All exceed \(1/500\). Using each floor at least half its input gives their sum at most \(2048j^2 2^{-j/500}<1/90\), decreasing in the specified range. This proves
\[
 \#\{\text{false coprime pairs}\}>\frac{L^2}{10M}
 \ \ge\ \frac{2^{95j/128}}{40}>2^{123274667}.
\]

## Scaled checks

The replay verifies the bounds on the exponents and constants with integer and rational arithmetic. On 16 smaller boxes it enumerated Y and solved for X by modular powering, then independently enumerated X and lifted Y one ternary digit at a time. All sets agreed, including six direct Cartesian checks. At \(j=18,\ M=4782969\) both methods found 1,619 false pairs. The scaled runs check the counting logic. The large-number lower bound follows from the inequalities.
