# What the doubling orbit gives the CM order

Set \(U_0=a,V_0=b\) for coprime integers with \(b>0\) and odd \(a\).
Exclude the pole \(a=-b\). Use the simultaneous signs from
\[
 U_{j+1}=U_j(U_j^3-8V_j^3)/g_{j+1},\qquad
 V_{j+1}=4V_j(U_j^3+V_j^3)/g_{j+1},
\]
where \(g_{j+1}\) is the positive gcd before reduction. An even numerator
stays even after dividing by the common power 4 when the denominator is
odd, making the resulting norm even. The odd branch is the one of interest.

Write \(\omega^2+\omega+1=0\), and put
\[
 \pi_j=A_j+B_j\omega=U_j^2+2V_j^2+2V_j(U_j+V_j)\omega,\quad
 N_j=\pi_j\bar\pi_j,\quad c_j=\gcd(A_j-1,B_j).
\]
Thus \(c_j\) is the largest positive rational integer dividing \(\pi_j-1\)
in \(\mathbf Z[\omega]\).

## Reduction and exact identities

The only possible cancellation is \(g_1=9\) if \(3\mid a+b\), with
\(g_1=1\) otherwise and \(g_j=1\) for every \(j\ge2\). Indeed, a common
prime other than 2 divides both \(a^3-8b^3\) and \(a^3+b^3\), hence divides
9 by coprimality. At 3 when \(3\mid a+b\), those valuations are
\(1+v_3(a-2b)\) and \(1+v_3(a+b)\), with minimum 2 because the arguments
differ by \(3b\). The numerator is odd. The identity
\[
 U_{j+1}+V_{j+1}=
 ((U_j+V_j)^2-3V_j^2)^2/g_{j+1}
\]
then shows that the reduced sum is a 3-adic unit at every positive step.

Expanding also gives
\[
 U_{j+1}+\omega V_{j+1}=\pi_j^2/g_{j+1},\qquad
 \pi_{j+1}=\pi_j^4/g_{j+1}^2-3\omega^2V_{j+1}^2 .
\]
For \(S_j=V_j(U_j+V_j)\) and \(D_j=U_j^2-U_jV_j+V_j^2\), this implies
\[
 \pi_j=D_j+(1+2\omega)S_j,\quad
 D_{j+1}=N_j^2/g_{j+1}^2,\quad N_j=D_j^2+3S_j^2 .
\]
In particular \(N_{j+1}=N_j^4+3S_{j+1}^2\) for \(j\ge1\), and
\(V_{j+1}=2B_jD_j\) there.

## All existing rational factors persist

For \(j\ge1\) write \(W=\pi_j-1\). The recurrence becomes
\[
 \pi_{j+1}-1=4W+6W^2+4W^3+W^4-3\omega^2 V_{j+1}^2 .
\]
Since \(2c_j\mid V_{j+1}\), if an odd prime divides \(c_j\) to exact
exponent \(e>0\), every term after the first vanishes modulo \(p^{e+1}\)
and the first has exact exponent \(e\) in the two coordinates together.
At 2 we have \(v_2(c_1)\ge4\). In fact \(8\mid V_1\), and \(U_1\)
is \(1\bmod8\) since \(a^4\equiv1\bmod8\) and \(g_1\equiv1\bmod8\).
Thus \(16\mid U_1^2-1\), and the asserted bound follows.
For \(k=v_2(c_j)\ge4\) the first term has exact valuation \(k+2\)
and all the remaining terms have valuation at least \(k+3\). Consequently
\[
 c_{j+1}=4c_j h_j,\quad h_j\text{ odd},\quad \gcd(c_j,h_j)=1,\qquad
 k_m=v_2(c_m)=v_2(c_1)+2m-2\ge2m+2.
\]
Every odd prime power already present keeps its exponent. New odd primes
can appear. For example, the first five odd parts of \(c_j\) at \((3,1)\)
are \(7,7,679,131047,131047\). At \((1,1)\) the first five contents are
\(16,64,256,1024,4096\). At \((5,2)\) their odd parts are all 19.

The inherited part alone is too small for the usual elliptic group-size
certificate. Since \(c_j^2\mid\operatorname{Norm}(\pi_j-1)\), one has
\(c_j\le\sqrt{N_j}+1\). Hence even the full inherited subgroup size is
bounded by
\[
 (4c_j)^2\le16(\sqrt{N_j}+1)^2
 \le 16(N_{j+1}^{1/8}+1)^2 .
\]
The Hasse-bound target grows as \(\sqrt{N_{j+1}}\). This estimate concerns
the inherited rational divisors only.

## A necessary halving test for primes

Suppose \(N_m=p>3\) is prime and the selected quadratic twist of
\(E:y^2=x^3+1\) has the orbit point \(P\) of exact order \(2^{m+2}\),
with \(m\ge1\). Its CM image under \((x,y)\mapsto(\omega x,y)\)
is independent because the two final nonzero doubles in \(E[2]\)
are distinct. This gives full rational \(2^{m+2}\)-torsion.

The split prime \(p\) gives ordinary CM with endomorphism ring
\(\mathbf Z[\omega]\). Frobenius has norm \(p\), so is a unit times
\(\pi_m\) or \(\bar\pi_m\). It fixes \(E[4]\), hence is 1 modulo 4
because an endomorphism vanishing on that kernel factors through \([4]\).
The two displayed generators are already 1 modulo 4 and only the unit 1
preserves this congruence. Thus Frobenius minus 1 is divisible by \(c_m\),
giving the full rational \(c_m\)-torsion. Here \(c_m<p\).

More precisely, 2 is inert in \(\mathbf Z[\omega]\). After division by
\(2^{k_m}\), Frobenius minus 1 has odd norm and acts invertibly on all
2-power torsion. Its rational 2-primary kernel is therefore exactly
\[
 E(\mathbf F_p)[2^\infty]\simeq(\mathbf Z/2^{k_m}\mathbf Z)^2
\]
on the chosen twist. The given \(P\) has exactly \(k_m-m-2\ge m\)
successive rational halvings. Every branch is rational through that
depth because the full torsion subgroup up to that exponent is rational.
Failure of a required halving rules out primality. The cost of finding
and certifying these halves efficiently remains open.

## Polynomial factors from the earlier orbit

Fix a positive integer \(b\) and a normalization branch \(g_1=1\) or 9.
Regard \(a\) as an indeterminate, with the recurrence above over
\(\mathbf Q(\omega)\). For any unit \(\epsilon\) and \(m\ge1\), the
polynomial \(\pi_m-\epsilon\) is coprime to every earlier \(U_j\) and
\(N_j\). The only possible common factors with any \(V_j\) or
\(U_j+\zeta V_j\), for \(\zeta^3=1\), come from the initial poles
\(a=-\zeta b\).

Indeed, embed in the algebraic closure of the 2-adic field. If \(v_2(a)<0\),
the numerator of each iterate strictly dominates the denominator in
absolute value, with \(v_2(U_{j+1})=4v_2(U_j)\). Hence
\(v_2(\pi_m)<0\). If \(v_2(a)>0\), both coordinates are in the maximal
ideal after the first step and \(v_2(\pi_m)>0\). Thus at a root of
\(\pi_m-\epsilon\), \(a\) is a 2-adic unit. Then each \(U_j\) is a unit,
each \(V_j\) for \(j\ge1\) lies in \(4\mathcal O\), and every \(\pi_j\)
and its conjugate reduce to a unit even at \(j=0\). No later
\(U_j^3+V_j^3\) can vanish. Only \(a^3+b^3=0\) can give a zero denominator.

At \(a=-\zeta b\) one has \(U_1=9\zeta b^4/g_1,\ V_1=0\), so
\[
 \pi_m=(9b^4/g_1)^{2\cdot4^{m-1}}\zeta^2.
\]
An exception occurs exactly at \(b=1,\ g_1=9,\ \epsilon=\zeta^2\).
The derivative of \(\pi_m\) there is
\(2\zeta\,4^m(\omega\zeta^2-1)/3\), giving a simple root except at
\(\zeta=\omega\). There the coefficient of \((a+\omega)^2\) is
\(-4^m(4^{m+1}-1)/9\). This follows by expanding the first step, whose
coefficient is \(-20/3\), then using the recurrence
\(C_{m+1}=4C_m-16^{m+1}/3\). Hence the exceptional multiplicity is two.

As a check, univariate factorization at \(b=1,g_1=1\) gave irreducible
rational norms of degrees 16 and 64 for all six units at depths 1 and 2.
For \(b=1,g_1=9\), substituting \(a=3s-1\) gave the two initial pole factors
\(s\) and \(3s^2-3s+1\) with the predicted multiplicities in the rational
norms. The obstruction covers polynomial inheritance from the orbit.
It allows accidental numerical divisors and other possible factorizations.
