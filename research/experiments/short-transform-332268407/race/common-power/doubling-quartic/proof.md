# Cancellation through the 4,096th-power symbols

In the [doubling grid](../doubling-grid/proof.md), all 55 known
prime components give at least one nontrivial quartic character.
Yet for each complete candidate the corresponding products are
identically one, even including multiplicities. The same cancellation
holds through every power of two from 4 to \(2^{m+1}\) at depth \(m\).
At the tested depth 11 this reaches 4,096.

## Statement and the quartic orientation

Use \(t\equiv1\bmod6\), \(m\ge1\), \((U_0,V_0)=(t,1)\) and
\[
 U_{j+1}=U_j(U_j^3-8V_j^3),\qquad V_{j+1}=4V_j(U_j^3+V_j^3).
\]
Over \(K=\mathbf Q(\omega)\), \(\omega^2+\omega+1=0\), put
\[
 U=U_m,\quad V=V_m,\quad
 \pi=U^2+2V^2+2V(U+V)\omega,\qquad N=\pi\bar\pi .
\]
The pair stays coprime. The numerator stays odd, an odd common
prime would divide 9, and \(U_{j+1}+V_{j+1}=((U_j+V_j)^2-3V_j^2)^2\)
keeps the sum a unit at 3. Thus \(N\) is coprime to 6.
For \(q^e\parallel N\) set
\[
 w=-(U^2+2V^2)/(2V(U+V)),\quad
 r_q=1+U/(wV),\quad i_q=(1+2w)/r_q \pmod q .
\]
Here \(V(U+V)\) is a unit at \(q\) by coprimality.
We have \(w^2+w+1=0,\ r_q^2=3,\ i_q^2=-1\).
For each \(\zeta=1,\omega,\omega^2\), reduce \(\zeta\) using
\(\omega\mapsto w\) and let \(b_q\in\mathbf Z/4\) satisfy
\[
 (t+\zeta)^{(q-1)/4}=i_q^{b_q}\pmod q .
\]
Then \(\sum e b_q=0\bmod4\). Squaring gives the corresponding
Jacobi cancellations, and multiplication gives the paired versions.

To see which ideal defines this symbol, take \(L=K(i)\),
\(r=(1+2\omega)/i\), and
\[
 \Delta=U+(1-r)\omega V,\qquad
 \operatorname{Norm}_{L/K}\Delta=\pi.
\]
At \(q\) exactly one prime of \(L\) in \((\Delta)\) occurs, with
\(\omega\mapsto w,\ i\mapsto i_q\) and exponent \(e\).
The quartic claim says \(((t+\zeta)/\Delta)_4=1\).

## Higher orientations from the Weil pairing

Let \(d=2^s,\ 2\le s\le m+1\), \(L=K(\mu_d)\), and take any
primitive \(d\)-th root \(\xi\). On \(E:y^2=x^3+1\) write
\(\rho(x,y)=(\omega x,y)\). Form the monic homogeneous product
\[
 H_\xi(u,v)=\prod_{x(Q)}(u-x(Q)v)
\]
over distinct abscissas with
\([d/2]Q=(-\omega,0)\) and \(e_d(\rho Q,Q)=\xi\), where \(e_d\)
is the Weil pairing. The pairing is unchanged by negating \(Q\).
Its value is primitive because \(Q,\rho Q\) form a basis of \(E[d]\),
as seen from their distinct final nonzero doubles.

There are \(d^2/8\) abscissas before specifying the pairing, by the
degree of multiplication by \(d/2\) and the sign pairs. These are
exactly the roots of the polynomial \(\pi_{s-2}\) from the displayed
recurrence, now in a variable seed. Indeed the next homogeneous pair
satisfies \(U_{j+1}+\omega V_{j+1}=\pi_j^2\), so the roots give that
fiber, and the monic degree is \(2\cdot4^{s-2}=d^2/8\).
Thus the roots are integral. The factors \(H_\xi\) have integral
coefficients in \(L\), and Galois conjugation over \(K\) permutes them
transitively because \(K\cap\mathbf Q(\mu_d)=\mathbf Q\). Each has
degree \(d/4\). For \(j=m-s+2\ge1\), put
\[
 \Delta_\xi=H_\xi(U_j,V_j).
 \qquad
 \operatorname{Norm}_{L/K}(\Delta_\xi)=\pi
\]
by composition. The two quartic factors above are the case \(s=2\).

At \(q\mid N\), the initial point \(P\) of abscissa \(t\) has exact
order \(2^{m+2}\) on \(E\) or its local quadratic twist. Its image
under \(\rho\) is independent by the same doubling argument, so the
Weil pairing gives \(q\equiv1\bmod 2^{m+2}\). The prime splits
completely in \(L\). Good reduction at \(q>3\) preserves prime-to-\(q\)
torsion and the pairing. Consequently exactly one prime in
\((\Delta_\xi)\) above \(q\) occurs, to exponent \(e=v_q(N)\).
It maps \(\omega\) to \(w\) and \(\xi\) to
\[
 \xi_q=e_d(\rho[2^j]P,[2^j]P).
\]
Indeed the abscissa and orientation determine the pairing, so the
conjugate fibers stay disjoint. With these local factors we obtain
\[
 \boxed{\displaystyle
 \left(\frac{t+\zeta}{\Delta_\xi}\right)_d=1
 \qquad(\zeta=1,\omega,\omega^2).}
\]

## Reciprocity

Use Hilbert reciprocity over \(L\) for \(a=t+\zeta,\ \Delta_\xi\).
At an odd prime dividing \(a\), the residue characteristic differs
from 3 since \(t\equiv1\bmod3\). Here \(U_1=9\zeta,\ V_1=0\) in
the residue field. Therefore
\[
 \Delta_\xi\equiv (9\zeta)^{4^{j-1}d/4}.
\]
This is a nonzero \(d\)-th power even at \(j=1\), since
\(9\zeta=(\sqrt3\,\zeta)^4\) and \(\sqrt3\in L\).
Hensel lifting makes it a local \(d\)-th power.

At 2 the seed is odd and \(U_1\equiv1,\ V_1\equiv0\bmod8\);
these congruences persist. Thus \(\Delta_\xi\equiv1\bmod8\).
The local lemma below applies because \(a\in K^\times\).
At other primes away from \(\Delta_\xi\) both entries are units
and the symbol is tame. All infinite places are complex. The
product formula leaves exactly the displayed residue symbol or its
inverse, proving the claim.

### Local lemma at 2

Write \(K_2=\mathbf Q_2(\omega)\), unramified quadratic, and
\(L_2=K_2(\mu_d)\), totally ramified of degree \(e=d/2\).
For any \(a\in K_2^\times\), the Kummer character of \(a^{1/d}\)
over \(L_2\) has conductor exponent at most \(3e\). Hence the
Hilbert symbol is trivial against \(1+8\mathcal O_{L_2}\).

By multiplicativity it suffices to take \(a=2\) or a unit with
\(v_2(a-1)=1\). Teichmüller units are \(d\)-th powers, and any
unit \(b\equiv1\bmod4\) is \((-b)/(-1)\). For these choices set
\(c=v_2(a)\). The polynomial \(x^d-a\) is Eisenstein, after shifting
by 1 for the unit case. The power basis therefore gives discriminant
exponent \(sd+c(d-1)\) by the derivative. The same formula with
\(s-1,d/2\) applies to \(x^{d/2}-a\).

In the complex permutation representation on the roots of \(x^d-a\),
the even Fourier modes are the pullback of the representation on the
squares of those roots. The odd Fourier lines form one orbit with
stabilizer \(G_{L_2}\), since the cyclotomic action is the full group
of odd units. On the line of frequency 1 the stabilizer acts by the
Kummer character or its inverse. Thus the odd part is its induction,
including when the character has order smaller than \(d\).
By the conductor-discriminant formula for permutation representations,
the induced conductor exponent is the difference
\((s+1+c)d/2\). The discriminant exponent of \(L_2/K_2\) is
\((s-1)d/2\), also obtained from \(x^{d/2}+1\) after shifting.
The induction formula for Artin conductors subtracts this exponent,
with residue degree one. The local character has conductor
\((2+c)e\le3e\), as required.

## Checks and boundary

[The program](check.py) fully factors all 34 depth-one inputs
\(t=1,7,\ldots,199\). Four are prime. All 30 composites have a
nontrivial local quartic symbol but all three products are one.
For \(t=7\) the exponent triples are \((0,0,3),(2,1,0),(2,3,1)\).
Two complete depth-two examples also have trivial octic products.
The cutoff matters. At \(m=1,t=1\), the next power, 8, gives
\(-1\) for the first symbol even though the candidate is prime.

The checker uses only small residues for the 55 known trial factors
at depth 11. It evaluates the pairing by Miller's tangent recurrence
on \(y^2=x^3+D^3\) with \(D=t^3+1,\ P=(Dt,D^2)\).
It checks all orientations through \(2^{12}\) against direct modular
powers, including the explicit \(i_q\) at 4. Among these components,
47 had a nontrivial individual quadratic character, 44 had a
nontrivial paired quadratic character and all 55 had a nontrivial
quartic character. These are local checks on known factors. The
full product at target size follows from reciprocity. The recorded
SHA-256 packs \((t,q,w,i_q,\xi_q,b_1,b_\omega,b_{\omega^2})\) as
unsigned little-endian 64-bit words in grid order, with \(\xi_q\)
and exponents at order 4,096. [Recorded results](result.json)

~~~sh
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B check.py
~~~
