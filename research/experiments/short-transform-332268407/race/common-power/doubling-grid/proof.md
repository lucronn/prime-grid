# An explicit elliptic family with a prescribed power of two at every divisor

At depth 11 this construction supplies two independent points of order **8,192** at every prime divisor. The least possible prime divisor for the whole family is **469,721,089**. Two implementations agreed on all 9,315 possible trial primes through \(2^{42}\), finding 55 factors across 46 of 128 inputs. Each input has over 101 million digits. The other 82 still need primality tests. [Grid results](scan.json) · [Independent results](verify.json)

## Constructing the integer

Let \(\omega^2+\omega+1=0\), \(\mathcal O=\mathbb Z[\omega]\). On \(E:y^2=x^3+1\) take the abscissa \(t=a/b\) in lowest terms. Begin with \(U_0=a,V_0=b\). Iterate the doubling map in projective coordinates, removing any common divisor at each step,
\[
 (U_{j+1}:V_{j+1})=
 \big(U_j(U_j^3-8V_j^3):4V_j(U_j^3+V_j^3)\big).
\]
For \(U=U_m,V=V_m\), define
\[
 A=U^2+2V^2,\quad B=2V(U+V),\quad
 \pi=A+B\omega,\qquad N_m=A^2-AB+B^2,\quad F=2^{m+2}.
\]
The trial block takes \(b=1,\ a=1,200,001+6i,\ 0\le i<128,\ m=11\). Here no cancellation occurs. The numerator stays odd, and \(U+V\) stays a unit at 3 since its next value is \(((U+V)^2-3V^2)^2\). Both properties follow from the initial congruences. The gcd bound below excludes other cancellations. Thus \(N_m\) is coprime to 6. Interval arithmetic applied to the exact polynomial operations certified each digit count separately, strictly increasing from 101,991,747 to 101,996,372.

## A square identity and the factor restriction

With \(g=U(U-2V), s=V(U+V)\), the unreduced next pair is \((g(g+4s),4s(g+s))\). As \(\pi=g-2\omega^2s\), it satisfies
\[
 U_{m+1}+\omega V_{m+1}=\pi^2
\]
before removing any content. If \(q>3\) divides \(N_m\), \(B\) is nonzero modulo \(q\). Otherwise \(V=0\) or \(U=-V\), and \(A\) is nonzero by coprimality. Therefore \(\omega\mapsto w=-A/B\bmod q\) gives a primitive cube root and \(q\equiv1\bmod3\).

The square identity shows that a point \(P\) with abscissa \(t\) satisfies
\[
 [2^{m+1}]P=(-w,0).
\]
All projective doublings are well defined at \(q>3\). If an intermediate point is infinity, all later doublings are infinity, incompatible with this endpoint. Thus \(P\) has exact order \(F\). Over \(\mathbf F_q\) use \(E\) or its quadratic twist according to the square character of \(t^3+1\). The automorphism \(\rho(x,y)=(wx,y)\) commutes with Frobenius and preserves the same group. The final points of order two for \(P,\rho P\) are distinct. Any nonzero relation modulo \(F\) between the two would give a nonzero relation at order two by multiplying by a power of two. Hence these points generate \(E[F]\) on the chosen twist.

For \(q\equiv1\bmod3\), the curve is ordinary with complex multiplication by \(\mathcal O\). Frobenius on the chosen twist has norm \(q\) and is 1 modulo \(F\), since its difference from the identity kills \(E[F]\) and factors through multiplication by \(F\). Consequently
\[
 \boxed{q=\operatorname{Norm}(1+F(i+j\omega))}\quad\Longleftrightarrow\quad
 4q=(2+F(2i-j))^2+3F^2j^2 .
\]
Conjugation lets us choose \(j>0\), since \(j=0\) gives a square. The [sieve](scan.py) enumerates this ellipse with exact integer square roots. Only one generator over each prime ideal is 1 modulo \(F\) because distinct units stay distinct there.

## The restriction is exact

Conversely, every prime \(q>3\) in this grid is split. Frobenius on \(E\) is a unit times the displayed generator or its conjugate. Since \(E[2]\) is rational, the unit is \(1\) or \(-1\). Thus Frobenius acts as a common sign on \(E[F]\), and every abscissa is rational. The two fibers of \([F/2]\) above \((-\omega,0)\) and \((-\omega^2,0)\) have \((F/2)^2\) points each. Taking abscissas identifies pairs of opposite points, leaving **exactly \(F^2/4\) residues** of \(t\) with \(q\mid N_m(t)\). The two orientations agree on the norm test. No other \(q>3\) gives a root.

For the unreduced monic polynomial at \(b=1\), \(U_m\) has degree \(4^m\) and \(V_m\) has degree \(4^m-1\). Hence the degree of \(N_m\) is exactly \(F^2/4\), and the grid roots are simple. This degree also follows from the [Weber-function argument](../cubic-torsion/proof.md). Over \(K=\mathbb Q(\omega)\), an abscissa \(t\) above \((-\omega,0)\) has \(t^3\) generating the ray class field of modulus \(F\mathcal O\). Its degree is \(|(\mathcal O/F)^\times|/6=F^2/8\) since 2 is inert. The factor \(\pi\) already has that degree. Also \(t\) recovers \(\omega=-A/B\) in characteristic zero, so \([\mathbb Q(t):\mathbb Q]=F^2/4\). Thus the polynomial over \(\mathbb Q\) is irreducible, attaining the degree bound for a parameter recovering both the abscissa and the orientation. Integer specializations can still factor.

## What is inherited and what a prime requires

The [order calculation](../doubling-order/proof.md) gives
\[
 c_m=\gcd(A_m-1,B_m),\qquad
 k_m=v_2(c_m)=v_2(c_1)+2m-2\ge2m+2
\]
for the odd-seed branch at \(m\ge1\). At a prime \(N_m\), the chosen twist has full rational \(2^{k_m}\)-torsion and exact 2-primary group \((\mathbb Z/2^{k_m})^2\). In particular \(P\) admits \(k_m-m-2\) successive rational halvings. All 128 test inputs have \(k_m=24\), requiring **11 halvings** for a prime.

There is a distinction between individual prime components and their product. For each \(q^e\parallel N_m\) let \(\eta_q\) generate the ideal \((q,\omega-w)\), normalized to \(1\bmod F\). The chosen Frobenius has this orientation since its action on differentials is zero at \(\omega=w\). Only one of the two ideals over \(q\) divides \(\pi\), by the nonvanishing of \(B\). Thus
\[
 \boxed{\displaystyle\prod_{q^e\parallel N_m}\eta_q^e=\pi}.
\]
The unit is fixed because both sides are 1 modulo \(F\). This is exact at every precision, including for repeated prime factors. Any test that first multiplies these actions and only then asks whether the resulting action is trivial on \(2^{k_m}\)-torsion automatically passes. Individual failures can cancel.

For example \(t=7,m=1\) gives
\(N_1=95,999,047,341,409=73\cdot102433\cdot12838201\).
The generators are \(1-8\omega,\ 361+112\omega,\ 1321+4056\omega\). Their product is \(9285777+10240192\omega\), congruent to 1 modulo 16. Each individual point fails the first required halving on its local twist. Fourteen of 25 fully factored controls failed at every component despite the product identity.

For every known factor of the full-size block we independently recovered \(\eta_q\) by Euclidean division in \(\mathcal O\) and checked halving by explicit square roots. If \(u,v,z\) are \(x+1,x+w,x+w^2\), a half is rational on the same twist precisely when \(uv,uz\) are squares. This is the usual two-descent test after rescaling the twist so \(x^3+1\) has the chosen square class. Taking \(a^2=uv,\ b^2=uz\), a half has abscissa \(x+a+b+ab/u\). Every computed half was doubled back. Of the 55 components, 44 admitted zero halvings, nine admitted one and two admitted two. The local evaluations used the factors already found by the grid. Discovering these failures cheaply without the factors is open. [Descent checker](descent.py) · [Component records](descent.json)

## Why ordinary Jacobi symbols miss every first-step failure

Take \(t\equiv1\bmod6,\ m\ge1\) and \(w=-A/B\bmod N_m\). Write
\(\eta_q=1+F(u_q+v_q\omega)\). Since \(k_m\ge m+3\), expanding the
Frobenius product modulo \(2F\) gives
\[
 \sum_{q^e\parallel N_m}e u_q\equiv
 \sum_{q^e\parallel N_m}e v_q\equiv0\pmod2 .
\]
For any half \(H\) of \(P\), let \(T_2=(-w,0)\) and
\(T_3=\rho T_2=(-w^2,0)\) in the original abscissa coordinates. Then
\[
 (\eta_q-1)H=(u_q+v_q\rho)[F]H=u_qT_2+v_qT_3 .
\]
Use radicals at the three roots \(-1,-w,-w^2\). Passing to the twist
scales each squared radical by a common factor, which cancels in products
of two square classes. Changing the signs of any two radicals translates
the half by the point at the remaining root, by the
[halving formula](../quartic-cm/proof.md). Thus translation by \(T_2\)
negates the product of radicals 1 and 2, and translation by \(T_3\)
negates the product of radicals 1 and 3. Each translation fixes the other
product. The resulting local signs are
\[
 \left(\frac{(t+1)(t+w)}q\right)=(-1)^{u_q},\qquad
 \left(\frac{(t+1)(t+w^2)}q\right)=(-1)^{v_q}.
\]
Both Jacobi symbols modulo \(N_m\) therefore equal **+1** even for repeated
prime factors. The three individual difference symbols are also +1.
Indeed, on the three-torsion generated by \((0,1)\) on the original curve,
\(\rho\) acts trivially. Frobenius on the twist acts there by the sign
\(((t^3+1)/q)\), so this sign equals \(\eta_q\bmod(1-\omega)\).
Their product with multiplicities is \(+1\) since
\(\pi\equiv (U+V)^2\equiv1\bmod(1-\omega)\). The three difference
symbols agree by the paired identities, and their product is this sign.

[The checker](descent.py) recomputes the local signs for all 55 known
factor hits and directly evaluates the five whole-number symbols for
each of the 25 small controls. In particular 44 known components fail
at the first step while the whole-number tests always accept.

## How large can the supplied order become?

For any reduced rational seed write \(H_j=\max(|U_j|,|V_j|)\) and \(h_j=\log_2 H_j\). The [doubling height calculation](../quartic-cm/proof.md) gives
\[
 H_j^4/72\le H_{j+1}\le 9H_j^4 .
\]
In detail the unreduced pair \(f,g\) has gcd dividing 36 by \(4Vf-Ug=-36UV^4\) and coprimality. Its maximum magnitude is at least \(H_j^4/2\). When \(|V|=H_j\), use \(g\) unless \(|U^3+V^3|<H_j^3/2\), when \(f\) suffices. For \(|U|=H_j\) use \(f\) for opposite signs or \(|V|\le H_j/3\), and \(g\) otherwise.

The only exceptional finite seeds are \(-1,0,2\), reaching infinity or zero. For \(H_0\ge8\) the lower bound twice gives \(h_2\ge12\). The [finite check](height.py) verifies this for all smaller nonexceptional seeds. Thus \(h_m\ge4^{m-2}(12-7/3)+7/3\) for \(m\ge2\). Also \(3H_m^4/4\le N_m\le37H_m^4\), by \(N_m=(B-A/2)^2+3A^2/4\). For positive depth 3 is absent after normalization. An even numerator gives exactly a factor 4 at 2. Even after removing that factor,
\[
 \log_2(N_m/\gcd(N_m,4)) > (29/192) F^2 .
\]
Hence the guaranteed subgroup grows only linearly in the input bit length at best. A direct Hasse certificate would need \(F^2>(N_m^{1/4}+1)^2\).

More sharply, **16,384 is the largest forced order \(F\)** for inputs from 100 to 125 million digits in this rational construction. The bound excludes \(m\ge14\) throughout that interval and \(m=13\) for \(H_0\ge16\). For \(H_0<16\) five exact steps and the height bounds place four nonexceptional seeds below the interval and all other 280 above at \(m=13\). At \(m=12\) the seed \(31\) gives 100,661,935 digits. This bound concerns the prescribed power of two, independently of the existence of other points. [Height calculation](height.json)

## Replay

The [first implementation](scan.py) uses the factored map modulo the 377,190-bit product of the eligible primes, and checks each factor separately. [The second](verify.cpp) uses the direct cubic formula over each prime and a separate primality test for the grid. The ordered prime list and all 55 ordered pairs of seeds and divisors have matching SHA-256 digests. The checker in descent.py also compares the factor pairs directly.

Run the Python scripts from this directory using Python 3.12 and python-flint. Compile verify.cpp with C++17 as indicated in its header. On Linux link OpenSSL with -lcrypto.

~~~sh
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B scan.py
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B descent.py
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B height.py
~~~
