# What cheap joint residue tests can reject

For the signed quartic grid, combining bases 2 and 5 to exploit their
known power relation **rejects zero extra candidates** after the
[algebraic exclusion](grid_aurif_quintic.md#rejecting-reducible-parameters-before-exponentiation).
This conclusion extends to products and quotients of cyclotomic units
using the compatible roots of unity supplied by the grid. The argument
covers multiplicative substitutions from the defining relation.
Additional arithmetic identities would need a separate analysis.

Write
\[
 T=\sigma2^a5^b,\quad N=25T^4+25T^3+15T^2+5T+1,\quad
 r=5T^2,\quad \zeta=r^2\bmod N,\quad E=(N-1)/5 .
\]
Here \(a,b\ge0,\ \sigma=\pm1\). The cyclotomic formulas use
\(s=1+2(\zeta+\zeta^{-1}),\ \lambda=1-\zeta,\ \epsilon=(1+s)/2\).
We have \(s^2=5,\ \lambda^2\epsilon=-s\zeta\) and
\(1+Ts\zeta=0\bmod N\). The identity
\(N(T)N(-T)=\Phi_5(r)\), with \(5\nmid N\), forces both \(r\) and
\(\zeta\) to have order 5 at every prime divisor.

## The apparent shortcut at order 5

At prime \(N\) the prediction for \(\beta^E\) is \(\zeta^{j(\beta)}\).

| \(\beta\) | \(2\) | \(5\) | \(s\) | \(\lambda\) | \(\epsilon\) | \(T\) | \(\zeta\) |
|---|---|---|---|---|---|---|---|
| \(j(\beta)\bmod5\) | \(-[T\text{ odd}]\) | \(-2E\) | \(-E\) | \(T\) | \(-2T\) | \(0\) | \(E\) |

The predicted characters of 2 and 5 cost almost nothing to compute.
To evaluate the other side cheaply, put
\[
 g=\gcd(a,2b+1),\qquad H=2^{2a/g}5^{(2b+1)/g},\qquad H^g=r.
\]
The algebraic exclusion leaves \(g\) a power of 5. Then \(g\mid E\),
since \(5^b\mid E\) and \(g\le 2b+1<5^b\) for \(b\ge1\). For
\(b=0\) we have \(g=1\).
The direct value \(H^E=r^{E/g}\) costs only an exponent modulo 5.
The joint prediction is
\[
 \zeta^{(2a/g)j(2)+((2b+1)/g)j(5)}
 =\zeta^{-2E(2b+1)/g}
 =\zeta^{-2E/g}
 =r^{E/g}.
\]
The first term vanishes because either \(a=0\) or \(T\) is even.
In the second equality \(5\mid E/g\) when \(b\ge1\).
Thus the equality follows for every surviving label, including composites.

## Deriving the predictions independently of primality

Work first with an abstract fifth root \(\zeta\) in \(K=\mathbb Q(\zeta)\)
and \(\alpha(T)=1+Ts\zeta\). Its norm is \(N\). The quotient by
\((\alpha(T))\) is \(\mathbb Z/N\) because \(\zeta=(5T^2)^2\) there.
At each prime ideal \(P\) dividing \((\alpha(T))\), of norm \(q\),
identify the local fifth roots with powers of the image of \(\zeta\).
The quintic Jacobi character adds the corresponding exponents of
\(\beta^{(q-1)/5}\bmod P\), with multiplicity. At prime \(N\) this is
exactly the exponent in the prediction above.

For \(\beta\) supported only over 2 and 5 this character depends on
\(T\bmod10\). Indeed, for \(T\equiv U\bmod10\), the ratio
\(C=\alpha(T)/\alpha(U)\) is a local fifth power at all places over
2 and 5.

* At 2, \(C\equiv1\bmod2\), and Hensel lifting applies to \(X^5-C\).
* At \(\lambda\), we have \(v_\lambda(5)=4,\ v_\lambda(s)=2\).
  Thus \(C\in1+\lambda^6\). The local logarithm and exponential
  identify \(1+\lambda^2\) with \(\lambda^2\mathcal O_{K_\lambda}\),
  so raising to the fifth power maps this group onto \(1+\lambda^6\).

By the Hilbert reciprocity product formula for \((\beta,C)_5\), the
other local symbols multiply to 1. At those places \(\beta\) is a unit,
so the product is the quotient of the two quintic Jacobi characters
(up to simultaneous inversion). This proves periodicity. The ten
representatives \(T=-4,-3,\ldots,5\) require only the following norms
in that order.
\[
 5021,\quad1471,\quad251,\quad11,\quad1,\quad71,\quad
 11\cdot61,\quad2851,\quad11\cdot751,\quad11\cdot1741 .
\]
Powering at these primes gives the displayed table. The \(T\) column
also follows from \(T\lambda^2\epsilon=1\) in the quotient ring.
The representative \(T=0\) uses the empty character product.

## Compatible higher characters

Set \(L=10g\) and \(\theta=-H\). Since \(g\) is a power of 5 and
\(H^g\) has order 5, \(H\) has order \(5g\) at every prime \(q\mid N\)
and modulo \(N\) itself. Thus \(\theta\) has order \(L\) and
\(L\mid q-1\). For each \(m\mid L\), set \(\omega_m=\theta^{L/m}\).
At \(q\) represent the local character of \(A\) as
\(A^{(q-1)/m}=\omega_m^{j_q(A)}\bmod q\). The corresponding global
product exponent is \(j(A)=\sum_{q^e\parallel N}e\,j_q(A)\bmod m\).

For \(A=\theta^v\) we have \(j_q(A)=v(q-1)/L\bmod m\). Expanding
\(N=\prod q^e\) modulo \(L^2\) gives
\[
 j(A)\equiv v\sum e(q-1)/L\equiv v(N-1)/L\bmod m.
\]
Consequently \(\omega_m^{j(A)}=A^{(N-1)/m}\bmod N\) automatically.
Combining comparisons of several orders \(m_i\mid L\) reduces to this
same setup with \(m=\operatorname{lcm}(m_i)\) by replacing each base
\(A_i\) with \(A_i^{m/m_i}\). The compatible roots ensure that both
sides combine in the same way.

## Which multiplicative substitutions become cheap

Take the field \(F=\mathbb Q(\xi)\) of a primitive \(5g\)-th root,
mapped to \(H\bmod N\). Use \(\zeta=\xi^{2g}\), consistent with the
earlier identification. Consider its group of units away from 2 and 5,
meaning nonzero elements whose valuations vanish outside those primes.
It includes all nonzero \(1\pm\xi^j\), their ratios and conjugates.
By the S-unit theorem the group modulo roots of unity is free abelian.
The generators 2 and \(s\) can be extended to a basis.

Indeed 2 is inert since 2 has order 4 modulo 5 and \(v_5(2^4-1)=1\),
so its valuation gives a direct coordinate. In the kernel of that
coordinate \(s\) is primitive. If \(s=\nu u^p\) for some prime \(p\)
and root of unity \(\nu\), adjoining more roots of unity would put
\(5^{1/p}\) for odd \(p\), or \(5^{1/4}\) for \(p=2\), in an abelian
extension of the rationals. The fields generated by these positive
real roots have nonreal conjugates by Eisenstein irreducibility.
They cannot be subfields of an abelian extension.

After using all multiplicative identities in \(F\), impose the
defining substitution
\[
 -\sigma\,2^{a/g}s^{(2b+1)/g}=\xi^{(5g+1)/2}\pmod N.
\]
Its left side squares to \(H\), and its \(g\)-th power is \(\zeta^{-1}\),
so the identity holds. It implies both \(Ts\zeta=-1\) and \(\xi=H\).
The two nonzero coordinates on the left are coprime. Thus imposing
this relation kills a primitive direction and leaves exactly the
original roots of unity as formal torsion. Their images are powers of
\(\theta\), already covered by the automatic equality.

For a base with coordinates \((x,y,\mathbf z)\) in the chosen basis,
the remaining invariants are
\[
 I=((2b+1)x-ay)/g,\qquad\mathbf z .
\]
If any invariant is nonzero, raising the base to \((N-1)/m\)
multiplies that integer invariant by \((N-1)/m\). In every expression
in the same basis after these substitutions, some exponent therefore
has magnitude at least
\[
 \frac{g(N-1)}{m(a+2b+1)}\ \ge\
 \frac{N-1}{10(a+2b+1)} .
\]
Equivalently, starting with basis generators and roots of unity, a
multiplication or division at most doubles the largest absolute
invariant available. The depth needed in this model is at least
\(\log_2 N-O(\log\log N)\). This bound concerns only the stated
multiplicative model. It leaves open other identities using addition
in the residue ring or new information about a particular candidate.

## Checks

The [single-threaded script](grid_aurif_units.py) uses Python 3.12 and
python-flint 0.9.0 with assertions enabled.

* For \(0<|T|\le2048\), the seven predictions matched the character
  products at all 4,096 labels, including 528 primes. Direct full
  fifth-power comparisons for 2, \(\lambda\) and \(\epsilon\) separately
  rejected all 3,568 composites in this sample. Base 5 rejected 3,566.
* For both signs of \(0\le a\le25,\ 0\le b\le13\), 124 of 728 labels
  had a known algebraic split. The cheap joint comparison passed every
  one of the remaining 43 primes and 561 composites.
* For the 60 surviving signed inputs with \(|T|\le2048\), explicit
  local products of the separate characters of \(-1,2,5\) agreed with
  the joint comparison at every order \(m>1\) dividing \(10g\).
  These included 47 composites. Four labels had \(10g=50\), and
  the remaining 56 had \(10g=10\).
