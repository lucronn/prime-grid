# Lifting two simultaneous roots by one square root

A third equation raises the forced minimum prime divisor from 433 to
**1,729**. Eliminating the three roots produced **2,927,593**, just
below \(1729^2\), and the roots prove it prime. The
[one-thread replay](grid_parallel_pelldiskmiddenserectspecial.py) took
0.344 milliseconds for construction and certificate checks in one run.

To scale the [previous construction](grid_parallel_pelldiskmiddenserectauto.md),
I tried restricting its input to arbitrarily high powers. For
\(f=2^a3^b\), consider forcing each prime divisor to have the form
\(q=u^2+3f^2v^2\). Even adjoining **all** roots of unity and all
radicals of elements of the original field in a single layer only
reaches \(f=288\). This bounds the form-based divisor floor
\(1+3f^2\) by 248,833. The proof applies regardless of the degrees
of the power substitutions. It gives no prize-size prime.

## The new root

Let \(\zeta=\exp(2\pi i/24)\), \(t=\zeta+\zeta^{-1}\) and \(b^2=t\).
Impose \((b+\zeta^5)^3=2\). Eliminating b gives
\[
    A=2-3t\zeta^5-\zeta^{15},\qquad B=t+3\zeta^{10},\qquad
    A^2-tB^2=0 .
\]
The absolute norm of \(A^2-tB^2\) is 237,135,033. Remove the full
power of three to obtain \(n=2927593\). A polynomial remainder sequence
modulo n, using only unit pivots, recovers \(z=2802036\). Taking
\(b=A(z)/B(z)\) gives 1,564,850. The proof needs only the checks
\[
 \gcd(n,6)=1,\qquad z^8-z^4+1=0,\qquad b^2=z+z^{-1},
 \qquad (b+z^5)^3=2\pmod n.
\]
At each prime divisor q these force \(q=1\bmod24\), two a cube,
and the trace of a primitive 24th root a square. Write
\(q=u^2+3v^2\), using the Eisenstein generator with integral coordinates.
It is unique up to signs, since the units preserving the normalization
at two are \(\pm1\). The [first two conditions](grid_parallel_pelldiskmiddenserectauto.md#constructing-a-prime)
give \(12\mid v\). The square trace gives \(8\mid v\) by the result
below, hence \(24\mid v\). Thus \(q\ge1+3\cdot24^2=1729\).
The previous divisor floor alone would permit a composite this large.

## Why the square trace works

Use \(K=\mathbf Q(\sqrt{-3})\) and let \(R_f\) be the ring class field
over K of the order \(\mathbf Z+2f\mathcal O_K\). As in the
[projective group calculation](grid_parallel_pelldiskmiddenserectauto.md#the-residue-group),
\([R_f:K]=f\) for smooth f as above. For primes \(q>3\), complete
splitting over the rationals in \(R_f\) is equivalent to
\(q=u^2+3v^2\) with \(f\mid v\). Conjugation acts by inversion over K.

Write \(E_0=\mathbf Q(\zeta)=K(\zeta_8)\). This is \(R_4\), since
\(q=1\bmod24\) is equivalent to \(4\mid v\) for the split primes,
and equality of the sets of completely split primes up to finite
exceptions identifies Galois fields by Chebotarev. I claim
\[
                    R_8=E_0(\sqrt t).
\]
Indeed \(t^2=2+\sqrt3\) and \(t^4-4t^2+1=0\), so t is a unit.
Its positive square root b cannot lie in the abelian field \(E_0\).
It would then be totally real, whereas t has a negative conjugate.

The automorphisms sending \(\zeta\) to powers 7 and 13 generate
\(\operatorname{Gal}(E_0/K)\). They send t to \(-1/t\) and \(-t\),
respectively. Lift them by \(b\mapsto i/b\) and \(b\mapsto ib\).
The lifts commute, each squares to the sign change of b, and complex
conjugation inverts them. Thus \(L=E_0(b)\) is abelian of degree
eight over K and Galois over the rationals.

The relative discriminant of \(E_0/K\) divides \(2^8\mathcal O_K\)
by the polynomial \(X^4+1\), and that of \(L/E_0\) divides
\(4\mathcal O_{E_0}\) by \(X^2-t\). Since two is inert in K, the
relative discriminant exponent of \(L/K\) at two is at most 24.
In fact \(E_0/K\) has discriminant exponent eight, since the
discriminants of K and \(\mathbf Q(\zeta_8)\) are coprime.
The conductor-discriminant formula therefore leaves at most 16 in
total for the four new characters. They differ by characters of
\(E_0/K\), whose conductors divide eight. If one new exponent were
above four, all four would have that same exponent. Consequently
the conductor divides 16.

The Artin map for \(L/K\) kills rational ideals prime to two.
For split primes the two factors cancel by inversion. At an inert
prime the rational Frobenius is in the conjugation coset and squares
to the identity, giving trivial Frobenius over K. At three the unique
prime is fixed by conjugation, so its Frobenius squares to the
identity, and the rational ideal is its square. Thus the Artin map
factors through the ring class quotient of conductor 16, giving
\(L\subseteq R_8\). The degrees agree. For \(q=1\bmod24\), adjoining
b splits completely just when \(z+z^{-1}\) is a square modulo q.
All eight primitive choices give the same answer.

## The full single layer of radicals

Let \(E=E_0(\sqrt[3]2)=R_{12}\). This equality follows from the
[previous cubic calculation](grid_parallel_pelldiskmiddenserectauto.md#constructing-a-prime)
in both directions and Chebotarev. In the reverse direction
\(3\mid v\) makes the integral generator primary up to sign, and
its residue modulo two is one, so two is a cube. Set
\[
       Z=\mathbf Q(\mu_\infty),\qquad
       T=E Z\left(\sqrt[m]{a}:m\ge1,\ a\in E^\times\right).
\]
Then the exact intersection with the smooth ring class tower is
\[
                \boxed{T\cap\bigcup_{a,b\ge0}R_{2^a3^b}=R_{288}.}
\]

First take f divisible by 12. Over K the projective group for
\(R_f\) is the product of its two- and three-primary components.
For \(f=2^a3^b\) the kernels down to moduli four and three are cyclic,
of orders \(2^{a-2}\) and \(3^{b-1}\). Indeed, writing
\(\delta=\sqrt{-3}\), start at \(1+4\delta\) or \(1+3\delta\).
Squaring \(u+v\delta\) gives second coordinate \(2uv\). Cubing gives
\(3v(u^2-v^2)\). In the respective cases the first coordinate stays
a unit at the chosen prime and the second valuation increases by one.
The orders thus equal the kernel sizes. In particular
\(\operatorname{Gal}(R_f/E)\) is cyclic of order \(f/12\).

The two-component of the projective group modulo \(2^a\) is generated
by \(1+2\delta\) of order \(2^{a-1}\) and the class of \(\delta\)
of order two. They are independent by reduction modulo two. Since
conjugation acts by inversion, the abelianization over the rationals
has order at most eight. Hence \(R_f\cap Z=E_0\), and
\(R_f\cap E Z=E\) by the Galois correspondence.

Put \(J=R_f\cap T\). The group \(U=\operatorname{Gal}(T/E Z)\)
maps onto \(\operatorname{Gal}(J/E)\). An automorphism over E with
cyclotomic exponent s acts on U by raising to s. This follows by
evaluating each element of U on each radical, whose underlying
radicand lies in E. Take s equal to 25 at two and three and one at
every other prime in the profinite unit group. It fixes the 24th
roots, hence extends over E and lifts to T since \(E\cap Z=E_0\).
Conjugation acts trivially on the abelian quotient
\(\operatorname{Gal}(J/E)\). As this quotient is a two-three group,
it is killed by 24. Its cyclicity bounds its order by 24.

Enlarge f to a multiple of 288. The unique subextension of degree
24 over E in \(R_f\) is \(R_{288}\). Conversely \(R_{288}/E\) is
cyclic of degree 24 and E contains all 24th roots of unity. Kummer
theory puts this field inside T. This proves the equality.

## Consequences for sparse inputs

Write \(F(X)=\operatorname{Norm}_{E/\mathbf Q}(X-\zeta-\sqrt[3]2)\).
For any fixed integer \(A\ne0\) and any \(m>0\), try \(F(Au^m)\).
All primes splitting completely in
\[
       E\left(\mu_m,\sqrt[m]{(\zeta+\sqrt[3]2)/A}\right)
\]
and its normal closure, outside the finitely many bad primes, divide
some value of the new polynomial. The normal closure lies in T.
If \(f\nmid288\), Chebotarev supplies infinitely many such primes
that fail to split completely in \(R_f\), since \(R_f\) lies outside T.
Thus an arbitrary power substitution cannot force \(f\nmid288\)
as a uniform form restriction.

The same ceiling applies to any nonempty Frobenius filter on a fixed
finite Galois subfield of T containing E, with primes required to
split in E. Enlarge the finite field by \(R_{288}\) and take one
allowed automorphism there. For \(f\nmid288\) enlarge the ring field
to \(R_{\operatorname{lcm}(288,f)}\). Its intersection with the
finite field is precisely \(R_{288}\). Keeping the chosen automorphism
fixed, its extensions therefore vary over a coset of the full group
above \(R_{288}\) in the ring field. Some extension acts nontrivially
on \(R_f\). Chebotarev again gives infinitely many exceptions.
Additional layers of radicals, conditions depending on the size of
the prime, and selection of isolated inputs lie outside this argument.

For the separate exponential sequence \(F(2^r)\), the direct check
found \(q=5209\), with \(2^{217}=1\bmod q\) and
\[
        \Phi_{24}(1828)=0,\qquad (2^{59}-1828)^3=2\bmod q .
\]
Every \(r=59\bmod217\) gives this divisor. Since 217 is coprime
to six, every unbounded arithmetic progression of positive r
with smooth step \(2^a3^b\) meets those exponents infinitely often.
Sieving out this divisor is easy. This example alone gives no
restriction on the remaining exponents.

## Checks

The replay checked all eight trace choices for each of the 9,732
primes one modulo 24 through one million. Exactly 4,870 met the square
condition and 1,604 also met the cubic condition. Direct enumeration
of \(u^2+48y^2\) matched divisibility of y by two and three throughout.
The two projective kernel generators had the predicted orders through
80 extra powers of each prime. FLINT independently proved 2,927,593
prime after the root certificate had been verified.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectspecial.py
~~~
