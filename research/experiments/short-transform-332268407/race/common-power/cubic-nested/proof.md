# A Pell construction attaining order eight

For odd \(j>0\) take
\[
 Z+W\sqrt2=(3+2\sqrt2)^j,\qquad
 X=Z^4,\qquad N=X^2-X+1.
\]
Here \(Z^2-2W^2=1\), \(Z\) is odd, and \(3\mid Z\) since
\(Z_{j+2}=6Z_{j+1}-Z_j\) and \(Z_1=3\).
The Pell equation supplies a nested square root that the
[non-nested radical construction](../cubic-torsion/proof.md) lacks.
It gives a specific order-eight abscissa modulo \(N\), including
composite inputs. A resulting condition on trial primes removes
about half the primes in the initial residue class through \(2^{20}\).

## Explicit point

In the ring modulo \(N\) put
\[
 Y=-Z^2,\quad \omega=-X,\quad i=Y^3,\quad
 s=(2X-1)i,\quad t=Z^3-Z^9 .
\]
Then \(\omega^2+\omega+1=0,\ i^2=-1,\ s^2=3,\ t^2=2\) by
\(X^3=-1\). On \(E:y^2=x^3+1\), define
\[
 x_4=s-1,\qquad
 a=siWt,\qquad c=s(s-1)/t,\qquad b=sc/a,\qquad
 x_8=x_4+a+b+c .
\]
The inversion is valid since \(a^2=3(1-Z^2)\) is coprime to \(N\).
The doubling map \(F(x)=x(x^3-8)/(4(x^3+1))\) satisfies
\[
 F(x_8)=x_4,\qquad F(x_4)=-1 .
\]

Indeed write \(r_1^2=s,\ r_2^2=s-1+\omega,\ r_3^2=s-1+\omega^2\).
Then
\[
 a^2=3(1+Y)=r_1^2r_2^2,\qquad
 c^2=3(2-s)=r_2^2r_3^2,\qquad ab=sc.
\]
The first equality uses \(Y^2=X,\ X^2-X+1=0\).
Thus \(a,b,c\) are the three pairwise products of suitable radicals.
The halving formula gives the claim. Equivalently this follows
algebraically by expanding the doubling map after substituting the
three products. All denominators are units, since after reduction
modulo each prime the second and fourth multiples are finite.

For each \(q\mid N\) the point with abscissa \(x_8\) is rational on
\(E\) or its quadratic twist in the model \(d y^2=x^3+1\).
It has exact order eight. Its image by
\(\rho:(x,y)\mapsto(\omega x,y)\) is independent because the two
fourth multiples are distinct nonzero 2-torsion points. This forces
the full order-eight subgroup over \(\mathbf F_q\) on the selected
twist.

## Filter in two small integer coordinates

Every prime \(q\mid N\) is \(1\bmod24\) since \(Z\bmod q\) has order
24. For such a prime the extra condition is
\[
 \boxed{\displaystyle q=A^2+48B^2,\qquad A+4B\equiv\pm1\bmod8.}
\]
The representation alone is automatic at \(q\equiv1\bmod24\).
The last congruence is the additional restriction.

To see this, the ordinary curve with \(j\)-invariant zero has
endomorphism ring \(\mathbf Z[\omega]\) over the algebraic closure,
since \(q\equiv1\bmod3\) and this is the maximal order. Its Frobenius
has norm \(q\). Since all 2-torsion is rational, Frobenius is congruent
to 1 modulo 2. Writing it as \(u+v\omega\) gives \(v\) even and
\(q=(u-v/2)^2+3(v/2)^2\). Reduction modulo 4 and then 8 forces
\(4\mid v/2\), yielding the representation. If the full
8-torsion is rational on a quadratic twist, Frobenius on the original
curve is \(1\) or \(-1\bmod8\) in the endomorphism ring, giving the
congruence. Here a map vanishing on \(E[8]\) factors through \([8]\).

Conversely an element \(A+4B+8B\omega\) with this norm and congruence
is Frobenius up to conjugation and sign. Indeed the two primes above
\(q\) are conjugate, and among unit associates only the two signs
preserve the residue 1 modulo 2. Conjugation preserves the displayed
condition. Thus every order-eight abscissa is rational. For each
primitive 24th root \(z\bmod q\), form \(s,i,t,\omega\) as above
with \(Z=z\). The four abscissas over \(x_4\) have the form
\(x_4\pm a\pm b\pm c\) with an even number of minus signs.
Taking half sums recovers \(a\) over the residue field. Hence
\(3(1-z^2)\) is a square and so is \(z^2-1\). Conversely this
last condition for even one such \(z\) supplies \(W^2=(z^2-1)/2\)
in the formula above. This establishes the equivalence with the
first square test in the progression sieve.

## Progressions of odd indices

For odd \(j\), writing \((1+\sqrt2)^j=L+M\sqrt2\) gives
\(L^2-2M^2=-1,\ Z_j-1=2L^2,\ Z_j+1=4M^2\).
Thus both \(z-1\) and \(z+1\) must be squares. Finally set
\(g=3+2\sqrt2\bmod q\). One needs
\[
 g^j=z\pm\sqrt{z^2-1}.
\]
If \(m\) is the order of \(g^2\), each right side \(v\) gives one
progression of \((j-1)/2\bmod m\) precisely when
\((v/g)^m=1\). Inversion preserves the odd coset, so both choices
qualify together. The [checker](check.py) counts these progressions.
It compares the counts with all indices in each period for primes
through 4096.

| Condition through \(2^{20}\) | Trial primes remaining |
| --- | ---: |
| \(q\equiv1\bmod24\) | 10,192 |
| CM congruence, equivalently \(z^2-1\) square | 5,084 |
| Both \(z-1\) and \(z+1\) squares for some \(z\) | 4,443 |
| Some odd index exists | 2,404 |

The CM condition lets one enumerate eligible trial primes by the
two small coordinates before doing group-order work. It does not
establish a faster full search. The program verified the doubling
identities on 31 odd indices including composites. Through \(j=25\),
FLINT certified primes at \(j=1,3,25\), of sizes 13, 54 and 501
bits. [Recorded checks](result.json)

## Limit at the next level

The rational Pell parametrization gives
\[
 Z=(1+2T^2)/(1-2T^2),\qquad W=2T/(1-2T^2).
\]
The rational function \(X=Z^4\) has degree eight, attaining the
[Weber-field degree bound](../cubic-torsion/proof.md) for order eight.
Order 16 would require degree at least 32 in that model. There is
also a direct obstruction on the integer sequence. The term \(j=13\)
has a factor \(409\equiv9\bmod16\). Full 16-torsion on a curve or
twist over that field is impossible by the Weil pairing. Thus the
next level requires additional restrictions or a different family.

~~~sh
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B check.py
~~~
