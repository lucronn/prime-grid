# A second quadratic form for the packed axis

For any subset of the [packed labels](grid_axis_packed.md), count
positive coprime pairs across its positions satisfying
\[
                     x^2+1105y^2=n_j.
\]
The parity of this count is **the parity of the number of primes**
in the subset. The known Gaussian point \((1,Y_j)\) makes the proof
work. On 320 reduced labels the count identified all 71 primes.
The basic Gaussian scan visits **69.0625 times as many coordinates**
per complete period as the sparse scan below. At prize size this scan
uses over \(2^{166096396}\) visits per label. The prime count there
remains unknown. [Reproduction script](grid_axis_genus.py)

## The two possible classes

Write \(m=1105=5\cdot13\cdot17=33^2+4^2\) and \(n=1+Y^2\).
On this grid \(8m\mid Y\) and \(3\nmid Y\), since all three primes
occur in the wheel. Thus \(n\equiv1\bmod4m\) and \(n\equiv2\bmod3\).
It lies strictly between consecutive squares. Every prime dividing n
is one modulo four because Y is a square root of minus one there.

Put \(K=\mathbf Q(\sqrt{-m})\), with integers
\(\mathcal O=\mathbf Z[\sqrt{-m}]\). For an integral ideal I of
norm h, the form \(z\mapsto z\bar z/h\) on an oriented basis of I
has integral coefficients and discriminant \(-4m\). Indeed
\((z)\subseteq I\) gives integrality and the basis has determinant h
relative to the basis of \(\mathcal O\). The form is primitive since
\(-4m\) is fundamental. It represents h by \(z=h\in I\).
Properly equivalent forms give the same ideal class, since an
orientation-preserving similarity of the complex plane is multiplication
by a scalar, here a quotient of two elements of K.

For a reduced form \([a,b,c]\) use \(-a<b\le a\le c\), with
\(b\ge0\) when \(a=c\), so \(3a^2\le4m\).
The [elementary reduction](grid_affine_singleton.md#why-the-test-is-exact)
and enumeration leave 16 forms. Just **two** represent one modulo
each of \(4,5,13,17\), namely \([1,0,1105]\) and \([26,26,49]\).
An ideal whose norm is a square unit at each modulus must give one
of these classes, by rescaling the vector locally.

## Distinguishing the classes

Set \(\alpha=33+4i\), \(T=K(i)=\mathbf Q(i,\sqrt m)\) and
\(L=T(\sqrt\alpha)\). This gives an everywhere unramified cyclic
extension \(L/K\) of degree four.

* Neither \(\alpha\) nor \(\alpha/m=1/\bar\alpha\) is a square in
  \(\mathbf Q(i)\), by taking norms. Squaring \(a+b\sqrt m\) shows
  \(\alpha\) is still a nonsquare in T. The automorphism sending
  \(i\mapsto-i,\ \sqrt m\mapsto-\sqrt m,\ \sqrt\alpha\mapsto
  \sqrt m/\sqrt\alpha\) fixes K. Its square negates \(\sqrt\alpha\).
* The two generators \(i\) and \((1+\sqrt m)/2\) of T over K have
  polynomial discriminants \(-4\) and m, which are coprime.
  In T the valuations of \(\alpha\) are even since
  \(\alpha\bar\alpha=m\) is a square there and the two factors are
  coprime. At odd primes remove a local square to get a unit, whose
  square root gives an unramified or trivial extension. At two,
  \((1+\sqrt\alpha)/2\) is integral with unit discriminant \(\alpha\).
  K has only complex infinite places.

By global Artin reciprocity for an everywhere unramified abelian
extension, the product of prime-ideal Frobenius elements with their
ideal multiplicities depends only on the ideal class. Principal ideals
map to the identity. [Milne, *Class Field Theory*, global reciprocity](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

The prime 7 splits in K since \(-m=1\bmod7\). For either ideal J
of norm 7, Frobenius sends i to \(-i\), so it has order four.
The class of \(J^2\) therefore has nonidentity image and norm
representative 49, a square unit at the four moduli. This accounts
for the second class. **An ideal of norm n with trivial image must
be principal.**

Suppose every \(p\mid n\) splits in K. For any ideal of norm n,
each Frobenius fixes i because \(p=1\bmod4\), hence
fixes T. Its action on \(\sqrt\alpha\) has sign
\((\frac{33+4Y}{p})\) by the finite-field square test. Either choice
of i modulo p gives the same sign since the product of the two
arguments is m modulo p, a square there. Indeed both \(-m\) and
\(-1\) are squares. With \(A=33+4Y\), the total sign is the Jacobi
symbol
\[
 \left(\frac{A}{n}\right)
 =\left(\frac{n}{A}\right)
 =\left(\frac{m}{A}\right)
 =\left(\frac{33}{m}\right)
 =\left(\frac{16}{33}\right)=1.
\]
Here \(16n=(4Y-33)A+m\) and \(A\equiv33\bmod m\). Thus every ideal
of norm n in this split case is principal.

## From points to the prime bit

An inert prime dividing n prevents a primitive point since it forces
both coordinates to vanish modulo that prime. In the split case a
primitive ideal of norm n assigns the whole exponent of each prime
to one of its two prime ideals. All \(2^{\omega(n)}\) choices are
principal by the preceding argument. The only units are \(\pm1\).
Conjugation pairs the two ideals giving one positive point, since
neither coordinate can vanish. Thus the primitive count is
\(2^{\omega(n)-1}\).

A prime n splits in K by reciprocity since \(n=1\bmod4m\). The
[proper-divisor exclusion](grid_axis_packed.md#a-shared-check-that-excludes-proper-divisors-of-one-residue)
rules out higher prime powers on the packed grid. Indeed if \(n=p^e\)
then e is odd, so \(v_2(p-1)=v_2(n-1)=114371854\). A proper p would
contradict that exclusion. This gives the claimed parity at each
position and therefore on every subset by addition.

## Sparse scan and checks

The square condition requires x in the following classes.

* Modulo m, \(x=\pm1,\pm324,\pm339,\pm441\) since \(x^2=1\bmod m\).
* Modulo 16, \(x\in\{0,1,4,7,8,9,12,15\}\) since \(x^2+y^2=1\bmod16\).
* Modulo three, \(x\ne0\) since \(x^2+y^2=2\bmod3\).

For each of the 128 classes modulo 53,040, scan \(1\le x\le Y\),
test whether \((n-x^2)/m\) is a square, and check coprimality.
The Gaussian scan with odd first coordinate takes \(y=4v,\ 3\nmid v\)
through Y, of density \(1/6\). Dividing by \(128/53040\) gives
\(1105/16=69.0625\). This comparison counts visits for those two
filters. For \(Y\ge2^{166096405}\) the complete periods alone
give \(128\lfloor Y/53040\rfloor>2^{166096396}\) visits.

The replay used \(Y=8mt,\ 1\le t\le480,\ 3\nmid t\).
Primitive counts 0, 1, 2 and 4 occurred 175, 71, 56 and 18 times.
The signs and counts agreed with independent local calculations
from the small labels' prime decompositions. Every parity agreed with
FLINT primality. All four x classes up to sign occurred among primes.
The scan made 1,638,400 visits and the Gaussian range count gave
113,152,160. The combined prime parity was one.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_axis_genus.py
~~~
