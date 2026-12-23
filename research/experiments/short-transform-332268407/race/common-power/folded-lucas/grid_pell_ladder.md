# A quadratic-field rejection test on the Pell sextic

The [Pell grid](grid_pell_six.md) permits an early rejection test with
three blocks of point doublings. The first uses the quadratic subfield
and the other two use a root supplied by the cubic. All 500 reduced
composites failed this test and all twelve primes passed. Including the
final base-five certificate, this cost 11.6 to 13.1 times the CPU time
of direct Euler testing. A shared walk over the quadratic field also
worked on reduced inputs. Its common increment has prohibitive size
at the prize exponent. [Replay](grid_pell_ladder.py)

## The two base-five terms

Use \(s=55365436,\ u=1000000001+10i,\ 0\le i<2^{25}\),
\(b=2^s u,\ A=22b^2=z/2,\ N=2A^3-2A+1\).
The exact Euler condition is
\[
             5^{A^3}=-5^A\bmod N.
\]
Starting at five, apply \(x\mapsto x^A\) three times, comparing the first
and third outputs. This uses \(6s=332192616\) squarings from the shifts
and at most 390 other products by ordinary binary powering, since
\(22u^2<2^{66}\). It avoids the dense middle of \(A^3-A\).

The polynomial relation \(2A^3-2A+1=0\bmod N\) cannot be used as an
exponent congruence at a prime. Modulo \(N-1\) its left side is one.
For example replacing \(2A^3\) by \(2A-1\) in a power of five would
introduce a factor of five at every prime label.

A nontrivial polynomial equality in a variable base, valid on **every**
quadratic nonresidue modulo a prime N, requires degree at least
\((N-1)/2\) by the root bound. Each multiplication layer can at most
double degree, even allowing free linear combinations using constants
from the cubic or quadratic field reduced at N. Hence this model
requires at least 332,192,809 layers at the bottom of the interval.
It leaves open identities specialized to five and equations reducing
to a polynomial identity at prime inputs.

## An explicit necessary condition at a prime

Write \(\delta^2=-11\) and orient its reduction by
\[
 \delta=22b(2A-1)(A+1)\bmod N,\qquad
 \pi=(2A-1)+2b(A-1)\delta .
\]
Direct polynomial reduction gives \(\pi=0\bmod N\) at this orientation
and \(\operatorname{Norm}\pi=N\). On the curve and points
\[
 E:\ y^2=x^3-237600x+45738000,\qquad
 P=(264,1188),\quad Q=(-476124,99056628\delta)
\]
one has \(Q=[\delta]P\), and at every prime label \([\pi]\) acts as
Frobenius. Consequently
\[
 \pi-1=2(A-1)(1+b\delta),\qquad
 T=[2](P+[b]Q),\qquad
                 \boxed{[A]T=T.}
\]
The filter tests only x-coordinate equality in projective coordinates.
A pass proceeds to the exact Euler certificate.

### Checking the endomorphism and its sign

Write \(a=-237600,\ c=45738000,\ f(x)=x^3+ax+c\).
Put \(\lambda=(1+\delta)/2,\ r=30(11-\delta)\). The third division
polynomial vanishes at r. Set
\[
 t=2(3r^2+a),\qquad v=4f(r),\qquad
 L(x)=x+t/(x-r)+v/(x-r)^2 .
\]
Vélu's degree-three quotient by the pair with abscissa r has
coefficients \(a-5t=a\lambda^4\) and \(c-7(v+rt)=c\lambda^6\).
Thus the map \((L(x)/\lambda^2,yL'(x)/\lambda^3)\) is an endomorphism
with differential \(\lambda\). In characteristic zero the differential
identifies the resulting copy of \(\mathbf Z[\lambda]\).
It sends P to \((110+2\delta,-4576+44\delta)\). Subtract its conjugate
using slope \(208\delta\) to obtain Q. The replay checks these identities
with cleared denominators modulo \(\delta^2+11\).

The curve \(E_0:y^2+y=x^3-x^2-7x+10\) has discriminant \(-11^3\).
Completing the square and translating x gives the short coefficients
\(-22/3,847/108\). E is its twist by \(180=5\cdot6^2\).
For a prime label the reduced endomorphism \([\pi]\) has degree N
and zero differential. It factors as Frobenius followed by an
automorphism. The j-invariant is \(-32768\), so only the two signs
are possible at these primes.

On \(E_0\) the kernel of \([\delta]\) has order eleven and is Galois
stable because conjugation preserves the kernel. The action on it is
an abelian character of order dividing ten and is unramified outside
eleven by good reduction. By Kronecker–Weber it factors through
\((\mathbf Z/11)^\times\), since the higher principal units form an
11-group. The prime label N is one modulo eleven, so Frobenius on
this kernel acts trivially on \(E_0\). The twist changes its sign
because \(N=3\bmod5,\ N=1\bmod4\). On E the scalar of \([\pi]\) on
this kernel is \(2A-1=-1\bmod11\). This selects Frobenius with the
stated sign.

## Work in the actual ladder

Compute \([u]Q\) and double s times. Form T and take \([22u^2]T\).
For the remaining \(2s\) doublings use the cubic to supply the root
\[
 r_0=30(4+12A-6A^2),\qquad f(r_0)=0\bmod N.
\]
In the shifted coordinate \(X/Z=x-r_0\), put
\(k=3r_0,\ h=3r_0^2+a\). The x-only doubling step is
\[
 X'=(X^2-h Z^2)^2,\qquad Z'=4XZ(X^2+kXZ+h Z^2).
\]
This tests the full input group including infinity, using a cross
product for the comparison. Each Jacobian double in the first block
takes six squares and three variable products. Each shifted step takes
three squares, two variable products and multiplications by k and h.
Even counting both parameter multiplications as free, the three long
blocks use \(19s=1051943284\) products. Counting them at full cost
gives \(23s=1273405028\). These figures omit short prefixes, additions
and any Euler follow-up.

CPU milliseconds, medians over three low-priority runs on 256 labels
per row with \(u=1+10i\). FLINT independently supplied primality.

| s | Primes | CM passes | Direct Euler | Three sparse powers | CM alone | CM then Euler |
|---:|---:|---:|---:|---:|---:|---:|
| 80 | 5 | 5 | 10.980 | 9.825 | 144.074 | 144.325 |
| 100 | 7 | 7 | 17.713 | 16.409 | 205.550 | 206.052 |

The point operations use Python and FLINT integers, while the
modular exponentiations run inside FLINT. The timings illustrate
the implementations. The product counts explain why reducing the
doubling count alone gives no comparable search speedup.

### Can a different endomorphism remove most of the depth?

Suppose at a prime label an x-comparison
\(x([\gamma]R)=x([\eta]R)\) must hold for every \(R\in E(\mathbf F_N)\),
where \(\gamma\ne\pm\eta\) are in \(\mathbf Z[\lambda]\).
The two kernels of \([\gamma-\eta]\) and \([\gamma+\eta]\) cover the
group. Each has at most its degree in geometric points. Therefore
\[
 \#E(\mathbf F_N)
 \le\operatorname{Norm}(\gamma-\eta)+\operatorname{Norm}(\gamma+\eta)
 =2\operatorname{Norm}\gamma+2\operatorname{Norm}\eta .
\]
An endomorphism of degree d induces an x-coordinate rational map
of degree d, by composing with the degree-two projection to the line.
The larger of the two maps has degree at least
\(\#E(\mathbf F_N)/4=(A-1)^2(1+11b^2)\).
A circuit computing the exact homogeneous numerator and denominator
from a variable projective x-coordinate thus needs **at least
332,192,808 product layers** across the target interval. For this
specific terminal map the degree is \(4A^2(1+11b^2)\), requiring at
least 332,192,810 layers. These bounds concern exact maps before
specialization. A test tailored solely to P could use other identities.

## Sharing the first block across indices

In characteristic zero the points \([2^s u]Q\) form an arithmetic
progression in the elliptic group with a single increment
\(D_s=[10\cdot2^s]Q\). Their x-coordinates are rational and their
y-coordinates are rational multiples of \(\delta\). Thus an exact
rational walk could supply each first block by one point addition
and reduction at its own modulus. At \(s=0,1,2\) and \(u=1,11,21,31\)
all twelve rational outputs agreed after cross multiplication with
separate modular ladders. The largest floor of the binary logarithm
of a coordinate height was 183,935 for x.

At prize size the numerator or denominator of \(x(D_s)\) in lowest
terms alone would require **over \(2^{110730882}\) bits**. To see this,
for \(x=X/Z\) in lowest terms put \(H=\max(|X|,|Z|)\). The duplication
forms are
\[
 F=(X^2-aZ^2)^2-8cXZ^3,\qquad
 G=4Z(X^3+aXZ^2+cZ^3).
\]
Their nonzero homogeneous resultant R gives identities for
\(RX^7,RZ^7\) using the eight degree-seven multiples of F and G
by cubic monomials, by the adjugate of the Sylvester matrix.
Each adjugate entry is at most \(7!\,2^{252}\) since all coefficients
are below \(2^{36}\) in magnitude. The gcd of the two values divides R.
Thus the reduced height after doubling exceeds
\(H^4/(8\cdot7!\,2^{252})>H^4/2^{268}\).
The initial floor logarithm at \([10]Q\) is 1,201 by direct rational
arithmetic. Iterating gives
\[
 \log_2 H(D_s)\ge 4^s(1201-268/3)+268/3>2^{2s+10}.
\]
This rules out carrying the shared increment as explicit reduced
fractions.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_pell_ladder.py
~~~
