# Eight quadratic conditions on the same grid position

Eight weight-one Eisenstein series give a conditional discovery bound
of **56.84%** on a fresh [affine grid](grid_affine_support.md). The
calculation multiplies coefficients **at the same index** and adds
these products along a line. A shared sweep on 2,048 small labels took
53.6 ms, versus 0.401 ms for FLINT primality decisions.

There is an obstruction to replacing the coefficientwise product by
a single modular form. For a formula covering the full prize-height
wheel class, the dimension of its Hecke span plus the number of
excluded primes exceeds \(2^{166096338}\). The proof below allows
arbitrary values at smaller indices. It concerns forms of fixed
weight and character. Methods specific to a chosen q or line, and
nonlinear processing of separate forms, have a different scope.
[Interval calculation and replay](grid_affine_quadratic_marks.py)

## Exact quadratic test and a coefficient substitute

Use the line construction and order certificate in
[the support calculation](grid_affine_support.md#what-a-mark-measures)
with \(m=8\) in the **construction**. The wheel modulus is
\(W'=4W=38798760\). Every label equals 12932921 modulo \(W'\).
Let
\[
 \mathcal D=\{-4,-8,-20,-7,-11,-52,-68,-19\},\qquad
 \chi_D(j)=(D/j)
\]
using the Kronecker symbol. These are eight odd primitive quadratic
characters. Call a prime \(p>19\) allowed when all signs are positive.
By quadratic reciprocity this requires \(p=1\bmod8\) and p a nonzero
square modulo each of 5, 7, 11, 13, 17, 19. Every prime label qualifies.

The exact test asks for a solution of \(x_D^2=D\bmod n\) for every D.
At each prime power dividing n, each equation has two roots or none,
by lifting simple roots. Thus the product of the counts modulo three
is one if all prime divisors are allowed and zero otherwise.

For a second test use the positive coefficients of the weight-one
Eisenstein series attached to \(1,\chi_D\):
\[
 b_D(n)=\sum_{d\mid n}\chi_D(d),\qquad
 \sum_{n\ge1} b_D(n)z^n=\sum_{d\ge1}\chi_D(d)\frac{z^d}{1-z^d},
 \qquad F(n)=\prod_{D\in\mathcal D} b_D(n)\bmod3 .
\]
For \(p^e\parallel n\), the local factor of \(b_D\) is \(e+1\)
for positive sign, and the indicator of even e for negative sign.
On squarefree n the two tests coincide. In particular \(F(n)=1\)
on every prime label. Repeated factors change some answers.
With \(n_0=129329201\) prime, \(n_0\cdot15401^2\) passes the exact
test but has \(F=0\). For \(n_0\cdot6991^2\) all signs at 6991 are
negative, so it fails the exact test but has \(F=1\).

## Cost of an aggregate

Ordinary multiplication of generating series adds their indices.
Here each term uses the same index eight times. For a direct
calculation the wheel excludes squares since \(n=2\bmod3\), and
\(\chi_D(n/d)=\chi_D(d)\) at each divisor. Thus
\[
 b_D(n)=2\sum_{d\mid n,\ d^2<n}\chi_D(d).
\]
For \(n_i=a+bi\), each d gives either no indices or one arithmetic
progression modulo \(d/\gcd(b,d)\). The replay visits d once, then
adds the eight signed contributions at every matching position above
the square cutoff. Its arrays retain only eight numbers per position.

| Wheel labels | Divisor visits | Prime labels | Nonzero products | Shared ms | FLINT ms |
|---:|---:|---:|---:|---:|---:|
| 32 | 49,570 | 7 | 7 | 5.710 | 0.009 |
| 256 | 140,851 | 64 | 64 | 17.087 | 0.061 |
| 2,048 | 398,614 | 471 | 471 | 53.634 | 0.401 |

These are single-thread controls on \(12932921+W'(L+i)\),
\(0\le i<L\), at the indicated small widths L. Every coefficient
product agreed with the independent local factors. The timings
compare a Python sweep with native primality checks. A direct sweep
at prize height visits at least \(2^{166096405}\) divisors to try.

## Finite-window obstruction to one modular form

Suppose a coefficient sequence a over a field of characteristic
three agrees with F on **all** \(X<n<2X\) in the above wheel class,
\(X=2^{332192810}\). Suppose its space of translates is generated
by good Hecke operators of the usual integral-weight form
\[
       (T_p a)(n)=a(pn)+\lambda_p a(n/p),\qquad \lambda_p\ne0 ,
\]
with zero at noninteger arguments. For a form of weight k and
character \(\varepsilon\) one has
\(\lambda_p=\varepsilon(p)p^{k-1}\) away from the level and three.
Write d for the dimension of the span and e for the number of primes
excluded from the rule.

Take \(Y=3\cdot2^{166096390}\). In \((Y,5Y/4]\) use two prime classes
modulo \(W'\), separately:

* Class 1 has all eight signs positive.
* Class 22170721 is minus one modulo 7 and one at the remaining
  wheel components. Only \(\chi_{-7}\) is negative.

Both classes square to 1. For p and r in the same class, including
\(p=r\), the number \(n_0pr\) is in the required wheel and interval
since \(X<n_0Y^2<n_0(5Y/4)^2<2X\). The matrix indexed by good primes
of a class has entries
\[
       (T_pT_r a)(n_0)=F(n_0pr)+[p=r]\lambda_p a(n_0).
\]
Its rank is at most d by applying the linear functionals
\(b\mapsto (T_p b)(n_0)\) to the vectors \(T_r a\).

If \(a(n_0)\ne0\), take the second class. The F term vanishes off the
diagonal by the negative sign, and on the diagonal by a positive
sign at exponent two. The matrix is invertible. If \(a(n_0)=0\),
take the first class. All off-diagonal entries are one and the
diagonal entries are zero. Its rank is at least its size minus one.
The replay also constructs two 32-prime examples of these matrices.

For each class, the [explicit theta estimate](grid_radial_smooth_pnt.md#the-modulus-and-zero-bounds)
with \(m=W'\), \(x\ge Y\), has relative error below 0.001. The replay
checks the hypotheses and uses the real-zero estimate with conductor
at most \(W'\). Thus each class contains more than
\[
       \frac{Y}{5\varphi(W')\log(5Y/4)}>2^{166096338}+1
\]
primes in this interval. Removing at most e primes proves
\(d+e>2^{166096338}\). This calculation uses the coefficient
substitute F, including its exact values at repeated prime factors.

## Composite budget for both tests

Use the [same Selberg weights, good-q estimate and mixed moment](grid_affine_support.md#bounding-a-false-mark).
Write \(R(T)=T/\varphi(T)\), \(L=2^{22}\), \(b=221243867\).
The allowed primes occupy 12,960 of the reduced classes modulo
\(W'/3=12932920\), a fraction \(1/256\). The replay enumerates
these classes through \(2^{27}\) and finds least allowed prime 15401.
For later bands \((2^a,2^u]\), put \(l_v=\log(2^v/(W'/3))\).
Partial summation of Brun–Titchmarsh gives the reciprocal bound
\[
          A_u=\frac1{128}\big(1/l_u+\log(l_u/l_a)\big).
\]
Use the original endpoints from 1024 through 166096406 after the
first band. The sum \(A\) including the first band is below 0.140318.
The omitted Euler-product logarithm is at most \(1/15400\).
With \(z_u=2^{\lfloor(b-u)/2\rfloor-1024}\) and
\(C_0=R(W)(1+2^{-492})\exp(A+1/15400)\), the exact quadratic test
has composite mean at most
\[
      U=L\left(C_0\sum_u A_u/\log z_u+9\cdot2^{-2048}\right)
         <0.0583850 .
\]

For any additional nonzero F write \(n=g^2v\), taking all disallowed
prime powers into \(g^2\). Every such exponent is even and \(g>1\).
If \(p\parallel g\), the exponent in n is two, so all eight signs at
p must be negative. Put \(a_p=1\) in that case of all negative signs,
and 2 otherwise. The cost of allowing these g is bounded by
\[
 B=\prod_{p>19}\left(1+\frac{R(p)}{p^{2a_p-2}(p^2-1)}\right)-1
   \ \ge\ \sum_g R(g)/g^2 .
\]
For the product beyond \(2^{20}\) the logarithmic tail is at most
\(\sum_{j>2^{20}}2/(j(j-1))=2/2^{20}\). The replay gives
\(B<0.000010286\).

For each \(1<g\le2^{60}\), impose divisibility by \(g^2\) and sieve
out disallowed primes outside g at level \(z_{60}\). A step sharing
a prime with g has no hits in a reduced progression. Otherwise the
main term acquires the factor at most \(R(g)/g^2\) and each pair of
weights still costs at most one in rounding. For larger g just sum
\(1/g^2+2^{-b}\) up to \(\sqrt{3X}\). The extra composite expectation
is therefore at most
\[
 L\left(C_0 B/\log z_{60}+2^{-2048}+2^{-60}+2^{166096406-b}\right)
 <0.000003786 .
\]
For the mixed moment the same gap factor multiplies these bounds.

Sum the chosen test modulo three and descend from the first nonzero
line. A line with one or two primes and no false marks guarantees a
prime choice. Using the [selection bound](grid_affine_support.md#from-one-line-to-a-selected-label)
with \(h=3\), the replay gives lower probabilities 0.56845375 for the
exact test and 0.56844138 for the eight series, after losses. Both
require completing the aggregate evaluations and final certificate.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_quadratic_marks.py
~~~
