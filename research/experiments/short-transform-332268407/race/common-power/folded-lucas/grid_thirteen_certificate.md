# A fixed primality certificate for \(2^e-13x^2\)

At \(e=332192833\) there are **263,350,045 distinct candidates**
above \(10^{100000000}\) with one fixed Lucas test and at most two
integer square checks per candidate. The [representation count](grid_twist_thirteen.md)
gives a separate way to look for hits. Its parity on this narrow
selection is unknown. All primality tests in the [replay](grid_thirteen_certificate.py)
use scaled grids. The [residue calculation](grid_thirteen_bands.md)
checks the first five ternary digits of the congruence at the target
exponent and proves a small prime at exponent 19.

## Selecting a thin family

Put \(R=104795152,\ M=3^R,\ J=131675022\). Let \(x_0\) be the odd
root in \((0,M)\) of
\[
                  13x_0^2=2^e-1\bmod M .
\]
At three the roots are \(1,-1\) and the derivative \(26x\) is a unit.
The two lifts are negatives modulo \(M\), so exactly one of their
positive representatives is odd. Newton iteration doubles the
precision at each step. Take
\[
         x=x_0+2Mj,\qquad -J\le j\le J,\qquad n=2^e-13x^2.
\]
The signed progression uses one representative of each attainable
absolute value. Opposite signs would require \(M\mid x_0\).
The bounds below use 125-bit real balls, with no full-size integers
constructed.
\[
 \begin{aligned}
  263350045&<\sqrt{2^e/26}/M<263350046,\\
  100000006&<\log_{10}(2^{e-1})<100000007,\\
  166096325&<\log_2(M^3/2^e)<166096326 .
 \end{aligned}
\]
Since \(|x|<(2J+1)M\), we have \(2^{e-1}<n<2^e<M^3/4\).
Every label gives \(n=1\bmod M,\ n=3\bmod8,\ n=2\bmod13\).
The last equality follows from \(e=1\bmod12\).

## One Lucas chain

The test works for every odd \(e\ge5\) prime to three, odd \(x\)
and \(M=3^R\ge9\) satisfying \(1<n<M^3/4\) and \(n=1\bmod M\).
Compute modulo \(n\)
\[
 V_0=2,\qquad V_1=-1/13,\qquad V_{k+2}=V_1 V_{k+1}-V_k .
\]
Require
\[
                         V_{(n-1)/3}=-1 .
\]
The denominator is invertible since \(n=2^e\bmod13\).
A binary ladder to \((n-1)/M\) followed by \(R-1\) applications of
\(V_{3k}=V_k(V_k^2-3)\) computes the value. An additional factor
check below makes this a deterministic test.

**Why every prime passes.** In the Eisenstein integers let
\(\omega^2+\omega+1=0,\ \pi=-1+3\omega,\ \alpha=\pi/\bar\pi\).
Then \(\pi\) is primary, has norm 13 and trace \(-5\). Hence
\(\alpha+\alpha^{-1}=(25-26)/13=-1/13\) and
\(V_k=\alpha^k+\alpha^{-k}\). For prime \(n=1\bmod3\), write
\(n=\rho\bar\rho\) with \(\rho\) primary. Use the cubic residue
symbol \((a/\rho)_3\), the cube root of unity congruent to
\(a^{(n-1)/3}\) modulo \(\rho\). Cubic reciprocity for primary
Eisenstein primes and conjugation give
\[
 \left(\frac{\alpha}{\rho}\right)_3
 =\frac{(\rho/\pi)_3}{(\rho/\bar\pi)_3}
 =(\rho/\pi)_3(\bar\rho/\pi)_3=(n/\pi)_3.
\]
Modulo \(\pi\), the last symbol equals \(2^{4e}=3^e\bmod13\).
This is nontrivial since three has order three modulo 13 and
\(3\nmid e\). In fact \(\omega=9\bmod\pi\), so the symbol is
\(\omega^{2e}\). The sum of this root and its inverse is \(-1\).

**Why both factor checks suffice.** Suppose the Lucas congruence
passes and let \(q\mid n\) be prime. We have \(q\ne2,3,13\).
For \(q=5\) the trace is \(-2\) modulo five, giving \(V_k=\pm2\),
so five cannot pass either. The two roots of
\(T^2-V_1T+1\) are reciprocal. Over \(\mathbf F_q\) their
discriminant is \(-3(15/13)^2\). Frobenius either fixes each root
or exchanges them. For a root \(\lambda\) its multiplicative
order therefore divides \(q-1\) or \(q+1\).
The test makes \(\lambda^{(n-1)/3}\) a nontrivial cube root of
unity. Thus the order contains the entire power of three in
\(n-1\), and \(q=\pm1\bmod M\).

Every prime factor is at least \(M-1\), and \(n<(M-1)^3\).
A composite must have two factors with equal signs because
\(n=1\bmod M\). Write
\[
 n=(Mu+s)(Mv+s),\qquad s\in\{1,-1\},\qquad A=(n-1)/M.
\]
Both \(u,v\) are positive and
\(u+v\le2(n/(M-1)+1)/M<M\). For each sign take
\[
             S=sA\bmod M\ \text{in }[0,M),\qquad
             P=(A-sS)/M .
\]
These must be \(u+v\) and \(uv\). If \(S,P>0\) and
\(S^2-4P\) is a nonnegative square, the two roots of
\(t^2-St+P\) are positive integers and give actual factors.
A candidate is prime exactly when the Lucas congruence passes
and neither sign gives such a pair.

## How large a prime can support an odd hit?

For the chosen \(e\), **every** positive \(2^e-13x^2=p y^2\)
with \(p\) prime, \(x\) odd and \(3\nmid x\) has \(p>2^{51}\).
This applies before the higher powers of three are imposed.
An odd value of \(\tau(n)/2\) implies such a representation
because exactly one prime exponent is \(1\bmod4\) and the
others are even. A nontrivial \(y\) is still possible.

Indeed \(p=19\bmod24\) by reduction modulo 24, and \(p\ne13\).
In \(K=\mathbf Q(\sqrt{-13p})\), the discriminant \(-13p\)
is \(1\bmod8\). Two splits and 13 ramifies. Let \(\mathfrak r\)
be the prime above 13. The element
\[
          \beta=(13x+y\sqrt{-13p})/2
\]
has norm \(13\cdot2^D\) with \(D=e-2=332192831\) prime.
The odd coordinates exclude divisibility by two, so
\((\beta)=\mathfrak r\,\mathfrak q^D\) for a prime
\(\mathfrak q\) above two. The class of \(\mathfrak r\) has
order two, since its square is principal and an element of norm
13 would give \(a^2+13p b^2=52\), impossible for \(p\ge19\).
Consequently \([\mathfrak q]^D=[\mathfrak r]\).
Order two for \([\mathfrak q]\) would make
\(\mathfrak r\mathfrak q\) principal, giving the equally impossible
equation \(a^2+13p b^2=104\). Hence
\[
                        2D\mid h(-13p).
\]

Suppose \(p\le2^{51}\). In a reduced positive form \((a,b,c)\)
of this discriminant,
\(a\le X=\lfloor\sqrt{13\cdot2^{51}/3}\rfloor=98781573\).
Also \(3\nmid a\) since the discriminant is a nonsquare modulo
three. Each \(a\) allows at most \(2^{\omega(a)}\) values of
\(-a<b\le a\) from \(b^2=-13p\bmod4a\). Each odd prime power
gives at most two roots, including ramified primes since the
discriminant is squarefree. For \(2^k\parallel a,\ k>0\), the
four roots modulo \(2^{k+2}\) project to two classes modulo
\(2^{k+1}\). The coefficient \(c\) is determined by \(a,b\).

The sum of these bounds counts pairs \(dt\le X\) with
\(3\nmid dt\) and \(d\) squarefree. Keep only the restrictions
\(4\nmid d,\ 25\nmid d\) on squarefreeness. For
\(F(L)=\#\{(d,t)>0:dt\le L,\ 3\nmid dt\}\) this yields
\[
 h(-13p)\le F(X)-F(X/4)-F(X/25)+F(X/100)
          =640347446 < 664385662=2D .
\]
The replay computes \(F\) by divisor sums split at the square
root, excluding multiples of three in each variable.

Different absolute labels cannot share \(p\). For two positive
solutions,
\[
 13(x_1y_2-x_2y_1)(x_1y_2+x_2y_1)=2^e(y_2^2-y_1^2).
\]
One parenthesis is twice an odd number and their product is
divisible by \(2^{e+3}\). Both have magnitude below \(2^{e+1}\).
The difference vanishes, and the equal norms then give equal
positive coordinates.

## Checks

The replay checked all 4,856 selected candidates over the scaled
grids through \(e=85\), using the smallest \(R\) with
\(3^{3R}>4\cdot2^e\). FLINT identified 217 primes. The fixed
test agreed throughout. At every prime a separate square root of
\(-3\) verified the actual cubic character \(\omega^{2e}\).
Enumeration of reduced forms checked the class-number divisibility
on 35 small values of \(p\).

Two constructed products have the same residues modulo \(8,13,M\)
as the prize family. Both pass the Lucas step and are caught by the
indicated sign in the factor check.

| \(R\) | Sign | First prime | Second prime |
|---:|---:|---:|---:|
| 21 | +1 | 88,431,825,978,163 | 235,818,202,608,433 |
| 22 | −1 | 1,073,420,524,985,453 | 2,862,454,733,294,543 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_thirteen_certificate.py
~~~
