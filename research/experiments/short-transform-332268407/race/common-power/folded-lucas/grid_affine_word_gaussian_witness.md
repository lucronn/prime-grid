# A short elliptic certificate and the cost of producing it

For the [five 100-million-digit candidates](grid_affine_word_gaussian.md#checking-the-award-boundary-and-the-cost-of-batching),
a single supplied integer can certify primality in about **41.52 million
elliptic doublings**, two short scalar multiplications and unit checks.
Preparing this integer by projection costs another **124.57 million
doublings**. All five primality questions remain open.

The projection attains a sharp degree bound for nonconstant rational
formulas applied to uniformly selected eligible abscissas. A separate test
of **406,080** small coefficient choices in three families found no fixed
formula that supplied a valid certificate for both reduced reference primes.
These findings direct the search away from shortening this projection.

[Verifier and experiments](grid_affine_word_gaussian_witness.py) ·
[Equality case](grid_affine_word_gaussian_boundary.md) ·
[Starting points](grid_affine_word_gaussian_seed.md) ·
[Fixed formulas](grid_affine_word_gaussian_formulas.py)

## Criterion

Let \(a,b\) be nonzero signed integers, \(z=a+bi\), \(P=a^2+b^2\)
prime with \(P\ge29\), \(h\ge3\), and put
\[
 \eta=1+i,\quad \alpha=1+2^h z,\quad N=|\alpha|^2.
\]
Require \(\gcd(b,N)=1\) and use \(I=-(1+2^ha)/(2^hb)\bmod N\).
It satisfies \(I^2=-1\). Choose the least odd \(r=2k+1>h/2\).
When \(h=2\bmod4\), \(P\ge61\) and \(h/2>\operatorname{bitlength}(P)\),
the [boundary proof](grid_affine_word_gaussian_boundary.md) lets us take
\(r=h/2\). In both cases \(3\le r\le h\).

The supplied witness is an integer \(1<w<N-1\). Require
\(\gcd(w^3-w,N)=1\). Use \(d=w^3-w\) and the point \(R=(w,1)\) on
\(d y^2=x^3-x\). Write \(T=(0,0)\) and \([i](x,y)=(-x,Iy)\).
Compute \(V=[2^k]R\) and check

* The abscissa \(t=x(V)\) has a unit denominator and \(t^3-t\) is a unit.
* \([z]V=T\) with the specified orientation I.

A pass proves N prime. A rejection discards this witness. For example,
\(a=5,\ b=2,\ h=9,\ N=7607297,\ w=6296375\) gives a passing check
with two doublings before the terminal calculation.

### Terminal calculation

Use the [existing projective formulas](grid_reuse_construct.py) to
compute adjacent abscissas \(X_j=x([j]V), X_{j+1}\) for
\(j=|a|,|b|\), with unit denominators. On writing \(g(x)=x^3-x\),
the chord law gives
\[
 D_j=2d\,y(V)y([j]V)
    =g(X_j)+g(t)-(X_{j+1}+X_j+t)(X_j-t)^2 .
\]
Use \(X_{-j}=X_j,\ D_{-j}=-D_j\). The projective differential addition
has output \(((XY+ZW)^2,t(XW-YZ)^2)\) for the pair \(X/Z,Y/W\)
whose points differ by V. Both entries could vanish at a prime divisor
only at equal abscissas with square \(-1\). This would force the
difference to be zero or T, excluded by the unit conditions. Doubling
is everywhere defined in odd characteristic.

For \(L=[a]V\), the coordinates of \(T-L\) are
\((-1/X_a,-y(L)/X_a^2)\). Therefore checking \([i][b]V=T-L\)
amounts to checking both congruences
\[
                    X_aX_b=1,\qquad I D_b X_a^2+D_a=0\pmod N .
\]
The first congruence forces unit abscissas. The second chooses the
correct sign. Reversing I alone failed at every affine positive control.

### Why a pass proves primality

At each prime divisor q of N, \(q=1\bmod4\) and q exceeds three.
The endomorphism \([\eta]\) has kernel \(\{O,T\}\).
Since \([z]V=T\), the point \([z]R\) has exact \(\eta\)-depth r,
meaning r is the first power of \(\eta\) that kills it. Also
\([\eta]V\ne O\) is killed by the Gaussian prime z. Thus the
annihilator of R contains \(\eta^r z\), and every element of the
annihilator is divisible by both \(\eta^r\) and z. These two elements
are coprime, so the annihilator ideal is \((\eta^r z)\).

The curve has Gaussian Frobenius \([\pi]\) of norm q in this
orientation. In detail, evaluation \(i\mapsto I\bmod q\) has a
Gaussian prime ideal as its kernel. A generator of norm q induces
an endomorphism of degree q with zero differential. It equals
q-power Frobenius followed by an automorphism fixing the origin.
Those automorphisms are the four Gaussian units for this curve,
so we can absorb that unit in the generator. This ensures
\(\pi\mid\alpha\), since \(\alpha\) vanishes under the same evaluation.
Frobenius fixes R, hence \(\pi=1\bmod \eta^r z\). The exclusion
below forces \(\pi\) to be an associate of \(\alpha\) and \(q=N\).
This argument uses each reduction separately and includes prime powers.

## Gaussian divisor exclusion for r above h/2

Set \(F=\eta^r,\ E=\eta^{4r-2h},\ \beta=(-i)^h z\). Then
\(\alpha=1+\eta^{2h}\beta=1+F^4\beta/E\),
\(E\mid F^2\) and \(\eta\mid E\).
If a proper nonunit factor is 1 modulo \(Fz\), so is its cofactor.
Writing them as \(1+F\beta u,1+F\beta v\), with \(uv\ne0\),
gives \(u+v=Ft,\ t+\beta uv=F^2/E\). Here t is a Gaussian integer,
nonzero because \(\beta\) cannot divide a power of \(\eta\).
Eliminating v gives
\[
             \beta u^2-F\beta tu+F^2/E=t.
\]
For fixed t the two exchanges of quadratic roots
\[
             u'=Ft-u,\qquad F'=E\beta tu-F
\]
preserve integrality, the equation and \(E\mid F^2\). The changing F
remains congruent to its original value up to sign modulo \(\beta\),
so it never vanishes.

Put \(B_0=|\beta|,\ U=|u|,\ V_0=|F|/\sqrt{|E|B_0}\).
For nonzero u, \(U\ge1\) and \(V_0\ge1/\sqrt{B_0}\), since
\(F^2/E\) is a nonzero Gaussian integer. If \(U\ge V_0\) and
\(|u'|\ge U\), then \(|u'|\ge|Ft|/2\) and
\[
 |t|\sqrt{|E|B_0}\,UV_0/2
 \le |uu'|\le V_0^2+|t|/B_0\le UV_0(1+|t|/\sqrt{B_0}).
\]
If \(V_0\ge U\) and \(|F'|\ge|F|\), the same inequalities hold
with \(|FF'|/(|E|B_0)\) and \(U^2+|t|/B_0\) in the middle.
Both contradict \(\sqrt{|E|B_0}/2>1+1/\sqrt{B_0}\), since
\(|E|\ge2,\ B_0\ge\sqrt{29},\ |t|\ge1\).

Thus a root exchange strictly decreases \(|u|^2+|F|^2\) until
\(u=0,\ F=F_0\). Reversing the exchanges, both coordinates stay
divisible by \(F_0\) and \(F/F_0=\pm1\bmod E\beta\).
At the original F this quotient must be a unit because F is a
pure power of \(\eta\) and \(\eta\mid E\). Consequently F never
decreased. Only one u exchange could have occurred, since two
would undo each other. But its first value is \(Ft-u=v\ne0\).
This contradiction proves the exclusion. The case \(E=1\) needs
a different final argument. The [boundary example](grid_affine_word_gaussian_boundary.md#why-the-boundary-needs-a-guard)
\(N=42981377\) passes an unguarded two-doubling test at \(w=39369776\).
The guarded verifier requires three doublings and rejects it.

## Counting valid witnesses exactly at a prime

Assume now N is prime. On \(y^2=x^3-x\) Frobenius is \(\alpha\).
Indeed \(\alpha\equiv1\bmod4\), and the rational two-torsion and
the rational point \((I,1-I)\) of order four fix the unit ambiguity
in the Frobenius argument. The [full derivation](grid_affine_word_gaussian_orbit.md#first-infinity-at-a-prime)
applies to either signed ordering. The rational group is
\(E[2^h z]\), a direct sum of the \(\eta^{2h}\) and z kernels.
The first has \(2^{2h}\) elements, with exactly \(2^{j-1}\)
of depth j for \(1\le j\le2h\). The second has P elements.

On a nonsquare twist Frobenius becomes \(-\alpha\), with
\(v_\eta(-\alpha-1)=2\). Hence a passing witness with \(r\ge3\)
must have square d. On a square twist, the required points are
exactly those with depth r and nonzero z component. For such a point,
V has integer order \(2P\), so the short ladders and their neighbors
are finite since \(\max(|a|,|b|)+1<2P\). The two choices of sign for
the point give one abscissa. The number of accepted integers w is
therefore
\[
                          |W|=(P-1)2^{r-2}.
\]

Let \(S\) be the abscissas x for which both x and \(x^2-1\) are
nonsquares. They are exactly the abscissas of points of depth \(2h\).
In one direction, a finite nonzero \([\eta]\)-image has square
abscissa \((-I/2)(y/x)^2\). Conversely, for a rational point with
nonzero square abscissa x, choose \(c^2=2Ix\). The quadratic
\(X^2-c^2X-1=0\) has square discriminant \(4(1-x^2)\), since
\(-1\) and \(x^2-1\) are squares. Then \((X,cX)\) lies on the curve
and its \([\eta]\)-image has abscissa x. Both O and T are images.
It follows that \(|S|=P2^{2h-2}\).

## A sharp bound for producing the certificate

Write \(D=2h-r\). For \(x\in S\), projecting by \([\eta^j]\)
gives a witness exactly when **j equals D** and the point has nonzero
z component. At this depth precisely \((P-1)/P\) of S succeeds.
The code uses \([\eta\,2^{(D-1)/2}]\), differing by a Gaussian unit
which preserves W. A fixed seed may miss the odd component. For
\(z=-12+7i,h=6\) the seed 5 fails and 6 succeeds at the prime 788993.

Even for a single fixed seed in S, any Gaussian scalar \(\lambda\)
taking it to W must satisfy \(v_\eta(\lambda)=D\). Its absolute value
is at least \(2^{D/2}\). Starting with that point and using only
additions and Gaussian units, coefficients after t additions have
absolute value at most \(2^t\). Hence at least \(\lceil D/2\rceil\)
additions are necessary. The stated projection attains this count
using doublings and one addition with the rotated point.

For a broader model, take any formally nonconstant rational function
\(A/B\) over the prime field of total degree at most d in one or more
independent uniform samples from S. Poles and undefined outputs fail.
For each \(w\in W\), the polynomial \(A-wB\) is nonzero. The polynomial
zero bound on a Cartesian product gives
\[
 \Pr[A/B\in W]\le d\,|W|/|S|=d\,(1-1/P)\,2^{-D}.
\]
This bound follows by induction on the number of variables, separating
zeros of the leading coefficient in the last variable and applying the
univariate root bound elsewhere. It is attained at \(d=2^D\) by the
abscissa map of \([\eta^D]\), an iteration of
\(x\mapsto(x^2-1)/(2Ix)\) of degree two per step.

A projective computation beginning with degree-one inputs and field
constants, using arbitrary linear operations and t layers of binary
multiplication, has degree at most \(2^t\). For one nonconstant
output, success probability at least one half requires **at least
D layers**. For L nonconstant outputs, the union bound replaces d by
the sum of their degrees. This result concerns witness generation at a
prime. It leaves room for preselected constants, correlated inputs,
other operations and composite screens that do not produce witnesses.

## Experiments

The replay checked all 157,364 abscissas at four primes, then pulled
the accepted set back under \([\eta]\) at every depth through \(D+1\).
Exactly \(|W|2^j\) abscissas passed at each \(0\le j\le D\), with
zero at \(D+1\). Among S, only depth D gave any hits.

| N | All w accepted directly | Eligible starting x | D | Hits from S at D |
|---:|---:|---:|---:|---:|
| 1,777 | 56 | 464 | 3 | 448 |
| 7,489 | 56 | 1,856 | 5 | 1,792 |
| 29,569 | 56 | 7,424 | 7 | 7,168 |
| 118,529 | 224 | 29,696 | 7 | 28,672 |

The replay also checked 12 witnesses using independent affine arithmetic.
Of 1,394 labels with a suitable seed in the small survey, FLINT confirmed
173 primes. The first seed gave 168 proofs, with another seed recovering
all five missed primes. All 1,221 composites rejected their proposals.
The [rotation control](grid_affine_word_gaussian_seed.md) separately
includes every surviving residue class. At the five large candidates
305 meets both character conditions. Its odd component is unknown.

### Fixed formulas outside the degree bound

At \(z=B+Ai\) using the actual parent coefficients, shifts 167 and 310
give proven primes of 447 and 733 bits. Both admit seed 305. The
[formula replay](grid_affine_word_gaussian_formulas.py) tries
\[
  w=\frac{a'H+b'}{c'H+d'},\qquad H=2^{\lfloor h/e\rfloor},
  \qquad e\in\{1,2,4\},
\]
with integer coefficients of magnitude at most 16. Remove common
scales, signs and reciprocals. Sign preserves W by the action of i.
Taking the reciprocal also preserves W since translation by the
order-two point T sends x to \(-1/x\) and disappears
under doubling. Zero forms and identical numerator and denominator
cannot give a witness.

For accepted w, the point lies in the doubling image because \(D\ge2\).
At the abscissa of a double, \(w,w-1,w+1\) are squares by the
duplication formula. Thus the numerator, denominator, their sum and
their difference must have the same quadratic character.
Screen for this at both primes and
run the full verifier at both on every remaining expression.

| e | Primitive tuples | Passed both sign screens | Passed both verifiers |
|---:|---:|---:|---:|
| 1 | 135,360 | 2,162 | 0 |
| 2 | 135,360 | 2,039 | 0 |
| 4 | 135,360 | 2,073 | 0 |

This excludes a universal formula in the tested box covering these
two prime cases. Candidate-specific fits and larger formulas are open.

## Cost

| h | Producer doublings | Verifier doublings | D |
|---:|---:|---:|---:|
| 166,096,347 | 124,572,259 | 41,524,087 | 249,144,519 |
| 166,096,350 | 124,572,262 | 41,524,087 | 249,144,525 |
| 166,096,419 | 124,572,313 | 41,524,105 | 249,144,627 |

Each doubling uses two squares and two products. Together the stages
cost \(4(h-1)\) such operations before the single \([\eta]\) update,
terminal ladders and inversions. The first row alone uses 664,385,384
operations, against 332,192,805 squares plus 14 multiplications by
three on the original positive A track with the direct Euler test.

The following are single-core median CPU milliseconds over seven
trials at proven primes with the actual parent. The Euler column uses
the [integer base \(U+2V\)](grid_affine_word_gaussian_grid.md#one-witness).
The elliptic code drives GMP from Python. The Euler code uses GMP
modular powering. These reduced timings give no full-size GPU rate.

| Bits | Prepare | Verify | Combined | Euler |
|---:|---:|---:|---:|---:|
| 733 | 0.268 | 0.434 | 0.701 | 0.078 |
| 833 | 0.383 | 0.544 | 0.926 | 0.112 |
| 1,309 | 0.995 | 1.012 | 2.007 | 0.341 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_word_gaussian_witness.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_word_gaussian_formulas.py
~~~
