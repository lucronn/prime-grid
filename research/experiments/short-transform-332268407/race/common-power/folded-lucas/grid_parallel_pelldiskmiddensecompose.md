# One known pair per label by composing quadratic forms

On all **134,217,728** positions of the [dense grid](grid_parallel_pelldiskmiddense.md),
there is a choice of quadratic forms with exactly one known conjugate
pair in the part where the second coordinate is divisible by
\(2^{83048238}\). **Every remaining point is on a composite label.**
The known pairs give the all-zero [physical 200-bit read](grid_parallel_pelldiskmiddensesimple.md).
The correction from composites gives the entire requested word.

The [replay](grid_parallel_pelldiskmiddensecompose.py) checks the
constants, counts and reduced examples. Changing fields by label
requires **130,093,324 distinct fields** for this construction, and
the low-coordinate sums still have exponential range. The identity
has yielded no practical speedup. See also the
[fixed-field calculation](grid_parallel_pelldiskmiddenseform.md).

## The initial representation

Write \(q=332192812,\ m=q/2,\ Q=2^q\). At label \(0\le j<2^{27}\) put
\[
 k=1+30j=d s^2,\qquad N=1+Qk,\qquad
 \delta=1+2^m s\sqrt{-d},
\]
where d is squarefree. Work in the maximal order of the imaginary
quadratic field of discriminant \(D=-c^2d\), with c equal to one
for \(d=3\bmod4\) and two otherwise.

The element \(\delta\) has norm N and trace two. The ideals
\((\delta)\) and \((\bar\delta)\) are coprime, since N is odd.
Consequently every prime dividing N splits. Each ideal of norm N is
obtained by distributing the multiplicities of those primes between
their two conjugate ideals. There are \(\tau(N)\) choices. Since
\(N=2\bmod3\) it is a nonsquare and conjugation pairs the choices
without fixed points. The parity of the pair count is
\(\tau(N)/2\bmod 2\), the [grid mark](grid_parallel_pelldisklog.md#compressing-the-marks).
When N is prime the known pair is the only one.

Moving one prime ideal to its conjugate multiplies its ideal class
by a square, since conjugation inverts classes. Starting at
\((\delta)\) shows that only **square classes** need to be counted.
The forthcoming construction chooses one form in each such class
with a special leading coefficient.

## Simultaneously excluding spurious high points

Each ideal class has a reduced form of leading coefficient
\(a\le\sqrt{|D|/3}\), by \(|b|\le a\le c'\) for a reduced
\([a,b,c']\). This gives an integral ideal of norm at most
\[
 R=\left\lfloor\sqrt{4\cdot4026531811/3}\right\rfloor
   =73271<5^7.
\]
Remove any rational integer divisors and all ramified prime ideals.
The first operation preserves the class and the second preserves
its square, since ramified prime ideals square to principal ideals.
Thus every square class occurs as \([B]^2\) with B primitive,
unramified and of norm at most R.

Five always splits since \(k=d s^2=1\bmod5\) and \(-1\) is a square
modulo five. Fix a prime ideal P above five. Replace B by \(P^7B\)
and remove any pairs \(P\bar P\), obtaining a primitive ideal A.
At most six copies of \(\bar P\) occurred in B. Therefore
\[
 5\mid r=\operatorname{Norm} A,\qquad
 r\le R5^7<2^{33},\qquad v_2(r)\le16.
\]
The classes \([A]^2=[P]^{14}[B]^2\) still range over all square
classes, as translation by a square permutes this subgroup. Choose
one such A per nonprincipal square class. For the principal class
use the unit ideal with \(r=1\).

## Theta products and the cutoff

For \(d>1\), the only units are \(\pm1\) since \(3\nmid d\).
The primitive ideal \(A^2\) has basis
\(r^2,(b+\sqrt D)/2\) with \(b^2=D\bmod4r^2\). Ideals I of
norm N in the inverse class correspond to generators of \(A^2I\)
up to sign. Conversely, every element of \(A^2\) of norm \(r^2N\)
gives such an integral ideal I. Write the generator as
\((z+y\sqrt D)/2\) and choose \(y>0\), possible since N is nonsquare.
The count for this class is exactly
\[
 z^2+|D|y^2=4r^2N,\qquad z=b y\bmod 2r^2.
\]
Equivalently, take coefficient \(4r^2N\) in the integer series
\[
 \sum_{a\bmod2r^2}
 \left(\sum_{z\equiv ba\bmod 2r^2} X^{z^2}\right)
 \left(\sum_{y>0,\ y\equiv a\bmod 2r^2} X^{|D|y^2}\right).
\]
For \(d=1\) use the principal Gaussian form with \(z=2x\) and
require y even. Rotation by the Gaussian units and negation select
one representative with x odd and y positive even. In all cases,
add over classes modulo four, then divide the even answer by two.

Let \(h=q/4+35\). In the high part \(2^h\mid y\), so
\[
 2^{2h}\mid (z-2r)(z+2r).
\]
One factor has valuation at most \(v_2(4r)\le18\). The other is
divisible by \(2^{2h-18}=2^{m+52}\), and has magnitude below
\(2^{m+51}\) since \(|z|\le 2r\sqrt N\) and \(N<2^{q+32}\).
It follows that
\[
 z=\pm2r,\qquad y=2^{m+1}rs/c.
\]
For every nonprincipal class, substituting into the basis congruence
gives \(\pm1=b2^m s/c\bmod r\), with the division performed in the
integers. Squaring gives \(1=-Qk\bmod r\). This is impossible since
\(5\mid r\) and \(N=2\bmod5\). The principal class gives both signs,
corresponding to the pair from \(\delta\).

## What the physical read retains

Each mark equals one XOR the parity of half the low count. The
[bucket map](grid_parallel_pelldiskmiddensesimple.md#the-weight-and-the-proposal)
is a bijection from j to \((g,u)\) with three bits in g and 24 in u.
In every bucket the known contribution sums all \(2^{24}\) words
\((1,u)\). The flag occurs an even number of times and every other
bit occurs \(2^{23}\) times. Hence the contribution vanishes in all
200 bits for every choice of the random matrices and cubic.
Although primes have no remaining points, each unmarked composite
has an odd number of remaining pairs. The
[recorded exclusions](grid_parallel_pelldiskmiddensereuse.md)
leave only 16,008,667 positions with unknown parity. Consequently
at least **118,209,061 labels** require an odd correction.

To count distinct fields let \(K=4026531811\). A square unit modulo
30 is 1 or 19. Every squarefree d equal to 1 modulo 30 through K is
used, taking \(s=1\). For d equal to 19 the smallest possible s is
seven, so this class extends through \(K/49\). Square exclusion by
Möbius inversion counts 127,491,493 and 2,601,831 fields respectively.

## Checks

For the first 128 labels the replay enumerates the short primitive
ideals by their roots modulo twice the norm. It lifts each root to
the square ideal, also after translation by a power of P, and verifies
that both sets give the same reduced classes. For speed in these
small controls it uses the least exponent with \(5^e>\sqrt{|D|/3}\).
At \(q=80\), directly enumerating \(2^{40}\mid y\) in the translated
forms gave exactly 256 oriented points in 1,362 forms. All came from
the principal representatives.

For full counts the replay switches to equivalent reduced forms.
There a point can move onto the axis \(y=0\), so that axis is
included once up to sign. The parity and weighted words agree with
literal counts of \(5x^2+12y^2=N\) on all 512 labels. Every prime had
exactly one pair. The correction counts below remove that known
pair from every label before taking parity.

| q | Primes | Marks | Labels with odd correction | All pairs |
|---:|---:|---:|---:|---:|
| 4 | 47 | 53 | 75 | 247 |
| 8 | 46 | 49 | 79 | 293 |
| 12 | 39 | 40 | 88 | 340 |
| 16 | 24 | 26 | 102 | 394 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddensecompose.py
~~~
