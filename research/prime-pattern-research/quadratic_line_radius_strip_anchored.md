# Sieve a complete triangular sum by its center

## Protocol · 2026-12-19

For \(A=16\bmod24\) test every positive label
\(N=A-3u^2\) with odd \(u>0\). Its mark is
\(f(N)=\tau(N)/2\bmod2\). The [complete sum](quadratic_line_radius_strip_triangles.md)
is a single square test. Try to force odd parity after excluding
small primes by choosing the center. Require an exact sum on
all survivors, including imprimitive representations. Separately
check whether that bit can belong entirely to composites.

* For squarefree \(S\mid A\), \((S,6)=1\), derive the result
  after removing all \(u\) sharing a prime with \(S\). Test
  wheel sets drawn from 5, 7, 13, 19 and 37, with all valuation
  patterns through two, at the first two compatible multiples
  coprime to the wheel after extracting those powers. Test
  whether inert partners cancel every correction. Include
  singleton sets that fail this condition. For every possible
  \(p=13\bmod24\) through \(2^{24}\), check whether one of
  the first small primes in each of two specified residue sets
  is inert for \(-3p\). Include composite \(p\) in this test.
* Try instead \(A=104b\), odd \(b=2\bmod3\),
  \((b/13)=-1\). Compare the sum over \(13\nmid u\) with
  the positive representations \(8b=y^2+39w^2\) and the
  parity of \(\tau(b)/2\). Use every such \(b\le4096\),
  also checking the entire wheel through 13 whenever the
  other primes have no roots. Count the losses on clipping
  to the upper half by size. Verify the local conditions
  through 251 and the exact number of lifts at small moduli.
* For \(b=\ell r^2\) take the eligible primes \(\ell\le83\)
  and \(r=17,19,37,61,109\) distinct from \(\ell\).
  Separate the slice \(r\mid u\), where every surviving
  label is composite. Test the exceptional contribution
  when \(r=13\bmod24\). Seek an odd primitive complement.
  Charge generation of any large auxiliary prime explicitly.
  Reject the method as a route to a single prime if its entire
  parity can come from a computable composite slice or if
  restricting to the certified progression is still unpriced.
  Use one low-priority M4 process and toy labels only.

## Removal of a known set of prime factors

Let \(S>1\) be squarefree, coprime to six and dividing \(A\).
At these primes, sieving the labels is equivalent to
\((u,S)=1\). For every \(p\mid S\) with \(p=13\bmod24\)
define
\[
 R_p=\#\{u,y>0\text{ odd}: A=3u^2+p y^2,\ (u,S/p)=1\}.
\]
Then the parity after the sieve is exactly
\[
 \boxed{\displaystyle
 \bigoplus_{\substack{u>0\ {\rm odd}\\(u,S)=1}} f(A-3u^2)
    =\sum_{\substack{p\mid S\\p=13\bmod24}} R_p\pmod2 .}
\]
Negative arguments have value zero. The right side can
include \(p^3\mid A-3u^2\), even where that marker itself
vanishes. It is a correction for scaling.

To prove it let \(B\) be the product of \(p\mid S\) with
\(p^2\mid A\). First remove the primes of \(B\) by
inclusion-exclusion. For \(d\mid B\), write \(u=dv\).
The [square identity](quadratic_line_radius_strip_hecke_local.md)
gives
\[
 f(d^2n)=f(n)+\sum_{p\mid d}[n=p y^2\text{ for some }y>0].
\]
The full sums at \(A/d^2\) all equal the square test at \(A\),
so they cancel for \(B>1\). If \(B=1\), the square test is
zero because a prime of \(S\) divides \(A\) exactly once.
For each correction at \(p\mid B\) group terms by their
original \(u\) and \(N=A-3u^2=p y^2\). Necessarily \(p\mid u\)
and \(p\mid y\). For any other \(q\mid B\), \(q\mid u\)
implies \(q\mid y\). Thus the sum over \(d\) containing \(p\)
cancels unless \((u,B/p)=1\). No \(q\mid S/B\) can divide
this \(u\), since that would force \(q^2\mid A\).

Now remove any \(p\mid S/B\) from the remaining terms.
When \(p\mid u\), the label has \(p\)-valuation one, so
the marked terms are exactly \(N=p y^2\). No two such
distinct primes can mark the same term. The index \(13\bmod24\)
forces the only possible prime class in the displayed sum.
This completes the proof for mixed valuations as well.

If every relevant \(p\) has a partner \(q\mid S\) with
\((-3p/q)=-1\), every \(R_p\) vanishes. The equation modulo
\(q\) would force \(q\mid u,y\). For a full initial wheel,
take a prime divisor of \(p-6\) with this property. Such a
divisor exists by the Jacobi symbol
\[
 \left(\frac{-3p}{p-6}\right)
 =\left(\frac{-18}{p-6}\right)
 =\left(\frac{-2}{p-6}\right)=-1
\]
since \(p-6=7\bmod8\) and is coprime to six.

Two smaller covers suffice through \(Y=2^{24}\). Testing all
699,051 integers \(13\bmod24\) through \(Y\), including
composites, found a partner in each of the following sets.

* Primes \(q=1\bmod3\) through 199. These allow \(A=0\bmod q\)
  while still allowing the required label \(C\bmod q\), since
  \(-3C\) is square, including \(C=2\) at seven.
* Primes \(q\ge5\) with \((3/q)=1\) through 191. For
  \(A=16s^2\), a prime with \((3/q)=-1\) and \(q\nmid s\)
  can never divide a label. In particular, if all primes
  with \((3/q)=1\) through \(Y\) divide \(s\), the complete
  TF24 survivor parity is zero. Here take \(S\) to contain
  exactly the wheel primes dividing \(s\).

The covers can be checked by residue tables on small primes.
They say nothing about a wheel omitting some required
partners. The complete TF24 sieve means all labels free of
primes through \(Y\), at every positive size. The target
progression imposes further restrictions.

## A single active wheel prime and discriminant −39

Take \(A=104b\) with \(b\) odd, \(b=2\bmod3\) and
\((b/13)=-1\). Now \(A=8\bmod16\), so the complete sum
vanishes. At \(13\mid u\) the label has valuation one.
Substituting \(u=13w\) gives
\[
 \bigoplus_{13\nmid u} f(A-3u^2)
 =\#\{y,w>0\text{ odd}: y^2+39w^2=8b\}\bmod2
 =\frac{\tau(b)}2\bmod2 .
\]
Here and below the parameters \(u\) are positive odd.
If \((3A/q)=-1\) for every other wheel prime \(q\ge5\),
this is exactly the parity on all TF24 survivors, obtained
by transferring the marker to an integer 104 times smaller.

For the last equality use the ring of integers of
\(\mathbb Q(\sqrt{-39})\). Its elements
\((y+w\sqrt{-39})/2\) of norm \(2b\) have both coordinates
odd. If both were even, the resulting sum of two integral
squares with weights 1 and 39 could not be 2 modulo four.
Both coordinates are nonzero. The units are the two signs.
Consequently the number of positive pairs is half the
number of principal ideals of norm \(2b\).

The primitive reduced positive forms of discriminant \(-39\)
are \([1,1,10],[3,3,4],[2,1,5],[2,-1,5]\), by
\(|B|\le A'\le\sqrt{39/3}\) for reduced coefficients
\([A',B,C']\) and the usual boundary sign convention.
The primes over two represent the last two classes,
distinct inverses. An integral ideal of norm \(b\) has
one of those two classes. Indeed the inverse ideal class
represents \(b\) by its norm form, and the first two forms
take only 0 and 1 modulo three. Thus exactly one prime over
two makes that ideal principal on multiplication. The prime
over two is unique in the resulting ideal since \(b\) is odd.

Let \(I(b)\) count all ideals of norm \(b\). The symbol
\((-39/b)=(b/3)(b/13)=1\). Inert primes of odd exponent
therefore occur in even number. If any occur, \(I(b)=0\)
and \(4\mid\tau(b)\). Otherwise \(I(b)\) equals \(\tau(b)\)
divided by the odd divisor-count factors at inert primes.
There is no ramification in \(b\). Since \(b=2\bmod3\) is
nonsquare, \(I(b)/2\) and \(\tau(b)/2\) have the same parity.
A prime-researcher independently checked this argument.

## Why an odd full sieve can come entirely from composites

Let \(b=\ell z^2\) with \(\ell>Y\) prime,
\(\ell=2\bmod3,\ (\ell/13)=-1\), and \(z\) coprime to
\(6P\ell\), where \(P=P_{24}\). Suppose every wheel prime
other than 13 has the stated nonresidue property. Then the
answer is odd, including for a composite \(b\). In particular
take \(z=r^j\) with \(j\ge1\) and \(r=16777289\) prime,
\((-39/r)=-1\). The entire slice \(r\mid u\) is composite
and itself has odd parity. Indeed the smaller query with
\(z/r\) still satisfies all the conditions. At its retained
labels \(n\), \(n=1\bmod3\) and \((n/13)=(-3/13)=1\).
Thus \((-39/n)=1\), excluding \(n=r y^2\). The square
identity gives \(f(r^2 n)=f(n)\). The complementary
primitive sum is even for every such \(j\).

These conditions have simultaneous solutions of the
intended size under Dirichlet GRH. With
\(X=3^{209590328}\), choose \(j\) so that
\(L=X/(104r^{2j})\) lies between \(2^{50000000}\)
and \(2^{50000050}\). Choose a class for \(\ell\bmod 9P\)
as follows.

* Require \(A=4\bmod9\), equivalent to
  \(\ell=8z^{-2}\bmod9\), and any nonresidue at 13.
* At \(q\mid P,\ q\ne13\) choose \(A=C+3u_q^2\bmod q\)
  with \(u_q\ne0\) and \((3A/q)=-1\). There are at least
  \((q-3)/2\) choices of \(u_q\). The character sum of
  \(9u_q^2+3C\) equals \(-1\) by counting a difference of
  two squares with nonzero right side. There are at most
  two zeroes and one input zero to exclude.

The class is a unit. The [explicit GRH bound](quadratic_line_radius_strip_grh.md)
at \(3L/4,L\) gives a prime in this class. The two errors
relative to the main term total at most
\(8(9P)\log^2 L/\sqrt L<2^{-320000}\).
Then \(3X/4<A<X\). This gives conditional existence.
The auxiliary prime already needs about 15 million digits.
There is no free procedure here to generate and prove it.

At 13 the equation \(3u^2=A-C\) has two simple roots
modulo 13 since \((-3/13)=1\). At each other odd prime
except three the chosen roots are also units. They lift
to both digits. At three, \((A-C)/3=1\bmod3\) lifts to
two unit roots at every required power. Norm five modulo
eight is automatic for odd \(u\). Thus for
\(d=W^2/3\) the odd parameters occupy \(2^{1077870}\)
classes modulo \(2d\) for the actual [TF24 step](quadratic_line_radius_strip_square_budget.md).
Each class supplies over \(2^{6008935}\) points with
\(N>X/2\), using \(u<\sqrt{X/12}\) and \(d<2^{160087465}\).
The complete odd bit still mixes these and many other
labels, including smaller sizes.

## Exceptional primitive sums

For \(b=\ell z^2\) as above, \(z>1\), put
\(Z_p=z/p^{v_p(z)}\). After also excluding every \(u\)
sharing a factor with \(z\), the first formula at
\(S=13\operatorname{rad}(z)\) gives
\[
 \sum_{\substack{p\mid z\\p=13\bmod24}}
 \#\{v,y>0\text{ odd}:3v^2+p y^2=104\ell Z_p^2,\
                   (v,13Z_p)=1\}\pmod2 .
\]
Indeed the correction for 13 is even. In the representations
of \(8\ell z^2\) by \(y^2+39w^2\), removing common primes
of \(z\) by inclusion-exclusion gives the sum of the odd
answers at every \(z/d\), \(d\mid\operatorname{rad}(z)\).
For each other correction the \(p^{2v_p(z)}\) on the
right forces \(p^{v_p(z)}\) into both coordinates by
successive reduction modulo \(p\).

A surviving \(p\) must have \((p/13)=1\) by reducing at 13,
then \((\ell/p)=-1\) by reducing at \(p\). Every
\(q\mid Z_p\) needs \((-3p/q)=1\). For a single prime
power \(z=p^j\) the equation requires \(p<104\ell\).
In fact there is at most one positive pair for \(p>Y\).
The algebraic integer \(\alpha=(3v+y\sqrt{-3p})/2\)
has norm \(78\ell\). Two solutions can be conjugated
to have the same prime ideal above \(\ell\). Both contain
the ramified prime over three. Hence
\(\alpha\overline\beta/(3\ell)\) is integral of norm
\(26^2\). Every nonreal integer in this quadratic ring
has norm at least \(3p/4\), so the quotient is \(\pm26\).
The positive pair is unique if it exists. This argument
and the inert-slice test were independently derived by a
prime-researcher.

## Checks

The [replay](quadratic_line_radius_strip_anchored.py)
tested 72 anchored queries with 27,104 retained labels.
All 64 protected queries were even. Four other queries
were odd. There were 40 mixed valuation patterns, 3,007
local choices and 519 lifted equations. All 314 inputs
to the discriminant calculation matched over 39,374
positions. Of the 165 odd answers, 23 came from composite
inputs. Clipping to the top half changed 171 answers,
including 16 of the 27 queries with no other divisibility
through 13. The 35 scaled tests included 29,075 positions,
600 known composites and 28 inert scales. In 32 cases
the copied slice was odd. The other three gave an odd
primitive complement, starting at \(\ell=11,p=61\)
with \(104\ell=3\cdot19^2+61\).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_anchored.py
~~~

The replay used .86 CPU seconds, .99 wall seconds and
29,523,968 bytes peak RSS on the M4. Preliminary small
pair enumeration and an arithmetic-library check used
.28 CPU seconds and .60 wall seconds. No target powers
or training. The half-odds estimate cannot use a whole
sieve parity without acquisition on shorter intervals.
The next test is to force a unique correction directly
with a prime above the sieve instead of scaling by an
inert prime.

