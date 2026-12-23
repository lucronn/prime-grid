# Can shifts by one quarter of the exponent supply a cheap witness?

## Protocol · December 20, 2026

The [short order](prime_norm_window_wheel_vieta.md) can remove
almost one quarter of the square ladder if a starting value
of the correct two-adic order is supplied. The [sampling
bound](prime_norm_window_wheel_sharedorder.md) leaves fixed
formulas open. Test the prime-researcher agent's obstruction
for the [direct panel](prime_norm_window_queueprice.md),
where \(r=166096404,\ T=2^{r/4},\ L=T^4\) and
\(N=f(T),\ f(Z)=Z^8+uZ^4+1,\ u=3\bmod6,\ 3\le u<2^{2078}\).

1. Prove or disprove that the degree-eight field generated
   by a root of \(f\) contains no fourth root of a positive
   nonsquare rational. Include the exceptional case where
   \(u-2\) is square. Turn a formal obstruction into a
   physical modular one for a numerator and denominator of
   degree at most seven. Bound coefficient heights separately
   for every \(q=2^j,\ 2\le j\le15\) when the rational
   base has positive numerator and denominator below
   \(2^{2078}\). Compare ordinary reduction with shifting
   the powered expression into a centered Laurent range.
   Require independent evaluation on toy moduli, both signs
   of the shifts, negative coefficients, and failures when
   the height or base restrictions are absent.
2. On all \(r=8,12,16,\ 3\le u\le225,\ u=3\bmod6\),
   verify the actual square-root identities and their
   cheap Jacobi tests by direct substitution, ordinary
   Jacobi symbols and trial labels. Test the minus sign
   in the symbol at \(L-1\) independently of the square
   identity. Check the one-bit shorter endpoint and the
   trivial base-nine control. Never drop a prime based
   on these signs. Avoid the held-out ranking labels.
3. Check a second route using complete ray classes to
   force high power residuosity of a fixed positive
   nonsquare rational at primes one modulo \(2^j\).
   Prove the necessary field-degree bound and test its
   group estimates on explicit affine groups through
   \(j=5\), including the exceptional base two. State
   the quantifier on the prime ideals. A sparse family
   may have extra constraints.
4. Price ideal savings against the matching full ladder,
   including candidate selection and independent proof.
   One low-priority M4 thread, no production labels, GPU,
   training or cloud.

## Result

In this representation, a positive nonsquare rational cannot
have a fourth root given by a quotient of two degree-seven
polynomials with integer coefficients of magnitude at most
\(2^{10378943}\). This is a modular obstruction at the actual
size. It covers 2, 3 and 6. A related bound works through
16,384th roots with smaller coefficients. Some candidate-specific
bases admit square roots immediately, but these save at most one
square before overhead.

### The field obstruction

The prime-researcher agent proposed the field argument and
the modular lift. Let \(\lambda\) be a root of
\(Y^2+uY+1\), \(K=\mathbb Q(\lambda)\),
\(w^2=\lambda,\ K_1=K(w)\), and
\(\theta^2=w,\ K_2=K_1(\theta)\). The discriminant
\(u^2-4\) lies strictly between \((u-1)^2\) and \(u^2\)
for \(u\ge3\). Both embeddings of \(\lambda\) are negative,
so \(K_1/K\) is quadratic.

If a nonzero \(a\in K\) is a square in \(K_1\), expanding
\((x+yw)^2\) shows \(a\) is a square in \(K\) or
\(\lambda\) times one. Thus both real signs agree, and the
rational norm of \(a\) is a square. The corresponding
square-or-\(w\)-times-square test holds from \(K_1\) to
\(K_2\) once the second quadratic step is established.

If \(w\) were square in \(K_1\), its norm \(-\lambda\)
would be square in \(K\). Write \(-\lambda=\eta^2\).
Then \(\eta\) is an integral unit. Norm \(+1\) would give
\(\operatorname{Tr}(\eta)^2=u+2=2\bmod3\), impossible.
So \(\eta\) has norm \(-1\), opposite real signs and
\(K_1=K(i)\), where \(w=\pm i\eta\). Dividing by
\((1+i)^2=2i\) would now make \(\pm\eta/2\) a square
in \(K_1\), contrary to the sign test. This includes
\(u-2\) square. Thus \(K_2\) has degree eight and \(f\)
is the minimal polynomial of \(\theta\).

Let \(b>0\) be rational and nonsquare. If \(\sqrt b\)
belongs to \(K_2\), then either it is in \(K_1\) or
\(bw\) is square in \(K_1\). The latter would again force
\(-\lambda\) square by taking the norm of \(bw\), and then
\(\pm b\eta/2\) square by dividing by \(2i\), impossible.
A square root of \(b\) in \(K_1\) must be in \(K\) by
positivity. Write it as \(z\). Its two real signs differ
and its norm is \(-b\), so \(z\) is not square in \(K_1\).
If it became square in \(K_2\), then \(zw\) would be square
in \(K_1\). Its norm \(-b\lambda\) again forces
\(-\lambda=\eta^2\), because \(b=z^2\). But
\(\pm z\eta/2\) has rational norm \(b/4\), a nonsquare.
This rules out any fourth root. An odd-degree extension
cannot create such a root since adjoining it has degree
dividing four by successive quadratic extensions.

### From a modular formula to an identity

Take \(b=B/D>0\) nonsquare, \(B,D<2^{2078}\) positive
integers. Let \(P,Q\) have degree at most seven and integer
coefficient magnitudes bounded by \(H=2^h\), with \(Q(T)\)
a unit modulo \(N\). An asserted \(q\)-th root, \(q=2^j\)
with \(j\ge2\), implies
\(DP(T)^q-BQ(T)^q=0\bmod N\).
The initial polynomial has coefficient sum in absolute
value at most \((B+D)(8H)^q\). Reduction by \(f\) uses
\(Z^m=-uZ^{m-4}-Z^{m-8}\) at \(m\ge8\), costing a
factor at most \(1+u\) per level. Ordinary reduction
has depth \(7q/4-1\).

The centered version first multiplies the entire powered
expression by \(Z^{-4d}\), \(d=\lfloor7q/8\rfloor\).
Both \(T\) and \(\theta\) are units. Exponents range from
\(-4d\) through \(7q-4d\le4d+7\). At negative exponents
use \(Z^m=-uZ^{m+4}-Z^{m+8}\), which never overshoots
degree seven. Both directions now have depth at most \(d\).
This shift minimizes the worst of the two reduction depths
because an interval at depth \(d\) has width at most
\(8d+7\).

The final remainder \(R\) has degree at most seven.
For either depth \(d\), enforce
\[
    2079+q(h+3)+2078d\le41524100 .
\]
Then its absolute coefficient sum is below \(T/2\).
Since \(|R(T)|<T^8/2<N\), the congruence gives integer
zero. Reduction modulo \(T\), followed by division by
\(T\) and repetition, forces every coefficient to vanish.
At \(\theta\) the denominator is nonzero by its degree.
Hence \(P(\theta)/Q(\theta)\) would be a \(q\)-th root,
contradicting the fourth-root obstruction.

| \(q\) | Ordinary maximum \(h\) | Centered maximum \(h\) |
|---:|---:|---:|
| 4 | 10,377,385 | 10,378,943 |
| 8 | 5,186,872 | 5,188,431 |
| 16 | 2,591,616 | 2,593,305 |
| 32 | 1,293,988 | 1,295,741 |
| 64 | 645,174 | 646,960 |
| 128 | 320,767 | 322,569 |
| 256 | 158,564 | 160,374 |
| 512 | 77,462 | 79,276 |
| 1,024 | 36,911 | 38,727 |
| 2,048 | 16,635 | 18,453 |
| 4,096 | 6,498 | 8,315 |
| 8,192 | 1,429 | 3,247 |
| 16,384 | — | 713 |
| 32,768 | — | — |

Dashes denote failure of this sufficient height bound
even for \(H=1\). A concrete escape outside the height
condition is \(T=2,u=9,N=401,\ 31^4=18\bmod401\).
Dropping nonsquareness also allows the identity \(2^4=16\).
The result constrains explicit short radical representations.
A high power residue need not come with such a formula.

### Square roots and one saved bit

Set \(V=2^{r/2}\). At the candidate modulus,
\[
 ((L+1)/V)^2=2-u,\quad ((L-1)/V)^2=-2-u,\quad
 (2L+u)^2=u^2-4 .
\]
The first two roots multiply to the third. Since
\(N=1\bmod8\), the denominators have positive Jacobi
symbol and quadratic reciprocity gives
\[
 \left(\frac{L+1}{N}\right)=\left(\frac{2-u}{L+1}\right),
 \qquad
 \left(\frac{L-1}{N}\right)=\left(\frac{u+2}{L-1}\right).
\]
For the second reduction \(L=1\bmod L-1\). Using the
sign of the corresponding **square** instead of the
residue of \(N\) gives an incorrect symbol. Applying
reciprocity again reduces the calculation to \(2^r\)
modulo the small odd integers \(u-2,u+2\). A negative
sign forces the corresponding squared base to return
minus one at \((N-1)/4\) on prime inputs. The Vieta
condition for \(F=L/2\) certifies such a pass throughout
the direct panel. The trivial base nine always works
at that endpoint because \(9^{(N-1)/4}=3^{(N-1)/2}\).

Of 114 small inputs, 22 were prime by trial division.
At least one of the three signs was negative on 75
inputs including 17 primes. All 134 negative signs
led to correct tests, and the wrong minus convention
gave 78 errors. For the two larger toy exponents
\(C=L/4>225\). At \(r=8\) any negative norm would
need \(d\le3,\ 7\le B\le d+2\), impossible. All
114 base-nine controls agreed. These tests use no
ranking or guaranteed exclusions based on the signs.

### Full ray classes

There is also a limit on forcing \(b\) to be a high
power using a complete ray class over a small number
field. Let \(q=2^j,\ j\ge3\), and let \(E\) be the
splitting field of \(X^q-b\) for a fixed positive
nonsquare rational \(b\). Its Galois group acts on root
indices by \(z\mapsto az+c\bmod q\), \(a\) odd.
The projection to \(a\) has order \(q/2\). The kernel
of translations has order \(m\ge q/2\). Indeed, if
\(m\mid q/4\), the positive fourth root would be in the
abelian cyclotomic field. Its real quartic field is
nonnormal since \(X^4-b\) is irreducible over the
rationals and has complex roots. Irreducibility follows
from the binomial criterion for a positive nonsquare.
If some odd prime valuation of \(b\) is odd,
\(\sqrt b\) ramifies there and cannot lie in the dyadic
cyclotomic field, so \(m=q\).

In an abelian subgroup with translation part of size
\(h\), every \(a\) must satisfy \(a=1\bmod h\).
For \(h\ge2\) at most \(q/h\) slopes remain, and for
\(h=1\) at most \(q/2\). The subgroup has size at most
\(q\). Thus its index is at least \(q/4\), strengthened
to \(q/2\) in the odd-prime case.

Suppose **every** unramified degree-one prime ideal in
one nonempty ray class of a degree-\(d\) number field
\(K'\), apart from finitely many exceptions, has rational
prime below it congruent to one modulo \(q\) with \(b\)
a \(q\)-th power. Such primes split completely in \(E\).
Adjoin \(E\) to the ray class field. By Chebotarev over
\(K'\), every conjugacy class lifting the specified ray
element occurs among degree-one prime ideals, since higher
residue degrees contribute density zero. All these lifts
act trivially on \(E\). Taking quotients shows the kernel
over the ray class field also fixes \(E\). Thus
\(EK'/K'\) is abelian and its group restricts to a subgroup
of index at most \(d\) in \(\operatorname{Gal}(E/\mathbb Q)\).
Consequently \(d\ge q/4\) or \(d\ge q/2\) as above.
In particular a full quadratic ray class cannot force
sixteenth powers of two, or eighth powers for a base
having an odd valuation at an odd prime. The sparse
direct progression can carry additional information
beyond a ray class.

### Controls and costs

The [integer replay](prime_norm_window_wheel_quarterroot.py)
checked 288 signed polynomial reductions at 1,152 evaluations,
including 1,080 invertible denominators and 291 cases within
the lift bound. For \(q=8,16,32\), full affine groups had
orders 32, 128, 512. At base two, compatibility of
\(\sqrt2=\zeta_8+\zeta_8^{-1}\) requires
\(c=(a^2-1)/8\bmod2\), giving orders 16, 64, 256.
The program checked closure, the slope counts and
commuting subgroups of size \(q\) in all six groups.

Even granting one saved square per primary and replay
on all 1,926,362 ideal trials saves only .14916 T4-day
at .0066899224 s per square. This grants free Jacobi
selection and identical correction costs despite the
larger multipliers. The known base nine already gives
the same formal first-step saving. There is no validated
incremental saving against that control. The [direct
calendar](prime_norm_window_queueprice.md) with full CPU
sieving, transfers, independent replay and 75 reserve days
stays near 138,000 years at .50. No production label
or prime rate was inferred.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -u prime_norm_window_wheel_quarterroot.py
~~~

One low-priority M4 thread used .25 CPU and .27 wall
seconds, peak 21,463,040 bytes. No GPU, cloud or training.
