# Reversing the small directions misses a long interval of divisors

Every genuine nontrivial point in a nonsingleton progression of
the [aggregate calculation](proth_diffusion_fareyaggregate.md) has
smaller divisor \(d\) in one of two ranges
\[
     \boxed{d\le936\,882\,815
        \quad\text{or}\quad
        d>\frac{2^{u-1}}{9\cdot402\,656\,251}>2^{u-33}.}
\]
In particular **all the intermediate factors require the singleton
part of the calculation**. There are two such actual points on
previously unresolved labels below. The small directions can be
reversed without scanning \(2^{110\,730\,955}\) seeds. A direct
implementation still has more than \(2^{58}\) possible primitive
directions. [Replay](proth_diffusion_fareyreverse.py)

## One parameter pair determines the offset and discriminant

Write \(u=166\,096\,403,\ N=2^{u-1},\ s=3073+6i,\ 0\le i<2^{26}\),
\(M=s_{\max}=402\,656\,251,\ n=1+232N^2s^2\).
Use the oriented coordinates \(X=1+4z,\ j>0\),
\(X^2+232j^2=n\). The known point has \(j=Ns\) and is excluded.
A singleton here refers to a progression of length one **before**
the final square-label test. In the aggregate calculation, two or
more terms imply a direction \((U,V)\) with
\[
 |U|<8M,\quad 0<V<M,\quad
 \beta=\frac{XU+58jV}{N}\in\mathbb Z .
\]
The step in \((z,j)\) is \(N(U,V)\). The initial direction
\((w,q)\) uses \(w=q\theta-rT\) for coprime \(r,q\),
\(\theta=-58j/X\bmod T\) even
and \(T=2^{110\,730\,955}\). Consequently \(\gcd(w,q)=\gcd(T,q)\)
is a power of two, and \(\nu_2(w)>\nu_2(q)\).
The subsequent scaling is dyadic. Thus
\((U,V)=g(2h,l)\) where \(g\) is a power of two, \(l\) is
positive odd, \(\gcd(h,l)=1,\ |h|<4M,\ l<M\).
The case \(h=0\) would force \(j=0\bmod N/(2g)\).
The offset calculation below then gives just the known point.

For each primitive direction use the **largest** power of two \(g\)
satisfying \(g|h|<4M,\ gl<M\). Enlarging the original multiplier
this way preserves integrality of \(\beta\). Define
\[
  R=N/(2g),\quad Q=8h^2+29l^2,\quad
  E=lX-8hj,\quad L=hX+29lj=R\beta,\quad \alpha=g^2 Q .
\]
The identity
\[
         8L^2+29E^2=Qn
\]
implies \(29E^2=Q\bmod8R^2\) and \(E=l\bmod4\).
There is exactly one such root modulo \(4R^2\). In fact writing
\(E=l+4t\) gives the simple lift
\(58t^2+29lt-h^2=0\bmod R^2\). Since
\[
             |E|<48NM^2<2R^2,
\]
only the centered root is possible. This uses \(N>96M^4\).
Now set
\[
 \Delta=\frac{Q-29E^2}{8R^2},\qquad
 \beta^2-116\alpha s^2=\Delta .
\]
No further discriminant choices are needed. The size bounds give
\(\alpha<157M^2\) and \(0\le-\Delta\le116\alpha M^2<2^{131}\).
For \(\Delta<0\) the [small Pell solver](proth_diffusion_fareyaggregate.py)
therefore applies directly, using the factorization of
\(116\alpha<2^{73}\) and \(-\Delta\). Its convergent limit
is \(\sigma M<2^{66}\) with \(116\alpha=D\sigma^2,\ D\)
squarefree. No loop over powers of a fundamental unit is required.

For each candidate \((s,\beta)\) form
\[
             X=\frac{8hR\beta+29l E}{Q},\qquad
             j=\frac{lR\beta-hE}{Q}.
\]
Check integrality, orientation, label, support and layer. Each
direction also gives at most one original seed, since
\(j/X=-h/(29l)\bmod T\) by \(T\mid R\), and the map between
seeds and slopes is bijective. This provides an alternative
check by running the forward solver at just that seed.

### Which recovered points are nonsingletons?

The primitive direction here is the same as the last convergent's.
Indeed with \(Y=NM/T\), the old direction satisfies
\(q\le Y,\ |w|Y<T,\ w=q\theta\bmod T\), while \(2h=l\theta\bmod T\).
The determinant \(wl-2hq\) is divisible by \(T\), and
\[
       |wl-2hq|< TM/Y+8MY<T
\]
at the stated scale. Thus the directions are proportional.
The reduced convergent has \(q=l,\ w=2h\), since any common
factor of the proportionality would divide both \(q\) and
\(r=(q\theta-w)/T\). Here \(l\theta-2h\) is a multiple of \(T\).

At a recovered point let \(g_0=N/\gcd(N,2L)\). The progression
through it has step \(Ng_0(2h,l)\). To see this, in the parameter
of the initial line set \(B=N/T\). Relative to the given point
the quadratic congruence becomes
\[
      t(Qt+2L/T)=0\bmod B^2 .
\]
If \(B\mid 2L/T\) the solutions are precisely multiples of \(B\).
Otherwise, with \(a=\nu_2(2L/T)<\log_2 B\), the roots through
zero form the multiples of \(B^2/2^a\). The other progression
is \(-Q^{-1}(2L/T)\) modulo the same stride. This follows by
comparing the two factor valuations since \(Q\) is odd.
Thus the progression containing the given point has a second
term exactly when one of the adjacent steps in either sign
lies in \([-4NM,4NM)\times[0,NM)\) in the \((z,j)\) plane.

### Number of directions

Take \(0<|h|<4M,\ 0<l<M\) odd in the second coordinate.
For odd \(d\) the number with both coordinates divisible by \(d\)
is
\[
     A(d)=2\lfloor(4M-1)/d\rfloor
                 \left\lfloor\frac{\lfloor(M-1)/d\rfloor+1}{2}\right\rfloor .
\]
Removing multiples of three and five gives
\(A(1)-A(3)-A(5)+A(15)=553\,410\,751\,073\,750\,000<2^{59}\).
Conversely subtract \(A(d)\) for every odd \(3\le d<M\).
Using \(\sum_{d\ge3,\ d\ {\rm odd}}d^{-2}=\pi^2/8-1<1/4\)
and \(\sum_{3\le d<M}1/d<21\), the number of primitive
directions exceeds
\((4M-1)(3M/4-22)>2^{58}\). These count the proposed loop,
including empty directions. A direct nonsquare direction can
require a root with hundreds of millions of bits of precision.

## The factor gap

Set \(S=2Ns\), \(E'=gE=VX-4Uj\), and
\(d_\pm=\gcd(n,SX\pm2j)\). The [norm bijection](proth_diffusion_fareywhole.md)
gives \(d_+d_-=n\). We have the two identities
\[
 N(\beta\pm58sE')=(X\mp116Sj)U+29(2j\pm SX)V .
\]
Both terms on the right are divisible by \(d_\pm\), since
\(X\mp116Sj=Xn\mp58S(2j\pm SX)\).
Consequently
\[
 \Delta=
 \left(\frac{\beta+58sE'}{d_+}\right)
 \left(\frac{\beta-58sE'}{d_-}\right)
\]
is a product of two integers. Here
\(\beta^2-58^2s^2 E'^2=n\Delta\) follows from the offset identity.
Also
\[
       (X\mp116Sj)^2+58(2j\pm SX)^2=n^2 .
\]
Cauchy's inequality therefore bounds
\(|\beta\pm58sE'|\le n\sqrt{\alpha/2}/N<9Mn/N\).
If the smaller divisor \(d\le N/(9M)\), the larger divisor
forces its quotient to vanish. This proves \(\Delta=0\).

When \(\Delta=0\), \(Q=29E^2\) forces \(h=29b\).
Write \(a=|E|,\ \epsilon=E/a\). Then
\(a^2=l^2+232b^2\), and the positive \(j\) branch gives
\[
   \beta=58gas,\quad
   X=(\epsilon l+232Nbs)/a,\quad
   j=(lNs-\epsilon b)/a .
\]
The other sign gives \(j<0\) since \(N>|b|\).
For \(h=0\) this leaves only \(j=Ns\). Otherwise
\(\gcd(a,2b)=1\) and \(SX-\epsilon 2j=2bn/a\).
Thus \(a\mid n\) and one of the gcds equals \(n/a\).
Since \(a\) is small it is the smaller divisor, and
\[
             d=a\le\sqrt{\alpha/29}
                     < M\sqrt{157/29} .
\]
This proves the displayed gap. In this branch
\(s=\epsilon b/(lN)\bmod a\), a single ordinary divisor
progression. Enumerating the [two positive forms](proth_diffusion_fareypool.md)
up to 936,882,815 suffices for this part.

## Two actual singleton witnesses

Search \(p=b^2+58\) for odd \(32769\le b<34000\).
The following two labels pass the [earlier mask](proth_diffusion_fareybelt.md).
Each prime gives two label starts modulo \(p\), with at most
one hit at each start since \(p>2^{26}\).

| \(b\) | \(p\) | Starts | In-pool index | \(s\) | \((n\bmod p^2)/p\) |
|---:|---:|---|---:|---:|---:|
| 32,845 | 1,078,794,083 | 37,984,188 and 681,210,843 | 37,984,188 | 227,908,201 | 1,016,454,717 |
| 33,049 | 1,092,236,459 | 14,881,123 and 713,275,492 | 14,881,123 | 89,289,811 | 381,137,242 |

Trial division and FLINT independently verify the two primes.
The replay recovers both starts by a modular square root and
by the form \(b^2+58\), then checks \(bS+1=0\bmod p\) and the
table's residue by direct powering of the original expression.
At each index, direct powering also excludes every one of the
82,024 odd primes through \(2^{20}\) and the 26,574 earlier
thin primes. Each new prime resolves exactly one previously
unresolved label. Relative to that mask, the pair gives
**50,438,657 excluded and 16,670,207 unresolved**.
These totals apply before any additional sieves.

For these two points \(j=((b^2-58)Ns+b)/p\) is positive odd.
Both factors lie in the gap, so both points are singletons
already in the first retained layer. The count of rejected
labels uses ordinary trial arithmetic.

## Moving powers of two into the labels

Replace \(u\) by \(u-r,\ N\) by \(N'=N/2^r\), and \(s,M\)
by \(s'=2^r s,\ M'=2^r M\). The norm, the seed modulus \(T\),
and \(Y\) are unchanged. The original grouping requires
\(T\mid N'\), hence \(0\le r\le55\,365\,447\).
Every retained divisor \(1<d\le M'/2\) then has a nonsingleton
progression before the final label filter.

Indeed use the [divisor orientation](proth_diffusion_fareycoset.md)
\(d=g_1 b^2+(58/g_1)c^2,\ D=g_1 b^2-(58/g_1)c^2\)
with \(b,c>0\). Keep its orientation fixed and change \(s'\)
by \(+d\) or \(-d\), choosing a value still in \([1,M']\).
The resulting lift is integral since the divisor congruence is
unchanged. The displayed sign of its second coordinate depends
only on \(D\), since \(D\) is nonzero and \(N'>bc\).
The primitive direction in \((z,j)\) is, up to signs,
\((58bc,|D|)\). Its components are coprime by the primitive row
conditions. Its horizontal magnitude is below \(4d\), and its
vertical magnitude is at most \(d\).

For this shift even at \(N'=T\), the direction solves
\(w=q\theta\bmod T\). This follows directly from the rational
slope identity of the divisor row. Its determinant against the
chosen convergent has magnitude below \(2Y^2+T/2<T\), since
\(4d\le2M'\le2Y\) and \(|D|\le M'/2\le Y/2\).
Thus the two lifts lie on the same line.
They differ by exactly \(N'/T\) line steps. The quadratic
congruence above puts them in the same root progression. In the
polynomial \(t(Qt+c)\bmod (N'/T)^2\) centered at one lift, the
other has \(t=\pm N'/T\), so \(N'/T\mid c\). All roots are
then the multiples of \(N'/T\). The retained layer test is constant
for \(H\le u-r-1\). The original label filter must still
require \(s'\) a multiple of \(2^r\).

At the largest shift this covers divisors through
\(2^{55\,365\,474}\). Enumerating the enlarged direction rectangle
costs \(O(2^{2r}M^2)\) choices, and the rational rows alone use
\(O(2^r M)\) ordinary form entries. The inverse root uniqueness
bound above used the original \(M,N\); it need not extend to
these enlarged rectangles. A control at \(u=34,\ M=13,\ d=31\)
changed a progression of length one to length four with \(r=3\).

## Controls and cost

The replay tested 52,366 primitive directions across four
smaller pools. It recovered all ten genuine points in
nonsingleton progressions and distinguished the other 320
singleton points by comparison with full divisor lifting and
the forward algorithm. For the curved [collision example](proth_diffusion_fareycentral.md)
at \(u=13\), supplying the offset at that smaller precision
recovered the two original labels by the Pell branch.
The low-priority single-thread M4 replay used 0.7385 internal
CPU seconds, 1.02 seconds elapsed and 59,883,520 peak resident
bytes. The search and earlier checks were additional. GPU and
Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyreverse.py
~~~
