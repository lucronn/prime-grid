# Four ordinary theta coefficients modulo three for CM level three

Let \(S=2^u s\), where \(u\ge4\), \(s>0\) is odd and \(3\nmid s\).
Write \(n=1+58S^2\), so \(n\equiv2\bmod3\) is nonsquare. Put
\[
 r_D(n)=\#\{(x,y)\in\mathbf Z_{>0}^2:x^2+Dy^2=n\},\qquad
 A=r_2(n),\quad H_j=r_{58\cdot4^{j+1}}(n),\quad 0\le j\le3 .
\]
The test is
\[
               \boxed{A\equiv H_1\equiv H_2\equiv H_3\ne0\pmod3}.
\]
Every prime passes. Failure proves compositeness. If \(n\) is
fourth-power-free, passing is equivalent to **all prime exponents
odd and every prime divisor represented by \(x^2+3712y^2\)**.
The representation condition is [CM level three](proth_cm58depth.md).
A pass still requires a primality proof.

For \(\theta(z)=\sum_{m\in\mathbf Z}z^{m^2}\), the coefficient
of \(z^n\) in \(\theta(z)\theta(z^D)\) is \(4r_D(n)\equiv r_D(n)\bmod3\).
All five forms have no axis points at \(n\). The four inputs
use \(D=2,928,3712,14848\). The last three also equal coefficients
modulo three of the single product for \(D=14848\) at indices
\(16n,4n,n\), respectively. Repeatedly divide the even first
coordinate by two and the equation by four. The auxiliary count
\(H_0\) at \(D=232\) serves to explain the test. These formulas
remove the [coordinate weights](proth_cm58theta.md). Fast
coefficient extraction at the prize exponent remains open.
[Single-thread replay](proth_cm58forms.py)

## Splitting the divisor counts

Every \(p\mid n\) splits in \(\mathbf Q(\sqrt{-58})\), since
\((58S)^2\equiv-58\bmod p\) and \(p\nmid58\).
The [two types](proth_diffusion_fareyphase.md) give
\(p=g b^2+(58/g)c^2\), with \(g=1,29\) and \(b\) odd.
Reduction modulo eight gives \(p\equiv1,3\) for \(g=1\) and
\(p\equiv5,7\) for \(g=29\). Hence the genus sign is
\(\chi(p)=(-2/p)\), positive precisely on the principal type.
The [Euclidean norm count](proth_diffusion_fareyternary.md) gives
\[
              2A=\sum_{d\mid n}\chi(d).
\]
Orient the ideal over each \(p\) by \(1+S\sqrt{-58}\) and use
the additive cyclic phase \(\ell(d)\) modulo eight. Its reduction
modulo \(2^j\) vanishes exactly when \(2^j\mid c\) on the typed
row for \(d\). The total phase vanishes and complementary divisors
have opposite phases.

In the [norm bijection](proth_diffusion_fareywhole.md) each
nontrivial pair contributes a point of second coordinate
\(y=|bq-cr|=|2bq-S|\), with \(q=(gbS\pm c)/d\).
As \(2^{j+1}\mid S\) and \(b,d\) are odd, the condition
\(2^{j+1}\mid y\) is equivalent to \(2^j\mid c\).
The trivial pair has \(y=S\) and zero phase. Consequently
\[
 2H_j=\#\{d\mid n:\ell(d)\equiv0\bmod2^j\},\quad
 2H_0=\tau(n),\quad 4H_1=\tau(n)+E,\quad E=\sum_{d\mid n}(-1/d).
\]
The last identity uses \((-1/d)=(-1)^{\ell(d)}\) by the typed
row modulo four.

Suppose all exponents are one or three. Any nonprincipal prime
forces \(A=0\) by cancellation. Otherwise \(A=\tau(n)/2\) is
a unit modulo three. At the first failed phase level \(j\),
all phases vanish modulo \(2^{j-1}\). A prime with nonzero
phase modulo \(2^j\) has equally many even and odd exponent choices
in a divisor. Exactly half the divisors then have zero phase
modulo \(2^j\), giving \(H_j=A/2\not\equiv A\bmod3\).
If all phases vanish then every count equals \(A\).

Now allow one or more exponents two. For \(A\) to be nonzero
modulo three, every odd-exponent prime must be principal and
every squared prime nonprincipal. Also \(3\mid\tau(n)\).
Any odd-exponent prime congruent to three modulo four makes
\(E=0\). Any squared prime congruent to one modulo four makes
\(3\mid E\). In the remaining case \(E=2A\), by the local
divisor sums. Thus \(H_1\) is either zero or \(A/2\) modulo
three and the test rejects.

For \(T=2^{26}\) raw labels with sieve bound \(B=2^{24}\),
assume the uniform-unit upper bound
\(\Pr(p^a\mid n)\le2/[p^{a-1}(p-1)]\) for \(p>B\).
Then the expected number of repeated-factor passes is at most
\(2T/B^2<4.77\cdot10^{-7}\) using \(a=3\), since cubes can pass.
Extra passes outside the CM criterion cost at most
\(2T/B^3<2.85\cdot10^{-14}\) using \(a=4\).
Both follow by summing \(1/[m(m-1)]\) over integers \(m>B\)
after bounding the other powers by \(B^{2-a}\).
These are conditional estimates. The cube bound uses an extra
assumption beyond the [earlier fourth-power model](proth_diffusion_fareyraw.md).

## Formal closure and linear compression

For each prime of exponent \(e\), genus bit \(g\) and phase \(b\),
multiply \(2A\) by \(\sum_{a=0}^e(-1)^{ga}\) and multiply
\(P\) by \(\sum_{a=0}^e X^{ab}\) over
\(\mathbf F_3[X]/(X^8-1)\), starting both products at one.
Track total genus and phase together with the desired decision.
On total class zero,
\(H_j=2\sum_{2^j\mid r}[X^r]P\bmod3\) for \(0\le r<8\).
One exponent three can be simulated by two formal primes of
classes \((g,b)\) and \((0,2b)\) by
\(1+x+x^2+x^3=(1+x)(1+x^2)\). This preserves the total class
and decision.

Closure over all sixteen classes with unit exponents reached
1,002 states. Normalize all counts by \(H_0\). Then
\(A/H_0\in\{0,1\}\) independently of exactly fourteen phase
triples
\[
 (H_1,H_2,H_3)/H_0\in
 \{(1,1,1),(1,1,2),(1,2,j),(2,j,j'): j,j'\in\mathbf F_3\}.
\]
Allowing squares reached 2,226 states with 111 five-count
profiles at total class zero and 73 projections onto the four
test coordinates. For each of the 40 projective directions
\(v\in\mathbf F_3^4\), at least one of \(\mathbf1+v,\mathbf1-v\)
is a failing projection. A linear map of rank below four has
a kernel containing one of these directions, hence a collision
with the passing vector \(\mathbf1\) even with arbitrary subsequent
decoding. The obstruction applies to this formal class model.
Realization of every profile by the actual labels is open.

## Forced residues

The nonprincipal primes \(31,37,61\) have representations
\(29+2c^2\) for \(c=1,2,4\), giving phase valuations \(0,1,2\).
When each occurs to exponent one, their eight subset sums fill
the eight phases exactly once, for either orientation of each
prime. This remains uniform after adding any cofactor phases.
Thus \(A=0,\ H_j=\tau(n)/2^{j+1}\), with residue vector
\[
 (A,H_0,H_1,H_2,H_3)\equiv(0,a,-a,a,-a),\qquad a=\tau(n)/2\bmod3 .
\]
The vector vanishes exactly when some remaining exponent is
two modulo three. In particular \(59^2\parallel n\) suffices.

For \(s=3073+6i,\ 0\le i<2^{26}\), the replay used CRT on
\(29S\equiv\pm c\bmod p\) with optional
\(S\equiv\pm(1+59\cdot30)\bmod59^2\), checking exact exponents
at the next powers. At \(u=12\) the triple occurs 7,108 times,
three with the extra square. The first triple at \(i=1218\)
has \(n=31\cdot37\cdot61\cdot1498763191727\).
At \(u=166096403\) the triple occurs 7,106 times, eight with
the extra square at indices
\(15511821,26195010,31862078,32056180,49127838,49321940,54989008,65672197\).
All these raw labels already have small sieve factors.

## Independent checks

Direct positive lattice scans matched all 360 counts on
72 labels with \(u=4,5,6,\ s=1+6i,\ 0\le i<24\).
At \(u=12,\ s=3073+6i\), independent CRT roots of \(-D\)
and Cornacchia verified all five counts at the two
[collision labels](proth_cm58theta.md).

| \(i\) | Prime factors | \(A\) points | \(H_0\) points | \((A,H_0,H_1,H_2,H_3)\) |
|---:|---|---|---|---|
| 1203 | 230930813, 446253013 | none | (1,21075968), (151602431,18577688) | (0,2,2,2,2) |
| 1369 | 98443249, 1259270417 | (193270635,208102298), (279145749,151730554) | (1,23115776), (287865601,13309976) | (2,2,2,2,2) |

At \(u=9,\ s=3073+6i,\ 0\le i\le11070\), factor-based
controls on 11,071 labels saw 25 of 28 normalized squarefree
profiles. The gate and exact CM screen agreed throughout,
retaining all 1,791 primes and 144 composites. The final
replay used 0.402 internal CPU seconds, 0.51 seconds elapsed
and 36,421,632 peak resident bytes. GPU use was zero.
These timings include reduced examples and small-factor CRT checks.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58forms.py
~~~
