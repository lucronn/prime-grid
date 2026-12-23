# Can a fixed base expose composites through early Jacobi signs?

On a reduced [product grid](grid_parallel_quotient.md), **all 512 allowed
sign and position combinations occurred among both primes and screened
composites**. A rule using just these combinations would have to keep
every one to retain every prime in the sample.

A separate argument below treats a fixed base of 3 at the full exponent.
It rules out a universal identity that rejects a unit-sign pattern on
the infinite arithmetic progression containing a row. The primes in
that argument may fall outside the finite grid and even beyond the
Proth bound. The result supplies no prize-size speedup estimate.

## Finite check

Take \(n=1+2^{30}h,\ h=402653185+6y,\ 0\le y<100000\). All satisfy
\(h<2^{30}\) and \(n\equiv17\bmod24\). Fix \(X_t=3^{h2^t}\bmod n\).
Query the Jacobi symbols of \(X_t-r\) for \(t=0,1\) and
\(r=-2,-1,1,2\). For every odd n,
\[
 \chi_n(X_1-1)=\chi_n(X_0-1)\chi_n(X_0+1).
\]
When all eight values are units, the remaining seven signs give at
most 128 patterns for each of four allowed residues of y modulo 5.

The [replay](grid_parallel_character.py) excluded 20,000 multiples of
5. At all 80,000 other positions, FLINT primality and the terminal
base-3 Proth test agreed. Direct Euler powers checked each sign at
primes. Of the 20,801 labels with a zero symbol, all were composite.
Screening through 16,411 left 17,270 positions, including just six
with a zero symbol. Each of those six gave a proper gcd.

| Nonzero symbols only | Positions | Occupied classes | Min to max per class |
|---|---:|---:|---:|
| Primes | 7,404 | 512 | 4 to 30 |
| All composites after excluding multiples of 5 | 51,795 | 512 | 70 to 135 |
| Composites screened through 16,411 | 9,860 | 512 | 6 to 32 |

The test measures coverage. It gives no out-of-sample estimate for
statistical ranking. A zero symbol means the gcd exceeds one, and a
proper gcd proves compositeness.

## Sign patterns at primes in an infinite row

Fix even \(m\ge4\), \(h_0\equiv1\bmod6\) and a positive multiple B of
6 with \(\gcd(1+2^m h_0,2^m B)=1\). Let h run over positive integers
congruent to \(h_0\bmod B\) for which \(p=1+2^m h\) is prime.
Both m and the base stay fixed. Write \(X_t=3^{h2^t}\bmod p\).

For integers \(L\ge1\), \(0\le T\le m-3\), assume
\[
 \lceil\log_2(T+1)\rceil+2+L2^{T+1}<m-T.
\]
At level \(0\le t\le T\), take any nonzero reduced rational offset
\(r=u/v,\ v>0,\ \max(|u|,v)\le 2^{L2^t}\).
Keep all such offsets except positive rational squares at levels
\(t>0\). For any d distinct retained level-offset pairs, **each
assignment of d Legendre signs to \(X_t-r\) has relative natural
density \(2^{-d}\)** among the stated primes. The finitely many
ramified primes can be discarded. For offsets restricted to
\(\pm1\), the claim holds all the way to \(T=m-3\) without the
height condition.

Omitted offsets reduce recursively by
\(X_t-c^2=(X_{t-1}-c)(X_{t-1}+c)\). The square root meets the previous
height bound. Offset zero has sign \(-1\) at level zero and \(+1\)
thereafter. These same relations hold for Jacobi signs on composite
labels when all queried values and denominators are units. Thus even
an adaptive sequence of these unit-sign queries, with choices based
on past signs and the fixed congruences, has a prime counterpart.
At \(t=m-2\) a new relation is forced at primes for the offsets
\(\pm1\), since \((X_t-1)(X_t+1)=-2\bmod p\) has sign \(+1\).

### Production parameters

Take \(m=332192810\) and \(h_0=u_x(402653185+6y_0)\),
\(u_x=1+6x,\ 0\le x,y_0<1024\). Choosing \(B=6u_x\) fixes the row
and allows y to grow. Further congruences can be imposed by taking
a suitable multiple of B that still satisfies the coprimality
condition. This includes retaining the residues of a sieve survivor
modulo the screened primes.

| L | T | Probes covered |
|---:|---:|---|
| 1 | 27 | Offsets \(\pm1,\pm2\) at levels 0 through 27 |
| 4 | 25 | Integers \(\pm1\) through \(\pm16\), 832 signs with 732 free |
| 59,000 | 11 | Integers \(0<\lvert c\rvert\le255\) for the current and two adjacent y positions |

For the adjacent positions the signs use the **same modulus** p.
With \(\Delta=\pm6u_x\), normalize \(3^{(h+\Delta)2^t}-c\) by
dividing by \(3^{\Delta2^t}\), a square. The resulting offset
\(c3^{-\Delta2^t}\) fits since \(255\cdot3^{36834}<2^{59000}\).
Probes taken modulo a neighbor's own label are outside this claim.

## Proof

Put \(\zeta=\zeta_{2^m}\), \(K=\mathbb Q(\zeta)\),
\(E=\mathbb Q(\zeta_{2^m B})\) and \(\alpha=3^{1/2^m}>0\).
We first show that the retained elements
\(R_{t,r}=\zeta^{2^t}-r\) are independent modulo squares in E.

**Offsets of absolute value one.** In K the elements
\(\lambda_j=1-\zeta^{2^j}\), \(0\le j\le m-2\), together with
\(\zeta\), are independent modulo squares. Indeed, in the norm to
\(\mathbb Q(\zeta^2)\), the first lambda maps to \(1-\zeta^2\),
a uniformizer above 2. Its norm to the rationals is 2. All later
lambdas map to squares, and \(\zeta\) maps to \(-\zeta^2\), a
nonsquare since it is a primitive root of order \(2^{m-1}\).
Valuation and then the unit class eliminate the first lambda and
\(\zeta\) from any relation. A lower-field element becomes a square
one floor higher only if its class below is trivial or that of
\(\zeta^2\), the defining radicand. Induct down to
\(\mathbb Q(i)\), where \(1-i\) and i are independent by valuation
and the absence of an eighth root of unity. Now
\(1+\zeta^{2^t}=\lambda_{t+1}/\lambda_t\), and \(-1\) is a square.
The retained offsets of absolute value one are therefore an
invertible triangular change of the lambda classes through \(T+1\).

**Other offsets.** For \(|u|\ne v\), let \(s=m-t\ge3\). The rational
norm of \(v\zeta^{2^t}-u\) from \(\mathbb Q(\zeta_{2^s})\) is
\[
 v^{2^{s-1}}+u^{2^{s-1}}.
\]
This has an odd prime divisor \(\ell\) of odd valuation. For opposite
parities the contrary would make it a square \(a^4+b^4=c^2\).
For odd u and v its 2-adic valuation is one, so the contrary gives
\(a^4+b^4=2c^2\) with distinct positive odd a and b. Both are
impossible by the descents below. Coprimality excludes primes
dividing uv. A prime ideal of odd valuation above \(\ell\) therefore
exists for \(R_{t,r}\), and its extensions to K retain odd valuation
because the cyclotomic tower ramifies only over 2.

At this ideal \(\zeta^{2^t}\) reduces to the rational value r with
exact order \(2^{m-t}\), so \(\ell\ge2^{m-t}+1\). Every allowed
numerator and denominator is smaller than \(\ell\). If two retained
offsets meet this ideal, order their levels as \(i\le j\). Reduction
gives \(r_j=r_i^{2^{j-i}}\bmod\ell\). The cross-multiplied difference
has absolute value at most \(2^{1+L2^{j+1}}<\ell\). Equality is
therefore rational, forcing the same offset at the same level or a
positive square at a later level. The latter was omitted.

A rational multiplier has the same valuation at every ideal of K over
\(\ell\). At least one such ideal misses **all** the retained offsets.
Indeed, an offset at level j occupies at most a fraction
\(1/2^{m-j-1}\) of these ideals. If it occurs, \(\ell\) splits
completely at that level and the primitive roots occur equally often
by conjugation. The total occupied fraction is bounded by
\[
 \sum_{j=0}^T\frac{2\cdot 2^{2L2^j}}{2^{m-j-1}}<1.
\]
Comparing the two ideal valuations eliminates each offset with
\(|r|\ne1\) from a squareclass relation even after multiplication by a
rational number and a power of \(\zeta\). The lambdas are supported
only over 2. An odd rational prime factor cannot occur to odd power
in a remaining relation, and 2 and \(-1\) are squares in K.

By the Chinese remainder theorem, the cyclotomic group of \(E/K\)
is a product of the cyclic 2-power lift and the unit groups at odd
prime powers dividing B. Its quadratic characters come from
\(\sqrt\zeta\) and the quadratic subfields of the odd prime
cyclotomic fields, generated by square roots of signed rational
primes. The preceding independence therefore persists over E.

**Fixing the base.** The field E contains \(\sqrt3\). At every prime
above 3 its valuation is \(3^{v_3(B)-1}\), odd, since the ramification
index over the rationals is \(2\cdot3^{v_3(B)-1}\). Every element of K
has even valuation there. Thus \(\sqrt3\) is independent of the
retained classes over E. The identity
\(\alpha^{2^{m-1}}=\sqrt3\) forces ramification index divisible by
\(2^{m-1}\) over E by the same valuation. Hence \(E(\alpha)/E\) is
cyclic of degree \(2^{m-1}\), with unique quadratic subfield
\(E(3^{1/4})\). It intersects the multiquadratic extension generated
by the retained square roots only in E.

**Counting primes.** For d retained pairs let
\(F=E(\alpha,\sqrt{R_{t,r}})\) denote the resulting field.
Then \(F/K\) is abelian, a compositum of cyclotomic, Kummer and quadratic
extensions over K. Prescribe the automorphism on E by exponent
\(p_0=1+2^m h_0\). It flips \(\sqrt3\) since \(p_0\equiv17\bmod24\).
It therefore extends by \(\alpha\mapsto\zeta\alpha\), and the d
square-root signs may be chosen freely by the disjointness above.

Chebotarev's density theorem over K gives equal densities to these
\(2^d\) Frobenius choices. Prime ideals of residue degree greater
than one have zero density. At a degree-one prime ideal over p with
the prescribed action we have \(p\equiv p_0\bmod 2^m B\) and
\(\alpha^{p-1}=3^h\equiv\zeta\) in the residue field. Thus the
Frobenius signs are exactly the Legendre signs in the claim.
Conversely, for each unramified p in the progression, \(3^h\) has
order \(2^m\) because \((3/p)=-1\). Since p splits completely in K,
exactly one ideal above p reduces \(\zeta\) to that root. This
one-to-one correspondence yields the stated relative densities for
rational primes.

### The two descents used for the norm

For \(a^4+b^4=c^2\) take a primitive positive solution of least c
with a odd. The primitive Pythagorean parametrization gives
\(a^2=d^2-e^2,\ b^2=2de,\ c=d^2+e^2\). Here d is odd by reduction
modulo 4, so \(d=D^2,\ e=2E^2\) by coprimality. Parametrize the
primitive triple \(a^2+e^2=d^2\) again to obtain \(e=2fg\),
\(d=f^2+g^2\) with coprime f,g. Then \(fg=E^2\) makes both f and g
squares, giving a smaller solution with hypotenuse \(D<c\).

For \(a^4+b^4=2c^2\) with unequal positive odd a and b, put
\(U=(a^2+b^2)/2,\ V=|a^2-b^2|/2\). The squares
\((ab)^2,U^2,c^2\) have common difference \(V^2\), so the right
triangle with legs \(c-ab,c+ab\) and hypotenuse \(2U\) has square
area. Choose such an integer triangle of least hypotenuse. It is
primitive, since dividing out a common factor preserves square area.
Its area is \(fg(f+g)(f-g)\) for coprime \(f>g\) of opposite parity.
These four factors are pairwise coprime, hence squares. Write
\(f=A^2,\ g=D^2,\ f+g=C^2,\ f-g=H^2\). Then
\((C+H)/2,(C-H)/2\) are positive integer legs with hypotenuse A
and square area \(D^2/4\), contradicting minimality.

## Replay

~~~sh
rtk proxy nice -n 19 env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B grid_parallel_character.py
~~~
