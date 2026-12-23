# Fixed seeds and the signs of four trace checkpoints

The [strip test](grid_record_strip.py) starts at \(u=d^2+2\) for
a small odd \(d\). An earlier [character bound](grid_record_trace_short.md)
varies the seed at a fixed prime. Here the seed stays fixed.

* On a scaled strip using the actual midpoint, reflection and
  four-prime viewer geometry, **all 16 sign patterns** at the four
  raw checkpoints occurred both at primes and at composites.
* Allowing the midpoint and shift to vary beyond the viewer, every
  sign pattern at those checkpoints occurs at arbitrarily large
  primes with the actual exponents and the same qualifying seed.
  This remains true under compatible fixed local trial filters.

The second statement varies the two integer parameters. It gives
no count of primes on the finite board or at a prescribed midpoint.
[Replay](grid_record_ray.py)

## The signs tested on the grid

Set
\[
 j=p+(s-1)/2,\quad C=2^{(s-1)/2}(2^p-1),\quad R=2^j,\quad
 z=1+Rv,\quad N(a,v)=2C^2a^2-z^2 .
\]
Use \(W_0=d^2+2,\ W_{i+1}=W_i^2-2\), as integers. For positive
\(N=7\bmod8\), qualification requires \(\gcd(d,N)=1\) and
\((d^2+4\mid N)=-1\). The four Jacobi symbols use numerators
\[
                   -W_{s-1},\quad W_j,\quad W_{s+p},
                         \quad W_{s+2p-2}.                         \tag{1}
\]
These are the values before the short label-dependent trace
ladders. Negating the first has no effect on the subsequent squares.

The control kept \(a=26442399\), \(w=-752368-v\), \(d=1\),
and used \(p=59,\ s=117\). It checked \(v=4\bmod5\) from
\(-5914906\) through \(-376186\). Require that
\(152509831+2t,\ 246682195+2t\) be prime for both \(t=v,w\).
Keep the displacement of six columns and 2,874 rows wholly within
each half, excluding row wrap. Also require that both scaled
candidates pass trial division through 19 and that \(\gcd(Ca,z)=1\).

There were 1,563 qualifying quartets, including 38 prime left
candidates. The replay verifies the following witnesses by FLINT
and the independent four-trace test.

| Signs in (1) | \(v\) giving a prime | \(v\) giving a composite |
|---|---:|---:|
| ---- | −1,290,811 | −380,041 |
| ---+ | −2,475,106 | −470,061 |
| --+- | −4,206,196 | −407,526 |
| --++ | −488,041 | −565,996 |
| -+-- | −2,194,906 | −481,156 |
| -+-+ | −2,320,536 | −451,291 |
| -++- | −1,360,066 | −416,431 |
| -+++ | −1,933,281 | −428,901 |
| +--- | −442,351 | −624,166 |
| +--+ | −5,009,596 | −389,631 |
| +-+- | −943,866 | −389,166 |
| +-++ | −4,270,011 | −478,261 |
| ++-- | −745,941 | −414,646 |
| ++-+ | −5,914,906 | −385,966 |
| +++- | −2,796,136 | −465,441 |
| ++++ | −5,558,371 | −408,066 |

## Prescribing the signs while keeping the exponents

Now fix \(p=110564921,\ s=111062969\), and any odd \(d\)
from 1 through 45. Let \(m\) encode any finite local filters on
\(a,v\) whose prime factors are smaller than \(2^{p+1}-1\).
Suppose an odd \(a_0\) and \(v_0\) are given with
\(\gcd(N(a_0,v_0),2(2^p-1)m)=1\). We can include \(d(d^2+4)\)
and all earlier seed moduli when coprime to the candidate.
Thus the filters can retain the first qualifying seed, both
reflected candidates' trial results, and the small-prime residues
of the four pixel labels.

Choose any finite set of distinct integers \(i\ge p-1\).
There are arbitrarily large prime values \(N(a,v)\) with
\(a=a_0,\ v=v_0\bmod m\) and **any prescribed list** of signs
\((W_i\mid N(a,v))\). This includes (1), since the minus sign is
a fixed symbol at these primes.

### Independent primes in the numerator

For \(i\ge1\), \(W_i=7\bmod8\), so some odd prime occurs to odd
exponent. The \(W_i\) are pairwise coprime since all later terms
are \(-2\), then \(2\), modulo any earlier term.
If \(q\mid W_i\), take a root \(\beta\) of \(X^2-uX+1\) over
\(\mathbf F_{q^2}\). Then
\(\beta^{2^i}+\beta^{-2^i}=0\), so its order is \(2^{i+2}\).
Frobenius fixes the root or inverts it. Hence
\[
                   q=\pm1\bmod 2^{i+2},\qquad
                   q\ge 2^{p+1}-1 .
\]
In particular \(q\) is coprime to \(2(2^p-1)m\).

To assign a symbol, prescribe \(N\) modulo every such \(q\),
using a nonzero residue. Quadratic reciprocity fixes
\((q\mid N)\) from \((N\mid q)\) since \(N=3\bmod4\).
Use one odd-exponent prime per \(W_i\) to get the desired product.
All prescribed residues can be realized by choosing \(a,v\)
modulo the individual primes. Indeed \(C,R\) are units there,
and \(z^2-2(Ca)^2\) represents every unit. In the split case it is
a product of two independent linear forms, and in the nonsplit case
the finite-field norm is onto. Combine these conditions with the
original local data by the Chinese remainder theorem.

The same proof works with fixed positive multipliers at distinct
effective indices. Write the desired numerator as
\(V_c(W_i)\) with \(c\) odd, \(c<2^{p+1}-1\) and
\(V_n(\beta+\beta^{-1})=\beta^n+\beta^{-n}\).
The linear term of \(V_c(X)\) is \(\pm cX\), and the polynomial
is odd, so every odd prime of \(W_i\) retains its multiplicity.
At any odd prime dividing \(V_c(W_i)\), the order of \(\beta\)
has two-part exactly \(2^{i+2}\). The odd prime supports thus
remain disjoint and above the local filters. Factors of two give
symbol one. This assertion holds for fixed multipliers. Multipliers
recomputed from varying \(a,v\) require another argument.

### Realizing a rational prime

In \(\mathbf Q(\sqrt2)\), choose
\(\alpha=1+Rv-Ca\sqrt2\) with the assigned congruences.
Its two real embeddings can be made negative and positive,
respectively, by increasing \(a\) in the chosen class.
Take \(m'\) to be the product of \(m\), two, and the new primes.
The ideal \((\alpha)\) is coprime to \(R(2^p-1)m'\).
By the prime ideal theorem in narrow ray classes, its class for
this modulus contains arbitrarily large degree-one prime ideals.
Higher residue degrees have density zero. Such a prime ideal has
a generator \(\alpha'=\lambda\alpha\), with \(\lambda\) totally
positive and congruent to one locally at the ray modulus.

The ring of integers is \(\mathbf Z[\sqrt2]\). The coefficients
of \(\alpha'\) therefore agree with those of \(\alpha\) modulo
\(R(2^p-1)m'\). Since this is a multiple of both \(Cm'\) and
\(Rm'\), we obtain
\(\alpha'=1+Rv'-Ca'\sqrt2\) with the required congruences on both
parameters. The opposite real signs imply \(a'>0\) and the norm
is a negative rational prime, giving prime \(N(a',v')\).
Also
\[
             |v'|<\sqrt2(1-2^{-p})a'+1/R.
\]
As \(a'\) becomes arbitrarily large, the same bound
\(|k-v'|\le\sqrt2 a'\) holds eventually for any fixed reflection
\(k\). This preserves the natural strip range as its width grows.
It does not keep the original viewer coordinates or require the
reflected candidate to be prime.

## Symbols built from the known square root

There is a related obstruction for fixed rational functions of
\(t=z/(Ca)\), where \(t^2=2\bmod N\).
Assume \(\gcd(z,Ca)=1\) and \(N>0\). Then
\[
 \mathbf Z[\sqrt2]/(z-Ca\sqrt2)\simeq\mathbf Z/N,
                 \qquad\sqrt2\mapsto t .
\]
Indeed the map is onto and both rings have \(N\) elements.
For a fixed \(f\in\mathbf Q(X)\), write
\(f(\sqrt2)=\gamma/\eta\) with nonzero integral numerator and
denominator. Use only unit evaluations, with \(N\) coprime to
the rational norms of both elements and the cleared denominators.
The Jacobi sign of \(f(t)\) at \(N\) is the quadratic ideal symbol
of \(\gamma\eta\) at \((z-Ca\sqrt2)\). This follows prime by
prime from the quotient isomorphism, including multiplicity.

By quadratic reciprocity in the number field the symbol depends
only on the narrow ray class. One may include \(4\gamma\eta\)
in the ray modulus, using the discriminant of
\(X^2-\gamma\eta\), or the rational multiple
\(4|\operatorname{Norm}(\gamma\eta)|\). Thus any finite list of
such signs observed even at a composite, subject to the unit
conditions, also occurs at arbitrarily large prime values of the
two-parameter form by the same ray argument. For odd positive
\(a\), reciprocity gives \((a\mid N)=1\), since
\(N=-z^2\bmod a\) and \(N=3\bmod4\). This extends the statement
to homogeneous rational expressions in \(a,z\), after factoring
out the appropriate power of \(a\). A function tailored to a
single fixed midpoint might obey additional relations that this
argument does not test.

## A short-order exception to the seed argument

At a prime let \(\beta\) be a root of \(X^2-uX+1\). The seed gives
\(\beta^{(N+1)/2}=-1\), so when \(N+1=2^s K\) with \(K\) odd,
the two-part of its order is \(2^s\).
This alone does not force the odd part above three.
At the scaled prime \(v=-442351\), the replay raises a valid root
to the power \(K\) by taking the new trace \(V_K(3)\). It recovers
an admissible \(d'\) by extracting a square root of \(V_K(3)-2\).
The new root has order exactly \(2^s\). This example uses an
unrestricted seed, outside the short seed table.

For the strip's size regime, the checkpoint \(x=W_{s-1}\)
gives an exact trichotomy, assuming the same qualification and
signed-divisor exclusion as in the strip test.

* If \(\gcd((x-2)(x+1),N)>1\), the input is composite. At a prime
  the powered root has two-part two, so it cannot have order one
  or three.
* If \((x+2)(x-1)=0\bmod N\), the input is prime. At each prime
  divisor the powered root then has order two or six, forcing the
  original order to have two-part \(2^s\). Every prime divisor is
  therefore \(\pm1\bmod 2^s\), which excludes a composite.
* Otherwise some prime divisor sees a root whose order has odd
  part above three. At a prime the preceding two cases exclude the
  smaller odd parts. At a composite there must be a prime divisor
  outside the two signed residue classes. There the powered root has
  odd order, with orders one and three excluded by the first case.

This check itself requires \(s-1\) trace doublings.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_ray.py
~~~
