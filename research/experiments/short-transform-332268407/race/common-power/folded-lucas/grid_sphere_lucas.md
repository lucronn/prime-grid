# One doubling chain for the sphere-family Lucas certificate

On the [power-of-two family](grid_translate_family.md) a deterministic
primality check takes at most **332,192,945 modular products**. The
original ladder uses 498,289,230 to 498,289,286. Both checks include
the large odd part of the exponent. The new method gets both required
traces from the same sequence of squarings.
The [coupled Lucas sweep](grid_sphere_sharedtrace.md) also shares
terminal calculations across the current candidate list. Writing
the full starting traces at every step still exceeds the annual
bandwidth budget by over four orders of magnitude.

At 2,101 bits this reduced the median time per candidate from 26.99 to
17.59 ms. One gcd also recovers exactly the product of all prime inputs
in a group. The full batch is too wide for this direct calculation.
[Replay and implementation](grid_sphere_lucas.py)

## Certificate

Write
\[
 n=2^{2r+2b+1}-(1+2^r j)^2,\quad A_j=2^{2b+1}-j^2,\quad
 d=2^{r+1},\quad h_j=2^{r-1}A_j-j .
\]
Here \(b\ge1,\ r\ge2b+2,\ j\) is odd, \(A_j>0\), and
\(3\nmid 1+2^r j\). Thus \(n=7\bmod24\) and \(n+1=d h_j\)
with \(h_j\) odd. The implementation forms \(n\) by shifting
\(A_j\) left \(2r\) places, then subtracting \(2^{r+1}j+1\).

Take \(D_k(z+z^{-1})=z^k+z^{-k}\), the Dickson polynomials with
\(D_0=2,\ D_1=X,\ D_{k+1}=XD_k-D_{k-1}\). Starting at \(L_0=4\),
iterate \(L_{i+1}=L_i^2-2\bmod n\). Save \(X=L_r\) and continue
to \(Y=L_{2r-1}\). Then
\[
  \boxed{\quad n\text{ prime}
      \iff D_{A_j}(Y)+D_{|j|}(X)=0\bmod n .\quad}                  \tag{1}
\]
Only two short odd-index ladders follow the shared squaring chain.

The square root \(s=(1+2^r j)/2^{r+b}\bmod n\) satisfies \(s^2=2\).
If \(n\) is prime, let \(w^2=3\) in its quadratic extension. Since
\((3/n)=-1\), Frobenius takes \(w\) to \(-w\). Put
\[
 z=(1+w)/s,\qquad g=z^2=2+w .
\]
Then \(z^{n+1}=-1\), so \(g^{(n+1)/2}=-1\). The trace
\(g+g^{-1}=4\) gives \(L_i=g^{2^i}+g^{-2^i}\). Since
\((n+1)/2=2^{2r-1}A_j-2^r j\), the traces in (1) cancel.
The implementation needs just the integer seed four.

Conversely take any prime \(p\) dividing \(n\). In the field
containing \(w^2=3\), \(g=2+w\) has order dividing
\(p-(3/p)\), by Frobenius and \((2+w)(2-w)=1\).
For \(v=g^{2^{2r-1}A_j},\ t=g^{2^r |j|}\), the test modulo \(p\)
is equivalent to
\[
   (v+t)(vt+1)=0 .
\]
Either branch gives \(g^{2^r(2^{r-1}A_j\pm |j|)}=-1\).
Both parenthesized exponents are odd. Thus \(d\) divides the order
of \(g\), forcing \(p=\pm1\bmod d\).

In fact **no proper divisor greater than one of an input** can be
\(\pm1\bmod d\). Its cofactor would have the opposite residue, so
\(n=(a d+1)(c d-1)\), \(a,c\ge1\). Both must be below \(2^{2b}\)
since \((2^{2b}d-1)(d-1)>2^{2r+2b+1}\). Thus \(h_j=c-a\bmod d\)
has a representative of absolute value below \(2^{2b}\). But
\(h_j=-d/4-j\bmod d\), whose distance to zero is at least
\(d/4-|j|>2^{2b}\). This proves (1).

## A shared product for any selection

Form \(P=\prod_{j\in S}n_j\) for any nonempty set of distinct labels.
Compute \(X,Y\) once modulo \(P\), and put
\[
 F=\prod_{a\in\{|j|:j\in S\}}\left(D_{2^{2b+1}-a^2}(Y)+D_a(X)\right).
 \qquad
 \boxed{\gcd(P,F)=\prod_{j\in S:\ n_j\text{ prime}} n_j.}
\]
Every selected prime divides its assigned factor. If a prime divides
**any** factor of \(F\) and divides an input, the two-branch argument
forces it to be \(\pm1\bmod d\). Therefore it equals that entire
input. This rules out cross terms on composites even for selections
whose members share divisors. Opposite labels use a single term.

There is a limit to covering additional labels with a single short
term \(D_u(Y)+D_v(X)\). At the prize size, take positive odd
\(u,v<2^{60}\). To force acceptance for every generator of the
order-\(n_j+1\) group at a prime, one needs
\(h_j\mid 2^{r-1}u\pm v\). Subtract \(u h_j\) after multiplying
by \(A_j\). This gives \(h_j\mid u j\pm A_j v\), whose right side
has absolute value below \(2^{116}<h_j\). Thus \(v/u=|j|/A_j\),
strictly increasing in \(|j|\). This guarantee covers at most one
absolute label per term. A seed of smaller order may have additional
coincidences.

## The cheap square-root signs

Both Jacobi symbols \((2\pm s\mid n)\) are always \(+1\).
At each \(p\mid n\), the existence of \(s\) forces \(p=\pm1\bmod8\).
Write \(s=\eta+\eta^{-1}\) with \(\eta\) a primitive eighth root,
and \(\beta^2=\eta\). Then \(2+s=(\beta+\beta^{-1})^2\).
The square root lies in the prime field precisely when
\(\beta^p=\beta^{\pm1}\), i.e. \(p=\pm1\bmod16\). The other sign
uses \(-\eta\) and gives the same answer. On the four classes
\(\{\pm1,\pm7\}\bmod16\) these two local values form a multiplicative
character. Their product with multiplicity is positive since
\(n=-1\bmod16\). This filter cannot discard any candidate.

## Arithmetic costs

For an odd \(k\) of bit length \(\ell\), a ladder uses
\(\ell-1\) squares and \(\ell-1\) mixed products. At \(k=1\)
the input is the answer. Otherwise initialize with \(D_1,D_2\).
For each internal bit use \(D_{2i+1}=D_iD_{i+1}-D_1\) and the
appropriate doubling. The final bit is one and needs just the mixed
product. Counting the seed-four chain gives
\[
     2r-1+2(\ell(A_j)+\ell(|j|)-2)
\]
modular products in all, at most 80 of them mixed at full size.
For \(r=166096393,\ b=27\), \(\ell(A_j)\) lies between 27 and 55.
If \(|j|<2^{27}\) then \(\ell(A_j)=55\). Otherwise
\(\ell(A_j)\le54\). Thus the total ranges from 332,192,891 to
332,192,945. The original implementation uses
\(3(r-1)+2\ell(A_j)\), since \(\ell(h_j)=r-1+\ell(A_j)\) here.
Removing the two endpoint products from its ladder would save
two products.

The 23,684,705 trial survivors would require between
7,867,890,626,432,155 and 7,867,891,905,406,225 modular products if
tested separately. For the common product method one dense residue
alone occupies over **983.48 decimal TB**, since each input exceeds
\(2^{2r+26}\). A batch with \(M\) distinct absolute labels takes
at most \(2r-1+161M\) products modulo its combined modulus, plus
construction of the modulus and the final gcd. A parity decoder
would use the singleton check on its selected label. Evaluation of
those parity queries remains open.

## Checks

All 1,443 reduced inputs agreed with FLINT primality and the earlier
Lucas check, including 166 primes. The square-root identities and
both Jacobi symbols held on all inputs. All 15 group gcds matched
the independently computed product of prime labels. Ten groups
included members sharing divisors, and the absolute labels eliminated
45 repeated trace terms.

At \(b=27\) the timing inputs were \(j=\pm(2^{26}-1)\) and
\(\pm(2^{26}+5)\). These are medians of four alternating passes over
all four labels with the same Python integer arithmetic and candidate
construction charged to both. All decisions agreed.

| Input bits | Earlier ms per label | Shared-chain ms per label | Ratio |
|---:|---:|---:|---:|
| 309 | 0.2163 | 0.1764 | 1.226 |
| 565 | 0.9691 | 0.7131 | 1.359 |
| 1,077 | 4.1235 | 2.8367 | 1.454 |
| 2,101 | 26.9906 | 17.5865 | 1.535 |

The single low-priority replay used 0.9049 internal CPU seconds.
Full-size modular arithmetic remains unmeasured.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --no-project --offline --python 3.12 --with python-flint==0.9.0 --with numpy==2.5.5 python -B -u grid_sphere_lucas.py
~~~
