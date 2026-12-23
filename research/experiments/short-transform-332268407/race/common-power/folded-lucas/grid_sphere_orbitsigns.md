# Lucas signs from short moduli

The prime pixel **12,343** at **(4,041, 16,383)** exposed the divisor
**878,814,913** of the 100-million-digit label \(j=26180729\) after one
Lucas doubling. Its trace \(12343^2-2=152349647\) coincides with the
chosen square root of two modulo that divisor. The seed has the two
Jacobi signs required for primality testing at this label.

The [Prime Grid](<../../../../../../Explore Prime Grid.html>)
supplied 22,999 odd prime seeds through 262,143 and the first 12,250 of
them through 131,071. The first set gave 15 new exclusions at depth zero,
the second eight after one doubling. Of these **23 distinct labels**,
seven used a qualifying seed. All 23 have direct prime divisors to
exponent one. The gain comes from additional factor tests.

Starting with the [collision screen](grid_sphere_cross.py), this leaves
**12,266,645 possible primes**. The [order bound](grid_sphere_order.md)
also settles the mark at zero in each case, leaving **13,123,223**
unresolved terms including the 856,578 known composites. The
[replay](grid_sphere_orbitsigns.py) supplies the records as EXCLUSIONS
in depth, seed, signed label, divisor order. Its remaining_labels()
reader removes them from the prior four ordered arrays. The updated
packed trial mask has SHA-256

~~~text
50a7cc86f2556901cea1e8348c10281a1c24b18cb5fbe0909b92986ca92494c8
~~~

## Shifted traces

Let \(T=2^r,\ K=2^b,\ Q=2K^2,\ B=KT,\ z=1+Tj\), with
\(r=166096393,\ b=27,\ N_j=2B^2-z^2\) and signed j in the
[original progression](grid_translate_family.md). Put \(s=z/B\bmod N_j\).
For any integer \(x\ge2\) let \(m\) be the odd part of \(x^2-2\).
Then in Jacobi symbols
\[
 \boxed{\left(\frac{x\pm s}{N_j}\right)=
             \left(\frac{1+T(j\pm Kx)}{m}\right).}
\]
Indeed \(A_\pm=Bx\pm z\) are positive, odd and \(\pm1\bmod8\).
Since \(N_j=7\bmod8\) and B is a power of two,
\[
 \left(\frac{x\pm s}{N_j}\right)=\left(\frac{A_\pm}{N_j}\right)
 =\left(\frac{-N_j}{A_\pm}\right)=\left(\frac{m}{A_\pm}\right).
\]
The last equality uses \(-N_j=B^2(x^2-2)\bmod A_\pm\).
Reciprocity contributes the sign of \(-1\) in the lower case, giving
the stated formula. For a positive integer c with odd part d we also
have \((c\mid N_j)=(-N_j\mid d)\).

Use \(x=a\) and \(x=a^2-2\). Factor the short \(m\), at most 68 bits
here. Each prime \(p>4\lfloor\sqrt Q\rfloor\) in it supplies two
possible signed labels
\[
          j=-T^{-1}\pm Kx\bmod p .
\]
Each has at most one representative in the strip. Check the archived
mask. The replay proves every selected p prime independently by trial
division, verifies the square-root collision, and evaluates \(N_j\bmod p^2\)
directly. For the pixel 12,343 the result divided by p is 527,201,968.

At a prime N, a qualifying seed a has
\((a-2\mid N)=1,\ (a+2\mid N)=-1\). A root \(w\) of
\(w^2-aw+1=0\) then has norm one and is a nonsquare there because
\(a+2\) is a nonsquare. Its order has two-part \(2^{r+1}\).
Write \(F(x)=x^2-2\). The trace \(F^i(a)=w^{2^i}+w^{-2^i}\) can
equal \(\pm s\) only when \(w^{2^i}\) has order eight. A collision
at either tested depth is impossible at a prime. A proper common
factor with m proves compositeness for any seed.

## Nonzero signs

For \(r=23,\ b=3\) the same 12,250 prime seeds were tested on two
small labels. Keep the qualifying seeds and read both signs at
every depth zero through three. Direct Jacobi symbols agreed with
the short-modulus formula throughout.

| j | Number | Prime | Qualified | Different eight-sign patterns | Fewest per pattern |
|---:|---:|:---:|---:|---:|---:|
| −9 | 3,307,331,127,345,151 | Yes | 3,022 | 256 | 4 |
| −7 | 5,559,130,907,475,967 | No | 3,070 | 256 | 4 |

There is also a general obstruction when all possible seeds are
allowed. At any prime N on the full strip, **every prescribed pattern**
of nonzero signs at both shifts over \(H\le55365467\) initial depths
occurs at some qualifying seed.

Include the two qualification polynomials \(X\pm2\) with the \(2H\)
polynomials \(F^i(X)\pm s,\ 0\le i<H\). Over the algebraic closure,
a root of a depth i polynomial is the trace of a root of unity of
exact order \(2^{i+3}\). These root sets are disjoint across depths
and signs and avoid the two endpoints. They are simple since a
critical preimage would pass through zero, then \(-2\) and 2.
Every nonempty product is therefore squarefree and has degree at
most \(D=2^{H+1}\).

Expand the indicator for a prescribed vector using the quadratic
character and discard at most D exceptional roots. Applying the
[Weil character bound as in the single-sign case](grid_record_trace_short.md)
to each nonconstant term gives at least
\[
                 N/2^{2H+2}-(D-1)\sqrt N-D
\]
realizing seeds. This is positive because \(\sqrt N>2^{166096406}\)
and \(3H+4\le166096405\). This obstruction concerns a rule on those
signs uniform over qualifying seeds. A fixed chosen seed or additional
arithmetic identities could give different information.

## Signs between surviving labels

For distinct odd i, j set \(u=(i-j)/2,\ v=(i+j)/2\). Let d and m
be the positive odd parts of \(|u|\) and \(Q-u^2\). Then
\[
 \left(\frac{N_i}{N_j}\right)=
 -\operatorname{sgn}(u)\left(\frac{-N_j}{d}\right)
                         \left(\frac{1+Tv}{m}\right).
\]
Indeed \(N_i-N_j=-4Tu(1+Tv)\). Write \(W=1+Tv=1\bmod8\).
Signed reciprocity gives \((W\mid N_j)=(N_j\mid |W|)\).
Since \(N_j=T^2(Q-u^2)\bmod W\), the last symbol equals
\((m\mid |W|)=(W\mid m)\). The remaining factors give the formula.
Both right-hand moduli have at most 55 bits. The collision screen
ensures every remaining pair gives a nonzero sign, with the reverse
pair giving its opposite. The replay checked 8,088 scaled pairs,
including zeros before screening.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_orbitsigns.py
~~~
