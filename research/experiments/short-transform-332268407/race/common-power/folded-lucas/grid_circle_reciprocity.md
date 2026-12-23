# What reciprocity reveals at a 2,310-pixel separation

The [extended mask](grid_circle_overlay.md) contains **535,390 pairs**
at the most frequent diagonal separation. Their mutual Jacobi symbols
use only three small-prime residues. At a smaller common Proth exponent,
every one of the 240 admissible residue classes has examples with both
endpoints prime, only the left prime, only the right prime and neither
prime. The [replay](grid_circle_reciprocity.py) uses the same surviving
index pairs for these examples.

Adding the third pixel 8,193 steps away gives 34,420 complete triangles.
Even retaining six separate Legendre signs, all 64 sign patterns occur
with all eight possible prime/composite patterns in smaller Proth tests.
These data eliminate **zero** prize-size positions by a rule that must
hold for all Proth inputs with these spacings. The result leaves open
tests using the specific exponent, other information about the labels
or nonlocal arithmetic.

## Reading a bond

Write \(n_t(m)=1+2^m(2+3t)\), with odd \(m\ge3\). The large exponent
is \(E=332192807\). Each step in \(t\) moves three pixels up and left on
the scaled diagonal. Let \(h>0\) and let \(u\) be its odd part. Since
\(n_t=17\bmod24\), the Jacobi symbols of 2 and 3 at \(n_t\) are
\(+1,-1\). By quadratic reciprocity for odd numbers,
\[
 \left(\frac{n_t}{n_{t+h}}\right)
 =\left(\frac{n_{t+h}}{n_t}\right)
 =\left(\frac{3h2^m}{n_t}\right)
 =-\left(\frac{n_t}{u}\right).
\]
This holds with composite denominators too. For the three edges of
the [overlay](grid_circle_overlay.md), the actual counts at \(E\)
over all pairs of survivors are

| Pixels | Index difference \(h\) | Odd part \(u\) | Pairs | Negative | Positive |
|---:|---:|---:|---:|---:|---:|
| 2,310 | 770 | \(5\cdot7\cdot11\) | 535,390 | 267,397 | 267,993 |
| 8,193 | 2,731 | 2,731 | 300,415 | 150,142 | 150,273 |
| 5,883 | 1,961 | \(37\cdot53\) | 315,875 | 157,316 | 158,559 |

The earlier trial screen excludes a zero symbol. Indeed it covers
every prime through \(2^{28}\), and every gap between two original
indices is less than \(2^{26}\). Thus every pair in the whole mask is
coprime. Products of pair symbols also follow from the same formula by
multiplicativity.

## Keeping the pair's exact residues

For \(h=770\), both endpoints have the same residue modulo 385. As
\(E=47\bmod60\), lowering the exponent to 47 preserves the residue
of each endpoint at its original index because the orders of 2 modulo
5, 7 and 11 divide 60. All \(\varphi(385)=240\) unit classes occur.
At exponent 47 the replay found and verified all 960 combinations of
the starting index class and the two prime bits. For example the
following starts all equal 30 modulo 385.

| \(t\) | \(n_t(47)\) | \(n_{t+770}(47)\) |
|---:|---|---|
| 65,095 | Composite | Composite |
| 30 | Prime | Composite |
| 18,895 | Composite | Prime |
| 2,022,435 | Prime | Prime |

For a fixed prime or composite pair outcome at the smaller exponent,
there is no inference about the same indices at \(E\). The examples
rule out any implication of that outcome from the displayed spacing,
index class and edge residues alone.

## Keeping the triangle's exact edge residues

Take the offsets \(0,770,2731\) from a surviving start \(t\).
For each edge store the common residue of its two endpoints modulo
each odd prime of its gap. The six primes are all distinct and their
product is \(D=385\cdot2731\cdot1961=2061864035\).
For an odd smaller exponent \(m\), put \(a=2^{E-m}\bmod D\).
A new start \(y\) matches these six residues exactly when
\[
 \begin{aligned}
 y&\equiv at+2(a-1)/3 \pmod{385\cdot2731},\\
 y&\equiv at+2(a-1)/3+770(a-1)\pmod{1961}.
 \end{aligned}
\]
Division uses the modular inverse of three. Substitution in
\(n_{y+b}(m)=n_{t+b}(E)\bmod p\) proves the conditions for the
starting offset \(b\) of each edge. The other endpoint has the
same residue at \(p\).

The replay takes the least nonnegative solution, trying \(m=47,107,167\)
in that order until all three new numbers are coprime to \(D\). The
counts were 32,806, 1,593 and 21 respectively. It then tries starts
\(y+jD\), retaining the spacings. Every original triangle has a
smaller example with all three composite and another with just
endpoint \(i\) prime for **each** of the three choices of \(i\).
The 137,680 checks preserve the full edge residues. The largest
\(j\) required was 159. The new starts can exceed the original
\(2^{26}\)-position range. All multipliers remain below \(2^m\).

Replacing each residue by its Legendre sign gives 64 patterns on the
original triangles, with frequencies from 252 to 1,112. Across the
smaller examples the replay verified all 512 combinations of sign
pattern and three primality bits. For instance the original triangle
starting at 14,178 supplied the edge residues for a triple of primes
starting at 56,905,168,253 at exponent 47.

All smaller outcomes quoted here use the exact
[base-three Proth check](proth_eta.md). Probable-prime flags select
examples for verification. For every saved example the replay computes
\(3^{(n-1)/2}\bmod n\) directly, with primality equivalent to the
answer \(-1\). A prime gives this answer by the Jacobi sign of three.
Conversely every prime divisor then has multiplicative order of three
divisible by \(2^m>\sqrt n\), proving primality. The replay recomputes
the mutual Jacobi symbols in both directions.

## Translating the entire pattern at fixed exponent

A separate statement applies to any finite collection of the surviving
indices. Let \(P\) be the product of the distinct primes dividing their
index differences, together with the primes in any common passed trial
screen. Replacing all indices \(t\) by \(t+jP\) preserves every pair
sign and every one of those trial residues. For the signs it suffices
to preserve residues modulo the primes of each gap, by Jacobi
multiplicativity. For any chosen endpoint its new value is
\[
 n_t(E)+3\cdot2^E Pj .
\]
The starting value is coprime to the step. Dirichlet's theorem on
primes in arithmetic progressions therefore gives infinitely many
translations where that endpoint is prime. This argument holds for
the unbounded progression. It supplies neither a simultaneous prime
claim nor a bound placing a translation in the original search range.
The smaller finite examples establish the separate Proth claim above.

## Replay

The single-threaded replay starts from the verified packed mask,
tries 872,507 smaller triangles and took 6.84 CPU seconds on one run.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_circle_reciprocity.py
~~~
