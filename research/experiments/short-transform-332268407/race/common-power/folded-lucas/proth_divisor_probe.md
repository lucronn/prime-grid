# Can short random seeds make the 95 squarings useful?

At a true prize-size prime \(p\) in the [divisor family](proth_divisor_order.md),
the [short root equation](proth_divisor_lift.md) requires finding a
residue \(y\) with \(y^{2^{95}}=-1\bmod p\) for its nonzero local
branch. Uniform full-width sampling almost never hits it. A possible
shortcut is to concentrate the samples on specially shifted short
intervals, or ratios of short integers.

Even granting 42 million probes on a single true prime, the chance of
hitting a specified nonzero target at least once is below **0.02551%**
for affine 64-bit probes and below **\(2.892\cdot10^{-10}\)** for
the scaled ratios below. These are upper bounds on the probability
of a hit in this sampling approach. They allow a new shift, scale
and target at each step chosen before a fresh uniform seed is drawn.

The probe allowance assumes that a chain costs 95 times
\(2256001/332268407\) seconds. Under that benchmark 27,022,998 seconds
allow fewer than 42 million chains. This is a planning scenario.
The bounds per draw hold independently of timings. The result leaves
open nonuniform generators, algebraic constructions and methods that
compute the count without finding any individual root.
[Integer bounds and small checks](proth_divisor_probe.py)

## Arbitrary affine transforms of one seed

Put \(X=2^{64}\), \(K=2^{95}\), \(p>2^{332192816}\).
A nonzero multiplier can be absorbed into the target \(c\ne0\).
For arbitrary \(b\) modulo \(p\) let
\[
             S=\{0\le x<X:(b+x)^K=c\bmod p\}.
\]
There are at most **112,029,501** elements of \(S\).

First suppose every unordered fourfold product of \(b+x\) from
\(S\), allowing repetitions, is distinct modulo \(p\). All have
\(K\)-th power \(c^4\), so \(\binom{|S|+3}{4}\le K\). This gives
\(|S|\le31,225,915\).

Otherwise take a collision and subtract the two products with \(T\)
in place of \(b\). Their difference \(F(T)\) is nonzero by unique
factorization, has degree at most three, and satisfies \(F(b)=0\bmod p\).
Its coefficient norm is at most \(2X^4\). There is a primitive
irreducible integer factor \(G\) of degree \(1\le u\le3\) vanishing
at \(b\) modulo \(p\), since the content is smaller than \(p\).
Omit at most three points with \(F(-x)=0\). At every other point,
\[
             1\le |G(-x)|\le|F(-x)|\le 2^{257}.
\]

### Lifting further product collisions

Let \(H\) be the difference of two products of equal length \(d\)
of the factors \(T+x\), with \(H(b)=0\bmod p\). For
\(d\le2(2^{19}+3)\) we have \(G\mid H\). To prove it, write
\(G(T)=a\prod_{i=1}^u(T-\alpha_i)\). The Mahler measure of a
polynomial is its absolute leading coefficient times the product
of the larger of 1 and each root magnitude. It is multiplicative,
at least one for nonzero integer polynomials, and bounded by the
coefficient 1-norm by Jensen's formula. Hence
\[
 |a|\prod_i(|\alpha_i|+X)
 \le 2^u M(G(XT))\le 2^u M(F(XT))
 \le 2^u\cdot2(2X)^4\le 2^{264}.
\]
For nonzero \(H\) the common modular root forces \(p\) to divide
the integer resultant, yet
\[
 |\operatorname{Res}(G,H)|
 \le |a|^d\prod_i2(|\alpha_i|+X)^d
 \le 2^{3+264d}\le 2^{276825651}<p.
\]
Thus the resultant vanishes. Evaluating at each \(\alpha_i\) and
multiplying shows that the corresponding products of \(|G(-x)|\)
are equal. The same conclusion holds if \(H\) is identically zero.

### Counting the remaining possibilities

Write \(v(x)\) for the vector of prime exponents of \(|G(-x)|\).
Its affine span has dimension at most four. Otherwise choose six
affinely independent vectors and take the corresponding six
residues \(b+x\). Use signed exponents, three positive and three
negative, summing to zero with each side of magnitude
\(3\le j\le R=2^{19}+3\). The products are \(K\)-th roots of unity
since the exponents sum to zero. There are
\[
 20\sum_{j=3}^R\binom{j-1}2^2
 =20\left(6\binom R5+6\binom R4+\binom R3\right)>K
\]
such exponent vectors. A collision after clearing denominators
has equal product lengths at most \(2R\). By the previous argument
it gives a nontrivial affine relation among the six vectors, which
is impossible.

Some projection to at most four prime coordinates is therefore
injective on the distinct vectors. Replacing the selected primes by
the first four primes can only increase the number of possible tuples.
The replay counts exactly 18,671,583 tuples with
\(2^a3^b5^c7^d\le2^{257}\). Each determines one absolute value
\(|G(-x)|\), which has at most six preimages. Adding back the three
omitted points proves the bound.

## Two independently sampled positive coordinates

Take \(1\le x,y<X\) and require \((x/y)^K=c\bmod p\).
The rational prime-exponent vectors of the distinct fractions have
affine dimension at most four. Indeed at
\(d=\lfloor332192815/128\rfloor\) all cross products from comparing
two \(d\)-fold products are below \(p\). Six independent vectors
would give \(\binom{d+5}5>K\) distinct products, all with the same
\(K\)-th power.

Again project onto at most four prime coordinates. A reduced fraction
with projected exponents \(e_i\) has numerator or denominator at least
\(\prod_i p_i^{|e_i|/2}\), by taking their geometric mean. Each
fraction has at most \((X-1)\prod_i p_i^{-|e_i|/2}\) representations.
Summing the geometric series bounds the number of pairs by
\[
 (X-1)\prod_{p_i=2,3,5,7}
       \frac{\sqrt{p_i}+1}{\sqrt{p_i}-1}<127(X-1).
\]
The probability per draw is below \(127/(X-1)\). Both campaign
bounds follow by a union bound.

The replay also checked 3,651 actual product collisions over three
small fields. Of these, 2,145 had nonzero resultants divisible by
the modulus and 1,506 gave exact norm equalities. An independent
calculation verified the dimension argument and tuple count.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_divisor_probe.py
