# Trying to generate the first root from short continued fractions

This generator recovered a square root of \(-1\) in 62 of 64
22–28-bit primes with 128 terms. It recovered none on **256 primes
from 72 to 391 bits**. Each miss has a separate arithmetic certificate
that covers every subset of the proposed relations. The generator
falls short of the [screening targets](proth_root_budget.md).
[Replay](proth_relations.py)

## Generating square relations

Take \(n=1+vT^2,\ v=1+6j,\ T=5^f2^{m/2}\). The known residue
\(vT\) squares to \(-v\bmod n\). For each convergent \(a_i/b_i\)
of \(\sqrt n\), add
\[
        a_i^2\equiv a_i^2-n b_i^2=(-1)^{i+1}Q_{i+1}\pmod n .
\]
Here the initial digit is \(d_0=\lfloor\sqrt n\rfloor\) and
\(P_0=0,Q_0=1\). Update
\[
 P_{i+1}=d_iQ_i-P_i,\quad Q_{i+1}=(n-P_{i+1}^2)/Q_i,\quad
 d_{i+1}=\lfloor(d_0+P_{i+1})/Q_{i+1}\rfloor.
\]
The norm identity follows by substituting the complete quotient
\((\sqrt n+P_{i+1})/Q_{i+1}\) into the convergent formula and using
\(a_i b_{i-1}-a_{i-1}b_i=(-1)^{i-1}\).
The replay keeps \(a_i\bmod n\) by the two-term recurrence and
directly verifies every congruence.

Seek any subset whose signed right sides multiply to \(-w^2\).
Dividing the product of the left-side roots by \(w\) modulo \(n\)
gives a root of \(-1\) whenever \(w\) is a unit. The prime controls
guarantee invertibility. On unknown inputs a proper gcd would also
be informative.

## Two independent decisions

For each absolute right side maintain a mask indicating which
relations use it to an odd power. If two bases share a factor \(d\),
replace them by both quotients with their old masks and \(d\) with
the XOR of those masks. Discard squares and unused bases. Each split
decreases the product of the bases. Once the surviving nonsquares
are pairwise coprime, a subset gives a square exactly when its binary
dot product with each mask is zero. Add the equation that an odd
number of negative signs was chosen. Solve by binary elimination and
verify any resulting root by modular squaring.

For an independent exclusion on every miss, find an odd \(D\) with
\[
                  (-1/D)=-1,\qquad (r_i/D)=+1
\]
for every signed right side \(r_i\), including \(-v\). Then no product
of those values can be a negative square. This uses Legendre-symbol
rows modulo primes below 2,000, combining them by binary elimination
to obtain the sign pattern above. A binary Jacobi implementation
verifies the resulting single modulus. The largest certificate used
749 bits. This method verified **1,049 misses** among 1,152 attempts.
Exhaustive subset enumeration also checked the gcd method on 3,003
six-element inputs with signs, squares and shared factors.

## Observations

In each row take the first 64 primes with \(j\ge1\), omitting square
\(v\). Check the Proth range, FLINT primality and the base-three
Proth congruence separately. The generator receives only \(n,v,T\)
and the term limit. A successful subset may include the supplied
relation in addition to those terms. Each entry counts successful
primes out of 64. The final column counts the 128-term results where
the selected witness used more than one relation.

| \(m\) | \(f\) | Input bits | 8 terms | 32 terms | 128 terms | Multiple relations |
|---:|---:|---|---:|---:|---:|---:|
| 16 | 0 | 22–28 | 4 | 32 | 62 | 48 |
| 32 | 0 | 38–44 | 0 | 0 | 5 | 3 |
| 64 | 0 | 72–77 | 0 | 0 | 0 | 0 |
| 80 | 12 | 144–150 | 0 | 0 | 0 | 0 |
| 160 | 12 | 222–230 | 0 | 0 | 0 | 0 |
| 320 | 12 | 383–391 | 0 | 0 | 0 | 0 |

The last three rows have the target \(5^{24}\) factor in \(n-1\).
The sample is deterministic. The certificates apply to these inputs
and this set of convergents. A different source of relations or a
longer sequence would require its own test.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_relations.py
