# Six checks with one linear combination cannot replace the coded pair

## Result · December 21, 2026

Keep the five direct rows \(A_0,\ldots,A_4\). Give a sixth row
its own independent computation of
\[
 C=\sum_{k=0}^{4} c_k A_k .
\]
For **every spacing \(B\ge5\)** and **at least ten transitions**,
every choice of zero or signed powers of two as integer coefficients
fails at least one of the following guarantees for an incorrect
unit endpoint. Write f for the number of broken transition equations
and e for the number of damaged check rows.

* Detect every error with \(f\le5,\ e\le1\).
* Detect every error with \(f+e\le5\).

At the proposed spacings **2,842 and 2,444**, the obstruction
covers **all integer coefficients** once there are at least 28
transitions. This also covers the earlier spacing 2,372.
The [two-code construction](gfn_coded_pair.md#proof) uses seven
independent rows and proves both guarantees in every abelian
group at even spacings \(B\ge6\). The counterexamples below
concern the same group-uniform assertion with one fixed linear
combination of the five direct discrepancies. The scope excludes
other six-row designs, randomized guarantees and tests specialized
to the group structure of a particular modulus.

## Error trajectories

Use additive notation for the group of unit ratios. An error
\(x_i\) at transition \(T-t_i\) has distance \(0\le t_i<T\).
Set \(u_i=2^{t_i}\). The intact discrepancy at index k and the
actual endpoint discrepancy are respectively
\[
 A_k=\sum_i u_i^k x_i,\qquad A_B.
\]
Every listed error can be applied to the intended transition from
its observed predecessor. A bad row may report a pass. It therefore
suffices to make \(A_B\ne0\), keep the code intact with \(C=0\),
and mask exactly the nonzero direct rows. The cyclic groups of
orders 11, 29 and 2,048 can, for example, be realized by powers
of 2 modulo 23, 3 modulo 59 and 7 modulo 12,289, respectively.
All samples are units, so the separate zero-endpoint rejection
cannot help.
[Stream assumptions](gfn_stream.md#a-check-that-survives-one-bad-row)

## Three errors and two damaged rows

Take \(p=11\) or 29 and work in \(\mathbb Z/p\mathbb Z\). Suppose
every coefficient is nonzero modulo p. The table gives roots u
and three errors x for each pair of positions \(i,j\). Among the
five direct discrepancies, exactly \(A_i=A_j=1\) are nonzero.
The final column lists **all** zero indices in a period of length
\(p-1\).

| p | i,j | u | x | Zero indices |
| ---: | --- | --- | --- | --- |
| 11 | 0,3 | 4,8,10 | 7,6,10 | 1,2,4 |
| 11 | 1,4 | 3,7,10 | 10,2,10 | 0,2,3 |
| 11 | 2,3 | 4,9,10 | 7,2,2 | 0,1,4 |
| 29 | 0,3 | 5,26,27 | 26,6,27 | 1,2,4 |
| 29 | 1,4 | 6,14,19 | 10,26,22 | 0,2,3 |
| 29 | 2,3 | 7,10,13 | 21,16,21 | 0,1,4 |

The three zero sets for each p have empty intersection. For any B,
choose a row with \(A_B\ne0\). Choose a scalar \(\lambda\) solving
\[
 \lambda^{j-i}=-c_i/c_j\pmod p.
\]
It exists because \(j-i\) is 1 or 3 and coprime to \(p-1\).
Replace every root u by \(\lambda u\). Since 2 generates the
nonzero residues, all three new roots have distinct representatives
\(2^t\) with \(0\le t<p-1\). Thus \(T\ge p-1\) suffices. The
new discrepancies are \(\lambda^k A_k\). This preserves the wrong
endpoint while forcing \(C=\lambda^i(c_i+c_j\lambda^{j-i})=0\).
Mask rows i and j. The resulting faults satisfy \(f+e=3+2=5\).

## A zero coefficient and one damaged row

If \(c_i=0\) as an integer, use the five polynomial coefficients
of
\[
 P_i(z)=\prod_{0\le k\le4,\ k\ne i}(z-2^k)
\]
as errors at distances zero through four in \(\mathbb Z/2048\mathbb Z\).
Then \(A_k=P_i(2^k)\) vanishes at every direct index except i.
For \(B\ge5\), each factor of \(P_i(2^B)\) has 2-adic valuation k,
so the product has valuation \(10-i<11\). At index i the valuation
is \(\sum_{k\ne i}\min(i,k)\le10-i\). The endpoint is wrong,
the code is zero and only
row i needs masking. This gives \(f\le5,\ e=1\).

For p equal to 11 or 29, the same polynomial works modulo p
whenever \(c_i=0\bmod p\) and \(B\bmod(p-1)\) lies outside
\(\{0,1,2,3,4\}\). The six evaluation points are then distinct,
so \(P_i(2^B)\ne0\). Together with the table this proves the
all-integer obstruction for those spacings and \(T\ge p-1\).
The residues of 2,842, 2,444 and 2,372 modulo 28 are 14, 8 and
20. More generally, all nonzero signed powers of two are units
modulo 11, which gives the spacing-independent result together
with the order-2,048 construction.

## Reproduction

The following Python 3 check passed for all 114 pair and coefficient
ratio choices. It tries every nonzero coefficient ratio
for every pair, reconstructs the actual transition distances, and
checks every endpoint index in both periods. It also checks all five
single holes. The valuation argument covers arbitrarily large B.

~~~python
from math import gcd

tables = {
    11: [((4,8,10), (7,6,10)), ((3,7,10), (10,2,10)), ((4,9,10), (7,2,2))],
    29: [((5,26,27), (26,6,27)), ((6,14,19), (10,26,22)), ((7,10,13), (21,16,21))],
}
pairs = [(0,3), (1,4), (2,3)]

def single(i, modulus):
    x = [1]
    for k in range(5):
        if k != i:
            x = [(a-(1 << k)*b) % modulus for a,b in zip([0]+x, x+[0])]
    def row(k):
        return sum(v*pow(2, k*t, modulus) for t,v in enumerate(x)) % modulus
    assert [k for k in range(5) if row(k)] == [i]
    return row

for p, cases in tables.items():
    index = {pow(2,t,p): t for t in range(p-1)}
    assert len(index) == p-1
    covered = set()
    for (i,j), (u,x) in zip(pairs, cases):
        assert gcd(j-i, p-1) == 1 and all(x)
        rows = [sum(v*pow(z,k,p) for v,z in zip(x,u)) % p for k in range(p-1)]
        assert rows[i] == rows[j] == 1
        assert {k for k,v in enumerate(rows) if not v} == set(range(5))-{i,j}
        covered.update(k for k,v in enumerate(rows) if v)
        for ratio in range(1,p):  # c_i/c_j
            scale = pow(-ratio, pow(j-i,-1,p-1), p)
            t = [index[scale*z % p] for z in u]
            assert len(set(t)) == 3
            changed = [sum(v*pow(2,k*d,p) for v,d in zip(x,t)) % p for k in range(p-1)]
            assert changed == [v*pow(scale,k,p) % p for k,v in enumerate(rows)]
            assert (ratio*changed[i]+changed[j]) % p == 0
    assert covered == set(range(p-1))
    for i in range(5):
        row = single(i,p)
        assert all(row(k) for k in range(5,p-1))

for i in range(5):
    row = single(i,2048)
    assert all(row(k) for k in range(5,12))  # 2^k = 0 mod 2048 from 11 onward
assert [k % 28 for k in (2842,2444,2372)] == [14,8,20]
for order, base, modulus in ((11,2,23),(29,3,59),(2048,7,12289)):
    assert pow(base,order,modulus) == 1
    assert len({pow(base,k,modulus) for k in range(order)}) == order
print("PASS six-check obstruction")
~~~
