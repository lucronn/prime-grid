# Exact sign tests made of interval products

The [six prefix bits and two inversion bits](proth_unit.md) cannot
give an exact depth-one sign on any prime in the Proth list, even
with an arbitrary lookup table for each prime and each coset. This is
an obstruction to the **all-label** identity. The [held-out scores](proth_holdout.md)
address prediction on average for four small fields.

A second obstruction covers every product built from any selection of
cells on a uniform grid of denominator 192 on squares or 96 on
nonsquares, with an arbitrary correction based on the inversion count
modulo eight. All six earlier intervals fit both grids. The result
allows separate cell selections and corrections for each prime and
each coset. It leaves open other grids, approximate rules and a direct
method for computing the [unit count](proth_unit.md) at a single label.
[Certificate generator and replay](proth_grid.py)

## A finite test valid at prize size

For a prime \(p=1+5^{24}2^{332192752}(1+6j)\) and label \(z\),
write
\[
 P_{d,l}(z)=\sum_{x=1}^{\lfloor lp/d\rfloor}\lfloor 2zx/p\rfloor\bmod2,
 \qquad 1\le l\le d/2 .
\]
This is the bit for the prefix ending at \(lp/d\). Taking differences
gives the cells. The last prefix, through \(p/2\), is constant on
each quadratic coset by Gauss's lemma. The inversion count \(I(z,p)\)
is for multiplication by \(z\) on \(1,\ldots,p-1\).

Use labels \(z=2^a3^b5^c\) with \(0\le a\le12,\ 0\le c\le9\).
The Legendre symbols of 2, 3 and 5 are \(+1,-1,+1\) respectively.
For equal parities of all three exponents the ratio of two labels
is the square of a rational unit \(s\). Its symbol is determined by
the difference of the two \(b\)'s divided by two. Thus the target bit
on these labels equals
\[
              \lfloor b/2\rfloor + C_{a\bmod2,b\bmod2,c\bmod2}\pmod2 .
\]
Allowing the offsets to be independent only makes fitting easier.

Use \(S=2^{20}5^{10}\). For a bound \(b\le B\) the label features
are identical for all integers \(p>2z\) with fixed residues
\(p\bmod S\) and \(p\bmod3^B\). Here \(p\equiv1\bmod S\) and
\(p\equiv2\bmod3\). To see this, set \(L=\lfloor lp/d\rfloor\),
\(H=\lfloor 2zl/d\rfloor\). Counting the same lattice points by rows
gives
\[
 P_{d,l}(z)= LH-\sum_{r=1}^{H}\lfloor rp/(2z)\rfloor\bmod2.
\]
The condition \(r\le H\) is exactly \(rp/(2z)\le lp/d\). Equality
of the two floors contributes zero. Since \(2d\) and \(4z\) divide
\(S3^B\), all needed parities agree. The inversion reciprocity
\[
 4zI(z,p)=(z-1)(p-1)(z+p-1)-4p I(p\bmod z,z)
\]
fixes \(I(z,p)\bmod8\) from \(p\bmod32z\), and \(32z\mid S3^B\).
The case \(z=1\) has inversion count zero. All formulas apply to the
composite representatives used by the replay since \(p\) is coprime
to \(2z\). The character argument only applies at the prime being modeled.

## Contradictions

For the nonlinear lookup use all \(b\le5\) and the six original
endpoints \(p/d\) with \(d=4,6,8,12,16,24\). In each of the 81
possible residue classes modulo 243, two labels have identical
exponent parities, prefix bits and inversion count modulo eight,
but opposite values of \((-1)^{\lfloor b/2\rfloor}\). The replay used
33 distinct pairs, all labels at most 1,728,000. For instance when
\(p\equiv8\bmod9\) the labels 1 and 36 agree on all features and
the required ratio is \((6/p)=-1\).

For the product rule put one column in a binary matrix for each
prefix except the last. Add one indicator column per combination
of \(a\bmod2,c\bmod2,\lfloor I/2\rfloor\bmod4\) for a fixed parity
of \(b\). These columns include the unknown orientation and any
inversion correction. Append the target \(\lfloor b/2\rfloor\bmod2\).
Row reduction produces a set of labels whose XOR is zero everywhere
except the target. Hence no linear choice of prefixes works.

| Coset | Grid | Allowed \(b\) | Residue cases | Largest contradicting set | Largest label used |
|---|---:|---|---:|---:|---:|
| Square | 192 | 0, 2, 4 | 27 | 66 | 6,480,000 |
| Nonsquare | 96 | 1, 3 | 9 | 40 | 42,187,500 |

Each set was verified again with a second integer in its class and
a different floor-sum recurrence. Both routines agreed with 48,640
direct prefix calculations.

    rtk proxy nice -n 19 python3 -B proth_grid.py
