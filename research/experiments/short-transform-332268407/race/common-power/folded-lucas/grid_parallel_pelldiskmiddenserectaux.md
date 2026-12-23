# A signed test and a sharp cost for reusing record-prime checkpoints

A base-three test on the [record-prime grid](grid_record_linear.md)
ends **one squaring earlier** and avoids the inverse used to extract
the proposed root. It still takes **332,192,810 consecutive squares**
after a small initial power. The test recognized all 216 primes among
2,773 distinct reduced cases. A failure of the second comparison
alone leaves the label unresolved.

I also tested whether precomputed values could let a search skip most
of that chain. With 3,020 arbitrary units free, making the 3,021
specified checkpoints still needs **13,128 products**. This is the
exact minimum on a successful prime in the multiplicative model below.
A method computing just the final decision could avoid producing these
checkpoints.

[Replay](grid_parallel_pelldiskmiddenserectaux.py) ·
[Earlier decreasing-order argument](principal_checkpoints.md)

## A test with one final product

Use the [certified Mersenne prime](https://www.mersenne.org/primes/?press=M136279841)
and parameters
\[
 s=136279841,\quad P=2^s-1,\quad h=59633129,\quad H=h-1,\qquad
 k=3j+2,\quad 0\le j<2^{26},\quad n=1+k2^hP^2.
\]
Here \(n=5\bmod12\) and \(B=k2^h<P-1\). Take \(x=3^k\bmod n\)
and \(X_t=x^{2^t}\bmod n\). Accept if
\[
 \boxed{X_{H+2s}X_H=-X_{H+s+1},\qquad X_{H+s}\ne-X_H\pmod n.}
\]
Both comparisons use only values already in the chain and one final
product. With \(w=X_{H+s}/X_H\), the first comparison says
\(w^P=-1\), and the second says \(w\ne-1\).
Indeed \(w=x^{2^H P}\) and \(P^2=2^{2s}-2^{s+1}+1\).

Then \(-w\) is a nontrivial P-th root. Some prime divisor q of n sees
it as nontrivial. At any q where it reduces to one the geometric
quotient of the P-th power is P modulo q, a unit, so it would be one
even at the full prime power. Thus some \(q=1\bmod P\).
If q is proper, write \(n=(1+uP)(1+vP)\). Then \(u,v\) are positive
even numbers and \(P\mid u+v\), so \(u+v\ge2P\). This gives
\(B=uv+(u+v)/P\ge2(u+v)-4+2\), impossible.
This is the [divisor exclusion](grid_record_linear.md#shared-generating-power)
in the special residue class needed here.

At a prime n the first test holds by quadratic reciprocity. If the
second fails, another quadratic nonresidue can be tried in place of
three. A uniform nonresidue at a prime misses with probability \(1/P\),
by cyclicity and \(P\nmid B\). On a success the order of x is exactly
\(2^h P^2\), since \(x^{2^HP^2}=-1\) fixes the two-part and the
nontriviality check requires both powers of P. Modulo signs its order
is \(R=2^H P^2\).

## Which checkpoints can be skipped?

Divide each of the three segments of lengths \(H,s,s\) into gaps of
110,000 with the shorter remainder first. The 3,021 gaps comprise
3,018 of length 110,000, two of length 99,841 and one of length 13,128.
Let their starts be \(t_0=0<t_1<\dots<t_{L-1}\), their lengths
\(g_i=t_{i+1}-t_i\), and \(t_L=H+2s\). Request \(X_{t_i}\) for
\(0\le i<L\), including \(X_H,X_{H+s}\) and excluding the terminal
value. This measures the cost of generating the intermediate values.
The test itself still needs a final comparison.

Count every supplied unit, including x if supplied, toward d.
Allow copies, inversions and signs for free. A product or quotient of
two available residues, including a square, costs one. Each checkpoint
may use any of the earlier results. Set C equal to the sum of the gaps
after deleting the d largest. Then the optimum is **exactly C**.
For the upper bound, omit the final gap as one of the largest, supply
the initial value and the checkpoint after every other omitted gap,
and square across the rest.

| Free units d | Minimum products | Lower bound with free shifts as below |
|---:|---:|---:|
| 1 | 332,082,810 | 332,082,703 |
| 2 | 331,972,810 | 331,972,703 |
| 32 | 328,672,810 | 328,672,703 |
| 512 | 275,872,810 | 275,872,703 |
| 2,048 | 106,912,810 | 106,912,703 |
| 3,018 | 212,810 | 212,703 |
| 3,019 | 112,969 | 112,862 |
| 3,020 | 13,128 | 13,021 |
| 3,021 | 0 | 0 |

For the shifted bound also allow multiplication by arbitrary powers
of each supplied unit j for free, with total absolute exponent
\(S_j\) and \(\prod_j(1+S_j)\le2^{107}\). A new residue arising from
some other operation can be counted as another supplied unit.
These are arithmetic counts at a prime. They leave other representations,
nonmultiplicative computation and early rejection of composites open.

## Closing the equal-order part of the chain

After time H the checkpoints all have order \(P^2\) modulo signs.
A proof by ratios of successive orders would count only the prefix.
Instead express every available value by an integral row of exponents
on the d supplied units, modulo signs. Let V have the checkpoint rows
\(v_i\), oriented by inversion as needed. After T products every minor
of the available rows in any column set J has absolute value at most
\[
                      2^T\prod_{j\in J}(1+S_j).
\]
The initial rows are unit vectors. A new sum or difference increases
the prior maximum by at most a factor of two by expanding the new row.
A shift by a in column j adds at most \(|a|\) times the bound omitting
that column, exactly covered by increasing \(S_j\).

Form W from the adjacent relation rows
\(2^{g_i}v_i-v_{i+1}\) for \(i<L-1\), and the final row
\[
              2^{g_{L-1}}v_{L-1}+v_{i(H)}-2v_{i(H+s)},
 \qquad t_{i(z)}=z.
\]
Every row of W evaluates to one modulo signs. The left multiplier
taking V to W has determinant
\(2^{H+2s}+2^H-2^{H+s+1}=R\), by eliminating the adjacent relations.
Thus both row lattices have the same rank r. Their quotient maps onto
the cyclic group generated by x modulo signs, so its index is a
multiple of R. Any choice of r independent W rows spans a sublattice
of at least that index in the V lattice. Expressing those rows in an
integral basis of the V lattice proves that every nonzero r-row minor
of W has absolute value at least R.

Conversely, expand such a minor by the displayed formulas. Each of its
rows introduces a factor at most \(2^{g_i}+3\). There are at most d
rows, so their gaps sum to at most \(t_L-C\). Hence
\[
 2^{t_L}(1-2^{-s})^2
 \ \le\ 2^{T+t_L-C}\prod_j(1+S_j)\,(1+3/2^{13128})^L .
\]
The ratio of the last factor to \((1-2^{-s})^2\) is strictly below
two, even replacing 13,128 by 16 and s by four. Integrality gives
\(T\ge C\) without shifts and \(T\ge C-107\) with the stated shifts.

### Arbitrary orders

The same argument applies to any order R modulo signs with
\(2^{t_L-1}\le R\le2^{t_L}\) on this schedule. Expand
\(2^{t_L}-R=\sum_{i<L} c_i 2^{t_i}\) with
\(0\le c_i<2^{g_i}\). Use the closing row
\(2^{g_{L-1}}v_{L-1}-\sum c_i v_i\) instead. Its coefficient sum
in absolute value is at most \((L+1)2^{g_{L-1}}\) since the last gap
is a largest one. Its determinant is R. This loses at most 13 products
in the lower bound because \(2(L+1)(1+3/2^{16})^L<2^{13}\).
No special shape of the order is needed for that estimate.

## Checks

The replay verified 176 closing determinants, including dense rows.
For \(s=3,h=1,k=2,n=197\) it used breadth-first search over actual
residues up to inversion and signs. The minima for offsets
\((0,3)\), \((0,1,3)\), \((0,2,3,4)\) as d grows from one to one
less than the number of offsets were respectively \(3\), \(3,1\)
and \(4,2,1\). The search visited 113,960 states across its levels.

For \(s=3,5,7,13,17,19,31\) it used odd \(1\le h<s-1\),
\(2\le k<500,\ k=2\bmod3,\ 4\mid k2^h<P-1\), comparing the
signed checks with direct modular powers and FLINT primality.
The reduced controls took 0.208 CPU seconds on one low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectaux.py
~~~
