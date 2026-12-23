# Odd windows for the final order witness

For the [repeated-prime step](grid_order_new_theta36_reuse.md) with
4,096-bit prime factors, the upper bound for one witness falls by
**5.6803%**, to **961,141,200 modular products**. The [saved
step](grid_radial_seed.md) with 216,697 distinct 512-bit factors also
admits this schedule. The improvement applies after candidate selection.
The [two-line coefficient](grid_order_new_theta36_circle.md) remains
expensive to extract.

| Factor width | Distinct factors | Previous bound | New bound | Residue slots |
|---:|---:|---:|---:|---:|
| 512 | 216,697 | 1,510,882,765 | 1,428,812,220 | 282 |
| 512 | 178,500 | 1,302,958,787 | 1,229,796,340 | 282 |
| 1,408 | 59,300 | 1,127,946,054 | 1,067,301,153 | 282 |
| 4,096 | 19,520 | 1,019,024,508 | 961,141,200 | 277 |

The table counts each squaring as one modular product. Generating the
step, integer work on exponents, gcds, the discriminant check, memory
traffic and independent verification cost extra. The slots exclude
modulus, exponent storage and multiplication workspace, following the
[previous tree](grid_radial_order_tree.md). Full-size wall time is unknown.

## One sequence of squares for all children

At a tree node let \(x\) be the incoming residue and \(e_i\) the product
of the factors outside child i but inside this node. We need \(x^{e_i}\)
for every child. Use a sliding window of width w, with
\(B=2^{w-1}\) buckets per child. Visit \(x^{2^j}\) for increasing j.
When the current low bit of a child's remaining exponent is one,
read the low w bits \(2k+1\) and multiply this power into bucket k
of that child. Subtract the digit. Halve all remaining exponents after
each step. A nonzero digit forces at least \(w-1\) zero bits afterwards.

For one child write \(H_k\) for the bucket products. Traverse k from
\(B-1\) down to zero with a running product \(C_k=\prod_{r\ge k} H_r\).
Accumulate \(D=\prod_{k=1}^{B-1} C_k\) as part of the traversal.
The child residue is
\[
 C_0 D^2 = \prod_{r=0}^{B-1} H_r^{2r+1}.
\]
Thus a seven-bit window uses 64 buckets per child, close to the
63 buckets for the old six-bit fixed digits. No inversion is required.

For s nonzero digits, u occupied buckets and highest index h, assembling
the buckets costs \(s-u\) products. Traversing them costs \(u-1\)
products for C and at most \(h-1\) for D when \(h>0\). One square and
one product finish the computation. If \(h=0\), return \(C_0\) directly.
For exponent width bounds \(l_i\), an overall bound including the shared
squarings is
\[
 \max_i l_i - 1
 + \sum_i (\lceil l_i/w\rceil + 2^{w-1} - 1).
\]

## Schedule and reduced tests

The [replay](grid_order_new_theta36_certfamily.py) searches balanced
splits into two through eight children, larger children first. At a node
with f children and r waiting siblings on the stack, require
\(r+6+f2^{w-1}\le282\). Cache the best product bound by prime width,
node size and r. At every leaf reserve 128 buckets plus six scratch slots.
As before, charge the scalar powers at widths
\(332192810+44-(b-1)F\) and b for F distinct b-bit factors. Use window
nine for the initial scalar and the best window up to eight for the
last one. Charge \(F-1\) products for combining the leaf differences.
The exponents, order conditions, discriminant test and sampling law
are those of the repeated-prime certificate.

The replay checked 3,600 powers against independent modular exponentiation.
It verified the first 16 saved 512-bit chains and checked their
complementary powers at two small moduli. On 768 reduced candidate and
base pairs, 55 of 79 primes passed the selected witness and all 689
composites were rejected. The composite \(701\cdot3851\) passed the
order checks and failed the discriminant test.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_certfamily.py
~~~
