# Sharing squarings in the final order proof

For a step q made from **216,697 distinct certified 512-bit primes**,
a four-way tree with six-bit digits needs at most **1,510,882,765
modular products**, counting each squaring as one product. On the same
input sizes an ordinary balanced binary tree with separate binary
powers needs at least **2,191,200,046 squarings** before counting
other multiplications. The reduction in product count exceeds 31%.
[Operation counts and checks](grid_radial_order_tree.py)

This prices one witness for a selected label. The [multinomial
search](grid_radial_multinomial.md) still requires a way to produce the
fractional readings. Prime generation, gcds, integer work on exponents,
storage traffic and independent verification are additional costs.

## Certificate

Let \(K=216697,\ N=332192810,\ 2^N<n<2^{N+44}\). With
\(q=\prod_{i=1}^K p_i\) as above,
\[
  110732167\le\log_2 q<110948864,\qquad q^3>n .
\]
Require \(n=1+kq\). For a witness \(1\le a<n\), compute
\(r=a^k\bmod n\) and all \(v_i=r^{q/p_i}\bmod n\).
Check \(v_1^{p_1}=1\bmod n\) and
\(\gcd(n,\prod_i(v_i-1))=1\). Then r has order exactly q modulo
every prime divisor of n. Apply the [cubic discriminant
test](grid_circle_certified.md#an-order-test-from-the-spacing) to
exclude a product of two such divisors. These conditions give a
deterministic certificate. At a prime n, a uniform witness misses with
probability at most \(\sum_i1/p_i<2^{-493}\).

Two factors could be omitted unconditionally by moving them into k,
since \(3\cdot511(K-2)>N+44\). Omitting three needs a check of the
actual product. All counts below use the full K.

## One stream for several powers

A node carrying h factors and a residue x splits into t groups of
sizes \(c_i\) differing by at most one, larger groups first. Use the
chosen fanout or h if smaller. Child i receives \(x^{E_i}\bmod n\)
where \(E_i\) is the product of all factors at this node outside
group i. This gives the required complementary powers at the leaves.

For digit size b put \(R=2^b\) and write \(E_i=\sum_j d_{ij}R^j\).
Stream \(x,x^R,x^{R^2},\ldots\) once, using b squarings per advance.
At index j put the current residue into bucket \(d_{ij}\) for each
child, multiplying entries in the same bucket and skipping zero
digits. The first entry of any bucket needs only assignment.

To read a child, scan its buckets downward from the highest occupied
digit D to one. At each digit, multiply the running product by the
bucket if present. Multiply the output by the running product at every
digit, including gaps. Each entry in bucket d contributes exactly d
times. Starting both products by assignment, the count for s nonzero
digits in u occupied buckets is
\[
  (s-u)+(u-1)+(D-1)=s+D-2 .
\]
No division or inversion is needed.

For each node choose b between one and the stated cap to minimize the
sum of the following bounds, breaking ties toward smaller b.
\[
 m_i=\left\lceil512(h-c_i)/b\right\rceil,\quad
 S=b(\max_i m_i-1),\qquad M=\sum_i(m_i+2^b-3).
\]
Here S counts squarings and M counts other multiplications. Apply the
same rule for a single exponent at the fixed cap for both scalar
powers, with widths \(N+44-511K=221460687\) and 512. Include another
\(K-1\) multiplications for the product of differences.

| Fanout | Digit cap | Depth | Squarings | Other multiplies | Total | Slots | GB |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 5 | 18 | 1,230,046,255 | 452,062,740 | 1,682,108,995 | 85 | 3.530 |
| 2 | 6 | 18 | 1,230,012,738 | 389,587,157 | 1,619,599,895 | 148 | 6.146 |
| 4 | 5 | 9 | 967,548,365 | 638,595,348 | 1,606,143,713 | 154 | 6.395 |
| 4 | 6 | 9 | 967,485,042 | 543,397,723 | 1,510,882,765 | 282 | 11.710 |
| 8 | 5 | 6 | 802,385,610 | 953,969,716 | 1,756,355,326 | 282 | 11.710 |
| 8 | 6 | 6 | 802,316,754 | 804,333,785 | 1,606,650,539 | 538 | 22.340 |

Slots measure dense residue storage under depth-first traversal.
Allow \(t(R-1)+6\) slots during a node for buckets, running values and
scratch residues. Reuse a cleared row for its output. During a child
visit only the unvisited siblings add slots. At a leaf reserve the
scalar workspace. Decimal GB uses 41,524,107 bytes per residue and
excludes the modulus, exponents, bookkeeping and multiplication
workspace. The replay computes these counts by node size.

For the comparison, a balanced binary tree has \(2^{18}-K\) leaves
at depth 17 and the rest at 18. Summing h over its internal nodes
gives \(J=18K-(2^{18}-K)=3855099\). The two separate complementary
powers at a node need at least \(511h\) binary squarings together.
The initial exponent is at least \(2^{N-512K}\). The final leaf
power adds at least 511 squarings, giving \(N-512K+511(J+1)\).
Product counts use equal weights for squaring and multiplication.
Wall time also depends on their relative costs and data movement.

## Scaled controls

The [replay](grid_radial_order_tree.py) checked 2,920 powers against
direct modular exponentiation and audited the bucket counts. Each
of the six schedules matched direct powers and the previous binary
order test on 521 scaled cases. There were 51 successful witnesses
per schedule. Both 5,461 and 26,824,547 passed the order conditions
and failed the discriminant test as required.

The earlier 922 seeded draws supplied eight FLINT-certified 512-bit
primes. All six schedules matched the direct complementary powers for
these factors modulo 65,537. The prize-size table uses arithmetic
bounds. The replay took 0.94 CPU seconds on one run.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_radial_order_tree.py
~~~
