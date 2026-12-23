# A shared Proth test with 8,192 values on each axis

A single modular power followed by one polynomial product and one
geometric evaluation can identify all primes in a chosen batch.
The two axes cover the full **67,108,864** multipliers. On a known
32-bit component the evaluation took **11.005 ms** against 139.619 ms
for the direct product. This measures the calculation **after** the
power. On 21 small candidates the full procedure took 292.569 ms
against 0.063 ms for separate Proth tests.

[Replay](grid_proth_chirp.py) · [Shortening the common power](grid_proth_draws.md) · [Two-coordinate proof](grid_proth_cross.md) · [Reusing archive residues](grid_proth_archive.md)

## Exact batch identity

Use the [original progression](proth_eta.md)
\[
 m=332192807,\quad A=8192,\quad h_t=2+3t,\quad
 N_t=1+2^m h_t,\qquad 0\le t<A^2 .
\]
Let P be the product of the selected labels, with each index used
once. It may include labels that share divisors. Write
\[
 z=3^{2^{m-1}}\bmod P,\qquad
 F(X)=\prod_{i=0}^{A-1}(X+z^{3i}).
\]
Then
\[
 \boxed{\displaystyle
 \gcd\left(P,\prod_{j=1}^{A}F(z^{3Aj-1})\right)
 =\prod_{t\ {\rm selected},\ N_t\ {\rm prime}}N_t .}
\]
Indeed, each difference \(3Aj-1-3i\) is \(2+3t\) for
\(t=Aj-i-1\), which covers the whole range exactly once. Thus
the tested product equals \(\prod_t (1+z^{h_t})\) up to the unit
\(z^{3A\binom A2}\).

For prime p in the batch, \(p=17\bmod24\) gives \((3/p)=-1\).
Euler's criterion yields \(z^{h_t}=-1\) at its own index.
For each prime q dividing a composite N in the batch,
\(q\ne 1\bmod 2^m\). Otherwise both q and \(N/q\) would exceed
\(2^m\), whereas \(N<2^{2m}\). Therefore the order of z modulo q
is odd, so no power of z can equal \(-1\) there. This also proves
that an actual prime label cannot divide a composite label. Including
unselected indices in the polynomial is safe.

## Evaluation without divisions

For \(F_b(X)=\prod_{i<b}(X+z^{3i})=\sum f_i X^i\),
\[
 F_{2b}(X)=F_b(X)\sum_{i=0}^b f_i z^{3b(b-i)} X^i.
\]
Starting at \(X+1\) takes 13 doublings. For the evaluation put
\(w=z^{3A}\), \(T_j=j(j+1)/2\), \(f_i=[X^i]F\). Use arrays
\[
 U_{A-i}=f_i z^{A-i} w^{\binom A2-\binom i2},\quad 0\le i\le A,
 \qquad V_j=w^{T_j},\quad 0\le j<2A.
\]
Since \(T_{i+k}=\binom i2+i+ik+T_k\), their convolution satisfies
\[
 (U*V)_{A+k}=z^A w^{\binom A2+T_k}F(z^{3A(k+1)-1}),\qquad 0\le k<A .
\]
Every scale is a unit. No division or distinctness of the evaluation
points is needed. The replay uses ordinary polynomial multiplication.
A length-\(2A\) cyclic convolution would suffice because only positions
below A receive wrapped terms. The two input arrays hold \(3A+1\)
coefficients. With quasi-linear polynomial multiplication this costs
quasi-linear work in A after z is supplied, as opposed to forming
the full square of A entries.

## Verification

* The replay checked 3,224 scaled values at 520 choices of modulus,
  unit and size, including repeated roots. A separate implementation
  checked 2,904 composite-modulus examples and both wrap signs.
* For odd m from 9 through 31, all 1,320 small batches agreed with
  FLINT on 10,560 numbers, including 1,531 primes. In these tests
  \(A=2^{\min(5,\lfloor(m-2)/2\rfloor)}\), so \(N<2^{2m}\).
* For the full exponent and all \(A^2\) positions, use the previously
  known component \(q=2147484791\) at \(t=50274634\). Reducing the
  exponent modulo \(q-1\) gives \(z=1156542003\). A separate NumPy
  calculation multiplied the 67,108,864 terms in blocks of 32 rows.
  Both routes returned **1,243,411,985** modulo q after removing the
  known scale. This uses q as a control. The result supplies no new
  verdict for an unresolved label. [Saved records](proth_eta_band34.md)
* At full index width and \(m=31\), take \(t_j=\lfloor j(A^2-1)/(k-1)\rfloor\)
  for \(0\le j<k\). FLINT found zero primes for \(k=16\) and four
  for \(k=21\) at indices 6,710,886, 43,620,760, 46,976,204 and
  63,753,419. The exact batch result and individual tests agreed.

| Full index range, m = 31 | Product bits | Polynomial method | Separate Proth |
|---|---:|---:|---:|
| 16 labels | 893 | 179.151 ms | 0.048 ms |
| 21 labels | 1,179 | 292.569 ms | 0.063 ms |

These are CPU medians of three alternating runs, including the full
power and reading out the product. Both methods return the product
of the primes. The shared algorithm handles a dense range even on
sparse batches. The measured ratios depend on batch size and software.

## Limits on the saving

The [modeled search](proth_eta_one.md#cost-of-the-missing-step) uses
3,840,000 chosen labels. One dense residue modulo their product uses
over 159.45 TB. The two dense arrays alone would occupy about 3.92 EB
before scratch space. Blocking changes peak storage. The initial
332,192,806 squarings already require over 5,248 years at 320 GB/s
if each square writes one full result. The same aggregate write count
holds if the batch is divided into pieces and each piece uses this
power. The complete direct implementation misses the budget.

A limitation persists even if an arbitrary number of powers of 3
can be combined. Start with \(3^a\) for \(|a|\le H\), use products
and quotients, and detect a prime by any pair of opposite values.
At a prime label, 3 has order divisible by \(2^m\) because it is a
nonsquare. Thus opposite \(3^u,3^v\) require
\(u\ne v,\quad 2^{m-1}\mid u-v\). At depth d, \(|u-v|\le 2^{d+1}H\).
Starting with 3 requires \(d\ge m-2\), regardless of the number
of comparisons. Even supplying every \(3^a\) whose absolute exponent
is below \(2^{28}\) leaves \(d>m-30\). This bound concerns generating
individual powers by binary products and quotients. It leaves open
direct calculation of the final aggregate by a different identity.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_proth_chirp.py
~~~
