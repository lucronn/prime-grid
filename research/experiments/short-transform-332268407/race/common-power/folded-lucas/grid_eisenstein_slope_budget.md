# Cost of writing a shared rational function at every binary step

A successful batch of 4,941,823 candidates needs **over 3.0017 years**
of writes at 320 GB/s under the dense representation below. The
5,628,696-candidate batch for the two-hit locator needs **over 2.0490
years**. These are lower bounds on traffic under specified storage
assumptions. They exclude arithmetic, reads, setup and verification.

[Replay](grid_eisenstein_slope_budget.py) · [Grid and batch sizes](grid_eisenstein_wheel.md) · [Shared-divisor bound](grid_eisenstein_monomial.md#how-much-sharing-can-the-modulus-gain)

## Which computation is priced

Use a single batch of n distinct labels from the 75-million grid,
containing at least one prime. Fix one sign per slope \(t_i=b_i/a_i\).
For each nonempty binary prefix \(e_j\) of \(E=A^2Z(Z+1)/3\), represent
the powers at **every** label by
\[
  2^{e_j} = P_j(t_i)/Q_j(t_i) \pmod {N_i}.
\]
Both polynomials have integer coefficients and degree at most a
fixed \(D<n\). Every evaluated denominator is a unit modulo its label.
The representation writes dense arrays, each with \(D+1\) slots
of uniform width \(w_j\) bits, with coefficient magnitudes below
\(2^{w_j}\). Width can change at each step. Charge only one array
per state, or \((D+1)w_j\) bits, and give the second array for free.
A year contains 365 days. The two batch sizes come from separate
unverified probability models for the desired outcome. The bounds
apply to any successful subset of the corresponding size.

## How often a power can be exceptional

At a prime label, \(2^E\) has order 3 and \(v_3(E)=m-1\), so the
order of 2 contains \(3^m\), with \(m=70490349\). If \(2^{e_j}\)
or \(2^{e_j+1}\) is a sixth root of unity, then
\(e_j=0\) or \(-1\bmod 3^{m-1}\).

The replay builds the actual 332,571,022-bit exponent. Its little-endian
bytes have SHA-256
8c6ac0704ccc3efc4fed15cdff2002c42c46a487aa80a85135ca1a6a3f0c4d8e.
They contain neither four consecutive zero bytes nor four consecutive
all-one bytes. Any run of 39 identical bits would contain four full
bytes, so every run has length at most 38.

Split the prefix lengths into three intervals of at most 111,000,000
positions. Two exceptional prefixes in the same interval are related
by \(e_{j+k}=2^k e_j+v\) with \(0\le v<2^k<3^{m-1}\). The two allowed
residues force \(v=0\) or \(2^k-1\). Hence \(k\le38\), even for the first
and last exceptional prefixes there. At most **117** exceptional
starts occur among all disjoint blocks.

## When a modular update is an exact equality

Each label exceeds \(2^H\), with \(H=332192806\). The angle-spacing
bound gives
\[
 \log_2\operatorname{lcm}(N_1,\ldots,N_n)> L=nH-1028988264776 .
\]
Use \(h=\sqrt{-3},\ \kappa=2Z+1,\ \nu=\kappa h/3\).
The identity \(4d_i N_i=\kappa^2a_i^2+3b_i^2\) sends h to
\(3b_i/(\kappa a_i)\) and hence \(\nu\) to \(t_i\) modulo \(N_i\).
These reductions are well defined. All prime divisors exceed
75 million, exceeding both coordinates, and any common divisor of
\(\kappa\) and \(N_i\) would divide \(3b_i^2\).

For small D, evaluate the two polynomials at \(\nu\) and multiply
both values by \(3^D\), obtaining Eisenstein integers \(p_j,q_j\).
The bit length of \(\kappa\) is 166,096,422 and \(D+1<2^{23}\).
Summing the absolute values of the cleared terms gives the bound
\[
 \operatorname{Norm}(p_j),\operatorname{Norm}(q_j)
 <2^W,\qquad W=2(w+166096430D+23)
\]
whenever all widths in the block are at most w. For the next bit
\(\epsilon\) the discrepancy
\[
 p_{j+1}q_j^2-2^\epsilon p_j^2q_{j+1}
\]
reduces to zero at every label. Its norm is divisible by their lcm
and is below \(9\cdot 2^{3W}\). When \(3W+4<L\), the discrepancy
vanishes in the field. The evaluated denominator is nonzero because
it reduces to a unit at the prime label.

For large D, evaluate at the rational slope of a single prime label,
clearing \(a_i^D\) instead. Both coordinates are below \(2^{17}\),
so the absolute values of the resulting integers are below \(2^J\)
with \(J=w+17D+23\). If \(3J+2<H\), the discrepancy has absolute
value below the prime and again vanishes exactly.

## Growth during a block

After k exact steps a starting value r becomes \(2^v r^{2^k}\) with
\(0\le v<2^k\). Reduce numerator and denominator to coprime terms.
A prime factor away from 2 in either term forces a final log base
two norm of at least \(2^k\), or a log absolute value of at least
\(2^k\) in the rational case. Otherwise r is a unit times \(2^a\)
because 2 is inert in the Eisenstein integers. Unless \(a=0\) or
\(-1\), the final exponent \(2^ka+v\) has magnitude at least \(2^k\).
The two exceptions reduce to the exceptional starts counted above.
The reduced heights cannot exceed the original heights.

Consequently 51 exact steps in a small-degree block would exceed
the allowed height since \(L<2^{51}\). In a large-degree block,
29 steps suffice since \(H<2^{29}\). Each nonexceptional block of
52 states therefore forces at least one wide array.

## Integer thresholds and traffic

The replay uses
\[
 C=\lfloor(L-7)/6\rfloor-24,\quad
 w_H=\lfloor(H-3)/3\rfloor-17(n-1)-24,\quad
 D_0=\lfloor C/(166096430+w_H)\rfloor,\quad
 w_L=C-166096430D_0.
\]
With \(D\le D_0\), \(w\le w_L\) forces exact small-degree updates.
With \(D>D_0\), \(w\le w_H\) forces exact large-degree updates.
The former forces at least one coefficient wider than \(w_L\)
per charged block, while the latter forces at least \(D_0+1\)
slots wider than \(w_H\). The conservative charge per block in
bits is \(\min(w_L,(D_0+1)w_H)\).

| Quantity | 4,941,823 labels | 5,628,696 labels |
|---|---:|---:|
| Degree cutoff | 1,418,110 | 1,719,469 |
| Small-degree width threshold in bits | 37,891,835,129,435 | 25,866,225,953,671 |
| Large-degree width threshold in bits | 26,719,936 | 15,043,095 |
| Minimum whole bytes per charged block | 4,736,479,391,179 | 3,233,268,819,956 |
| Years for 6,395,479 charged blocks, rounded down | 3.0017 | 2.0490 |
| Years if always above cutoff, using 30-state blocks, rounded down | 5.2030 | 3.5517 |

If capacity varies, use the same proof on blocks entirely on one
side of the cutoff, padding the field evaluations algebraically to
the largest degree in the block. To fit one year, at least 4,264,884
or 3,274,329 blocks respectively would have to cross the cutoff.
The estimate leaves open unrestricted switching, compressed storage,
reuse without full writes, other exponentiation chains, and methods
computing only the final result.

## Reduced check

For each of the first two, three and four primes congruent to 1
modulo 3 taken together, use all four coordinates for every pair.
At three successive m values per grid, reduce every prefix power
modulo the oriented Eisenstein product. For a remainder
\(u+v\omega\), the common linear fraction is
\[
 \frac{\kappa(2u-v)+3vt}{2\kappa}.
\]
At every prefix the replay verifies its value against separate
integer powers at each label. The final gcd must equal the product
of the prime labels identified by FLINT.

| Labels per grid | Prefixes | Comparisons | Prime occurrences | Mean maximum coefficient width as share of product bits |
|---|---:|---:|---:|---:|
| 4 | 1,185 | 4,740 | 0 | 61.5% |
| 12 | 1,818 | 21,816 | 1 | 53.3% |
| 24 | 3,352 | 80,448 | 1 | 51.5% |

All **6,355 prefixes**, **107,004 comparisons** and nine final
gcds passed. Only the exponent and cost constants were computed
at full size.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_eisenstein_slope_budget.py
~~~
