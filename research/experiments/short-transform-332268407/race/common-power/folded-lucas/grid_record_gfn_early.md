# Can an eighth-power character replace the long base-two screen?

For \(A=Rw\) with odd w, let \(F=2A,\ N=1+F^4\), using the [23 Proth inputs](grid_record_gfn.md) for R. Every prime N satisfies
\[
                  2^{A^4}=(-1)^{(w-1)/2}F\pmod N .
\]
Computing the corresponding eighth-power residue symbols by reciprocity gives exactly the same predicted signs on **every composite**. This proposed early screen would remove **zero** of the [8,855,345 surviving prime multipliers](grid_record_gfn_sieve.md).

[Replay](grid_record_gfn_early.py) · [Earlier single-label calculation](grid_record_gfn_seed.md) · [Hilbert reciprocity, Milne VIII §§5.8–5.10](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=247)

## Why multiplication hides the local discrepancies

Let \(\zeta\) be a primitive eighth root, \(K=\mathbf Q(\zeta)\), and \(\pi_A=1+F\zeta\) of norm N. At each prime \(q\mid N\), F has order eight, so \(q=1\bmod8\). There is exactly one prime of K over q that divides \(\pi_A\), the one sending \(\zeta\) to \(F^3=-1/F\bmod q\). Its multiplicity is \(\nu_q(N)\).

For an element g of K that is a unit at all these primes, define the local index \(j_q(g)\bmod8\) by reducing at this root and writing
\[
       g^{(q-1)/8}=(F^3)^{j_q(g)}\pmod q.
\]
The aggregate symbol is \(\zeta^{J_A(g)}\), with \(J_A(g)=\sum_{q\mid N}\nu_q(N)j_q(g)\bmod8\).

For every g with no odd prime in its numerator or denominator ideals, the index depends only on \(A\bmod64\). Indeed for \(A=B\bmod64\), the ratio \(\pi_A/\pi_B\) differs from 1 by a multiple of 128 at the places over two. It is a local eighth power by Hensel's lemma since \(7>2\cdot3\). Apply the eighth Hilbert symbol product formula with g and this ratio. The remaining odd-place terms give the quotient of the two aggregate symbols. This yields \(J_A(g)=J_B(g)\) without any primality hypothesis on the norms.

Each listed \(P_i\) also has \(J_A(P_i)=0\). It is an eighth power locally at two since \(P_i=1\bmod128\). At primes over \(P_i\) the element \(\pi_A\) is 1 modulo \(P_i\) and hence a local eighth power. The same product formula now leaves only the aggregate symbol at \(\pi_A\). Therefore \(J_A(R)=0\).

## A finite table

The replay finds one prime \(1+(2B)^4\) for each odd class of B modulo 64, with \(B\le1277\). It computes the indices by modular powers on these primes. The four entries with the same B modulo 16 always agree. The seven bases below have norms supported at two, taking \(F=\zeta^3\) in K and \(i=\zeta^2\). Thus these exponents hold on all odd A. The table also covers products and quotients by addition and subtraction of columns.

| A mod 16 | \(\zeta\) | \(1-\zeta\) | \(1+\zeta-\zeta^3\) | \(1+i\) | 2 | \(1-F\) | \(1+F\) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 2 | 7 | 7 | 5 | 6 | 0 | 5 |
| 3 | 2 | 0 | 1 | 1 | 6 | 3 | 6 |
| 5 | 2 | 5 | 3 | 5 | 6 | 2 | 3 |
| 7 | 2 | 6 | 5 | 1 | 6 | 5 | 4 |
| 9 | 2 | 3 | 7 | 5 | 6 | 4 | 1 |
| 11 | 2 | 4 | 1 | 1 | 6 | 7 | 2 |
| 13 | 2 | 1 | 3 | 5 | 6 | 6 | 7 |
| 15 | 2 | 2 | 5 | 1 | 6 | 1 | 0 |

Since \(2Rw=\zeta^3\) in the reductions, \(J_A(w)=3J_A(\zeta)-J_A(2)-J_A(R)=0\). At a prime label, \(2=-i(1+i)^2\) gives \(2^{A^4}=\zeta^{J_A(1+i)-2}\), with exponent 3 or 7 according to A modulo four. As \(R=1\bmod4\) and \(\zeta^3=F\), this proves the stated base-two condition. On a composite the same aggregate sign need not equal the actual residue of the long power.

## Reduced controls

Use all odd primes \(w<2048\) other than R and keep labels with no divisor through 257. Both scaled R values are 1 modulo 128. The replay uses FLINT primality and the small labels' factorizations to evaluate all local symbols independently.

| R | Input labels | After sieve | Primes | Composites with a different local vector | Aggregate passes | Actual long-power passes |
|---:|---:|---:|---:|---:|---:|---:|
| 257 | 307 | 156 | 34 | 122 | 156 | 34 |
| 641 | 307 | 157 | 30 | 127 | 157 | 30 |

A separate \(A=511\) control included \(17^2\mid N\). The replay took 0.823 CPU seconds on one low-priority thread. The long congruence is a necessary condition. A candidate that passes it still needs a proof.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u grid_record_gfn_early.py
~~~
