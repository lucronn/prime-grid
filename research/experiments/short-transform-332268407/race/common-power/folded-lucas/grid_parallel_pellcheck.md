# Can the compressed grid identify a prime?

An all-composite grid reproduced all **71,844 highlighted positions** of the 44-bit calculation and the empty 67-bit result. This time the two grids agree even on the exact row values \(Y_i\), column step \(8QK\), and every starting coordinate modulo \(8QM\) for a 29,900,000-bit M. The original labels still have unknown primality. [Replay](grid_parallel_pellcheck.py) · [Original grid and notation](grid_parallel_pellrows.md)

## A small example with known primes

Use \(n_j=2Y^2-(z+40j)^2\) for \(Y=235921\), with four columns starting at zero. The exact bit is the parity of positive odd solutions to \(x^2+16y^2=n_j\). The compressed bit counts the solutions modulo 768 with \(x<2^{19},y<2^{17}\).

| Starting z | Primes from FLINT | Exact bits | Compressed bits |
|---:|:---:|:---:|:---:|
| 6,501 | 1001 | 1001 | 1001 |
| 67,941 | 0000 | 0000 | 1001 |

The two primes are 111,275,173,481 and 111,273,598,841. The starts differ by \(2\cdot8\cdot5\cdot768\). Every modulus dividing 768 gives identical observations on these rows. The replay checked the whole compressed table by convolving both full residue histograms, representing \(2^{34}\) pairs, and by directly summing the shortened 64-by-4 table. This example was selected to demonstrate ambiguity. The [earlier 1,024-position control](grid_parallel_pellrows.md#what-the-fast-calculation-measures) measured recall on a separate sample.

## The full-size control

Write \(R=2^{166096405}\), \(Q=qP\), \(Y_i=Y_0+2Qi\), \(D=8QK\), and \(z_{ij}=z_0+8Qi+Dj\). The 1,536 rows each have 4,096 columns. Let M equal \(\prod_{h=1}^{1000}(2^h-1)\) shifted left until it has 29,900,000 bits. It contains the [earlier observation period](grid_parallel_pellrows.md#an-all-composite-copy).

Change the initial z and its row increment by multiples of \(8QM\), writing the new coordinate \(z'_{ij}=a+bi+Dj\). Pick distinct primes \(p_j=7\bmod8\) coprime to \(QM\) and all \(Y_i\). For \(p=p_j\) choose \(u_j^2=2\bmod p^2\). The Chinese remainder theorem gives simultaneous conditions
\[
 a=u_jY_0+p-Dj,\qquad b=2Qu_j\pmod{p^2}.
\]
Then \(2Y_i^2-(z'_{ij})^2=-2u_jY_i p\bmod p^2\). Each label has its assigned prime divisor exactly once. Since both \(-8\) and \(-16\) are nonsquares modulo p, a representation would force both x and y divisible by p. Thus every exact bit vanishes.

The primes ran from 33,554,503 to 33,837,487. The product of their squares had 204,850 bits. The replay checked the coordinate endpoints, expanded each new label as a quadratic in i, and checked the nonzero quotient modulo p at all **6,291,456** positions. All labels remain between \(R^2\) and \(2R^2\), with 100,000,001 digits.

The original implementation used the low 21 bits and a common residue. For the copy the replay used first differences of the quadratic in j modulo the full 44-bit period and the same short square tables. Both packed masks had SHA-256 430efd72fa87cd34d5788134c692492099441532fc991292837c97ab908053fc. The two compressed field words again equal 8,195,346 and 1,053,181. The decoder's proposed positions 383,457 and 4,906,994 are both composite on the copy. The full-size run took 11.72 seconds of low-priority CPU time including setup.

## Combining observations on fresh grids

Use the [fresh sampling law](grid_parallel_pellrows.md#fresh-sampling-and-the-50-calculation). Allow a selector to see q, K, every Y and each starting z modulo \(8Q\). It may adaptively request additional residues of each starting z, with the least common multiple \(M_i\) of the extra moduli in each row limited to 29,900,000 bits. This includes any cyclic counts computable from those residues. Each attempted position returns one prime-or-composite bit. The bound concerns this information restriction. Full coordinates, factor witnesses or other feedback can convey more information.

Fix the selector's random coins and follow its path assuming every attempted position fails. For each possible residue transcript on this path, the start in row i is uniform on a progression with step \(\operatorname{lcm}(8Q,M_i)\). Indeed the choices of queries are determined by earlier residues along the path. Conditioning on these residues restricts each row separately. Any first success on the real path must be among the attempts on this simulated path.

The probability that any original z interval has length below \(2^{-100}R\) is below \(2^{-80}\) by the [short-interval count](grid_parallel_pellrows.md#how-much-can-a-predictor-use). Work before aborting for translations outside the cone and count only successes inside it. On the other intervals the step is below \(2^{135903557+29900000}\), giving at least \(2^{292747}\) consecutive lifts. Apply the [progression sieve](grid_parallel_pellrows.md#a-second-position-on-the-same-row) with \(L=292747\) and \(e=29900000\). The replay gives
\[
 G>2509.05994,\qquad
 u<0.000398556,\qquad
 \Pr(\text{success within }k\text{ attempts})\le 2^{-80}+ku.
\]
Here u bounds an individual position after observing the residues. Fourteen attempts give **less than 0.558%**. Even 1,254 attempts fall below 50%. The [earlier 0.005212% ceiling](grid_parallel_pellrows.md#how-much-can-a-predictor-use) uses a smaller set of observations.

There is also an all-composite completion of each such long-interval residue transcript. A segmented sieve found 13,083,890 primes 7 modulo eight between \(2^{25}\) and \(2^{30}\). An independent residue-class Legendre sieve gave the endpoint counts 516,013 and 13,599,903. All these primes are coprime to Q. At most \(\lfloor(166096406+29900000)/25\rfloor=7839856\) divide \(Y_i M_i\). Choose 4,096 others separately per row. Prescribe the new row start modulo each \(p_j^2\) as \(u_jY_i+p_j-Dj\) while retaining all observed residues. The resulting period is below \(2^{166049317}\). There is room for a solution in each interval even after reserving the column translations of length below \(2^{-190000}R\).

## Can several periods remove all false pairs?

For a prime label the exact square equation has one positive odd pair \((x_0,y_0)\). Fix \(y=y_0\) and let \(x=2i+1\), \(0\le i<R\). Any weight on \((x^2+d y_0^2)\bmod m\) has period m in i. A linear combination of tables with moduli \(m_j\) therefore satisfies the recurrence \(\prod_j(S^{m_j}-1)\), where S shifts i by one. Both end coefficients are units. A run of \(\sum_j m_j\) zeros forces the sequence to vanish everywhere, by applying the recurrence in both directions.

Selecting just the true pair requires one nonzero entry with at least \(R/2\) consecutive zeros on one side. So removing every false pair by such weights requires \(\sum_j m_j>2^{166096404}\). This is a bound on total period length for individual isolation. Parity cancellation among different false pairs and algorithms avoiding full tables require separate analysis.

## Replay

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pellcheck.py
~~~
