# How much of an Euler test can the Mersenne candidates share?

A single power screens a whole batch. Every prime survives. With a
uniform random unit, each composite has at most **one chance in four**
of surviving. In 32 small trials, all four primes passed each time
and all 512 composite comparisons failed. The shared calculation took
2.8 times the CPU time of separate Lucas–Lehmer tests in the last run.

On the [50% discovery schedule](grid_census.md) the common exponent
saves **1.49%** of the sum of individual exponent lengths. It
alone would occupy about **96.05 TB** in uncompressed binary.
The cost calculation below grants multiplication on a batch the
speed measured for just one candidate. Even with that assumption,
changing the grouping or the order of candidates still requires
over **162,675 T4-years** in this model. A separate result allows
a different polynomial test on each candidate after a common power.

[Replay](grid_census_universal.py) · [Divisor counter](grid_census_universal.cpp) · [Census odds and step time](grid_census.md#costs-and-assumptions)

## One power and a sharp error bound

For distinct odd prime exponents p write
\[
 M_p=2^p-1,\qquad h_p=(p-1)/2,\qquad
 E_p=(M_p-1)/2=4^{h_p}-1,\qquad E=\operatorname{lcm}_p E_p.
\]
All \(E_p\) and E are odd. For each \(M=M_p\) let k be maximal
with \(M^k\mid E\). Reject M if \(\gcd(M,E/M^k)>1\), since this is
a proper divisor. For every other M use the modulus \(M^{k+1}\).
Take the product of these mutually coprime moduli, draw a uniform
unit a modulo the product and compute \(a^E\) once modulo it. Keep
a label if the result modulo its lifted modulus is either sign of one.

For a prime M, \(M^k E_p\mid E\) since \(E_p\) and M are coprime.
Euler's theorem modulo \(M^{k+1}\) gives a square root of one,
necessarily one of the two signs. For a composite M, let \(q^e\)
run through its exact prime powers. Conditional on reaching the
power test, \(v_q(E)=ke\). Write \(u_q=\phi(q^{(k+1)e})\).
The unit group modulo this prime power is cyclic. The number of
preimages of one is \(\gcd(E,u_q)\), and negation gives as many
preimages of minus one. By the Chinese remainder theorem the
probability of passing is
\[
        2\prod_{q^e\parallel M}\frac{\gcd(E,u_q)}{u_q}
       \ \le\ 2\prod_{q^e\parallel M}\frac{1}{q^{e-1}2^{v_2(q-1)}} .
\]
Two has odd order p modulo q, so q is 1 or 7 modulo 8. M has at
least two distinct prime divisors. An even power is impossible
modulo eight, and for an odd power \(M=v^j,\ j>1\), the odd integer
\((v^j+1)/(v+1)>1\) would divide a power of two. Three or more
distinct factors give at most \(1/4\). With two distinct factors,
one in class 1 gives at most \(1/8\). If both are in class 7,
at least one is repeated because \(M=7\bmod8\). Its additional
factor \(q^{e-1}\) gives the claim. Lifting preserves this last
penalty even when E contains q.

The bound is attained at p = 43 in the batch 29, 43, 2713. The three
factors 431, 9719 and 2099863 are all 7 modulo eight and the odd
parts of their unit orders divide E. At \(M_{11}=2047\) the unlifted
test gave 242 of 1,936 units, exactly one eighth, in each of three
small groups. The replay also checks the lifted probabilities
independently. Sixteen independent rounds would bound the chance
of any surviving composite on the entire archive by
\(2329806/4^{16}<0.000543\). A survivor still needs a primality proof.

### The two linked pairs

A prime divisor q of \(M_p\) divides \(E_{p'}\) exactly when
\(p\mid p'-1\), since \(\operatorname{ord}_q(2)=p\).
In this archive the largest exponent is less than four times the
smallest, so \(p'=2p+1\) is the only possibility. In that case
\(E_{p'}=M_p(2^p+1)\), giving k one and no partial gcd. Only
\((370066589,740133179)\) and \((405000041,810000083)\) occur.
The original 50% schedule contains neither complete pair.
The replay also tested a lift to \(7^3\) for 3 and 43, and a
proper gcd at 2047 for 11 and 1013.

## Computing the cost without forming E

Let U contain every positive divisor of at least one \(h_p\).
Then
\[
       E=\prod_{d\in U}\Phi_d(4).
\]
For each odd prime q put \(f=\operatorname{ord}_q(4)\).
The valuation of \(4^{fu}-1\) is \(v_q(4^f-1)+v_q(u)\).
Consequently the cyclotomic factors involving q occur at index f
with valuation \(v_q(4^f-1)\) and at \(fq^j,\ j\ge1\), each with
valuation one. This follows by Möbius inversion or by summing the
proposed valuations over all divisors. U includes every member of
the chain up to its last occurrence, giving the maximum valuation.

In the Möbius product for \(\Phi_d(4)/4^{\phi(d)}\) each of the
numerator and denominator is between \(1-\sum_{i\ge1}4^{-i}=2/3\)
and one. Thus \(|\log_2\Phi_d(4)-2\phi(d)|<1\).
The counter factors each small \(h_p\), generates its divisors
and totients and uses one bit per possible index to suppress repeats.
It checked \(\sum_{d\mid h_p}2\phi(d)=p-1\) at each label.
An independent integer calculation checked all 1,464 prefixes of
24 shuffled lists against literal LCMs. The full union step used
0.89 CPU seconds on the last run, excluding reconstruction of the
saved list and compilation.

| Candidates in original cost order | Sum of new \(2\phi(d)\) | Error bound in bits | Fraction of separate exponent lengths |
|---:|---:|---:|---:|
| 14 | 4,693,065,476 | 247 | 99.99999% |
| 1,000 | 334,162,522,032 | 15,658 | 99.99838% |
| 2,032,617 | 768,439,050,641,488 | 13,385,256 | 98.51009% |
| 2,329,806 | 896,645,907,566,452 | 14,979,216 | 98.33096% |

The ordering uses modeled hazard per p. The 50% prefix has the same
count as the original schedule. The direct Euler exponent lengths
sum to 780,061,283,109,862 bits on this prefix. Both lengths refer
to powering from scratch. The existing PRP checkpoint uses a
different calculation.

### Allowing an arbitrary choice of labels and batches

Charge one [benchmark step](../../broad-screen/cuda/summary.json)
per multiplication, allowing inversion for free. From a variable base
and constants, t multiplications with arbitrary reuse can produce
an exponent of magnitude at most \(2^t\). Charge even the largest
product modulus just 6.6899224 ms per step. This gives
4,713,956,027 whole steps per year. Precomputation, reading the
answer, repetitions and verification are all free in this calculation.

Assign each index in U to its first label in the original ordering,
once for the full archive. For the indices assigned to p define
\(w_p=\sum_d(2\phi(d)-1)-1\). For **any** subset S its LCM has
base-two logarithm at least \(\sum_{p\in S}(w_p+1)\), since every
assigned index of a selected label occurs. This remains true when
each subset is screened in its own batch. Under the independent
archive model at least 2,032,615 labels are necessary. Even that
many smallest weights sum to **766,307,953,813,948**.
Allowing the final label fractionally and sorting by modeled hazard
per weight gives a stronger lower bound of 162,675.81 T4-years.
At one year the same relaxation gives at most 0.00062633% discovery
probability. These are model calculations for this list and one
common exponent per batch.

The weights also cover an exponent e chosen to give an image of
size at most \(2^b\) in a cyclic group of order \(M_p-1\) for each
selected label. If the image size is \(l_p\), then
\(E_p\mid e l_p\). Hence the LCM divides \(e\prod l_p\).
Even subtracting one million bits per label from the smallest
2,032,615 weights still requires over 162,130 T4-years in the model.

## Different corrections after one shared power

The actual test need not use identical exponents. For example the
replay used \(Y=3^{2^{88}}\) for the eight prime exponents from
89 to 127. Each input then checked \(Y^{2^{p-89}}=-3\bmod M_p\).
This gives the base-three Euler test since \(M_p=7\bmod12\).
The survivors 89, 107 and 127 agreed with Lucas–Lehmer.
The exponent correction in this example ranges from one to \(2^{38}\).

More generally, grant a single positive exponent e per batch,
and free choices of integers \(1\le a_p\le2^k,\ |b_p|\le2^k\).
Require
\[
            0\ne a_p e+b_p\equiv0\bmod E_p.                     \tag{1}
\]
This also covers any individual polynomial \(F_p(X,Y)\) of degree
at most \(2^k\) in each variable where \(F_p(X,X^e)\) is nonzero
as a polynomial modulo \(M_p\), yet zero after imposing
\(X^{M_p-1}=1\). Two nonzero terms of the substituted polynomial
must then have distinct exponents equal modulo \(M_p-1\).
Their differences give (1), since the X-degree is below \(E_p\).
These are formal identities imposed for every chosen label.
Tests using other properties of the base or multiple independent
shared values can fall outside (1).

For each \(k<d\le2k\), all labels with \(d\mid h_p\) use the
same ratio \(b_p/a_p\) within a batch. Indeed \(4^d-1\) divides
every cross difference \(a_p b_q-a_q b_p\), whose magnitude is
at most \(2^{2k+1}<4^d-1\). Reduce the common pair to \(A,B\)
and write \((a_p,b_p)=t_p(A,B)\). For a nonempty class S within
a batch,
\[
 \operatorname{lcm}_{p\in S} E_p
       \mid |Ae+B|\prod_{p\in S} t_p,\qquad
 |Ae+B|\prod t_p \le (e+1)2^{k|S|}.
\]
For the upper bound, each \(t_p\max(A,|B|)\le2^k\).
Thus the shared powering steps in the batch are at least
\(\sum_{p\in S}(w_p-k)\), using \(\log_2(e+1)\le1+\log_2 e\).
For pure additive corrections \(a_p=1,\ |b_p|<2^{2k}\) the
differences themselves agree modulo \(4^d-1\), hence agree
exactly. Their common magnitude is smaller than e at these
indices, so the same argument uses \(w_p\) without the k loss.

Assign each label meeting at least one such d to any one of its
qualifying classes. Each batch now pays for at least the average
of its k class bounds. Across all batches the original selection
can omit at most 297,191 labels. Sum the cheapest mandatory weights
among the qualifying labels and divide by k. All values below are
rounded down for the polynomial version.

| k | Labels in the union | Required in the union | T4-years at least |
|---:|---:|---:|---:|
| 8 | 1,271,458 | 974,267 | 9,493.43 |
| 512 | 991,931 | 694,740 | 104.48 |
| 4,096 | 852,981 | 555,790 | 10.38 |
| 8,192 | 730,547 | 433,356 | 4.01 |
| 16,384 | 797,668 | 500,477 | 2.32 |
| 32,768 | 883,524 | 586,333 | 1.37 |

The replay independently classified every label at k = 8 and
recomputed the bands at every 10,007th label by direct divisor
enumeration. It checked 884 small congruence classes for uniqueness
of the correction ratio. This removes one candidate for a shortcut
even granting free corrections. The estimate assumes independent
multiplication chains across batches and fixed census probabilities.

## Offline replay

The CPU sample used the 20 prime exponents from 37 through 127.
The common exponent took 1,197 bits versus 1,540 individually.
Median batch times in milliseconds over five runs were 0.070,
0.099, 0.144 and 0.550 for groups of 1, 4, 8 and 20. Separate
Lucas–Lehmer proofs took 0.194 ms. Each random screen includes base
selection and construction of its exponent and modulus. Python integer
powers agreed with FLINT on all individual residues. The timings
are small-input implementation measurements.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_census_universal.py
~~~
