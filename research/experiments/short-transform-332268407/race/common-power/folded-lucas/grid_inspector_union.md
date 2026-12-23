# A shared Euler test and an 81-bit readout for 134,217,728 quartics

Two implementations agree on **62,708,625 survivors** after trial division
through 4,096. The shared exponent takes just 0.0735% more binary squares
than the shortest individual exponent. The arithmetic operates on much
larger residues. On eight-label controls the pooled calculation took
6.3 to 6.7 times as long as separate Euler tests. With 16 GiB available per
dense residue, even writes alone would take **over 12,461 T4-years** at
the modeled 50% count. No full-size primality claim follows.

[Full replay](grid_inspector_union.py) ·
[Independent screen](grid_inspector_union_audit.py) ·
[Earlier quartic construction](grid_inspector_transfer.md) ·
[Earlier pooled order test](grid_heritage_pool.md)

## The grid

Use the [archived Mersenne primes](https://www.mersenne.org/primes/)
\(M_s=2^s-1\) and put
\[
 P=M_{82589933}, \qquad
 B=P M_{2281}^4 M_{3217} M_{23209}^4 M_{44497}^2 M_{132049}^2 .
\]
For \(K=2220,\ 0\le i<27\), put \(u_i=17a_i4^i\),
\(r_i=1+2^K u_i\), with the odd coefficients in this order.

~~~text
3203 4835 7901 251 1583 4781 131 467 305 215 131 6257 2243 425
221 1139 173 9977 5135 1205 329 845 173 2621 2261 3689 4853
~~~

Each \(r_i\) has a Proth certificate at base three. The replays check
the size condition and \(3^{(r_i-1)/2}=-1\bmod r_i\).
Unlike the Mersenne inputs, each is one modulo eight. For a subset A set
\[
 V_A=\prod_{i\in A}r_i,\quad Q_A=B V_A,\quad
 N_A=1+4096 Q_A^4,\quad U=B\prod_{i=0}^{26}r_i.
\]
Unique factorization distinguishes all masks, including zero. The sum
of the archived indices with multiplicities is 83,048,202. Bounding B
relative to two to that power between \(1-14/2^K\) and
\(1-2^{-2281}\) gives these dimensions by interval arithmetic.

| Endpoint | Bits | Decimal digits |
|---|---:|---:|
| Empty subset | 332,192,820 | 100,000,004 |
| Full subset | 332,436,920 | 100,073,485 |

At every prime divisor of a candidate the element \(8Q_A\) has order
eight. For each of the 133 primes \(q=1\bmod 8\) through 4,096, split
the indices into 13 low and 14 high positions. Join the low values
\(-(8B V_{\rm low})^4\) to high values \(V_{\rm high}^{-4}\)
modulo q, and clear matches. The second scan splits 14 and 13 and
uses the four primitive eighth roots directly. Both eliminated
71,509,103 candidates. The second also checked 93 positions against
the product of all small primes. The 16 MiB bitmaps, low mask bit
first and one for a survivor, have the same SHA-256 digest.

~~~text
bff19146e9d4ab1bbb28a48d38737fc4256eee36d11815d06e09969b62b2ab36
~~~

## A sign screen with a finite error bound

Choose a single integer w, put \(g=3w^2\), and compute
\[
             Y=g^{2048 U^4}\bmod H ,
\]
where H is the product or least common multiple of the selected labels.
At every prime label not dividing w, Y equals minus one. Indeed
\(N_A=5\bmod12\) and \(U/Q_A\) is odd. The sign alone gives a
screen. The following bound is over w for the actual fixed labels.

For a composite label N and w uniform modulo N, the probability of
\(Y=-1\bmod N\) is **less than \(2^{-167}\)**. To prove this, a
pass requires \(4096\mid q-1\) at every prime \(q\mid N\), by the
two-part of the order. Put
\[
 q-1=4096 c_q d_q,\qquad c_q=\gcd((q-1)/4096,U^4).
\]
At q the condition on the seed is a prescribed value of \(w^{4096 U^4}\).
Among nonzero seeds the fraction is zero or \(1/d_q\), by cyclicity.
If q divides U it must be an unselected auxiliary prime, since N is
coprime to B. Then \(2^{K-12}\mid d_q\) and that single prime suffices
for the asserted bound. Otherwise at \(q^e\parallel N\) the corresponding
fraction is at most \(1/(q^{e-1}d_q)\le d_q^{-e}\), since \(q\nmid U\).
Nonunit seeds there fail. Independence across prime powers for a uniform
residue gives an upper bound of \(1/L\) for \(L=\prod d_q^e\).

Every prime dividing U except P is one modulo 17. For \(d_q=1\),
unless \(P\mid c_q\), we have \(q=1+4096c_q=0\bmod17\), impossible
since \(q>17\). There are at most four such exceptional factors with
multiplicity, since \(P^5>N\). Exempting P is important because
\(B=14\bmod17\) and all labels are five modulo 17.

All prime factors of U are one or minus one modulo \(2^K\). Thus
\(c_q=\epsilon_q\bmod 2^K\) for a sign \(\epsilon_q\). It follows that
\[
 Z=\prod (1+4096\epsilon_q d_q)^e\equiv N\equiv4097\bmod 2^{K+12}.
\]
Since N is composite, \(|Z|\ge4095^2>4097\), giving
\(|Z|\ge2^{2232}-4097\). If \(L\le2^{167}\) there are at most
167 factors with \(d_q\ge2\), counting repetitions. This gives
\(|Z|\le4097^{171}2^{167}<2^{2220}\), a contradiction.

For an implementable common draw take \(332436920+192\) uniform bits.
Reduction modulo any one label changes event probabilities by less
than \(2^{-192}\). A prime is missed by the sign only if w vanishes
modulo it. A union bound over all \(2^{27}\) labels puts the probability
of any incorrect sign classification below \(2^{-139}\), without
independence between labels. This estimate does not apply to a
predetermined base. The next criterion proves positive results.

## Extracting only certified primes

Save an intermediate result in the same powering schedule,
\[
 X=g^{2048(U/P)^4P}\bmod H,\qquad
 Y=X^{P^3}\bmod H,\qquad
 W=\frac{\gcd(H,Y+1)}{\gcd(H,X+1)} .
\]
The binary square count for the single exponent is 332,436,918.
Factoring the exponent into these two stages changes that count by
at most one, before extra products. The square count ignores the
different cost of arithmetic at the width of H.

For \(N=1+D_0P^4\) in the grid, \(D_0+1<P^2\) by the size bounds.
A proper prime divisor equal to one modulo \(P^2\) would give
\(N=(1+aP^2)(1+bP^2)\) with positive a and b. Then
\(a+b\equiv0\bmod P^2\) but \(a+b\le ab+1<D_0+1\).
Hence no such prime divisor exists. At any prime power dividing H
whose prime is a proper divisor of a label, the unit-group order
contains at most one P. If \(Y=-1\) there, then the order of X
divides \(2P^3\) and is coprime to P because the exponent producing X
includes P. Consequently \(X=-1\) there. Conversely \(X=-1\)
implies \(Y=-1\). Nonunits contribute to neither gcd. This cancels
the entire shared or repeated contribution by checking each power.

A prime label divides no other label since it would divide a nonzero
\(V_A^4-V_{A'}^4\) of magnitude below \(2^{244100}\). Thus W is
exactly the product of the prime labels at which g is a unit and its
order contains \(P^2\). At a prime, conditional on w uniform among
units, the miss probability is \(P^{-3}\) because the group order
contains exactly \(P^4\) and multiplication of exponents by two is
invertible on that component. A fixed base can miss. A recovered label
has an individual certificate by recomputing \(Y=-1,\ X\ne-1\bmod N\).
Indeed at a composite every component would cancel.

## Reading up to two addresses with 81 bit queries

Let \(C=4096 B^4,\ D=1+C\). Each selected prime in W has form
\(1+C x\) with \(x=V_A^4\). Number the bits of W from zero.
For h hits, \(W\equiv4097^h\bmod 2^{40}\). For \(m>0\),
\(\nu_2(4097^m-1)=12+\nu_2(m)\), so all counts through \(2^{27}\)
have different low words. The bottom 12 bits are already known.
Read bits 12 through 39 and compare to h equal to zero, one and two.
A larger count signals that the batch should be subdivided.

For \(s_A=\sum_{i\in A}u_i\), expansion gives
\(x=1+2^{K+2}s_A\bmod 2^{2K+1}\). Hence
\[
 W\equiv D^h+2^{K+14}B^4D^{h-1}\sum_A s_A
              \bmod 2^{K+14+54}\qquad(1\le h\le2).
\]
Starting at index zero, predict W using the already recovered
multiplicities and zero for undecided positions. A discrepancy in
bit \(K+14+2i\) means index i occurs once, because \(u_i/4^i\)
is odd. Otherwise, for two hits only, a discrepancy in the next
bit means two occurrences. Later indices affect neither bit. For
one hit this recovers the address with 28 + 27 queries.

For two hits with factors x and y, the counts give
\(xy=\prod r_i^{4m_i}\), where \(m_i\) is the multiplicity. Use
\[
 D(1+Cxy)-W=C(x-1)(y-1)
 \equiv 2^{2K+16} B^4 s_A s_{A'}\bmod 2^{2K+16+103}.
\]
Put each double occurrence on both sides, all single occurrences
initially on the left. Fix the first single index f on the left.
The difference of the two sums has valuation \(2f\) regardless of
choices at higher indices. Moving a later single j from left to right
changes their product by \(u_j(s_{\rm left}-s_{\rm right}-u_j)\)
of valuation exactly \(2(f+j)\). Later moves have higher valuation.
Predict W from the displayed formula and compare just bit
\(2K+16+2(f+j)\). A mismatch requires moving j. The largest possible
\(2(f+j)\) is 102. The initial orientation only names the first address.

With r single indices the second phase takes \(54-r\) queries and
the third takes \(r-1\). Distinct addresses imply \(r>0\).
The total is **81 bits**. The replay counted every read on 1,396
synthetic outputs, including all pairs of singleton indices, randomly
overlapping masks, all pairs varying only the top four bits with two
choices of shared low bits, and three-hit overflow.

## End-to-end check

For d variable positions, the count uses \(d+1\) bits and the two-hit
total is \(3d\) queries. The largest required width after shifting the
product term is \(4d-5\). With \(d=3,\ K=8,\ B=P=M_{127}\), both the
linear width six and product width seven fit. Each of these cubes uses
three verified primes \(1+17a_i2^{8+2i}\) and satisfies the split bound.

| Coefficients | Recovered masks | Prime sizes in bits |
|---|---|---|
| 51, 69, 45 | 3, 5 | 672, 678 |
| 21, 5, 1949 | 5, 7 | 694, 760 |

The replay took base three through the full shared power modulo the
least common multiple, the two gcds and the decoder with nine bit
queries. FLINT independently proved each of the four recovered primes
and classified the other twelve positions composite. Restricting the
cubes to their first four and first three masks also tested the
one-hit and empty branches. The large-K sign error bound is unnecessary
for the exact gcd calculation.

## Measurements and cost

On 240 different reduced labels using \(M_{107}\) or \(M_{127}\)
and triples of ten small primes, FLINT found three primes. The two
gcds reproduced the expected subset for all 240 base/modulus cases,
including nonunits. Fifteen of the 30 groups had overlapping divisors.
Deliberately raising three to \(P^4\) preserved the prime signs and
made the quotient one. Exhausting 843,776 nonzero seeds at nine small
primes checked the local acceptance counts, including 4,096 matches
in 147,456 seeds at \(d=36\) and all seeds at \(d=1\). The latter
control uses a different U from the prize family.

On groups of eight the median CPU times in two runs were 2.931 and
2.848 ms pooled versus 0.441 and 0.448 ms for separate signs.
This comparison includes gcds on the
pooled side, with both modulus and exponent inputs preassembled.
The reduced sign decisions also agreed with the independent primality
results. None of these timings measure a prize-size power.

Use the rough-number model with independent rate
\(\prod_{p\le4096}(1-1/p)^{-1}/(332436920\log 2)\).
This assigns a 50% discovery chance at **10,758,239** survivors.
The rate and independence are assumptions for these structured inputs.
The [Mersenne step benchmark](grid_inspector.md) applied to the minimum
square count gives about 758,134 T4-years for separate tests. For one
product modulus, writing a dense residue per square of the common
exponent takes over 14,716 years at 320 GB/s, giving away all reads,
multiplications and setup.

Even ideal removal of repeated factors leaves a large cost. For m
distinct masks write \(H=\operatorname{lcm} N_A\) and use
\(b=332192819,\ T=332436920,\ J=244100\). In the sum of log gcds
over ordered pairs, diagonal terms contribute at most mT. Off the
diagonal, cancel common variables from \(V_A^4-V_{A'}^4\).
The gcd divides the remaining difference. Its log is bounded by the
sum of \(4\log_2 r_i\) for indices in the symmetric difference.
Each index differs on at most \(m^2/2\) ordered pairs, so
\[
 \sum_{A,A'}\log_2\gcd(N_A,N_{A'})\le mT+m^2J/2 .
\]
For each prime power \(q^a\) let t count the labels divisible by it.
The sums of \(\log_2 q,\ t\log_2 q,\ t^2\log_2 q\) over the powers
with \(t>0\) are respectively \(\log_2 H\), the log of the product
and the log-gcd sum. Cauchy–Schwarz gives
\[
                 \log_2 H\ge\frac{m b^2}{T+mJ/2}.
\]
At the modeled count this exceeds 112.99 GB in a single batch.
The same lower bound holds for the sum over any partition because
the product of batch LCMs is a multiple of the LCM of the union.
Even this bound gives over 3.719 years of writes at \(b-1\) squares.

Allowing 16 GiB for a single dense residue limits each such batch
to at most 488 labels. Using 488 in the denominator and summing
over the partition gives **over 12,461 years** for writes alone.
This eliminates the explicit dense implementation under that storage
assumption. The 81 bits refer to W after the gcds. A method to compute
those bits directly could have different costs.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B grid_inspector_union.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B grid_inspector_union_audit.py
~~~
