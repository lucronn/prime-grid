# Recovering prime locations from coprime splits

The [single-pass calculation](proth_diffusion_unitary_xor.py) recovered
all **189 primes** in 110 disjoint lists of at most three small inputs.
It reads one 63-bit word from a sum over coprime factor pairs. On the
same 323 inputs the scan took 4.702 CPU ms versus 0.167 ms for direct
Proth testing in one run. At a fixed list width of 512 the gap grew
rapidly with the size of the numbers.

The real 31-to-34-bit factor archive supplies **one part** of the
required sum. Its contribution including products of known factors
is 3294270766419542125. The contribution from the remaining candidates
is unknown. The 70.97% probability below is conditional on acquiring
the full word and on a model for prime incidence.

## What diffuses

Take the [wide progression](proth_cm58wraplogtags.md), with
\(M=332192807,\ Q=2^M,\ n_i=1+(2+3i)Q,\ 0\le i<2^{28}\).
Use subsets of the 21,047,049 survivors of trial division through
\(2^{31}\). Ranks below start at one in index order for that snapshot.
Every candidate is 17 modulo 24. A square would contradict reduction
modulo three. If \(n_i=c^r\) for odd \(r>1\), the geometric quotient
is odd, so \(c=1\bmod Q\), impossible since \(n_i<Q^2\).
Thus a candidate with one distinct prime divisor is prime. A selected
candidate still requires a proof. The base-three Proth congruence
\(3^{(n_i-1)/2}=-1\bmod n_i\) suffices and holds at every prime here.

Use multiplicative diffusion with the extra condition that the two
components be coprime. Each entire prime power of n independently
receives a fair random bit, assigning it to one side of a split.
After j rounds it has a j-bit address. The unnormalized path count
is \((2^j)^{\omega(n)}\), where \(\omega\) counts distinct prime
divisors. Equivalently this is the \(2^j\)-fold unitary convolution
of the all-ones function. The normalized counts for \(n>1\) satisfy

\[
 h_j(n)=2^{j(\omega(n)-1)},\quad h_0(n)=1,\quad
 h_{j+1}(n)=h_j(n)+2^j
   \sum_{\substack{1<a<b,\ ab=n\\(a,b)=1}} h_j(a)h_j(b).
\]

The two orientations of the trivial split produce the first term.
Pairing the orientations of every other split gives the second.
This computation needs only integer additions and multiplications
modulo the desired power of two. It keeps repeated prime factors
together. It differs from [ordinary Dirichlet diffusion](proth_cm58wraplogheat.md),
which allows a prime power to be divided between the two sides.

## One pass with XOR

At \(j=1\) the parity of \(h_1\) is the prime indicator. Equivalently
each unordered coprime factor pair, including the trivial one, contributes
one copy of the position's word under bitwise XOR. This uses the
[unitary divisor parity](proth_cm58unitchain.md) directly.
Initialize with every weight once. For each possible small side
\(d>2^{31}\) coprime to six the only possible index is

\[
 i=(-2-2^{-M})/3\bmod d,\qquad 0\le i<d.
\]

XOR the weight there if selected, \(d^2<n_i\) and
\(\gcd(d,n_i/d)=1\). A remainder modulo \(d^2\) gives the same gcd
using \((n_i\bmod d^2)/d\). The small implementation uses the
integer quotient. The search needs no list of every divisor for
each candidate. It still scans up to the square root of the largest
candidate, beyond \(2^{166096403}\) at the prize exponent.
A proper split already proves the corresponding label composite.

### Recovering three groups from 63 bits

Take the first 10,485,755 ranks. Partition into groups of five.
Represent the group number \(b\), from 1 to \(2^{21}-1\), by the
binary coefficients of an element of
\(F=\mathbf F_2[u]/(u^{21}+u^6+u^5+u^2+1)\).
Assign every member the three fields \((b,b^3,b^5)\) of 21 bits each.
The XOR of all contributions is the field sum of the words for
prime positions.

With at most three prime hits, repeated groups cancel in pairs.
Pad the remaining distinct group numbers with zeros to length
three. Write their power sums as \(s,c,f\) for powers \(1,3,5\).
Let \(D=c+s^3\), the product of the three pairwise differences.
If \(D=0\), return the single group s if nonzero and no groups
otherwise. For \(D\ne0\), the elementary symmetric functions are

\[
 e_1=s,\qquad e_2=(f+s^2c)/D,\qquad e_3=D+s e_2 .
\]

These follow by summing the cubic root equation and then the
equation multiplied by the square of each root. Find the roots
of \(X^3+sX^2+e_2X+e_3\) and drop zero. Verify the word by
re-encoding. If at least one group survives, testing at most five
numbers in the first returned group reaches a prime under the
three-hit promise. Two hits in one group can cancel completely.
Larger counts can alias smaller patterns, so they receive zero
credit in the probability estimate.

### Archive calculation at the actual exponent

The [verified archive](proth_eta_band34.md) covers the first
\(2^{26}\) raw indices. Its 5,263,001 trial survivors form a prefix
of the wide 31-bit list. This includes positions set aside after
trial division in the previous study. The archived primes are
between \(2^{31}\) and \(2^{34}\) and divide to exponent one.
In that interval every possible divisor of a trial survivor is a
prime. The archive gives their entire contribution on the prefix.

| Recorded primes at the same position | Number of positions |
|---:|---:|
| 1 | 442,821 |
| 2 | 20,413 |
| 3 | 628 |
| 4 | 17 |

Each nonempty subset of the recorded primes at a position is also
a coprime split with small side below \(2^{136}\). There are 508,711
such subsets. For t recorded primes the \(2^t-1\) copies always
give one XOR. Including the initial trivial split gives zero at
each of these 463,879 positions, as required for a composite.
The remaining splits there cancel as well. Using only single primes
would leave **20,430 known composites** contributing to the word.

| Included nontrivial splits | XOR |
|---|---:|
| 485,599 individual prime records | 4670703002546493364 |
| All nonempty subsets of these records within each position | 3294270766419542125 |

To sum codes cheaply, compute \(V_j=\bigoplus_{b:\,b_j=1} b\)
over the supplied multiset of group numbers. Frobenius linearity
gives \(\sum b^3=\sum_j u^{2j}V_j\) and
\(\sum b^5=\sum_j u^{4j}V_j\). This costs 21 masked XORs of the
array and 42 small field products. An independent per-record pass
and a direct field calculation on the first 256 inputs cross-check
the computation. The archived prefix took 0.159 CPU seconds to
process in the measured run. This reuses known factors.

## Integer projections that retain multiplicities

The [integer replay](proth_diffusion_unitary.py) keeps the weighted
sum of each round modulo \(2^b\). Write \(T=d(d+1)/2\). For \(b\le T\)
form the coefficients of

\[
 P(X)=\prod_{j=1}^d(X-2^j)/(1-2^j)\pmod{2^b}.
\]

Every denominator is odd. Take the dot product of the coefficients
with the d+1 successive weighted sums including the initial one.
This substitutes \(X=2^{\omega(n)-1}\) before summing. For a prime,
\(P(1)=1\). For \(2\le\omega\le d+1\) one factor vanishes. For larger
\(\omega\), the numerator has exactly T factors of two counted with
multiplicity. Hence the result is exactly the sum of the prime weights
modulo \(2^b\).

This precision is optimal for a universal integer linear combination
of normalized pure convolution powers obtained along a d-step addition
chain. If the powers are \(z_0=1,z_1,\ldots,z_d\), then \(z_j\le2^j\).
The sequence \(a_r=\sum_j c_j z_j^r\) obeys the recurrence with
characteristic polynomial \(\prod_j(X-z_j)\). If \(a_0\) is odd and
\(a_1,\ldots,a_{d+1}\) vanish modulo \(2^b\), the recurrence forces
\(2^b\mid\prod z_j\), whence \(b\le T\). The single-pass method above
instead works in the additive group of binary vectors.

| Rounds | Bits | Input ranks | Guaranteed case | Final tests at most |
|---:|---:|---:|---|---:|
| 9 | 45 | 12,582,910 | First occupied field contains one hit | 1 |
| 10 | 55 | 8,500,000 | One or two hits | 1 |
| 11 | 64 | 10,992,168 | One to three hits | 6 |

For nine rounds, use the first \(2^{22}-1\) ranks as low weights.
Encode the next \(2^{23}-1\) positions by local rank shifted by 22.
A singleton in the low field survives any sum in the high one.
If the low field is empty, a singleton in the high field suffices.

For ten rounds take \(p=23300723\) and weight
\(r+(2p-1)(r^2\bmod p)\) at rank r. There is no carry between the
two fields for at most two hits. Pad with zero. The sum s and sum
of squares t give the product \((s^2-t)/2\) over the field, so a
quadratic recovers both ranks. The same weights cover the entire
original list of 23,300,718 survivors.

### Three groups in one machine word, with repetitions

Partition ranks into groups of six numbered \(1,\ldots,p-1\) with
\(p=1832029\). Put \(L=p^2-1\) and work in the quadratic field with
\(\alpha^2=7\). Here seven is a nonsquare, and \(g=1+\alpha\) has
order L as checked at every prime divisor of L. For bucket b, choose
the least nonnegative weight such that

\[
 w_b=b\bmod p,\qquad g^{w_b}=1+b\alpha .
\]

CRT applies because \(p,L\) are coprime. Zero is its own padding word.
There is no wrap for three hits since
\(3(pL-1)=18446683092324985077<2^{64}\).
For their sum W, \(e_1=W\bmod p\) and
\[
 g^W=(1+7e_2)+(e_1+7e_3)\alpha .
\]
This gives all elementary symmetric functions and a cubic over
the base field. Keep root multiplicities when checking the word.

Precompute the base-field logarithm and power tables for
\(g^{p+1}=-6\). For \(0\le r\le p\) iterate \(g^r=a+c\alpha\).
Skip the unique \(a=0\). The slopes \(b=c/a\) cover the base field
once each because powers differing by a base-field factor have
exponents equal modulo \(p+1\). Then
\(j=r-(p+1)\log_{-6}(a)\bmod L\) and
\(w_b=j+L((j-b)\bmod p)\). These two linear passes constructed all
1,832,029 weights in 0.86 to 1.82 CPU seconds. The initial sum at
prize size is 7634203544488124868. Computing the other readings
requires the coprime splits.

## Conditional probabilities and tests

Use the [previous joint assumptions](proth_cm58wraplogtags.md) at
the 31-bit trial cutoff. The marginal bounds per billion are 165
below on clean positions and 167 above on all. Subtract 1,057
possibly unclean positions. The joint estimates go through order
13. For t specified hits use Bonferroni through 11 exclusions at
t=1,2 and through 9 at t=3. The script evaluates the bounds with
Arb. For the nine-round case add the disjoint events of a low
singleton, or an empty low field and high singleton. For the XOR
case subtract \(10(2^{21}-1)(167\cdot10^{-9})^2\) for a pair lost
in one group.

| Observation | Conditional lower estimate |
|---|---:|
| 45-bit sum | 51.26498% |
| 55-bit sum | 57.69172% |
| 64-bit sum | 70.99899% |
| 63-bit XOR | 70.97465% |

These are model calculations on fixed numbers at the stated
checkpoint. They assume access to the exact observations. The extra
archive calculation measures part of one observation. A proof of a
discovered prime and its independent verification remain necessary.

The eight reduced lists used exponents 5 through 19 and 323 survivors.
Independent Proth and FLINT classifications agreed. The XOR decoder
recovered the exact prime positions in all 110 disjoint groups of
up to three, with hit-count histogram 8, 35, 47, 20. A separate
implementation reproduced that histogram and tested 8,000 artificial
binary words. The integer replay tested 4,117 artificial pair codes
and 6,200 triple codes including repetitions. Independent quadratic
field arithmetic checked all slopes and 6,018 triple cases.

Removing every split with the smaller factor cubed above the list
maximum caused 105 of 134 composites to appear prime. The complete
ten-round projection took 1.255 ms after 6.378 ms of indexing,
versus 3.802 ms for the [older 27 convolutions](proth_cm58wraplogband.md)
after indexing and 0.156 ms for direct Proth. The index construction
already reveals which labels have nontrivial splits.

Here are separate measurements of the one-pass XOR on 512 raw
positions at each exponent. Times exclude the common trial sieve,
weight generation and final decoding. Small timings vary with load.

| Exponent | Survivors | Primes | Largest d | Scan CPU ms | Proth CPU ms |
|---:|---:|---:|---:|---:|---:|
| 17 | 134 | 79 | 14,184 | 1.412 | 0.069 |
| 21 | 146 | 76 | 56,737 | 6.176 | 0.165 |
| 25 | 144 | 70 | 226,949 | 27.499 | 0.229 |
| 29 | 137 | 58 | 906,021 | 115.266 | 0.238 |

Only a method computing the sum without that scan could make this
reduction competitive. A [separate test of short projections](proth_diffusion_cosets.md)
examines observing a masked shared modular power.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_unitary.py
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_unitary_xor.py
~~~
