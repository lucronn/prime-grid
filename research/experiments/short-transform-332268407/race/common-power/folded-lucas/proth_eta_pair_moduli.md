# Four unweighted divisor counts suffice deterministically

For each of the [4,798,662 eligible inputs](proth_eta_shift_extract.md),
primality is equivalent to four zero residues, each at most 25 bits.
The first counts ordinary proper factor pairs. The others count
short tuples of pairwise coprime divisors at the same input. This
uses the proven upper bound on total prime multiplicity. It gives
no efficient method yet for computing the counts at prize size.
[Experiments and certificate](proth_eta_pair_moduli.py)

## Four counts at the original integer

Write \(n=1+2^m(2+3t)\), \(m=332192807\), \(0\le t<2^{26}\).
Every prime divisor exceeds \(2^{34}\), and \(n<2^{m+28}\).
For \(n=\prod_{i=1}^r q_i^{e_i}\), this gives
\[
 1\le\Omega(n)=\sum_i e_i\le9\,770\,377 .
\]
The residue 17 modulo 24 excludes squares. Put
\(C=\tau(n)/2-1\), the number of unordered pairs \(1<a<b\) with
\(ab=n\). For \(j\ge1\) let \(A_j\) count
\[
 1<a_1<\cdots<a_j,\qquad
 a_1\cdots a_j\mid n,\qquad
 \gcd(a_i,a_k)=1\quad(i\ne k).
\]
Each tuple counts once. In particular \(A_1=2C+1\).

A prime is characterized by all four residues being zero.

| Count | Modulus |
|---|---:|
| \(C\) | 9,720,000 |
| \(A_2\) | 19,440,000 |
| \(A_3\) | 9,720,000 |
| \(A_4\) | 3,240,000 |

All four counts vanish at a prime. Suppose all congruences hold.
Use the polynomial
\[
 P(x)=\prod_i(1+e_i x)
     =1+\sum_{j\ge1} A_j x(x-1)\cdots(x-j+1).
\]
At an integer \(k\ge1\), the left side counts divisors of \(n^k\).
It also counts ordered lists of \(k\) pairwise coprime positive
integers whose product divides \(n\). Each prime either stays out
or chooses a slot and an exponent from 1 through \(e_i\).
The \(j\) nonunit entries are distinct and can be placed in the
slots in the indicated falling factorial number of ways.

For each \(\ell\in\{2,3,5\}\) the congruences imply
\(P(k)\equiv1+k\bmod\ell^2\) at \(1\le k\le\ell-1\).
If some \(e_i\) were neither zero nor one modulo \(\ell\),
\(k=-1/e_i\bmod\ell\) would be in \(1,\ldots,\ell-2\) and make
\(P(k)\) vanish modulo \(\ell\). At \(k=\ell-1\) the value has
valuation exactly one, so exactly one exponent is 1 modulo \(\ell\).
The exceptional index may differ for the three primes.

Consequently every product of \(s\) distinct exponents is divisible
by \(30^{s-1}\). To form a tuple counted by \(A_j\), choose
\(s\ge j\) prime divisors, choose one positive exponent for each,
and partition the chosen primes into \(j\) nonempty unlabeled blocks.
The product of the exponent counts is a multiple of \(30^{j-1}\).
Thus \(30^{j-1}\mid A_j\). Differentiating at zero gives
\[
 \Omega(n)=P'(0)=\sum_{j\ge1}(-1)^{j-1}(j-1)!\, A_j .
\]
For \(j\ge5\) each term vanishes modulo
\(L=4!\,30^4=19\,440\,000\). Hence
\[
 \Omega(n)-1\equiv 2C-A_2+2A_3-6A_4\equiv0\bmod L.
\]
Since \(0\le\Omega(n)-1<L\), the only possibility is a prime.
The same reasoning covers nonsquares outside the progression
whenever the multiplicity bound holds.

## A smaller intermediate result

It suffices to first check \(P(k)\equiv1+k\) at \(k=1,2,3,4\) with
respective moduli \(60,45,5,25\). For each prime \(\ell\) the
first \(\ell-2\) checks need only its first power and the last
one needs its square. These checks already force the exceptional
index condition. They give \(\Omega(n)\equiv1\bmod30\). Thus one
further signed residue
\[
  \frac{2C-A_2+2A_3-6A_4}{30}\bmod648000
\]
equals \((\Omega(n)-1)/30\) exactly as a nonnegative integer.
This last quantity uses at most 19 bits. The modular calculation
before exact division can use modulus \(L\). The replay uses the
original-index falling factorial formula for each small check.

## Adversarial multiplicity controls

For each row of the four-count test there is an exponent vector
within the multiplicity bound on which only that row detects the
composite. These examples concern the exponent restrictions alone.

| Only rejection | Positive prime exponents | Nonzero residue |
|---|---|---:|
| \(C\) | 243, 80000 | 40,121 |
| \(A_2\) | 1, 9720000 | 9,720,000 |
| \(A_3\) | 1, 1800, 3600, 1800, 6472800 | 3,240,000 |
| \(A_4\) | 1296001, 120, 120, 720, 840, 1440, 3884760 | 2,376,000 |

The replay also builds 209 exponent vectors in which the exceptional
index for each of 2, 3 and 5 can differ. The four-term derivative
recovered the total multiplicity exactly in all cases.

## A 100,000,002-digit composite with 515 zero bits in C

There exists an odd composite of the target decimal length with
all factors greater than \(2^{34}\), residue 17 modulo 24 and
\(\nu_2(C)=515\). It satisfies \(\nu_2(n-1)=513\), placing it
outside the specific progression in the search. This separates
the size and multiplicity constraints from the much stronger
condition \(2^{332192807}\mid n-1\).

Take the first 90 odd primes \(u_i\) in order with 5 moved to the
front. The positive multiplicities \(x_i\) in the replay satisfy
\[
 \sum x_i=13264,\qquad \sum (u_i-1)x_i=2873932,\qquad
 \prod u_i^{x_i}=1+2^{515}\bmod2^{516}.
\]
Use \(x_i\) distinct primes with exponent \(u_i-1\) and one
additional prime of exponent 1. The last congruence proves the
claimed valuation because \(\tau(n)/2=\prod u_i^{x_i}\).
The four test residues are 6,530,624, 19,212,188, 4,047,604 and
2,236,224.

To find the multiplicities, reduce \(\pm u_i\) to the sign
congruent to 1 modulo 4. Compute its base-five discrete logarithm
modulo \(2^{512}\) by successive bit lifting. Use the lattice of
integer vectors whose dot product with these logs vanishes modulo
\(2^{510}\). The first log equals 1, so a basis consists of
\(2^{510}\) times the first coordinate vector and, for each later
coordinate, its unit vector minus its log times the first vector.
After LLL reduction, round the basis coordinates of the all-150
vector to integers. Check positivity, sign and the product directly.
The replay verifies the resulting certificate independently of the
lattice construction.

The actual prime bases for this synthetic example come from
\(q=1+k2^{60}\) in increasing order with \(k=1\bmod3\), starting
at \(k\ge54160169190425496\). The base-three Proth congruence
certifies each retained 116-bit prime. Write \(U\) for their
product with the stated multiplicities. The 528-bit prime \(p\)
of exponent 1 satisfies
\[
 p=2\bmod3,\qquad pU=1+2^{513}\bmod2^{514}.
\]
Only the latter modulus is needed to construct \(p\) from \(U\).
The exact replay verifies primality of \(p\) and bounds
\(\log_{10}(pU)\) using interval arithmetic and the smallest and
largest allowed bases. It lies between 100000001.36743 and
100000001.36746. This avoids allocating the full composite.

## Direct comparison

A separate enumeration of increasing coprime tuples through 49,152
checked both tests on 2,048 indices \(24j+17\), including 630 primes,
177 inputs with repeated factors and 22 with four or more distinct
prime factors. For comparison each new exponent \(e\) updates
\(A_j\) to \((1+je)A_j+eA_{j-1}\), with \(A_0=1\), by adding the
prime to an existing block or a new one. All counts matched. This
verification recurrence takes the factorization as input. Direct
tuple enumeration still scales with the integer range.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_pair_moduli.py
~~~
