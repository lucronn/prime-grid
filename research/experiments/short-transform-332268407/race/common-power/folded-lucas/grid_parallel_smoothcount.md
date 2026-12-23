# One exact power across 694,031,743 smooth multipliers

The [prime-pair construction](grid_parallel_pairs.md) extends to every
\(289\le j<2^{33}\) coprime to six with all prime divisors at most
65,536. This gives **694,031,743 distinct candidates**, including
21,362,916 prime pairs and 672,668,827 additional multipliers. Their
sizes range from 100,000,003 to 100,000,018 digits. Adding the disjoint
[Gaussian family](grid_parallel_transfer.md) gives **700,755,298**
labels using exactly the same exponent.

The full-size calculations counted candidates and checked the
arithmetic bounds. A direct common power on the smooth subset would
require a modulus larger than 28.81 decimal PB. Complete primality
checks below cover 300 reduced labels. [Replay](grid_parallel_smoothcount.py)

## Count without enumerating billions of labels

Set \(B=65536,\ n=2B^2-1=8589934591\). The count of positive
integers through n coprime to six is 2,863,311,531. Subtract
\[
 S=\sum_{\substack{1\le k\le n/(B+1)\\(k,6)=1}}
   \big(\pi(\lfloor n/k\rfloor)-\pi(B)\big)=2175739858.
\]
Each integer is counted in S once for every distinct prime divisor
above B. With two distinct such primes it must be exactly their
product, because \(2(B+1)^2>n\). The correction is therefore
\[
 T=\sum_{\substack{B<p\le\sqrt n\\p\ {\rm prime}}}
 \big(\pi(\lfloor n/p\rfloor)-\pi(p)\big)=6460166 .
\]
Squares of oversized primes appear once in S and zero times in T.
The 96 integers below 289 coprime to six all survive, giving
\(2863311531-S+T-96=694031743\).

The replay computes \(\pi(v)\) for each distinct \(v=\lfloor n/k\rfloor\).
The set includes every positive integer through \(\lfloor\sqrt n\rfloor\)
and is closed under taking positive integer quotients. Start with
\(A(v)=v-1\) counting integers from 2 to v. For each successive
prime p through \(\sqrt n\), visit v in descending order down to
\(p^2\) and subtract \(A(\lfloor v/p\rfloor)-A(p-1)\). This removes
exactly the composites with least prime divisor p. The replay gave
\(\pi(n)=393615806,\ \pi(B)=6542\). Three independent direct sieves
at \(B=64,256,512\) confirmed 467, 8,412 and 35,539 labels using
the respective lower limits 17, 17 and 289.

All 6,536 primes from 17 through 65,521 can be paired with repetition.
Their minimum product is 289 and maximum is \(65521^2<2^{33}\).
Unique factorization gives \(6536\cdot6537/2=21362916\) distinct
members of the smooth set. A Gaussian multiplier
\(36d+12+1/d\) is integral only at \(d=1\), yielding 49, below this
set.

## Proof of the common exponent

Retain the [Gaussian parameters](grid_parallel_transfer.md). The number
\(L_0\) is the product of the highest powers below \(2^{30}\) for
primes from 5 through B. Write \(P=\prod_{5\le p\le2000000}p\) over
primes, \(L=P L_0,\ \Lambda=L L_0^2,\ H=12L\), and put
\[
 \begin{aligned}
 m&=160044210,\quad s=110730957,\quad R=2^m,\quad Q=2^s,\quad c=R/Q,\\
 W&=1+RH^2,\quad C=R W L^2,\quad w=Lj,\quad u=Hw,\\
 N_j&=1+Cj^2=1+Rw^2+R^2u^2 .
 \end{aligned}
\]
For a prime divisor p of j let \(p^\alpha\) be its contribution
to \(L_0\). Since \(\alpha\ge1\) and \(p^{\alpha+1}>2^{30}\), we have
\(p^{2\alpha+1}\ge(p^{\alpha+1})^{3/2}>2^{45}\).
Hence \(j\mid L_0^2\), so \(w\mid\Lambda\) with odd quotient.
Each \(N_j\) is 1 modulo P and 17 modulo 24. Its size increases
strictly in j. The maximum allowed j is
\(8589934579=1237\cdot1549\cdot4483\), obtained by checking divisibility
into \(L_0^2\) downwards from n. At both endpoints interval logarithms
of \(R^2u^2\) and \(R^2(u^2+1)\) give the same digit count.

Write \(\ell=3026094\) for the bit length of L. Then
\(w<2^{\ell+33}\) and \(2^{2\ell+7}<u<2^{2\ell+37}\).
In particular \(2^{332192810}<N_j<2^{332192871}\).
Also \(cw^2<Q\) and \(c^2u^2+1<Q\), since
\(m-s+2\ell+66<s\) and \(2(m-s)+4\ell+75\le s\).
If a proper divisor greater than one were 1 modulo Q, a split
\(N_j=(1+Qa)(1+Qb)\) would imply
\[
 a+b+Qab=cw^2+Qc^2u^2.
\]
Then \(ab\le c^2u^2\) and \(a+b\le ab+1<Q\).
Comparing the digits would give
\[
 (a-b)^2=c^2w^2(w^2-4H^2)=(cwL)^2(j^2-576).
\]
This is impossible because \((j-1)^2<j^2-576<j^2\) for all \(j\ge289\).

For a batch with least common multiple M calculate
\[
 Z=3^{cW\Lambda^2}\bmod M,\qquad Y=Z^{2^{s-2}}\bmod M .
\]
At every prime label \(Y^2=-1\bmod N_j\) by Euler's criterion
with nonresidue three and the odd exponent correction
\((\Lambda/w)^2\). Conversely any prime dividing \(N_j\) and
\(Y^2+1\) gives Z order Q, so that prime must equal \(N_j\) by
the split exclusion. Thus \(\gcd(M,Y^2+1)\) equals the product
of precisely the prime labels, including for mixtures with Gaussian
labels by the same exclusion there.

## Storage and arithmetic cost

Take any k distinct smooth multipliers. If p divides two or more
labels then \(p>2000000,\ p\nmid C\), and all the corresponding
j are equal up to sign modulo p. Choose one sign for each j so that
the signed integers coincide modulo p. They are distinct integers
in \([-n,n]\). Thus the number \(t_p\) of labels divisible by p
satisfies \(t_p-1\le\lfloor 2n/p\rfloor\). No two labels can share
\(p^2\), since \(p^2>2n\) and p cannot divide both the sum and
the difference of their multipliers. Indeed \(p\mid j\) would
give \(N_j=1\bmod p\).

Consequently the ratio of the product to the lcm divides
\((2n)!\), because the excess exponent of each shared p is
\(t_p-1\). For a smaller subset the pairwise gcds give another
bound. Each divides the difference of the two squared multipliers,
of magnitude less than \(2^{66}\). This allows different primes
to divide the sum and the difference of the two multipliers.
Together these give
\[
 \log_2 M>332192810k-\min\left(34\cdot2^{34},66\binom{k}{2}\right).
\]

Charging a single full residue write per ordinary binary square
of the 332,763,771-bit exponent through Y yields the following
bandwidth floors at 320 GB/s and 365 days per year. This accounting
excludes reads, multiplication costs and gcds. It allows groups
to change every step since the product of the batch lcms is
a multiple of the joint lcm. More compact representations or
indirect gcd methods require separate analysis.
[T4 specifications](https://www.nvidia.com/en-us/data-center/tesla-t4/)

| Number of smooth labels | Width in decimal units, lower bound | Device-years, lower bound |
|---:|---:|---:|
| 731 | 30.35 GB | 1.0008 |
| 6,176,050 | 256.38 TB | 8,454 |
| 694,031,743 | 28.81 PB | 950,293 |

The middle row uses the [earlier rough-model trial count](grid_parallel_sanity.md).
The count of available multipliers supplies no calibration of prime
density for this family.

## Complete reduced controls

Use the 30 multipliers \(289\le j\le1057\) with
\(j\mid L_0^2,\ L_0=25\cdot49\cdot11\cdot13\cdot17\cdot19\cdot23\).
This is the 23-smooth set coprime to six over the stated range and
includes the six products of 17, 19 and 23 with repetition. For
\(0\le i<10\) take \(L=35L_0(6i+1)\), its bit length \(\ell\),
\(m=4\ell+50\), \(s=\lceil(2m+4\ell+30)/3\rceil\).
Each of the ten batches had noncoprime members.

The aggregate gcd, per-label readout, direct Euler powers and FLINT
agreed on all 300 labels. The four prime positions were
\((i,j)=(0,847),(5,425),(9,299),(9,847)\), all beyond the
six-product subset. The two initial replays used 0.536 and 0.518
CPU seconds for the common power with lcm and gcd, versus 0.045
and 0.046 seconds for the separate Euler powers.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_smoothcount.py
~~~
