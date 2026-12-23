# Prime positions from simple roots over a 64-bit field

A targeted scan proved **4,222 more composites** among the
[6,834,896 positions screened through 70 million](grid_parallel_sqholdout.md).
This branch leaves **6,830,674 unresolved**. It tested 24,252 primes between
70 and 300 million with \(2^{10}\mid p-1\) or \(3^6\mid p-1\) and
\(p=1\bmod12\). The other primes in that interval were outside this scan.

An exact alternative to the [large order cutoffs](grid_parallel_sqcross.md)
uses a 64-bit field and a polynomial truncated at total degree two.
It separates prime labels even when composites pass the smaller cutoff.
Computing the six coefficients quickly is open. The experiment below used
factorizations of small labels to calculate them.

[Replay](grid_parallel_sqprune.py) · [Divisor records](grid_parallel_sqprune.u32le)

## Measured spacing

The most productive divisor, **165,937,897**, hit 208 original positions
beginning at \(r=4939\). Their 207 consecutive spacings were 164,895
(65 times), 207,146 (68 times), and their sum 372,041 (74 times).
Fifty-four positions survived the prior screens. Direct substitution
verified those exclusions, including \(r=749021\).

The [line sieve](grid_parallel_sqlines.md) found 47,719 hits over the original
grid and 4,225 incidences over the frozen survivors. A temporary build
raised the input bound and kept the mask fixed during the scan. The
native sweep took 0.071–0.076 CPU seconds on one low-priority thread,
excluding compilation, preparation, and verification. Each new position
has one stored divisor, from 2,160 distinct primes. A separate reader
reconstructed v with 60-digit decimal arithmetic and verified all
4,222 records using \(1+36(2^v3^r)^4\bmod p\).

## A small spectral test with exact recovery

For the [balanced labels](grid_parallel_sqgenerate.md), put
\[
 N_r=1+2^{a_r}3^{b_r},\quad a_r=4v+2,\quad b_r=4r+2.
\]
The first and last open positions at 70 million are 9 and 52,397,571.
Monotonicity gives \(a_r\ge74,\ b_r\ge38\) throughout the selection.
Use
\[
 q=27\cdot 2^{59}+1=15564440312192434177,\qquad
 \zeta=5^{27}=7450580596923828125.
\]
The check \(\zeta^{2^{58}}=-1\bmod q\) proves q prime by Proth's theorem
and gives \(\zeta\) exact order \(2^{59}\). All prime divisors of a
label equal 1 modulo 12. Thus a divisor p carrying this much binary
order satisfies \(p=1\bmod 3\cdot2^{59}\). Among the ten possible such
integers above one below \(2^{64}\), q is the only prime. Checking the
original 16,288 strips found no hit for q.

Let \(A_r\) permute the \(N_r\) residues by multiplication by five.
For any selection define
\[
 F(X,Y)=\prod_r\det((\zeta+X+rY)I-A_r)\in\mathbf F_q[X,Y].
\]
This is a direct sum of separate blocks. The matrix dimension is
\(\sum_r N_r\). Denote the multiplicity of \(\zeta\) in the characteristic
polynomial of block r by \(m_r\). The first nonzero homogeneous part is
\[
 H(X,Y)=C\prod_r (X+rY)^{m_r},\qquad C\ne0 .
\]
**The simple roots of \(H(X,1)\) are exactly the negatives of the prime
positions.** Distinct positions stay distinct in this field.

* At a prime, five generates all nonzero residues. The polynomial is
  \((Z-1)(Z^{N_r-1}-1)\). The second factor vanishes at \(\zeta\)
  and \(q\nmid N_r-1\), so \(m_r=1\).
* A cycle of length d contributes \(Z^d-1\), vanishing at \(\zeta\)
  exactly for \(2^{59}\mid d\). Every cycle length divides
  \(\operatorname{ord}_{N_r}(5)\). If any cycle qualifies, some
  \(p\mid N_r\) has \(2^{59}\mid\operatorname{ord}_p(5)\), since lifting
  to a power of the odd prime p only adds p factors to the order.
  At a composite the cycles starting at 1 and \(N_r/p\) have different
  additive orders \(N_r\) and p. Both qualify. Hence \(m_r=0\) or
  \(m_r\ge2\), including repeated factors and inseparable cycles.

With degree budget two, request the six coefficients of F through total
degree two. Any nonzero answer includes H and recovers all primes directly.
If all vanish, divide the selection in two and repeat. A singleton with
all six coefficients zero is composite. This is deterministic, even
if many proper divisors cross the threshold. In the favorable case of
exactly one prime and no marked composites, the ratio of the Y and X
coefficients gives its position.

## How often could the degree increase?

The following estimates use the [random residue model](grid_parallel_sqallhits.md)
on frozen primitive exponent pairs. They concern simulated proper-divisor
hits. The true prime count is unknown. At each eligible p use hit probability
\(4/(p-1)\) per label. No independence between labels or between primes is
needed for the one-cutoff union bound.

For \(D\) supported on two and three and divisible by twelve, let \(A(u)\)
count primes \(p=1+kD\) for \(1\le k\le u\). Then \(A(u)\le u\).
The [Brun–Titchmarsh inequality](https://doi.org/10.1112/S0025579300004708)
on the interval \((1,1+Du]\) gives \(A(u)\le6u/\log u\) for \(u>1\)
because \(\varphi(D)=D/3\). Use \(T=2^{332192826}/D\), larger than
every required k and above \(e^6\) at the cutoffs here. Partial summation
split at \(e^6\) gives
\[
 \sum_{k\le T:\ 1+kD\ {\rm prime}}\frac4{kD}
 \le \frac4D\left(7+6\log\frac{332192826\log 2}{6}\right)<\frac{448}D .
\]
With \(D=3\cdot2^{59}\), the model probability that even one proper
divisor marks any of the 6,834,896 positions is at most
\(6{,}834{,}896\cdot448/D<1.78\cdot10^{-9}\). This covers all subsequent
subsets simultaneously. It bounds the probability of any excess degree,
not its magnitude. An unusual hit can contribute a huge multiplicity.

A separate two-cutoff variant tests whether both \(2^s\) and \(3^t\)
divide the order modulo each batch product. Every prime in the frozen set
passes for \(s\le74,t\le38\). One proper prime supplying both cutoffs
has modulus \(2^s3^t\). Two distinct primes must separately meet moduli
\(3\cdot2^s\) and \(4\cdot3^t\). Assuming independent randomization
at distinct primes, a union bound across a fixed partition of n positions
with batches of size at most b gives
\[
 \Pr(\text{a batch has both marks from proper divisors})
 \le n\,\frac{448+b\,448^2/12}{2^s3^t}.
\]
For \((s,t,b)=(22,14,1),(26,16,64),(36,23,6834896)\) these bounds
are 0.005851, 0.002534 and 0.000121. This variant allows marks on
different labels within a batch. The simple-root decoder uses a single
binary cutoff per block.

## Controls

The fresh sparse interval gave the following incidence counts. For the
last two rows filter trial primes using the actual order of five.
A single position can have several incidences.

| Condition | Trial primes | Model mean | Observed |
|---|---:|---:|---:|
| \(2^{10}\mid p-1\) | 11,856 | 2,081.44 | 2,072 |
| \(3^6\mid p-1\) | 12,443 | 2,168.36 | 2,153 |
| \(2^{10}\mid\operatorname{ord}_p(5)\) | 7,907 | 1,386.56 | 1,376 |
| \(3^6\mid\operatorname{ord}_p(5)\) | 9,330 | 1,623.67 | 1,702 |

In the last two rows the two sets of positions were disjoint. Grouping
the frozen survivors by ascending r, 22 groups of 64 and 283 groups of
1,024 had hits on both sides. This finite interval cannot establish
accuracy at the far larger cutoff.

Twenty independent dense characteristic-polynomial calculations checked
both multiplicities and leading coefficients against cycle counts. On
odd heights 7 through 35, keep positions with \(a_r\ge s\) and use
\(\zeta^{2^{59-s}}\). The degree-two decoder matched FLINT primality
at every eligible position.

| s | Positions | Primes | Marked composites |
|---:|---:|---:|---:|
| 3 | 191 | 12 | 124 |
| 10 | 186 | 12 | 9 |
| 59 | 74 | 4 | 0 |

At height 33 the last cutoff recovered \(r=4,5\) in a single quadratic.
The reduced replay used known factors to compute the initial terms before
simulating the degree budget. Even one direct permutation at target size
would visit more than \(10^{100000000}\) residues.

## Reuse

The record file stores r followed by p as little-endian unsigned 32-bit
integers, sorted by r. Its SHA-256 is
~~~text
b98a5dbcfc0e72a5410d7bc502a33ab018a3d8d4c32a0e7113fbf65e8911a97a
~~~
Load the resulting mask with one byte per r, indexing by r minus one.
~~~python
from grid_parallel_sqprune import survivor_flags
flags = survivor_flags()
~~~
Packed low bit first, the mask has SHA-256
~~~text
c375676d874e408094fbcd9fbf045ce85285f6fc729795168b3dec80b28bd568
~~~
~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqprune.py
~~~
