# Choosing the base to skip small divisors

At degree 32,768, a single **4,431-bit multiplier** produces over
\(2^{299}\) distinct 100,000,001-digit numbers \(1+x^{32768}\).
Every one passes trial division through \(2^{29}\). Ordinary bases
in the same size interval pass at 32.3719%, and a plain square
parameter passes at 62.4953%. The construction gives over **3.089
times as many screened survivors per proposal** as the ordinary bases.
It does not establish an increase in prime probability per proof.

The next prime band showed a small gain at degree 32,768 and a small
loss at 65,536. In ten reduced intervals the construction produced
130 proven primes in 3,286 Proth tests. The same number of ordinary
survivors produced 112. The smaller degrees account for the lead.
Primality at prize size remains open.
[Construction, exact bounds and replay](grid_affine_order_sparse.py)

## Construction

Set \(N=332192810,\ d=2^e,\ s=\lfloor N/(2d)\rfloor+2\). Use
\[
 v=6j+1,\quad x=2^s a v^2,\quad n=x^d+1,\qquad
 2^N<x^d<2^{N+1}.
\]
Take a positive squarefree multiplier a coprime to six. Use all
positive v of this form in the interval. The replay computes the two
integer endpoints with 512-bit interval arithmetic. Distinct j give
distinct n. Every n has 100,000,001 digits, is five modulo 12 and
has \(a v^2<2^s\). Thus the [base-three Proth certificate](grid_affine_order_range.md#bases-and-proof-path)
applies to every candidate.

Call \(p=2dk+1\) split when p is prime. Every prime divisor of n is
split, since x has order \(2d\) there. For a split p not dividing a,
\[
            p\mid n \quad\Longleftrightarrow\quad
            v^{2d}=-(2^sa)^{-d}\pmod p.
\]
There are \(2d\) roots if the right side has kth power one and none
otherwise. This power equals \((-1)^k(a/p)\), with the Legendre symbol
at p, since \(p=1\bmod8\). Consequently the prescription
\[
                       (a/p)=(-1)^{k+1}
\]
**eliminates p for all j at once**. Primes dividing a are already
excluded. This uses the [shared quadratic restriction](gfn_reciprocity.md)
to design the input instead of checking each trial prime on each draw.

Use a row for each split prime through \(2^{29}\). For every prime
\(\ell\ge5\) outside the split class, form a binary column with entry
one where \((\ell/p)=-1\). Quadratic reciprocity lets the replay
tabulate squares modulo the smaller \(\ell\). The desired vector has
ones for even k. Multiplication of selected primes adds these columns
modulo two.

The replay processes columns in increasing order, reducing first at
the highest occupied row. Once the full row rank and 64 dependencies
are available it solves for the desired vector. Then it tries each
dependency in sequence, accepting a change only when it decreases a.
It verifies the resulting signs directly by Euler's criterion. A
separate progression sieve checks the list of split primes. At both
endpoints and the midpoint of the resulting j range it independently
checks n modulo the product of all split primes through the cutoff.

| Degree d | Prescribed signs | Bits in a | Floor of \(\log_2\) candidate count |
|---:|---:|---:|---:|
| 16,384 | 1,697 | 9,946 | 77 |
| 32,768 | 852 | 4,431 | 299 |
| 65,536 | 427 | 1,911 | 291 |
| 131,072 | 211 | 797 | 213 |
| 262,144 | 107 | 314 | 137 |
| 524,288 | 55 | 131 | 69 |
| 1,048,576 | 28 | 71 | 18 |
| 2,097,152 | 10 | 14 | 6 |

For degree 32,768 the SHA-256 of a as decimal ASCII without a
newline is
~~~text
7f5bd98901073dbf4d154a117fb20b132a67e1545792201d00a48d1a3ac3ce7b
~~~

## Testing beyond the chosen primes

After choosing a, use the fresh interval \(2^{29}<p\le2^{33}\).
The ordinary comparison uses \(x=2^s(6j+1)\) at the same degree
and size. Compare only candidates passing the earlier screen.
The percentages below apply to the full finite j intervals.

| Degree | Split primes in next band | With roots after design | Designed bases surviving | Ordinary survivors passing |
|---:|---:|---:|---:|---:|
| 32,768 | 11,099 | 5,467 | 88.13041% | 87.97004% |
| 65,536 | 5,549 | 2,837 | 87.62821% | 87.96331% |

For each active prime the number r of excluded j classes is \(2d\)
for the designed bases and d for ordinary ones. The coefficient of
j in v is invertible at p. The full-period survival rate is
\(\prod_p(1-r/p)\), over the active primes. For ordinary bases the
two disjoint bands are independent on a complete period.

With h active primes and \(J\ge2^w\) integer inputs, the difference
between the actual fraction and the full-period rate is at most
\[
 \frac{(\sum_p r/p)^t}{t!}+\frac{t(hr)^t}{2^w}.
\]
Use Bonferroni on both sides through orders \(t-1,t\). The difference
of the corresponding ideal bounds is at most the first term. Each
intersection of j prime conditions selects \(r^j\) residue classes,
each costing at most one in rounding. Summing these costs through
order t gives the second term.

At the two displayed degrees use \(t=8\) on the designed holdout.
The absolute error is below \(2.3\cdot10^{-12}\). For the ordinary
comparison use \(t=64,\ w=2400\), allowed by the
[base interval length](grid_affine_order_range.md#bases-and-proof-path).
Take the quotient of survival through both bands by survival in the
first. Its difference from the second product is below \(2^{-95}\).
The plain square comparison at the first cutoff uses \(a=1\), so
only even k are active. Use \(t=10\) and the smaller designed interval
length as a lower bound for its input count.

## Checking prime yield at reduced sizes

In each interval use the complete designed range and the same number
of ordinary survivors, taking ordinary j in increasing order from the
first eligible base. Use \(N/d=72,76,\ldots\) through 88, 80 and 76
for degrees 4, 8 and 16 respectively. Every survivor received a
base-three Proth test. FLINT probable-prime decisions agreed in all
6,572 cases.

| Degree | Screen | a | Ordinary proposals | Proof tests per method | Designed primes | Ordinary primes |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 128 | 707 | 4,000 | 2,304 | 107 | 86 |
| 8 | 256 | 77 | 1,895 | 772 | 20 | 21 |
| 16 | 512 | 47 | 309 | 210 | 3 | 5 |

The sign construction removes initial trial rejections exactly.
These finite comparisons leave the cost of discovering a prize prime
unresolved.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --python 3.12 python -B -u grid_affine_order_sparse.py
~~~
