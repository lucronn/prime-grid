# How much a second question saves on the prime grid

Across fresh draws of the **512-row, 8,371,200-position grid**, a
single parity bit chooses between two groups. One 22-bit coefficient
from that group gives a **53.3174% lower bound** on finding and
certifying a prime, assuming exact answers at 100 million digits.
To reach 50% over this distribution requires **23 adaptive bits** or
**44 fixed XOR bits** in the observation model below, which allows
one final nomination.

The [distinct-row control](grid_order_new_theta36_axisjoin.md)
reproduced every mark on 8,371,200 different small integers. Its
23-bit decoder proposed a composite. Even reusing one table for
512 proofs cost 23.920 ms against 5.113 ms for direct testing.
The [six-coefficient sampler](grid_order_new_theta36_axismesh.md)
reduces the randomness needed for row selection. The
[prediction bounds](grid_order_new_theta36_axisjoint.md) and
[shared Euler test](grid_order_new_theta36_axispower.md) examine
alternatives to exact coefficient extraction.

The [unweighted product](grid_order_new_theta36_axisjump.md) encodes
the address in the label itself on 6,815,744 distinct positions.
The [panel calculation](grid_order_new_theta36_axispanel.md) uses
one geometric factor for 16,350 shifts. A [binary approximation](grid_order_new_theta36_axissketch.md)
to the strip tests still leaves exponentially many terms.

The smaller grid reduces the [previous 23-bit plan](grid_order_new_theta36_axisprefix.md)
from 43,355,257 positions and up to 23 sequential decisions to
8,371,200 positions and two decisions. The number of random starts
increases from ten to 512. The new calculation still visits more than
\(2^{166096410}\) coordinates at full size. On two reduced tests with
all 8,371,200 positions, both the fixed and adaptive methods proposed
composites. Direct testing found primes sooner.

[Bounds and replay](grid_order_new_theta36_axisrounds.py) ·
[Two coefficient readers](grid_order_new_theta36_axisrounds.cpp) ·
[Three independent starts](grid_order_new_theta36_axispilot.md)

| Rows per group | Width per row | Screen through Y | Any 22 bits, upper | Adaptive 23 bits, lower | Fixed XOR 43 bits, upper | Fixed XOR 44 bits, lower |
|---:|---:|---:|---:|---:|---:|---:|
| 48 | 87,200 | \(2^{24}\) | 41.88601% | 50.86637% | 48.878% | 48.2316% |
| 256 | 16,350 | \(2^{26}\) | 44.30942% | 53.31743% | 48.726% | 50.17171% |

For 48 rows the fixed minimum lies between 44 and 45. Concatenating
the first-group parity and both 22-bit words gives the adaptive result
in 45 fixed bits.

## Screen every position by choosing the stride

Use the [fresh certified product](grid_radial_seed.md#distribution-of-the-product)
q of 216,697 distinct 512-bit primes with duplicate abort. Put
\[
 N=332192810,\quad X=2^N,\quad W=9699690,\quad S=4Wq,\quad
 r=1+S/2,\qquad K=\lceil X/S\rceil>2^{221243920}.
\]
Let \(L=\prod_{19<p\le Y}p\) over primes. Draw B uniformly among
multiples of L in \([2K,3K)\). For two groups of m rows, independently
choose each A uniformly in \([K,2K)\) subject to \((r+SA,L)=1\).
Use up to 512 attempts per start and abort on exhaustion. Within a row
the w positions are
\[
 n_j=r+S(A+jB),\quad 0\le j<w,\qquad c=(r+SA-13)/24,\quad d=SB/24.
\]
Since L divides B, each start screens its entire row. Positions are
13 modulo 24, exceed X and lie below \(2^{27}X<q^3\). Each group
has \(mw=4185600\) occurrences. Equal starts count separately.

For the information bounds the selector knows q, B, the schedule
and independent random coins. It learns about the starts only from
the answer bits. A fixed XOR assigns one binary word to each slot
before seeing any answers and returns their bitwise sum over marked
slots. Tags may repeat. The decoder chooses at most one slot. The
certifier then evaluates that label and uses the
[order and discriminant test](grid_radial_order_tree.md#certificate)
with an independent uniform base. The lower bounds on required reply
length apply in this model. A calculator using the starts directly
has additional information.

## One pilot bit and a position word

Let \(P(t)=\prod_{i\ge1}(1-t^i)^{13}\) in characteristic two.
The [mark](grid_order_new_theta36_line.md#which-coefficient-to-read)
\(b_{ij}=[t^{c_i+jd}]P(t)\) is one at every prime and at certain
labels of the form prime times a square. Give slot \(iw+j\) tag
\(u^{iw+j}\) in the binary polynomial ring modulo
\[
 (u^9+u^4+1)(u^{13}+u^4+u^3+u+1).
\]
The two cycles of u have coprime lengths 511 and 8191, verified by
enumerating every nonzero state. Their product is 4,185,601. The
position word \(Z=\sum_{i,j}b_{ij}u^{iw+j}\) fits in 22 bits.
Reduce it modulo each polynomial, use two tables of 8,702 states
in total and combine the two position remainders by CRT. Reject
missing states or a result outside the group. A singleton always
decodes. Multiple marks can produce a plausible wrong address.

The adaptive version asks for first-group parity. Choose the first
group if odd and the second otherwise. Obtain Z only for that group.
The fixed version reads both Z words at once. Choose the first when
its word is nonzero and the second otherwise. Both versions submit
only the decoded position of the chosen group.

For a group set \(T_i=c_i+(w-1)d,\ T=\max_i T_i\). Its word is
\[
 [t^T]\ \frac{P(t)}{1+u^{-1}t^d}
 \sum_{i=0}^{m-1} u^{iw+w-1}t^{T-T_i}.
\]
For the parity read use unit weights throughout. Since \(0\le c_i<d\),
the same cutoff includes exactly w slots on every row. The
[shared table](grid_order_new_theta36_symmetry.md) uses one deposit
per start per eligible y and one lookup per x. It walks the positive
coordinates of \(x^2+12y^2=24(a+b)+13\), with
\(a=(x^2-1)/24,\ b=(y^2-1)/2\). At the larger wheel, even the x loop
visits approximately \(\sqrt{24T}/3\) coordinates, with
\(T\ge16349X/12\). The native code supports reduced \(d\le2^{23}\).

## Bounds for the screened rows

Write \(C(y)=\prod_{p\le y}p/(p-1)\) and \(H=\Pr((r+SA,L)=1)\)
before conditioning. Complete periods give
\[
 |H-C(19)/C(Y)|\le L/K<2^{-1000}.
\]
The [directed product](grid_order_new_theta36_screenyield.py)
and a GMP primorial give the following bounds.

| Y | Bits in L | C(Y) between | H between |
|---:|---:|---:|---:|
| \(2^{24}\) | 24,197,120 | 29.62941551362 and 29.62941551364 | 0.1973421243182 and 0.1973421243184 |
| \(2^{26}\) | 96,805,547 | 32.09838475878 and 32.09838475883 | 0.1821628048794 and 0.1821628048798 |

For good q use the [uniform single-position estimates](grid_order_new_theta36_circle.md#the-moment-bound-with-a-common-stride)
\(a=C(19)/(N\log 2),\ a_-=a(1-2^{-59})N/(N+28)\),
\(a_+=a(1+2^{-58})\). At each fixed B the unscreened prime
probability is between these endpoints. Primality implies acceptance,
so the conditional row mean is between \(l=w a_-/H_{\rm high}\)
and \(h=w a_+/H_{\rm low}\).

For the factorial second moment of one row average over B. Split the
consecutive choices of B/L into \(2^{44}\) balanced bins. For two
indices \(i<j\), enlarge the possible \(k=A+iB\) in each bin to their
full enclosing interval. Its length is at most \(K(1+2^{-18})\)
since the span of B in a bin is at most \(2K/2^{44}\). The first
prime \(r+Sk\) has density at most \(a_+\) on that interval by the
same prime estimate. It already enforces acceptance of A.

For fixed k the second label steps by \(SL(j-i)\) in the bin.
The prime factors of \(j-i\) all divide WL. The bin has at least
\(2^b\) terms, \(b=221243920-\operatorname{bits}(L)-46\).
The [Brun–Titchmarsh inequality](https://doi.org/10.1112/S0025579300004708)
bounds the prime fraction by \(2C(Y)(1+2^{-492})/(b\log2)\).
A nonreduced class has zero primes here. Thus with J the row prime
count,
\[
 E[J(J-1)]\le D=(1+2^{-18})h w
               \frac{2C(Y)(1+2^{-492})}{b\log2}.
\]
The two D values are below 0.000424523 and 0.000027736 respectively.
All first moments are uniform in B. Only the average pair bound is used.

For a composite mark \(n=p s^2\), the screen gives \(s>Y\).
For \(s\le2^{60}\) coprime to S, p lies in one reduced class modulo S
on an interval of length \(SK/s^2\). Brun–Titchmarsh and
\(\sum_{s>Y}s^{-2}\le 1/Y\) bound this contribution. Charge every
larger square at \(1/s^2+1/K\), using \(s<2^{166096419}\).
The loss over both groups is at most
\[
 \frac{2mw}{H_{\rm low}}\left[
 \frac{2 C(19)(1+2^{-492})}{(221243920-120)Y\log2}
 +2^{-60}+2^{166096419-221243920}\right].
\]
This is below \(1.929\cdot10^{-7}\) or \(5.226\cdot10^{-8}\).
Also charge \(2^{-40}\) for q and the witness and \(2^{-120}\)
for \(2m(1-H_{\rm low})^{512}\).

### Success guarantees

Given B the rows are independent. Since \([J=1]\ge J-J(J-1)\)
and every other row is empty with probability at least \(1-h\),
the probability of exactly one prime in a group, averaged over B, is
at least \(s=m(l-D)(1-h)^{m-1}\). Uniformly in B the probability
of an even count is at least \(e=(1+(1-2h)^m)/2\) by multiplying the
row parity expectations. The two events that certify success are
a singleton in group one, or a singleton in group two with group
one even. Thus the adaptive lower bound is \(s(1+e)\) less losses.
The fixed version credits the second singleton only when group one
is empty, giving \(s(1+(1-h)^m)\) less losses. In neither calculation
do we assume independence after averaging over B.

### Why 22 adaptive bits fall short

At most \(2^{22}\) slots can be nominated across all replies. A row
with k such slots misses with probability at least \(1-kh/w\).
Multiply across independent rows given B. This product is smallest
when filling as many rows as possible, since moving one choice from
a smaller to a larger partial row decreases their product. With
\(2^{22}=mw+8704\), success is at most
\(1-(1-h)^m(1-8704h/w)+2^{-40}\).

### Why 43 fixed XOR bits fall short

Charge \(mD\) for any of the \(2m\) rows containing two or more
primes. In the remaining calculation **map** such rows to empty,
preserving independence. Charge the composite-mark and global losses
as above. Fix good q, B, the decoder and all coins. The resulting
row variables are independent, each empty with probability at least
\(1-h\), with probability at most \(p=h/w\) at each singleton slot.

For every distinct tag designate one representative slot of largest
singleton probability. Let t sum those probabilities and let K' count
the occupied representatives. Split successful states into two cases.

* If no other representative is occupied, erase the decoded singleton.
  The remaining state has zero representatives. For each possible tag
  of the erased slot, its restoration determines the original answer,
  hence the decoder fixes the slot. The probability ratio for that
  restoration is at most the representative probability divided by
  \(1-h\). Summing gives \(t\Pr(K'=0)/(1-h)\le t e^{-t}/(1-h)\).
* Otherwise distribute the state's mass equally over the other occupied
  representatives. Erase the decoded slot and one of these representatives.
  Given the remaining state and the original answer, the decoded slot
  is fixed. The residual XOR fixes the erased representative's tag and
  therefore its identity. The restoration costs at most
  \((p/(1-h))^2/(1+K')\) times the remaining state's mass, with K'
  counted after erasure. There are at most \(2^{43}\) answers.

By independence, \(E[x^{K'}]\le\exp[-t(1-x)]\) on \([0,1]\).
Integrating gives \(E[1/(1+K')]\le(1-e^{-t})/t\), with value one
at zero. The replay subdivides \(0\le t\le2mh\) into 4,096 intervals.
It bounds the increasing t factor by the right endpoint and the
decreasing exponential and reciprocal mean by the left. Including
losses, the two success ceilings are 0.488779 and 0.487257.
The proof permits repeated and zero tags. The argument also applies
to several fixed linear replies by concatenation.

## Independent checks and timing

The restoration inequalities passed all 4,096 assignments of two-bit
tags to six slots, with all 27 outcomes of three independent rows
and the optimal decoder for each assignment. Polynomial arithmetic
checked 4,101 position tags including both endpoints and the row cut.

On 1,024 reduced draws at \(q=257,\ W=6,\ X=2^{16},\ L=5\),
formal Euler coefficients and prime-times-square enumeration agreed
with the native words. The adaptive search recovered all 287 selected
singletons and certified 252 primes. It rejected 35 composite marks.
The fixed rule recovered all 234 cases covered by its guarantee,
certifying 205 primes. The tests used base two and independently
checked every nomination with FLINT and the base-order condition.

The two larger fixtures used all 8,371,200 slots at \(W=6,\ L=35\).
Repetitions left 4,098,400 and 964,650 distinct labels respectively.
The 48-row groups used
\(q=32749,X=2^{26},d=6877290\) and had 649,548 and 649,647 marks.
The 256-row groups used \(q=16381,X=2^{25},d=3440010\) and had
709,157 and 708,592 marks. An independent divisor sieve reconstructed
both words via the two small registers, checking each distinct row.
All three distinct proposals were composite. These tests exercise
the arithmetic at full slot count and a much higher mark density.

| Rows per group | First and second words in hex | Adaptive ms | Fixed ms | Direct ms | Direct prime |
|---:|---|---:|---:|---:|---:|
| 48 | bf08d, 35a95 | 161.507 | 156.374 | 0.062 | 934,132,477 |
| 256 | 2bed09, 2ce2ca | 55.671 | 57.731 | 0.012 | 54,057,301 |

Times include lookup and proof attempts. They are median CPU times
over three runs per grid method and 21 for direct testing. Drawing inputs, building
register tables and independent verification are outside the timer.
GMP formed the actual extra wheel products in 0.19 and 1.08 CPU
seconds in one replay. A full prize-size answer remains uncomputed.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_axisrounds.py
~~~
