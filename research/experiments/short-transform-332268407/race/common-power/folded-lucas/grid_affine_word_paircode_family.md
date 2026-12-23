# What the short inputs leave undecided

Across **144 smaller grids** all the candidate residues, the reduced
common power and every trial result through 50 were identical. The
actual prime products gave 106 empty batches, 36 with one prime and
two with two primes. Each of the ten survivors was the only prime
in at least one batch.

At full size, **every position** of the [24-bit grid](grid_affine_word_paircode.md)
has a composite alternative that passes trial division through
\(2^{37}\) and agrees on both short inputs at that position. The
original candidate at index 3 remains unresolved. Its alternative has
the explicit divisor 137,440,264,193.

A second result limits sharing work by dropping repeated factors.
In a uniform draw from the family below, with probability **above
98.716%** at least 3,500,000 labels survive and every subset of that
size has LCM above 145.20 decimal TB. This is a statement about
supply and storage. Primality frequencies are a separate assumption.

[Replay](grid_affine_word_paircode_family.py) · [Collision counts](grid_affine_word_paircode.cpp) ·
[Original decoder](grid_affine_word_paircode.md#recovering-one-or-two-positions)

## A family with identical reduced operands

Keep the 24 pairs, multipliers \(u_i\), common multiple H, address prime
\(P=33554467\) and \(D=2^{17}\) of the original grid. Set
\[
 k=1268,\qquad C=2^{185},\qquad R=P^3\cdot27\cdot56489.
\]
Take \(c=C+(2j+1)R\) with \(j\ge0\) and \(c<2C\). The count J is
425,540,125,691,933,126,379,158,256. Put
\[
 N_i(c)=1+(2^k c u_i)^D,\qquad E(c)=(2^k c H)^D/2.
\]
The original formulas correspond to the separate endpoint c=C.
All new c are odd, coprime to three, and \(cu_i<2^{186}2^{1082}=2^k\)
using the measured maximum multiplier. The same Proth proof and
common gcd apply. The new labels have 100,003,241 to 100,047,439
decimal digits by interval logarithms.

All \(N_i(c)\) agree with their original values modulo \(P^3\). These
residues identify i, and for fixed i the integer is strictly increasing
in c. Hence all labels across these grids are distinct. As
\(P-1=2\cdot27\cdot11\cdot56489\) and \(11\mid H\), all E agree modulo
\((P-1)P^2\). Thus for any fixed subset the two inputs
\[
 \left(\prod_i N_i(c)\bmod P^3,\ (3^{E(c)}+1)\bmod P^3\right)
\]
are constant, including at C. The second is 20,854,144,612,303,326,844,843.
Computing the gcd first still gives the exact prime product.

## A screened composite at any specified index

Let \(q=137440264193\), the first prime above \(2^{37}\) congruent to
one modulo \(2D\). It is coprime to \(2RH\). Choose any root
\(z^D=-1\bmod q\), obtained by raising a quadratic nonresidue to
\((q-1)/(2D)\). Impose \(c=z/(2^k u_i)\bmod q\). At least
\(\lfloor J/q\rfloor=3,096,182,390,150,021\) consecutive values of
the new progression parameter are available.

A prime divisor of a label is one modulo \(2D\) by the order of
\(2^kcu_i\). There are 42,526 such primes p below \(2^{37}\), all
coprime to \(2RqH\). At each p exactly D residue classes of the new
parameter are forbidden. The union bound removes at most
\[
 \sum_p D/p + 42526 D/\lfloor J/q\rfloor < 0.714
\]
of the progression. This proves the assertion for each i separately.
The sieve results at other indices may depend on the choice of i.

For \(i=3\) take
\(c=49039857307708444843686432551352973633504743436819741121\).
Both labels survived the original screen. Both reduce to
31,045,728,341,812,296,346,090 modulo \(P^3\). Direct repeated squaring
modulo q gave 125,140,112,477 on the original and zero on the new label.
If a rule using just the two short operands and individual survival
certifies any prime across the family, it accepts a composite too.

## Complete small comparison

Use the [reduced four pairs](grid_affine_word_paircode.py) with P=41,
seed 2, D=2, k=93, \(C=2^{46}\). Use R equal to the LCM of
\(15P^3\) and the primes one modulo four through 50, or 245,151,652,395.
This freezes every small trial on every position. Exhaust all 144 c.
FLINT tested each of the 2,304 integers. A separate base-three Proth
evaluation gave the same histogram. The full shared gcd for the
survivors in each batch equaled the product of the FLINT primes and
the 52-bit scheme with the smaller P decoded all positions correctly.
The sole-winner indices were 1, 2, 3, 4, 6, 7, 8, 12, 13 and 15.
These different outcomes at identical inputs were verified on
the smaller grids.

## How many candidates survive a random draw?

The next two estimates use j uniform among all J choices, without
conditioning on other results. For each of the 42,526 primes p above
let \(Z_p\) be the fraction of the \(2^{24}\) candidates it strikes.
Let \(Z=\sum_p Z_p\). This overcounts exclusions. On a full period,
\(E Z_p=d_p=D/p\). For a uniform label i let f be the distribution
of \(u_i^D\bmod p\) on the subgroup of size \(t=(p-1)/D\).
Each bin corresponds to D values of c modulo p, and c=0 strikes
nothing. Thus \(E Z_p^2=d_p\sum_x f(x)^2\).

The distribution f is the convolution of the two distributions of
the lower and upper twelve choices. Their squared norms a and b
are the ordered collision counts divided by \(4096^2\). Translating
the two distributions by constants preserves those counts. Averaging
translates contracts the squared norm. Alternatively center both
distributions by subtracting \(1/t\). Cauchy–Schwarz bounds the
absolute deviation in each bin by \(\sqrt{(a-1/t)(b-1/t)}\). Hence
\[
 \sum_x f(x)^2 \le U_p=\min\left(a,b,\frac1t+t(a-1/t)(b-1/t)\right).
\]
This needs only two tables of 4,096 entries per p. The replay
cross-checks both tables by direct multiplication on spaced primes,
including the first three and the last. The two counts at
786,433 are 2,796,288 and 2,796,224.

On J consecutive draws the probability of any one residue class differs
from the period average by at most \(1/J\). With \(M=42526D\) and
\(\mu=\sum d_p\), the mean error is at most M/J. For the second moment
the sum of \(Z_p^2\) over one period is at most D. For different p and
r, CRT gives sum \(D^2\) for \(Z_p Z_r\) over a joint period. Thus
\[
 \operatorname{Var} Z
 \le \sum_p d_p(U_p-d_p) + (M+1+2\mu)M/J
 <0.000070170 .
\]
Here \(\mu<0.713361594\). For fewer than 3,500,000 survivors one needs
\(Z\ge (2^{24}-3500000+1)/2^{24}\). The one-sided variance bound
\(V/(V+\mathrm{gap}^2)\), with the gap above the upper bound on the
mean, gives failure probability below 0.01139548.

## How much can repeated factors save?

For each i and every prime power \(p^e\) with \(p>2^{37}\) dividing
its label and at least one other label, charge i \(\log_2 p\) bits.
The sum over i dominates the log of product divided by LCM on **every**
subset of screened survivors at once. At each prime-power level with
r occurrences in the subset, the loss is \(\max(0,r-1)\) copies.

First make a list in the proof independent of c. For a pair i,j with
Hamming distance h, cancel all matching choices, leaving two distinct
products A and B below \(2^{46h}\). Any shared power divides
\(A^D-B^D\) because the cancelled factors are units there. Summing
over j bounds the weight of the possible prime powers for one i by
\(S=46D\cdot24\cdot2^{23}\) bits. The probability of any one power
dividing the chosen label is at most \(D/p^e+D/J\), since the roots
are simple at p and each lifts uniquely. A nonunit multiplier gives
probability zero.

Charge \(DS/J\) once for all errors and \(DS/2^{65}\) for primes
above \(2^{65}\). For smaller primes sum over all e and use
\(p/(p-1)\le 2^{37}/(2^{37}-1)\). To bound the remaining first-power
sum use the [Brun–Titchmarsh inequality](https://en.wikipedia.org/wiki/Brun%E2%80%93Titchmarsh_theorem)
with modulus \(2^{18}\) and totient D. Partial summation against
\(\log_2 x/x\), dropping the negative lower endpoint, gives for b=65
\[
 D\sum_{2^{37}<p\le2^b,\ p=1\bmod2^{18}}\frac{\log_2 p}{p}
 \le \frac2{\log 2}
 \left(\frac b{b-18}+(b-37)\log2+
 (18\log2-1)\log\frac{b-18}{19}\right).
\]
All together the mean charge per label is below 94.296 bits.
Markov's inequality bounds the probability of total loss above
\(2^{40}\) bits by 0.00143884. Combining with the supply bound gives
the joint probability above 98.716%. Selecting a subset after seeing
the grid is allowed. Fixing c in advance or searching for an exceptional
c would need a different justification.

## Implications for computing the shared power

On the joint event the LCM of any n surviving labels has log base
two above \(L=n\cdot332203575-2^{40}\). For 3,494,190 labels, the
earlier optimistic 50% count under the independent density heuristic,
this exceeds 144.96 TB in packed bits. At 320 GB/s and 365.25 days
per year, writing one such residue per square on the fixed common
chain takes over 6,793 device-years. Even partitioning arbitrarily
and using different common multiples of the individual Euler exponents
in the parts takes over 4,768 device-years in this model. The product
of the batch LCMs is a multiple of the union LCM, and each binary
chain needs at least 332,203,574 squares. These figures omit all reads,
arithmetic and verification.

### Smaller fractions and changing the groups

Consider the final \(T=1268D-1\) squarings. A label may use its odd
part \(A=(cu_i)^D\) or \((cH)^D\). In the divided version store
\(3^{\lfloor A2^t/3\rfloor}\) modulo the label at \(0\le t<T\).
The recurrence is \(Y=3^b X^2\), where \(b=\lfloor 2r/3\rfloor\)
and \(r=A2^t\bmod3\). Cubing and multiplying by \(3^r\) restores
the original power. In the ordinary version use \(3^{A2^t}\) with
b=0. For that version count only labels whose penultimate value
is outside \(\{1,-1\}\), so no earlier value can be either sign.
This includes every prime because its last value is −1.

At each time allow any partition into groups. A group stores one
signed rational with denominator invertible at every member, reducing
to the required state. Charge \(h(X)=1+\log_2\max(|a|,d)\) bits
for \(X=a/d\) in lowest terms, \(d>0\). Assume each group has at
most B distinct predecessor groups and B successor groups. Groups
may both split and merge. The count charges a fresh explicit state
per group per time, granting free grouping and conversion.

In 55 consecutive divided states, consider a path with every edge
exact over the rationals. Then \(3^r X^3\) squares exactly. Its
initial valuation at three is nonzero, so after 54 edges its log
height is at least \(2^{54}\). The last X alone costs more bits
than the whole grid's product, since \(3h(X)+4\ge2^{54}\).
For 54 ordinary states the same conclusion follows by 53 exact
squares starting outside \(0,1,-1\).

Otherwise each path has an inexact edge. On an edge \(X=a/d\) to
\(Y=f/g\), the nonzero integer \(3^b a^2g-fd^2\) is a multiple of
every label using the edge, and has log magnitude at most
\(2h(X)+h(Y)\). The product of these integers over inexact edges
is a multiple of the LCM of all counted labels. Summing heights,
each window therefore costs at least \(L/(3B)\) bits. The replay
tests both recurrences on changing pairs in three reduced batches.

For 3,494,190 counted labels the divided schedule needs **over
14.45/B device-years** of these writes and the ordinary schedule
over 14.72/B. In particular a transition degree up to 14 still
exceeds one year. Wider regrouping, skipping intermediate states,
or a direct evaluation of an aggregate require separate cost models.

## Replay

Run from this directory using the cached environment. The full replay
took 4.97 CPU seconds on one low-priority thread, excluding compilation.
The prime probabilities at prize size remain unmeasured.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_word_paircode_family.py
~~~
