# How much prime selection can a translated grid buy?

Choose one uniform displacement from the [translated bands](grid_sphere_bandtransfer.md).
Read up to **500,000 bits** at the high and low ends of its index.
Use the full trial screen through **759,250,124** at up to **65,536**
positions of your choice. Each position can depend on the previous
results. Then choose any 13 positions in the band, including positions
outside the screen sample.

The chance that even one of these 13 has **no prime factor through
\(2^{2000000}\)** is less than **0.040%**. The same bound applies to
finding a prime. It is a bound on actual integers under uniform sampling
of the displacement. No model of prime density, independence of labels
or cost per test enters the calculation. The 13 proposals use the
[earlier annual test count](grid_strip_limit.md) for comparison.

The selection rule receives the specified observations of the random
index. A rule that reads the whole index and calculates other functions
of it has more information. The result concerns one translated band,
leaving the prime status of every original fixed candidate open.
[Executable checks](grid_sphere_bandodds.py)

## Visible control

On [Prime Grid](<../../../../../../Explore Prime Grid.html>)
use the five positions \(j=7,13,15,19,21\) and the bands
\[
   N_j(u)=2^{29}-(1+1024j-84u)^2,\qquad 0\le u<64.
\]
The first inspection at each u uses \(j=19\), starting with
**158296063** at upper pixel **(17698, 11552)**. The other two
inspections depend on which of 17, 23 and 31 hit, and the corresponding
values of u modulo the hitting primes. The proposal uses the first
of the three passing all tests.

All 320 labels passed through seven. There were 241 passing through
31, including 83 primes. The procedure made 63 proposals and found 21
primes. Both mirrored lookups and the viewer's small-factor code
agreed with FLINT throughout. Across the complete period of 12,121
indices, counts for all 291 distinct adaptive reports matched a second
calculation using the remaining residues at each prime. A separate
check with four more split primes tested the Selberg weights on all
320 values and reproduced their exact quadratic mean in two ways.
These small controls check the calculation. The large bounds follow
from the explicit inequalities below.

## Displacements and observations

Use \(R=166096393,\ T=2^R,\ K=2^{27}T,\ J=189812531\). Let j range
over the 12,266,645 [current positions](grid_sphere_orbitsigns.md).
Take
\[
 Y=2^{25},\quad Z=4J=759250124,\quad
 P_0=\prod_{3\le p\le Y}p,\quad
 \delta=2^{110730948}P_0 u,\qquad 1\le u<2^{6962522},
\]
where products indexed by p run over primes. The [transfer calculation](grid_sphere_bandtransfer.md)
shows \(0<\delta<T/16\) and gives a deterministic Lucas certificate for
\[
                 N_j(u)=2K^2-(1+Tj-\delta)^2.
\]
These numbers exceed \(2^{332192812}\). Their residues through Y
match the original values. Every odd prime factor is split, i.e.
1 or 7 modulo eight, since two must be a square modulo it.

After fixing a total of at most 500,000 high and low bits of the
6,962,522-bit index, the unknown is uniform on a consecutive interval
of integers w with length \(L\ge2^{6450000}\). Indeed the low bits
set a stride, the high bits cut out an interval, and deleting zero
loses at most one term. Before probing residues, the choice of which
end to read next may depend on the bits seen so far. Each possible
bit transcript still fixes a prefix and suffix. Write \(\delta=d_0+Dw\).
The calculation uses only \(0<D<2^R\), the size bound on N and
the stated sampling interval once the fixed trial results are given.

For each split prime \(Y<p\le Z\), allow up to \(2^{17}\) questions
of the form \(w=a\bmod p\). The choice of prime and residue can depend
on all earlier answers. An inspection of a complete position uses at
most two such questions per prime, since the quadratic has two roots
if \(p\nmid D\). For \(p\mid D\) the result is fixed. Thus 65,536
complete inspections fit, even revealing which root hit. A full
primality test on a proposed position can give a yes or no answer.
Simulate all of those as misses to determine which labels the rule
proposes along this path. A first success must occur on that list.
The rule can use independent randomness by fixing its coins first.

## Conditioning on the whole adaptive report

Use the [split prime counts](grid_sphere_bandtransfer.py) to get
\[
 \sum_{\substack{Y<p\le Z\\p\ \mathrm{split}}}1/p<0.091,\qquad
 \sum_{\substack{p\le Z\\p\ \mathrm{split}}}1/(p-1)<1.150391 .
\]
The replay takes all distinct \(\lfloor 2^{30}/i\rfloor\le Z\)
and Z as endpoints. For each interval \((a,b]\), multiply its prime
count by \(1/(a+1)\) or \(1/a\), rounding upwards at scale \(2^{64}\).
There are 19,576,780 split primes through Z.

First consider the auxiliary distribution in which w has independent
uniform residues at these primes. At each p one can generate answers
by choosing an independent uniform rank from 1 through p for the
first successful distinct residue query. Until that rank, any new
query has the same chance of succeeding as a uniform draw from the
remaining residues. Repeats supply no extra information. The number
of primes with a positive answer is bounded by the number H with
rank at most \(2^{17}\). Its mean is below 12,000. Hence
\[
 \Pr(H\ge14000)
 \le\frac{\mathbb E\binom H{1000}}{\binom{14000}{1000}}
 \le(12000/13000)^{1000}<2^{-115}.
\]
The numerator bound expands the binomial moment over sets of
independent primes.

Fix any possible transcript with fewer than 14,000 positive primes.
Its positive answers fix one class modulo their product \(M<2^{420000}\).
For all other queried primes the transcript forbids \(\nu_p\le 2^{17}\)
residues. These constraints suffice to reproduce the transcript by
induction over the queries. Restricting to the positive class leaves
at least \(2^{6030000}\) consecutive indices t with \(w=w_0+Mt\).
At every remaining p, the forbidden set in t has the same size. Thus
\[
 \lambda=\sum_p\nu_p/p<12000,\quad \nu_p/p\le1/256,\quad
 W=\prod_p(1-\nu_p/p)>\exp(-12000\cdot256/255)>2^{-17400}.
\]

For any f coprime to all queried primes, and any one class modulo f,
the fraction in that class satisfying the negative answers is
\[
 \frac Wf+E,\qquad
 |E|< \frac{2^{-20880}}f + 2^{-4139999}.                         \tag{1}
\]
Indeed bracket the negative answers by inclusion-exclusion through
degrees 44,999 and 45,000. For uniform complete periods the gap is
at most \(\lambda^{45000}/(45000! f)<2^{-20880}/f\).
Each joint residue class has at most one endpoint error. The total
number counted is below \(2^{42\cdot45000+1}\) since
\(\sum\nu_p<2^{42}\). This gives the second error after division
by the interval length.

At \(f=1\), multiplying by the fraction in the positive class gives
the actual transcript probability within relative error \(2^{-3300}\)
of \(W/M\). This includes rounding \(L/M\) to count that class.
Summing this comparison over the good transcripts transfers the
previous tail bound to the actual interval. The exceptional reports
have total probability less than \(2^{-114}\). The argument compares
complete transcript probabilities and pays no factor for the number
of possible paths.

## A sieve after observing all the answers

Set \(z=2^{2000000}\) and take squarefree indices \(d\le z\) supported
on split primes \(Z<p\le z,\ p\nmid D\). For any chosen j on this
transcript, divisibility by d specifies \(2^{\omega(d)}\) classes
of t modulo d, since those primes divide neither M nor D.
Use the [Selberg upper weights](proth_diffusion_fareythin.md#selberg-upper-bound-in-both-boxes)
with \(g(p)=2/p,\ h(p)=2/(p-2)\), extended multiplicatively, and
\(G=\sum_d h(d)\). The weights satisfy
\[
 \rho_1=1,\quad|\rho_d|\le1,\qquad
 \sum_{d,e}\rho_d\rho_e g([d,e])=1/G.
\]
Here \([d,e]\) denotes least common multiple. At a proposal having
no prime divisor through z the square
\((\sum_{d\mid N_j}\rho_d)^2\) equals one. Elsewhere it is nonnegative.

Apply (1) to every root class for \(f=[d,e]\). The main term before
normalizing by the negative answers is \(W/G\). The sum of absolute
errors is at most
\[
 2^{-20880}(1+2\log z)^6+
 2^{-4139999}z^2(1+\log z)^2 < 2^{-3300} W .
\]
For the first term each prime in the least common multiple has three
placements into d and e and two roots. Thus the reciprocal sum is at
most \(\sum_{f\le z^2}6^{\omega(f)}/f\) over squarefree f, bounded by
the sixth power of the harmonic sum by assigning primes to six factors.
For the second term use \(2^{\omega([d,e])}\le\tau(d)\tau(e)\)
and \(\sum_{d\le z}\tau(d)\le z(1+\log z)\).

## Lower bound on G

Use the character \(\chi\) modulo eight equal to 1 at 1 and 7, to
\(-1\) at 3 and 5, and zero at even integers. Put
\(a(n)=\sum_{d\mid n}\chi(d)\ge0\). As in the
[harmonic sieve comparison](proth_diffusion_fareythin.md#a-lower-bound-for-the-sieve-denominator),
\[
 \sum_{n\le z}\frac{a(n)}n
       =\sum_{d\le z}\frac{\chi(d)}d H_{\lfloor z/d\rfloor}
       >\frac35\log z .
\]
For the last inequality use the first 64 d. The replay checks
\(\sum_{d\le64}\chi(d)/d>3/5+1/64\) and
\(\sum_{d\le64}\chi(d)\log(d)/d<-0.39\).
The harmonic approximation \(|H_{\lfloor x\rfloor}-\log x-\gamma|\le2/x\)
costs at most \(128/z\) there. The remaining tail is at least
\(-(1+\log z)/64\) by summation by parts, since the character
prefix sums have absolute value at most one.

At an allowed split prime, the entire positive-power mass is
\((1-1/p)^{-2}-1\le h(p)\). Group n by the product of its distinct
allowed primes. Extending all prime powers without a size limit
therefore bounds this harmonic sum by \(CG\). In C the prime two
costs a factor two. All inert primes together cost at most
\(\prod_{p>2}(1-p^{-2})^{-1}=\pi^2/8<5/4\). For omitted split primes
use \(-\log(1-1/p)\le1/(p-1)\). At most \(R/29\) primes above Z
can divide D, so
\[
 C\le (5/2)\exp(2(1.150391+R/(29Z)))<25.5.
\]

On every good report the conditional probability of a proposal
passing the larger screen is consequently below
\[
 \frac{25.5/((3/5)\log z)+2^{-3300}}{1-2^{-3300}}
 <0.00003066.
\]
The union bound over 13 proposals plus the exceptional probability
gives the stated ceiling. Even granting reports for free, this bound
would require at least 16,308 proposals for a 50% chance under these
sampling and information rules.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_bandodds.py
~~~
