# One certified grid step at each of eleven scales

A single known prime divisor q of \(n-1\) suffices if \(q^3>n\).
We can generate q with the same grid rule at about one third the
bit length. Its output is biased, since the rule chooses among marks
and retries failures. A bound on the probability of each possible
output controls that bias through all eleven scales.

Given **exact** aggregate evaluations, one top-level trial including
the generation of its step has success probability above **50.402049%**.
The expected total for the order tests is below **672 million modular
squarings**. Checking one additional mark before each intermediate
order test lowers the upper bound to **525 million**. Each includes
retries and counts smaller modular squarings at full weight. The
[earlier product tree](grid_circle_certified.md) had a bound of
2,236,628,523 squarings for a single final witness. These figures
compare bounds for the certificates. The cost of computing the
aggregate answers still governs feasibility.

[Numerical bounds and batch replay](grid_circle_recursive.py) ·
[Two 1,695-digit primes and witnesses](grid_circle_recursive.json) ·
[A smaller top batch using 255 strips](grid_circle_wheel.md)

## Generate a prime step

Write \(N_0=332192810\) and \(N_{j+1}=\lfloor N_j/3\rfloor+1\).
At level j the interval is \([X,2X)\) for \(X=2^{N_j}\).
The base case \(N_{11}=1876\) draws independent uniform odd integers
in its interval until one passes a rigorous primality test. The result
is uniform on the primes there. As in the
[prime pool bound](grid_circle_vaughan.md), summing the explicit
modulus-120 estimate over the 32 reduced classes gives more than
\(0.99X/\log(2X)>2^{-12}X\) primes. Thus the mean number of odd
draws is below 660. A preliminary screen may reject known composites
before the proof. Base-case certification is costed separately.

For \(0\le j\le10\), obtain q by recursively generating a prime at
level \(j+1\). Write \(D=2^{N_{j+1}}\), so \(D\le q<2D<X^{0.35}\)
and \(q^3\ge 2X\). Choose the grid parameters as follows.

| Level | Fixed modulus m | Residue c | Group size C |
|---|---:|---:|---:|
| 0 | 38,798,760 | 277,238,417 | \(11\cdot 2^{17}\) |
| 1 through 10 | 120 | 17 | \(\lfloor N_j/128\rfloor\) |

Use the [certified grid construction](grid_circle_certified.md#placing-the-grid)
with \(S=mq,\ L=31C\). In brief, \(n_0\) is the first label at least X
that is c modulo m and 1 modulo q. With \(W=\prod_{p\le L}p\) over primes,
put \(M=1+W\lfloor(\lfloor X/S\rfloor-1)/W\rfloor\). Take A and B
independently uniform modulo M, and read
\[
                   n_i=n_0+S((A+iB)\bmod M),\qquad 0\le i<L.
\]
All nonzero index differences are units modulo M. The pairs of
positions are independent at a fixed q. At each scale
\[
  S(W+1)<2^{-512}X,\quad
  0\le X-SM<S(W+1),\quad
  \sqrt{2X}/M<2^{-510},\quad 16C<2^{26}-1 .
\]
For the first and third inequalities use \(S<2mD\),
\(\log_2 W<2L+\lceil\log_2 L\rceil\) and the exponents in the table
below. In particular \(1/M<2S/X\).

Perform the [two adaptive reads](grid_circle_cyclic.md#two-answers)
on the circle marks. If the result gives an address, try to certify
its label n. For \(k=(n-1)/q\), use an independent uniform
\(a\in[1,n-1]\) and \(r=a^k\bmod n\). Check
\[
           r^q=1\bmod n,\qquad \gcd(r-1,n)=1 .
\]
These conditions force every prime divisor of n to be 1 modulo q.
Apply the [cubic discriminant check](grid_circle_certified.md#an-order-test-from-the-spacing)
to eliminate the remaining composite case. For a prime the chance of
witness failure is exactly \(1/q\). The two powers together require
at most \(\lfloor\log_2 k\rfloor+\lfloor\log_2 q\rfloor\le N_j\)
squarings by binary powering. Each returned prime can carry the
certificates of its smaller steps down to the base case.

At levels 1 through 10, a **block** draws q once and tries up to
64 times with that q, stopping on the first verified prime. Every
attempt uses fresh randomness, including the grid, decoder and witness.
After 64 failures generate a fresh independent q and begin a new
block. This avoids the possibility of indefinite retries with a
poorly distributed step. At level 0 use just one q and one attempt.

## Bound the bias of a recursively chosen q

At level j assume that each prime q from level \(j+1\) has probability
at most \(2^a/D\), with \(a=12+44(10-j)\). The base case supplies
\(a=12\) at \(j=10\). The induction from one level to the next is
completed below.

Use the discrepancy
\[
 E_m(q)=\frac1X\max_{(b,mq)=1}\sup_{0\le Y\le3X}
 |\varphi(mq)\theta(Y;mq,b)-\varphi(m)\theta(Y;m,b)|.
\]
Since q is prime, every nonprincipal character modulo q is primitive,
and all possible q lie in a **single** dyadic scale \([D,2D)\). In the
[character estimate (1)](grid_circle_vaughan.md#a-maximal-estimate-on-one-scale)
weight that scale by \(2^a/D\). The elementary short-sum bound grows
by at most \(2^{19}\) for the top fixed modulus and uses its original
constant for m equal to 120. Let \(u=19\) at level 0 and \(u=0\)
elsewhere, and \(\ell=2+\log(4X)\). The result is
\[
 \begin{aligned}
 \mathbb E E_m(q)
 &\le 2^a\varphi(m)2^{12+u}\ell^6
  \left(D^2 X^{-5/6}+D^{-1}+X^{-1/24}+D X^{-1/2}\right) \\
 &\quad +\varphi(m) X^{-0.65}\log X .
 \end{aligned}
\]
The last term bounds the contribution of the prime q itself. The
derivation requires only the stated upper bound on individual
probabilities. No uniformity within the possible outputs is needed.

Each term in parentheses is at most \(X^{-1/24}\).
Write \(h=\lceil\log_2\ell\rceil\). The base-two log of the first
line is bounded by \(a+\lceil\log_2\varphi(m)\rceil+12+u+6h+2-N_j/24\).
The last column rounds this bound up. The correction term is below
\(2^{-3000}\) at every level.

| j | \(N_j\) | \(N_{j+1}\) | a | h | Log bound |
|---:|---:|---:|---:|---:|---:|
| 0 | 332,192,810 | 110,730,937 | 452 | 28 | −13,840,691 |
| 1 | 110,730,937 | 36,910,313 | 408 | 27 | −4,613,200 |
| 2 | 36,910,313 | 12,303,438 | 364 | 25 | −1,537,396 |
| 3 | 12,303,438 | 4,101,147 | 320 | 24 | −512,160 |
| 4 | 4,101,147 | 1,367,050 | 276 | 22 | −170,454 |
| 5 | 1,367,050 | 455,684 | 232 | 20 | −56,589 |
| 6 | 455,684 | 151,895 | 188 | 19 | −18,665 |
| 7 | 151,895 | 50,632 | 144 | 17 | −6,063 |
| 8 | 50,632 | 16,878 | 100 | 16 | −1,894 |
| 9 | 16,878 | 5,627 | 56 | 14 | −544 |
| 10 | 5,627 | 1,876 | 12 | 12 | −131 |

Markov's inequality gives \(E_m(q)\le 2^{-96}\) except with
probability at most \(2^{-32}\) at the intermediate levels. At the
top the corresponding bounds are \(2^{-164}\) and \(2^{-60}\).
Call a q satisfying its discrepancy bound good.

## Success, retries and the output distribution

For a good intermediate q, repeat the
[marginal estimates](grid_circle_certified.md#marginal-probabilities)
with the smaller cutoff \(R=2^{32}\) and the modulus-120 constant
\(1/840\). Let \(w=(N_j-65)\log 2,\ v=(N_j+1)\log 2\). The
relative error from both discrepancy terms is at most
\(2\cdot2^{-96}R^2X/(SM)<2^{-30}\). Thus put
\[
 \begin{aligned}
 \delta &= 3.01\cdot32/(840w)+2^{-30},\\
 a_0 &= (120/32)(1-\delta)/v,\qquad
 b_0 = (120/32)(1+\delta)(1+2^{-490})/w,\\
 f &= b_0\left(\frac{\pi^2}{6}\cdot\frac34\cdot\frac89\cdot\frac{24}{25}-1\right)
      +2^{-32}+2^{-510}.
 \end{aligned}
\]
All endpoint logs exceed \(\log(8\cdot10^9)\).
Since \(q\ge2^{1876}\), the factor \(1+2^{-490}\) bounds
\(q/\varphi(q)\). The [isolation inequality](grid_circle_cyclic.md#why-the-two-reads-suffice)
bounds the success probability in each attempt at this q from below by
\[
 (1-1/D)\frac{3La_0-L(L-1+2(C-1))b_0(b_0+f)}4 > 0.49 .
\]
Across the ten parameter sets the smallest lower bound exceeds
0.49097 at \(N_{10}=5627\) and the largest \(Lf\) is below 0.076.
At the top the original marginal bounds apply unchanged, with
\(1-1/D\) for witness success. Including the probability of a bad q
gives the lower bound **0.50402049** for the one top attempt.

An intermediate block therefore fails with probability less than
\(\epsilon=2^{-31}\), since \(2^{-32}+0.51^{64}<\epsilon\).
Repeated blocks terminate almost surely. For any particular output
n, the step q must divide \(n-1\). At most two primes in \([D,2D)\)
can do so because \(D^3\ge 2X\). Given such a q, in 64 attempts the
chance of seeing n anywhere on the grids is at most \(64L/M\).
A union bound on the two possible q and the geometric sum over
blocks give
\[
 \Pr(\text{output }n)
 \le \frac{2\cdot 2^a}{D}\frac{64L\cdot4mD}{X(1-\epsilon)}
 < \frac{2^{a+44}}{X}.
\]
Here \(m=120\), \(L<2^{25}\), and \(1/M<2mq/X<4mD/X\) holds even
for a bad q. This proves the next input bound and completes the
induction.

## Total cost including regeneration

Per successful intermediate generation the mean number of attempts
is bounded by
\[
 \frac{1/0.49+64\cdot 2^{-32}}{1-\epsilon}<2.041 .
\]
Each block uses one freshly certified child. The expected number of
invocations at any one lower level, counting all regenerated subtrees,
is at most \((1-\epsilon)^{-10}\) per top trial. Fresh randomness in
each invocation means that whether it is started is independent of
its own future cost. Thus the mean number of aggregate answers needed
for two reads per attempt is below \(2(1+10\cdot2.041(1-\epsilon)^{-10})<42.83\).
The expected number of squarings in the order checks is at most
\[
 N_0+(1-\epsilon)^{-10}\cdot2.041
       \sum_{j=1}^{10}N_j < 671189852,\qquad
 \sum_{j=1}^{10}N_j=166093601 .
\]
Generating the witnesses of a successful chain without retries costs
at most \(N_0+\sum_{j=1}^{10}N_j=498286411\) squarings.
Store r in each certificate. The verifier needs only \(r^q\),
the gcd and the discriminant test at each link. This reduces replay
to at most \(\sum_{j=1}^{11}N_j=166095477\) squarings apart from
the 1,877-bit base proof.

If single-position mark queries are available cheaply, ask for the
decoded mark before each intermediate order test and skip zero marks.
All prime returns survive. Per intermediate generation exactly one
witness succeeds. Additional attempts on prime labels average at most
\(2.041\cdot 2^{-1876}\) because only failed witnesses contribute.
On good q, a composite witness attempt requires at least one composite
mark, with probability at most \(Lf<0.076\) on each fresh grid.
On bad q, charge all 64 possible attempts. This gives at most
\[
 1+2.041(2^{-1876}+0.076)
      +64\cdot 2^{-32}/(1-\epsilon)<1.156
\]
order tests per intermediate generation in expectation. Replacing
2.041 by 1.156 in the squaring bound gives fewer than **524,197,014**
squarings, at the expense of fewer than 20.42 extra single-position
queries in expectation.

All work estimates above exclude evaluation of the marks themselves,
sampling overhead, ordinary modular multiplications, gcds and the
base proofs. They do not establish a wall time at prize size.

## First full recursive grid

The seeded control used the exact level-10 parameters. Python's
Random generator seeded with 277238417 generated odd integers
\(2^{1876}+2u+1\) using 1,875-bit draws u. FLINT verified draw 89
as a 566-digit prime. Call it q. The next two uniform draws modulo
M supplied A and B. The wheel through 1,333 has 1,879 bits, while
M has 3,744. All 1,333 labels are distinct and 5,628 bits long.

This trial used **exact prime flags** in the decoder. The calculation
obtained them by checking each candidate. The gcd against the product
of all primes through 65,536 excluded 1,056 candidates. Of 277
remaining numbers, 275 failed the base-2 Fermat congruence. For the
last two the same calculation gave \(r=2^{(n-1)/q}\bmod n\),
\(r^q=1\bmod n\) and \(\gcd(r-1,n)=1\). Both passed the cubic
discriminant check. The saved residues permitted an independent
replay using Python integer powers and a second FLINT proof of q.
This confirmed the primes at indices **406 and 854**.

Their groups are 10 and 20. The first answer was 30, the selector
was 16 and the second field word was 20,807,550. It decoded index
**854**. The 1,695 decimal digits of that prime have SHA-256
**45dad9e2d70d440d729e4028f780f73d0e7706fb57eb42ea66c95e0c09aa8e76**
with no newline. A certificate verifier can accept either result even
without reproducing the random choices.

The low-priority replay took 7.22 CPU seconds to obtain the child
prime, 0.093 seconds to screen and 5.03 seconds for the 277 modular
power tests. These timings illustrate the cost of direct classification
at the smallest nontrivial level. They exclude independent replay.
The circle marks may include extra composites. The two recorded words
describe the prime flags only.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_circle_recursive.py
~~~
