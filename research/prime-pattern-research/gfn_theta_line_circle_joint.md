# Eight primitive norm conditions on a common 26-bit progression

## Protocol before the replay · December 21, 2026

Intersect the [primitive Gaussian support](gfn_theta_line_circle_occupied.md)
with the seven other [class-number-one forms](prime_norm_window_wheel_concurrent.md#positive-counts)
on the same integer. Work on the four 112-million-bit
panels with common shifts 43, 49, 52 and 55 million.
Try to prove fewer than six jointly occupied slots in
expectation and a cap of 50 outside probability .01
on 5,420,000 positions. Use no hypothesis on the
distribution of actual primes in the target progression
for either bound. Use Brun–Titchmarsh on nested conductor
ranges to bound the harmonic mass supported on primes
splitting in every field. Test a simplex of products
instead of equal boxes for the factorial moment.
Compare all orders 1 through 16 and replay the best
orders with exact rational bounds. Include dropping
the last form and a single split condition as controls.

Use primitive representations throughout, including
at nonsquarefree composites. Check the eight form
conditions independently by lattice enumeration and
trial division at small scale, with every slot a
quadratic residue in all eight characters. Check each
rank separately, one common-rank conjunction and the
failure of multiplying stream totals. Include a prime,
an inert square, a repeated split prime and a composite
whose prime factors all split. Test the joint radical
inequality on exact products, and try a counterexample
to treating the conditions as probabilistically
independent. Aim for one low-priority M4 CPU second,
no target arithmetic, GPU, cloud or fitting.

## One support containing every prime

Use the four [passing rows](gfn_theta_line_circle_output.md#which-rows-pass).
For each physical N require a primitive representation
in **every** one of the forms of discriminants
\[
              -4,-8,-7,-11,-19,-43,-67,-163 .
\]
They are \(x^2+y^2,\ x^2+2y^2\) and
\(x^2+xy+(1+q)y^2/4\) for the six odd q. All have
class number one by the [reduced-form check](prime_norm_window_wheel_concurrent.md#positive-counts).
An integer here has no ramified prime divisors. At an
inert divisor the norm forces both coordinates to be
zero modulo that prime. When all prime divisors split,
assign each prime power to one conjugate. The resulting
ideal has a generator and the generator is primitive.
There are \(2^{\omega(N)-1}\) primitive representations
up to units and conjugation in each passing form.
The exponent counts distinct prime divisors even on
squareful inputs.

Thus a joint hit is exactly an integer all of whose
prime divisors are one modulo eight and quadratic
residues at every listed odd q. The first two signs
give the condition at eight. For the others
\((-q/p)=(p/q)\) by reciprocity. Since the physical N
itself is one modulo eight and one modulo all six q,
**every prime passes**. Previously tested composites
and prior knowledge are not used. The comparison takes
zero prior exclusions. A nonprime may still pass.

Let \(U_8\) be the number of joint hits in a full
panel of \(n=5420000\) slots. In a surviving slot each
of the eight normalized primitive counts has the same
value. A paired count of all tuples could multiply the
number of records at a composite by an enormous factor.
Here we count a slot just once, and the target of every
test is the same slot.

## An unconditional bound on jointly split primes

Let \(B=\lfloor(w-128)/2\rfloor\) for a supply above
\(2^w\) starts. For primes \(Y<p\le2^B,\ Y=2^{26}\),
call those meeting every sign allowed, and the rest
bad. Bound the harmonic product C over allowed primes,
\(\prod(1-1/p)^{-1}\). Large conductors are unnecessary
near the bottom. Let \(Q_j\) be eight times the first
j odd q. These moduli for j equal to 4, 5, 6 are
below \(2^{19},2^{26},2^{33}\), respectively. Among
their reduced classes the first \(j+2\) signs leave
exactly fraction \(2^{-j-2}\) by CRT. Every allowed
prime lies in these classes.

For \(x=2^v\) let A(x) count allowed primes above Y
through x. The [Brun–Titchmarsh inequality](https://doi.org/10.1112/S0025579300004708)
gives
\[
          A(x)\le \frac{x}{2^{j+1}\log(x/Q_j)}
                  \quad (x>Q_j).
\]
Apply partial summation to this single counting function,
using j equal to 4 on \(26\le v\le33\), 5 through 40
and 6 above 40. The integral of \(A(x)/x^2\) has a
single final endpoint correction \(A(2^B)/2^B\).
Including the higher reciprocal powers costs at most
\(1/Y\) by telescoping. Hence
\[
 \log C\le\frac{\log2}{32}+\frac{\log2}{64}
       +\frac{\log((B-33)/7)}{128}
       +\frac1{128(B-33)\log2}+\frac1Y .
\]
For all four rows \((B-33)/7<2^{23}(17/16)\).
The log is below .157531 and \(C<1.171\) by rational
Taylor bounds. For seven forms retain j equal to five
above 33. This gives \(C<1.313\) by replacing the last
integral and endpoint with denominator 64 and using
\(B-26\) in place of \(B-33\). These bounds use no
prime-density assumption on N and no GRH.

### Recovering the whole simplex

Let \(G_b(x)\) be the harmonic sum over integers
through \(2^x\) supported on bad primes, including one.
For \(0\le x\le B\) unique factorization gives
\[
     G_b(x)\ge G(x)/C\ge\lambda_-x/C=\alpha x
\]
with the [rough harmonic bound](gfn_theta_line_hit_volume.md#harmonic-bounds).
For t distinct slots use the [joint large sieve](gfn_theta_line_circle_occupied.md#simultaneous-survival-of-several-slots)
with bad primes. Each prime forbids t distinct residues
of the start. Its squarefree-product denominator dominates
the reciprocal mass of **all ordered t-tuples** of
bad-supported integers with product at most \(2^B\).
Indeed grouping by the radical gives at most
\((1-1/p)^{-t}-1\le t/(p-t)\) per prime, even if the
size limits are removed after grouping.

Call the corresponding tuple mass up to \(2^x\) \(M_t(x)\).
It exceeds or equals \((\alpha x)^t/t!\). The case
\(t=1\) is the bound above. For the induction use
\[
 M_t(x)=\int_{[0,x]}M_{t-1}(x-y)\,dG_b(y).
\]
Replace the integrand by the inductive lower bound,
a decreasing function of y. Partial summation, including
the atom at zero, allows replacing \(G_b(y)\) by
\(\alpha y\). The integral of the power gives the next
factorial. Requiring each component individually below
\(2^{B/t}\) instead gives only \((\alpha B/t)^t\).
The same reasoning can be used for noninteger \(B/t\).

The resulting finite-start bounds, with \(L=1+2^{-128}\),
are
\[
 \mathbb E U_8\le Ln/(\alpha B),\qquad
 \Pr(U_8>m)\le
 \frac{L\binom nt t!}{(\alpha B)^t\binom{m+1}t}.
\]
They allow any dependence of the slot labels. A superset
screen testing only the bad primes up to \(2^B\) obeys
the same bounds. Even this finite prime range is far
beyond literal traversal.

## Results and acquisition cost

The [checker](gfn_theta_line_circle_joint.py) evaluates all
orders 1 through 16. The cap is the smallest m certified
by the chosen comparison at .01 overflow. For all four
eight-form rows order five attains the displayed cap,
and order six independently suffices. The latter was
also checked by separate arithmetic. Probability entries
round upward for order five.

| Common shift | One-form mean upper | Seven-form mean upper | Eight-form mean upper | Equal-box cap | Full-product cap | Overflow upper |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 43M | 6,692.54 | 5.379 | 4.797 | 62 | 33 | .009125 |
| 49M | 7,045.41 | 5.960 | 5.316 | 68 | 36 | .009733 |
| 52M | 6,951.72 | 5.803 | 5.175 | 66 | 35 | .009845 |
| 55M | 7,045.03 | 5.960 | 5.315 | 68 | 36 | .009728 |

The one-form column comes from the [earlier comparison](gfn_theta_line_circle_occupied.md#simultaneous-survival-of-several-slots).
These upper bounds are not measured frequencies. Seven
forms gave caps 37, 40, 39 and 40. On the 43M row a
uniform draw over the set of distinct joint hits across
all starts, if nonempty and containing a prime, has a
prime fraction at least \(5420000/4.79654>1129900\)
times that of the whole population. If the actual mean
prime count per start is at least the assumed .99 rate
times n, that conditional fraction is above 15.52%.
Both computations require counting each occupied
start and slot once. Uniformly sampling tuples or first
drawing a start and then choosing a survivor would
change the weights. There is no sampler at these costs.

### Testing each index produced

Suppose a routine reports all occupied indices at the
random start and signals overflow. Abort above m.
Under the [same all-slot prime model and debits](gfn_theta_line_circle_occupied.md#conditional-test-budget),
the probability floors are .514617046256 / .511058472770
nominal / .99 before any additional extraction failures.
The .01 debit covers the entire overflow event, with
no independence from primality. Test all m if needed
and independently replay a winner. The generic scenario
charges 7,390,834.534344016 seconds per full test,
plus 75 days per campaign for generation, interrupts,
incidents, retries and delivery. Add extraction, checks,
and any excess over those allowances.

| Common shift | Tests at cap | T4-years for tests, replay and reserve | Seconds per hit for a preliminary decision if setup is free |
| ---: | ---: | ---: | ---: |
| 43M | 33 | 8.168187 | 311,997.907 |
| 49M | 36 | 8.870791 | 285,998.081 |
| 52M | 35 | 8.636590 | 294,169.455 |
| 55M | 36 | 8.870791 | 285,998.081 |

Against the same-family nominal direct quota of
1,183,752.515 modeled T4-years for the 50% threshold,
the 43M **test, replay and reserve component** is
144,922× smaller, a 99.99930% reduction. This comparison
assumes a complete, timely index at no cost. The cost
of obtaining the joint support is unknown. The last
column instead permits a preliminary decision at each
occupied slot and one full proof plus replay in a year.
At 43M this would require
\[
       S+33T\le10295930.931\ {\rm seconds}
\]
for total excess setup and extraction S and per-slot
decision T. One option is an exact primitive parity in
one field on the retained indices. If instead two
full proof attempts and one replay are allowed,
2,905,096.396 seconds remain and a ranking rule must
demonstrate sufficient recall in its first two positions.
No evidence for that recall is assumed here.

### Small tests and negative controls

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_circle_joint.py
~~~

The first completely split primes detected were 2,753
and 6,689. The lattice calculation used
\((2x+by)^2=4N-|\Delta|y^2\) with b zero or one,
checking both signs, parity, gcd and the unit count.
For the first prime, its square and the product of the
two primes the eight normalized primitive multiplicities
were uniformly 1, 1 and 2. A prime square can alias the
prime bit in these controls. The full progression
excludes proper powers. The square of each selected
non-splitting prime times 2,753 satisfied all the
characters and failed the joint primitive test.

Across the 35 inputs there were 16 joint hits and the
individual totals were 27, 24, 22, 27, 23, 27, 26 and
23. The product of marginal fractions missed the joint
fraction. The negative controls alone had a hit in
every separate list but none at a common rank. All
280 primitive counts matched the prime-factor rule.
All products at cuts 43, 112, 216 and 625 through order
four satisfied the radical majorants, including repeated
factors. The four final supports had 12, 30, 57 and
167 products in 12, 29, 54 and 159 radical classes.

One M4 thread used .12 CPU / .14 elapsed seconds, peak
20,725,760 bytes. The independent prime-researcher
derivation checked the character classes, integrated
bound, simplex induction and the order-six caps.
No GPU, cloud or physical labels. Credit 0% and 1.0000×
to this route against the [same-valuation campaign](gfn_wave_dispatch.md#repricing-on-the-same-valuations).
Next test whether queries for a common rank can use
a single weighted coefficient without creating the
Cartesian product of the eight lists.
