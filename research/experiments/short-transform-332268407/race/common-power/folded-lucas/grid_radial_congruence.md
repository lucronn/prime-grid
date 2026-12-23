# How much can polynomial congruences tell us about the walk?

On the [62-row walk](grid_radial_walk.md), an integer polynomial in
all 62 multipliers tested modulo one candidate reduces to divisibility
of **one fixed integer**. A zero integer makes the equality automatic.
For every other case below, adding up to \(2^{80}\) adaptive equality
tests increases the prime-selection upper bound by **less than
\(2^{-150}\)** before unit conditioning.

This allows the fixed integer to have as many as \(2^{1000000}\)
bits. For example, a fixed base below \(2^{2^{29}}\) raised to a
fixed product of 1,953 of the 512-bit factors of q fits the bound.
Testing its equality to one at any candidate gives negligible additional
information. A base with an exponent depending on the full multiplier,
as in the [actual signed detector](grid_radial_subset.md), needs a
different argument. [Interval arithmetic and controls](grid_radial_congruence.py)

## The observation model

Use either of these existing models, each with fixed walk moves, the
original saved screen and a uniformly sampled common start before its
value is supplied.

* The [walk budget](grid_radial_walk_budget.md) allows adaptive raw
  congruence data of combined period at most \(2^{150000000}\).
* The [auxiliary-field bound](grid_radial_lift_bound.md) gives all
  row remainders through \(10^8\), complete prime valuations through
  \(2^{128}\) and up to \(2^{80}\) further divisibility questions.

Add the following queries on either model's simulated all-composite
path. Choose a row i, a scale a and an integer polynomial F from the
selector's available information, including earlier answers, and ask
\[
          F(k_1,\ldots,k_{62})=0\bmod n,\qquad n=1+mk_i,\quad m=2qa .
\]
Differences of expressions, products, determinants and arithmetic
circuits using addition, subtraction and multiplication all qualify.
Other labels can be expanded as affine polynomials in their respective
multipliers. The observation is the equality bit. Arbitrary intermediate
residues, small gcd values and extra hidden inputs are outside the model.

## Specializing at one row

On each wrap interval, all \(\Delta_j=k_j-k_i\) are fixed. In the
candidate ring m is a unit and \(k_j=\Delta_j-1/m\bmod n\).
For total degree at most d define
\[
 R=m^d F\big(\Delta_1-1/m,\ldots,\Delta_{62}-1/m\big)\in\mathbb Z .
\]
Then \(m^d F(k_1,\ldots,k_{62})=R\bmod n\), giving
\(\gcd(F(k_1,\ldots,k_{62}),n)=\gcd(R,n)\).
Require \(R=0\) or \(\log_2 |R|<2^{1000000}\) on every permitted
query. The generalization of the [polynomial identity check](grid_seven_record.md)
here uses the nonzero value as well as the zero case.

Simulate a yes exactly when \(R=0\). The simulation can use unlimited
computations on the known data. Fix the selector's randomness and its
resulting observation record. Any first different answer to these
queries on the real path requires \(n\mid R\) for a fixed nonzero R
on that list. The previous estimates already charge a first prime
proposal, short wrap interval, and any exceptional observations in
their respective models.

Before the optional negative divisibility answers the record gives a
uniform consecutive parameter t of length \(L\ge2^{71339830}\).
The label is \(n=c+St\) where \(S=mT,\ T\le2^{150000000}\).
This includes queries at a position known to be composite. Set
\(g=\gcd(c,S)\). Then \(n'=n/g\) is a reduced progression, with
\[
 n'\ge n/S>2^{332192810-110852886-36-150000000}>2^{70000000}.
\]
Thus \(n\mid R\) requires \(n'\mid R\). The same argument below
bounds the event \(\gcd(n,R)>g\,2^{70000000}\), since
\(\gcd(n,R)\le g\gcd(n',R)\).

## Cost of conditioning on the other rows

Put \(s=70000000,\ h=1001024,\ B=2^h\). For every \(f\le2^{s+h}\)
the conditional probability of **one prescribed residue of t modulo f**
is at most \(32/f\). For a raw congruence record the endpoint bound
\(1/f+1/L\) suffices.

In the valuation model use [the no-hit calculation](grid_radial_lift_bound.md#counting-the-negative-answers).
For \(p>10^8\) at most \(\nu_p\le62\) classes are forbidden and the
density product \(J=\prod_p(1-\nu_p/p)>2^{-289}\).
A class at f conflicting with one of these restrictions is impossible.
Otherwise inclusion-exclusion through degrees 1023 and 1024 gives the
probability before normalization as
\[
 \frac Jf\prod_{p\mid f}(1-\nu_p/p)^{-1}+E_f,\qquad
 |E_f|\le \frac{100^{1024}}{1024!\,f}+\frac{2^{1+134\cdot1024}}L .
\]
This formula also holds for nonsquarefree f. The one specified class
fixes its residue at every prime dividing f. All remaining restrictions
are coprime to the full f. For the stated range,
\(f|E_f|<2^{-1500}J\). The product is at most
\[
 \exp\!\left(\frac{124(s+h)}{26\cdot10^8}\right)<30
\]
since each relevant prime uses over 26 bits of f. Dividing by
\(J+E_1\) gives the claimed \(32/f\). For any modulus p, including
\(p>2^{s+h}\), the weaker bound \(2^{290}(1/p+1/L)\) follows by
discarding restrictions in the numerator only.

## A nonzero constant almost never contains a whole label

The reduced progression \(n'\) can vanish in at most one class
modulo any f. Large prime factors \(p>B\) of R therefore give a
total hit probability at most
\[
 2^{1000000+290}(1/B+1/L)<2^{-733}.
\]
If all prime factors of \(\gcd(n',R)\) are at most B and this gcd
exceeds \(2^s\), multiply its prime factors with multiplicity up to the
first crossing. This gives a divisor \(2^s<f\le2^{s+h}\) of \(n'\)
supported on primes at most B. With \(\alpha=5/h\), the total
probability is at most
\[
       32\,2^{-\alpha s}\prod_{p\le B}(1-p^{-1+\alpha})^{-1}.
\]

To bound the logarithm of this product, terms of power two and above
contribute at most
\(\sum_{j\ge2}j^{-3/2}/(2(1-2^{-3/4}))<3\), since
\(\alpha<1/4\). Convexity in \(\log p\) gives
\(p^\alpha-1\le31\log p/\log B\). Also
\(\sum_{p\le B}(\log p)/p\le2\log B\) by
\(\prod p^{\lfloor B/p\rfloor}\mid B!\) and
\(\lfloor B/p\rfloor\ge B/(2p)\). Writing
\(U(B)=\prod_{p\le B}p/(p-1)\), the first powers contribute at most
\(\log U(B)+62\). Thus the bound is at most
\[
 32\,2^{-\alpha s} U(B)e^{65} < 2^{-230.62}
\]
using the explicit upper estimate on \(U(B)\).
[Dusart, Theorem 6.12](https://arxiv.org/pdf/1002.0442#page=11)

The union bound over the simulated list gives total additional loss
below \(2^{-150}\). The earlier proposal minima apply at the displayed
precision over a fresh common start. The actual completed draw is one
realization.

## Comparing powers in auxiliary fields

For a supplied field, nonzero bases and exponents affine in the row
multipliers, an equality between two powers reduces on the wrap
interval to
\[
                 \xi^{k_i}=\eta
\]
for known group elements. Equal bases with identical exponent
coefficients give a constant comparison. In general a consistent
comparison selects one residue of \(k_i\) modulo the order of \(\xi\).
When the joint period fits the raw congruence budget, that budget
already allows these comparisons. The valuation model covers tests
for divisibility, including the same-row sign queries.

Arbitrary shifted equality queries can reveal full remainders. Take
two different rows with known \(\Delta=k_j-k_i\ne0\). For any prime
\(p\nmid\Delta\) choose a field element b of order p. Existence follows
by taking any prime divisor of \(2^p-1\) for the field characteristic
and using b equal to two. Then
\[
 b^{(e+1)k_i}=b^{e k_j}\quad\Longleftrightarrow\quad
                        k_i=e\Delta\bmod p .
\]
Running e from zero to \(p-1\) gives exactly one match. This explains
why unrestricted shifted equalities need a different information budget.

Indeed for \(x=2^{29}\) the product of the primes through x exceeds
\(2^{536198923}\). The central binomial coefficient
is at least \(2^x/(x+1)\) and divides \(\operatorname{lcm}(1,\ldots,x)\)
by the factorial valuation formula. Prime powers beyond the first
contribute at most \(\sqrt x\log_2 x\) extra bits to the lcm.
Both \(|\Delta|\) and \(k_i\) are less than \(2^{221339933}\).
Even removing the primes dividing \(\Delta\) leaves a product larger
than \(k_i\). The remainders determine the entire multiplier by CRT
using fewer than \(x^2=2^{58}\) equality questions. This is an
information example with arbitrary supplied fields. The original
grid already gives the full multiplier once its start is supplied.

## Controls

The replay verified 14,400 polynomial specializations and an equal
number of identities, including 1,200 cases with a nonreduced
progression. One nonzero specialization vanished modulo the toy
label. A separate check compared 566 residue classes with exact counts
under forbidden congruences, including 273 conflicts. Finally 288
field comparisons in four fields gave the predicted constants and
shifted classes and recovered four toy multipliers modulo 5,005.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_radial_congruence.py
~~~
