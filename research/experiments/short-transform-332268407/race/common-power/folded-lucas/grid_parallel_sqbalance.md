# Which exponent residues help on the balanced grid?

Extending the [balanced strip](grid_parallel_sqprimitive.md) from
one to two million proved **424,249 more labels composite**. The
combined screen leaves **8,506,679** candidates of unknown primality.
A forecast from the exponents modulo 3, 5 and 7 gave its preferred
quarter **1.00155×** the average chance of surviving that extension.
A separate prime-selection experiment on smaller integers found
19 primes among 1,267 preferred labels against 24.89 expected.
[Offline replay](grid_parallel_sqbalance.py)

## A necessary test using three directions

Write \(a=2r+1,\ b=2v+1,\ I=3^a2^b,\ N=1+I^2\).
If \(d=\gcd(a,b)>1\), then d is odd and
\(1+(3^{a/d}2^{b/d})^2\) is a proper divisor. Every prime survives
this rejection. After trial division through one million it reduces
9,223,384 labels to 8,930,928. After two million it reduces
8,771,618 to 8,506,679. Assuming there is at least one prime, the
respective gains in prime share from this extra check are exactly
**1.03275×** and **1.03114×**, rounded.

Each remaining pair defines a direction \((a:b)\) modulo every
prime \(\ell\), represented by \(b/a\) or the vertical direction
when \(a=0\bmod\ell\). For a possible trial prime \(p=4h+1=1\bmod12\)
and any odd prime \(\ell\mid h\), put
\[
       C=3^{(p-1)/\ell}\bmod p,\qquad D=2^{(p-1)/\ell}\bmod p.
\]
If \(p\mid N\), then \(I^4=1\bmod p\) and \(C^aD^b=1\bmod p\).
If both powers equal one, every direction is allowed. Otherwise,
the homomorphism from the two-dimensional space over the field
of \(\ell\) elements onto the \(\ell\)-th roots of unity has
a one-dimensional kernel. Exactly one direction qualifies. To
determine it, check the vertical direction when \(D=1\), and
otherwise find the unique \(j<\ell\) with \(CD^j=1\).

The three directions modulo 3, 5 and 7 give 192 possible classes.
For 17,616 trial primes in the new strip, the necessary conditions
allow 35,963,585,710 of 157,327,227,648 possible label–prime pairs.
They rule out **77.14%** of the individual trial comparisons. The
native strip sieve already shares work across labels, so this
count alone gives no runtime estimate.

## Forecast before the new strikes

To model the missing information at p, let A and B be the exponents
representing 3 and 2 in a cyclic generator of the multiplicative
group modulo p. Only the powers C and D above are computed. The
exact hit condition is \(aA+bB=\pm h\bmod 4h\). The supplementary
laws give A even and \(B=h\bmod 2\). With independent uniform
values subject to these parities, \(aA+bB\) is uniform on the
parity-h coset because \(\gcd(a,b)=1\). Thus each primitive pair
has hit probability \(1/h\), regardless of its residue pattern.

Now condition on the two character values for each of
\(\ell=3,5,7\) dividing h. Write g for the product of those primes.
These values fix A and B modulo g. In this model \(aA+bB\)
is uniform in a class modulo \(2g\), by the same coprimality.
Both targets belong to that class when all directions qualify.
The conditional hit probability is then \(g/h\), and zero otherwise.
This uniformity is a modeling assumption about unobserved information
at a prime. Actual labels and their divisors are deterministic.

The replay predicts survival by multiplying the conditional survival
rates over the new primes. It computes these scores before opening
the masks. It ranks the classes by increasing forecast risk, then
uses their cumulative population midpoints to assign quarters.

| Forecast risk | Labels | Predicted exclusions | Actual exclusions | Survival vs average |
|---|---:|---:|---:|---:|
| Lowest | 2,206,392 | 101,261 | 101,547 | 1.001553× |
| Second | 2,256,437 | 105,631 | 104,229 | 1.001377× |
| Third | 2,201,822 | 104,185 | 106,897 | 0.998902× |
| Highest | 2,266,277 | 109,571 | 111,576 | 0.998184× |

The forecast gives 420,647 total exclusions against 424,249 observed.
Surviving an extra trial interval and actually being prime are
different outcomes.

## A bound that needs no prediction model

Suppose a rule selects an occupied class by any weighting, then
chooses uniformly inside it. Write m for the minimum occupied
population, n for the full survivor count and P for the number
of primes in that population. The chance of a prime is at most
\(P/m\), at most \(n/m\) times the uniform rate when \(P>0\).
This bound permits an oracle to choose the class with highest
actual prime rate. It applies to any coarser grouping as well.

| Features after the one-million trial and gcd screens | Occupied cells | Minimum population | Upper bound on lift |
|---|---:|---:|---:|
| Three joint directions | 135 | 35,002 | 255.16× |
| \(r,v\bmod30\) | 272 | 18,134 | 492.50× |
| \(r,v\bmod105\) | 6,480 | 692 | 12,906× |
| \(r,v\bmod143\) | 20,160 | 206 | 43,355× |
| \(r,v\bmod210\) | 12,960 | 308 | 28,997× |
| \(r,v\bmod420\) | 51,840 | 55 | 162,381× |

At two million, the 135 occupied direction classes have minimum
size 33,385 and the corresponding ceiling is 254.81×. The small
cells for modulus 420 illustrate a limitation of the bound.
Their true prime counts are unknown. A rule using more information
inside cells requires separate evaluation.

## Fresh prime outcomes at smaller heights

Use odd heights H from 101 through 531 and
\(1\le r\le\lfloor H/\log_2 3\rfloor\), with v chosen by the
original parity adjustment. Distinct heights have disjoint
half-open intervals \([H,H+2)\) for \(\log_2(3^r2^v)\).
The replay builds the integers, enforces \(d=1\), and checks
coprimality with the primorial through one million using a product
per height. FLINT rejects composites, and the [exact base-five
endpoint](grid_parallel_sqgenerate.md) verifies each positive.

Train on the 2,160 surviving labels at heights 101 through 299,
including 103 primes. For each value of each feature, use the
score \(\log((A+4)/(E+4))\) with A the number of training primes
in that value and E its expected prime count under uniform draws
within each height. Sum scores for r parity and the three separate
directions. In each new row choose the top quarter rounded down,
breaking ties by increasing r. The choice precedes evaluation of
the new prime labels.

At heights 301 through 531, 5,243 labels survived, including 103
primes. The 1,267 choices contained 19 primes. Matching the number
of choices independently within each row gives expectation 24.89
and hypergeometric reference standard deviation 4.31. The measured
ratio was 0.763×, a difference of −1.37 reference standard deviations.
This sample gives no evidence of useful enrichment.

The replay builds the original native screen and a temporary copy
with the trial and allocation bounds increased to two million.
It checks both SHA-256 digests, recomputes every surviving exponent
gcd, and directly checks eight fresh exclusions by substitution at
all 17,616 trial primes. The two-million mask SHA-256 is
~~~
2b536aef3e584eed3f25b2e89f634815485276c599d10d78e15bcfd1eef4605e
~~~

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqbalance.py
~~~
