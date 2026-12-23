# Adaptive rational centers after first strikes on the whole grid

On one [cubic grid](prime_norm_window_sampler_cubic.md),
grant every [first-strike observation](prime_norm_window_sampler_transcript.md)
and adaptive affine phase words on all 9,830,100 slots.
With a combined charge of **25,060,000 bits** as defined
below, the probability that three choices include a prime
is below **.466979**. The result is unconditional. It permits
deliberate choices of the slopes, offsets and rational centers
after viewing the screening results. It grants free inference
and verification.

## Covered probes

Write \(a=a_0\) for the one hidden starting coefficient in
\([0,U)\), \(U=2^{219000000}-3\). Reveal the other seven
coefficients, the wrap decisions, 9,000 fixed high and low
bits, all residues through TF25 above the base wheel and the
first striking prime on each remaining slot through TF32.
Within a wrap interval every slot is \(n_s=A_s+ma\).
Allow any finite batch of outputs
\[
             \left\lfloor 2^{64}\{\alpha_j a+\beta_j\}\right\rfloor .
\]
The index \(j\) ranges over all requested words, including the
slots. For a phase on \(n_s\) multiply the proposed slope by
\(m\) and include the known translation in \(\beta_j\).
Any independent coins and training can be fixed in advance.
Follow the all-failure branch for binary proof feedback.

The equality constraints in the record specify one progression
of step \(u=2^bD\). Here \(b\) counts the low bits, and \(D\)
is the product of the TF25 primes above the wheel and the
subsequent primes causing a first strike. Other primes above
TF25 have forbidden residues specified by the record.

At each batch, within the current integer interval of length
\(J\) and progression step \(u\), write
\[
 \alpha_j=A_j'/Q+\epsilon_j,\qquad
 q=Q/\gcd(Q,u),\qquad
 W=1+\sum_j\left\lceil 2^{64}J|\epsilon_j|\right\rceil .
\]
Here \(A_j'\) and \(Q>0\) are integers. Use a common denominator
within the batch. Grant \(a\bmod Q\) as well. Split each
compatible class into intervals of constant answers. At fixed
residue the rational term is constant modulo one, and the
unwrapped floor of the remaining affine term is monotone.
Between consecutive integers it changes at most the total
difference of the endpoint floors in all, which is bounded by
the indicated ceiling. Thus each class uses at most \(W\)
intervals, even with ties and negative drift. The new step is
\(uq\). Allow the next center, denominator, shifts and slopes
to depend on all earlier replies.

A sufficient charge is the maximum along any path of
\(\sum\log_2(qW)\). The proof below gives a discount for
previous misses. The bound applies to the full decision tree
on the equality progressions. Inconsistent branches can stop
when the budget is reached. The phase responses carry only
the information specified above.

* **Exact rational slopes.** There is no interval charge.
  The denominator charge telescopes to the logarithm of the
  combined least common multiple after removing the factors
  already in the initial step. Any finite number of adaptive
  probes sharing denominators dividing a single
  \(Q\le2^{25060000}\) fits. Even 391,562 separate 64-bit
  denominators fit without overlap.
* **One batch.** Suppose \(J|\epsilon_j|\le1\) for each
  effective slope. A joint batch of 1,300,000 directions
  across the entire grid costs less than 108 interval bits.
  This holds whether the batch was committed before TF32 or
  chosen from its reports. Centers and offsets must be fixed
  before the answers in that batch.
* **Successive batches.** One new full-grid direction at
  the same drift costs at most 88 interval bits. Thus 284,772
  adaptive directions fit when all center denominators already
  divide the initial step. A smaller current interval can
  accommodate proportionally larger displacement. Every new
  denominator and cut is charged on that branch.

These ceilings concern the probability of a prime in a list
of three. Larger intermediate lists have a different bound.

## Cancellation of the previous misses

Use the [first-strike notation and upper square](prime_norm_window_sampler_transcript.md).
At a missed prime \(p\) let \(\nu_p\) be the number of residues
striking at least one still-live slot and put \(r_p=\nu_p/p\).
For a fixed record let
\[
 w=D^{-1}\prod_{\rm missed}(1-r_p),\qquad
 E=\sum_{\rm missed}r_p\log_2 p .
\]
The auxiliary probabilities \(w\) sum to one in each
wrap and window cell.

At one refinement, take \(P\) to be the remaining missed
primes dividing \(q\). Write
\[
        \rho=\prod_{p\in P}(1-r_p),\qquad
        d=\sum_{p\in P} r_p\log_2 p .
\]
Exactly \(q\rho\) refined classes are compatible by CRT.
On each, the primes in \(P\) have already been enforced
and drop out of the missed-prime square. Its reciprocal
normalization increases by at most \(1/\rho\) relative to
the corresponding full-product bound.

For an interval use its length divided by the progression
step, denoted \(\ell=J/u\). The actual count is at most
\(\ell+1\). In each compatible class the new interval lengths
sum to \(\ell/q\) in the new units. Consequently
\[
       \sum_{\rm children}\ell_{\rm child}/\rho=\ell,\qquad
       \sum_{\rm children}1/\rho\le qW .
\]
One may keep empty lattice intervals in this calculation.
The equalities apply separately at every adaptive node.
The first identity cancels the entire inflation on the
main term.

For a leaf write \(\rho_*\) for the product of the class
fractions along its path and \(d_*\) for the sum of the
removed costs. With \(h>0\) use the square at log level
\(L=\lceil E-d_*+h\rceil\). Its squared norm \(G_e\)
satisfies
\[
      \frac1{G_e}\le\frac{D w}{\rho_* g}.
\]
Here \(g\) is a lower bound on the probability that a sum
of independent \(\log_2p\) contributions, each present with
probability \(r_p\) on the remaining primes, is at most
its mean plus \(h\). This is exactly the product truncation
argument of the original square. For the endpoint use
\(2^{2L}\le2^{2(E+h+1)}2^{-2d_*}\). Repeated use of the
second child bound gives
\[
 \sum_{\rm leaves}2^{-2d_*}/\rho_* \le 2^B,\qquad
 B=\max_{\rm paths}\sum_{\rm batches}
                \big(\log_2(qW)-2d\big).                         \tag{1}
\]
Thus the discount is valid even with adaptive choices.
Each discounted prime satisfies \(2r_p\le2\cdot9830100/2^{25}<1\).
The charge still covers the logarithm of the product of all
new prime divisors above \(2^{32}\) in the final step.

## A sharper cost for the screening record

Put \(M(t)\) equal to the number of survivors through \(2^t\)
for real \(25\le t\le32\). The base product has log size
below \(B_0=46925000\). Partition \((2^{20},2^{25}]\) at
\(\lfloor2^{25}/j\rfloor,\ 1\le j\le32\).
For each interval use \(c\log_2(s/c)\) from its
[prime count and first moment](cf_sieve.py) \(c,s\).
Concavity bounds the log product by their sum,
46,924,196.992 rounded up.

Let \(A(t)=\sum_{p\le2^t}-\log(1-1/p)=
\gamma+\log(t\log2)+e(t)\). The
[Euler product estimates](quadratic_line_radius_strip_square_budget.md)
give \(|e(t)|\le\eta(t)=1/(2(t\log2)^2-1)\).
At 25 use the [tighter wheel endpoints](quadratic_line_radius_strip_singular_one_word.md)
to get \(25(\eta(25)+|e(25)|)<.043\).
Integration of \(v\,dA(v)\) gives
\[
 \sum_{2^{25}<p\le2^t}\frac{\log_2 p}{p}
 \le t-25+t\eta(t)+25|e(25)|+\int_{25}^t\eta(v)\,dv
 < t-25+.043 .
\]
Indeed \(v^2\eta(v)\le25^2\eta(25)\).
Sum this bound for each slot until its first strike or the
end. Charge \(\log_2p\) to each slot removed, covering the
corresponding factor in \(D\) even for simultaneous strikes.
This proves
\[
 E\le\int_{25}^{32}M(t)\,dt+.043 M(25),\qquad
 \log_2D+2E\le B_0+C,
\]
\[
 C=(25+.086)M(25)+3\int_{25}^{32}M(t)\,dt-32M(32).             \tag{2}
\]

Use the [full-box coupling](prime_norm_window_sampler_cubic.md)
and [mixed-level occupancy bounds](prime_norm_window_sampler_occupancy.md).
The bounds for an arbitrary real cutoff use the same prime
product and Bonferroni estimates, with all cutoffs below
\(2^{32}\). For \(k=25.086,\ s(t)=k+3(t-25)\), let \(I_t\)
be one slot's survival bit. Its contribution \(X\) to \(C\)
lies between zero and \(s(32)\). Nesting gives
\[
 X^2=k^2 I_{25}+6\int_{25}^{32}s(t)I_t\,dt+
                  ((s(32)-32)^2-s(32)^2)I_{32}.
\]
For \(l=\log2,\ \sigma=1/(50l^2)\), bound \(\mathbb E I_t\)
between \(1/(V_+e^\gamma l(t+\sigma))-2^{-352}\) and
\(1/(V_-e^\gamma l(t-\sigma))+2^{-352}\) using the TF20
wheel endpoints \(V_\pm\). Integrate directly, using the
tighter TF25 density at the starting atom and the original
TF32 enclosure at the last one.

This gives \(14.83838<\mathbb EX<14.92341\) and
\(\mathbb EX^2<344.154\). The mixed-level covariance
bound for two distinct positions on a row costs at most
\(79^2 2^{-351}\) after integration. Thus a row has
variance below 4,062,318 and centered magnitude below
1,023,891. With independence through order four, if \(v\)
and \(b_*\) denote those row bounds, then
\[
 B_0+\mathbb E C<193625000,\qquad
 \mathbb E(C-\mathbb EC)^4\le
 300 b_*^2v+3\cdot300\cdot299v^2<1.29\cdot10^{21}.
\]
Discard \(B_0+C>193625000+T\), costing at most
\(1.29\cdot10^{21}/T^4\). The joint tape and box debit
is below \(8.763\cdot10^{-10}\).

## Counting prime choices on the remaining paths

Use the ordinary label Selberg square at level \(2^R\).
Exclude primes through \(2^{32}\) and all divisors of the
final progression step. The [harmonic lower bound](prime_norm_window_sampler.md)
gives squared norm at least \(V_*R\log2\) where
\[
 V_*=.02528726\left(1-\frac{B}{32(2^{32}-1)}\right).
\]
This charges every extra large prime via (1). For the
missed-prime square put \(E_*=7.043\cdot9830100\).
Equation (2) gives \(E\le E_*\). Each independent
contribution is at most 32, so the variance is at most
\(32E_*\). Cantelli and the exponential moment bound give
\[
 g=\max\left\{\frac{h^2}{32E_*+h^2},\
 1-\exp\left(\frac{h-(E_*+h)\log(1+h/E_*)}{32}\right)\right\}.
\]
The second estimate uses \(t=\log(1+h/E_*)/32\) in the
[upper square tail](prime_norm_window_sampler_transcript.md).

For a fixed proposal at a leaf the separated-frequency
estimate bounds its prime count by
\[
 \frac{D w}{\rho_* g V_* R\log2}
 \left[\ell+1+2^{2(L+R)}(1+2(L+R)\log2)\right].
\]
The length identity sums the first term to the original
length times its path weight. Summing the endpoint terms
uses (1). Require
\[
 193625000+T+2(h+1+R)+B+9000 \le 219000000-512 .
\]
After summing over at most \(301\cdot2^{9000}\) initial
cells and the unit path weights, the relative endpoint
charge is below \(2^{-450}\) as
\(301(2+219000000\log2)<2^{37}\) and \(2^{219000000}/U<2\).
This remains valid when different records choose entirely
different denominators. With three proposals, the ceiling is
\[
 8.763\cdot10^{-10}+\frac{1.29\cdot10^{21}}{T^4}
             +\frac{3(1+2^{-450})}{g V_* R\log2}.
\]

| \(B\) | \(T\) | \(h\) | \(R\) | Three choices upper |
|---:|---:|---:|---:|---:|
| 0 | 5,300,000 | 210,000 | 9,822,743 | .000019061133 |
| 1,000,000 | 5,200,000 | 210,000 | 9,372,743 | .000020027319 |
| 5,000,000 | 4,800,000 | 190,000 | 7,592,743 | .000024980527 |
| 10,000,000 | 4,100,000 | 180,000 | 5,452,743 | .000035978508 |
| 15,000,000 | 3,200,000 | 180,000 | 3,402,743 | .000062642211 |
| 20,000,000 | 2,300,000 | 160,000 | 1,372,743 | .000171187958 |
| 24,000,000 | 900,000 | 130,000 | 102,743 | .003670000615 |
| 25,000,000 | 300,000 | 21,000 | 11,743 | .247072512793 |
| 25,060,000 | 245,000 | 18,500 | 11,743 | .466978945864 |

## Checks

The [replay](prime_norm_window_sampler_centers.py) uses
192-bit interval arithmetic. Exact small grids covered
91 first-strike records, 157 splits constrained by previous
misses, 5,656 leaves and 310 direct phase comparisons over two
adaptive rounds. The normalized length identities, endpoint
inequalities and recovered inputs agreed in every case.
Two offline low-priority M4 replays and a scalar quotient
check used 2.00 CPU seconds, 2.14 summed wall seconds and
75,579,392 bytes peak RSS. No GPU, Colab, physical labels
or predictive holdouts.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_centers.py
~~~
