# Omission with competing composite marks

## Protocol · 2026-12-20

Use the [guarded linear quartets](prime_norm_window_strips.md).
Keep the wheel through \(2^{25}\), the 7,284 guard squares,
no historical exclusions and the independent accepted-start law.
Delete the entire progression \(2^a\mid 9v-1\) from the second
unary in every response. Test a sieve bound for the lost prime
representations, allowing all missing composite representations
to create competing marks. Give those marks the most adverse
dependence on the presence of a prime in their own quartet.
Test a random linear partition, selection without replacement
and a separate charge for every primary proof attempted.

Check the local norm densities and sieve quadratic form on small
moduli, the regular branch on prime and semiprime labels, and the
selection bound on complete miniature hash spaces. Use offline
arithmetic only. Reject a search schedule below .50 after all
charges. Require a price for computing all responses before
claiming a discovery-time improvement.

## Result

At **\(a=20\)**, 128 quartets and up to eight proposals give a
conditional modeled floor above **.51365045** with 32 independent
buckets, and above **.50543955** with a structured linear map.
This deletes
\(2^{19}\) times as many second coordinates as the
[39-layer control](prime_norm_window_overlap.md). Counting any
missing representation as a loss would charge 16 units of
probability here. Instead the prime-only omission debit across
all positions is at most .0032. Competing composite marks enter
the selection calculation below.

| Quantity | Full parity tree | Linear map | Independent buckets |
| --- | ---: | ---: | ---: |
| Quartets at 32,768 ranks | 56 | 128 | 128 |
| Slots | 7,340,032 | 16,777,216 | 16,777,216 |
| Primary proofs, maximum | 1 | 8 | 8 |
| Independent replays, maximum | 1 | 1 | 1 |
| Binary responses | 23 | 1,136 | 224 |
| Seconds for acquisition and remaining work | 19,018,314 | 546,392.88 | 546,392.88 |
| Mean seconds available per bit | 826,883.22 | 480.98 | 2,439.25 |
| Conditional net floor | .50002740 | .50543955 | .51365045 |

The 20-bit cutoff removes all the singular witnesses in the
earlier obstruction. At the [peak-optimal origin](prime_norm_window_load.md)
the same two-bit recursion bounds the normalized incidence mass
removed by \((1/8)(3/8)^{19}<1.1\cdot10^{-9}\).
The zero section retains fraction \(1-2^{-20}\). Acquisition of
the retained regular layers remains open. The direct projection
stays at [about 138,222 years](prime_norm_window_reciprocal.md)
for .50 on one T4 and one concurrent M4 thread.

## What the regular branch detects

Use \(F=2x^2+x+9v^2-2v,\ q=9v-1,\ p=4x+1\).
Every representation of a target \(N=72F+17\) gives
\[
                     N=(3p)^2+2(2q)^2 .
\]
Conversely in \(N=c^2+2d^2\), the residues at 3 and 8 give
\(3\mid c,\ 2\mid d\). Reduction modulo 9 gives
\((d/2)^2=1\bmod9\). Choose the two signs uniquely to give
\(c/3=1\bmod4\) and \(d/2=-1\bmod9\). The norm ring
\(\mathbb Z[\sqrt{-2}]\) is Euclidean by separate rounding
of its two coordinates. Each prime target has exactly one site
by unique factorization and splitting at \(N=1\bmod8\).

Keeping just odd \(q\) loses primes and admits an extra class
of composites. For odd norm define \(u=d/c\bmod4\).
Multiplication adds these residues. The extra denominator
\(1-2u_1u_2\) is one modulo four unless both are odd, in
which case the numerator is even and changing its sign does
not change its residue. At a label that is a product of two
distinct primes both 3 modulo 8, each prime generator has odd
second coordinate. Conjugating just one generator changes \(u\)
by two. The two sites therefore have opposite parities of \(q\).
Each branch alone marks the composite. The full parity cancels it.

## A sieve for the omitted primes

Write \(r=166096404,\ T=2^r,\ A=2^{110730963}\),
\(M_0=WJ,\ K=AM_0\), where \(W\) is the wheel from 5
and \(J\) the guard product. The targets in a quartet are
\[
 N_{i,d}=72(t_0+iK+dT^2/2^{18})+17,\quad
 0\le i<n=32768,\quad 0\le d<4 .
\]
Fix one position and a passing low wheel word. Each increment of
the free high word raises \(t_0\) by \(K\). Over its \(Y\) values
the [area argument](prime_norm_window_load.md) gives mean omitted
sites \(m_0 2^{-a}(1\pm\epsilon)\), where
\[
 \Gamma=\prod_{5\le p\le2^{25}}(1-\chi_{-2}(p)/p),\quad
 m_0=\pi\Gamma/\sqrt{18}<.999985,\qquad
 \epsilon=(16\sqrt{18}/\pi)T/Y<2^{-6000000}.
\]
The product is over primes. Here \(\chi_{-2}\) denotes the
quadratic character of discriminant \(-8\). All exact sites
are inside the unary clips. The fixed guard and wheel residues
are units. The condition \(2^a\mid q\) selects one class modulo
\(2^a\) and is already imposed on the pairs modulo \(A\).

For a squarefree positive integer \(l\) supported above the wheel
let \(X_l\) count in expectation the omitted sites with \(l\mid N\).
The extra local density is multiplicative, with
\[
 g(p)=1-(1-1/p)(1-\chi_{-2}(p)/p).
\]
At a split prime the zero set is two lines with one common point.
At an inert prime only the origin occurs. Combining by CRT,
each original residue pair modulo \(K\) has \(l^2g(l)\) lifts.
The same annulus of area \(\pi KY/\sqrt{18}\), tiled with
squares of side \(Kl\), gives
\[
                X_l=m_0 2^{-a}g(l)(1\pm\epsilon l).
\]
Indeed the per-class boundary error becomes \(16T/(Kl)\)
and the main count is \(\pi Y/(Kl^2\sqrt{18})\).
For \(l\le z^2,\ z=2^{1000000}\), \(Kl\ll T\), so the
two enlarged radii stay in the range of the cell estimate.

Take squarefree off-wheel indices \(d\le z\). Let \(h\) be
multiplicative on these indices with \(h(p)=g(p)/(1-g(p))\)
and let \(G_z=\sum_{d\le z}h(d)\). Use
\[
 \lambda_d=\frac{\mu_{\rm Mob}(d)}{g(d)G_z}
               \sum_{\substack{j\le z\\d\mid j}} h(j).
\]
Here \(\lambda_1=1\) and \(|\lambda_d|\le1\), since for each
coprime cofactor \(b\le z/d\) all products of \(b\) with
divisors of \(d\) enter \(G_z\). Expanding the square gives
\[
 \sum_{d,e}\lambda_d\lambda_e g([d,e])
 =\sum_j\frac{1}{h(j)}
       \left(\sum_{j\mid d}\lambda_d g(d)\right)^2
 =1/G_z .
\]
The inner sum is \(\mu_{\rm Mob}(j)h(j)/G_z\) by inversion.
For a prime target the divisor sum of the weights is one.
The square is nonnegative everywhere, so the omitted-prime
probability is at most \(m_0 2^{-a}(1/G_z+\epsilon z^4)\).
The remainder allows \(z^2\) pairs with lcm at most \(z^2\).

For a numerical lower bound on \(G_z\) write
\(\rho=1*\chi_{-2}\). Unique factorization gives \(2\rho(l)\)
signed representations by \(c^2+2d^2=l\), including both units.
The local series \(\sum_{j\ge1}\rho(p^j)/p^j=h(p)\) off the
wheel follows from the two Euler factors. Group the positive
sum through \(z\) by the radical of its off-wheel part. Extending
the powers and all wheel factors to infinity gives
\[
 G_z\ge
 \frac{2\Gamma}{9(W/\varphi(W))}
       \sum_{l\le z}\frac{\rho(l)}l
 > .029\,\frac{\log(z/16)}4>5025 .
\]
The factors at 2 and 3 are \(1/2\) and \(4/9\). For the other
wheel factors use \(\Gamma>1.3504\) from the
[site mean](prime_norm_window_annuli.md) and
\(\varphi(W)/W>3\cdot.03240017066179\).
For \(t\ge16\), the integer square
\(|c|,|d|\le\sqrt t/2\) excluding its origin gives
\(\sum_{l\le t}\rho(l)\ge t/4\). Partial summation gives the
displayed logarithm. Thus the omitted-prime probability per
position is **below \(2^{-a}/5000\)**. This sieve is used
only for the bound. It requires no production sieve pass.

## Several nominations with dependent omissions

Take \(G=128\) independent quartets. Use the
[prime-first bound](prime_norm_window_translates.md) with the
[linear gap estimate](prime_norm_window_strips.md) under
Dirichlet GRH. There are more than \(2^{221229661}\) possible
prime starts per position under the full sampler. For the
prime count \(Z\) in one quartet use
\[
 \mu=\frac{4n}{.03240017066179(2r+1)\log 2},\quad
 (1-10^{-6})\mu\le \mathbb E Z\le (1+10^{-6})\mu<\bar\mu=.0175691,
 \quad \mathbb E Z(Z-1)\le12.052\mu^2 .
\]
For \(a=20\) let \(u=4n2^{-20}=1/8\).
The chance of retaining at least one prime in a quartet exceeds
\[
       (1-10^{-6})\mu-12.052\mu^2/2-u/5000>s=.01568393
\]
by the two-term Bonferroni inequality. For analysis only,
independently thin the indicators of this event down to exact
probability \(s\), calling their sum \(W_*\sim{\rm Bin}(G,s)\).
This coupling discards no marks in the algorithm.

Work first with the thinned bitmap with any original composite
false marks cleared. Charge the entire probability of their
existence at the end. Every remaining false mark costs at least
one omitted site. Let \(F_i\) count all omitted sites in quartet
\(i\), including primes, and \(F_*=\sum_i F_i\).
If \(W_*=w>0\), the fraction of true marks is at least
\(w/(w+F_*)\). For \(m=8\) random nominations without replacement
the success probability is at least \(H(F_*/w)\), where
\[
                         H(x)=1-(x/(1+x))^m .
\]
With fewer than \(m\) marks try them all. This bound assumes
the selected indices are recovered. The cost of bucket collisions
is given below.

Let \(f_1,f_0\) be the conditional means of \(F_i\) on the
coupled good and other quartets. Then \(sf_1+(1-s)f_0\le u\).
Independence across quartets gives
\(\mathbb E[F_*/w\mid W_*=w]=f_1+(G-w)f_0/w\).
Consequently for some **common** \(t\in[0,1]\) these means are
bounded above by
\[
 y_w(t)=(1-t)\frac{u(G-w)}{(1-s)w}+t\frac{u}{s}.
\]
For example use \(t=sf_1/u\). No assumption about the number
of omitted composite sites on a prime-bearing quartet is needed.

For every \(x\ge m-1\) the tangent
\(L_x(y)=H(x)+H'(x)(y-x)\) lies below \(H(y)\) for all \(y\ge0\).
Indeed \(H\) is convex above \((m-1)/2\), concave below it,
and the tangent's intercept is at most one for \(x\ge m-1\).
Take \(x_w=\max(m-1,y_w(.41))\). This numerical choice tightens
the lower bound, independently of the actual outcomes. The
tangent slopes are negative. Summing the affine lower bounds
and minimizing over \(t\) therefore costs only two evaluations
\[
 \min_{t=0,1}\sum_{w=1}^G {G\choose w}s^w(1-s)^{G-w}
             L_{x_w}(y_w(t)) > .51903977 .
\]
The two values are .51903977869259 and .51920102492200.

## Acquiring the nominations with a linear map

Concatenate the 7 quartet bits, 15 rank bits and two translate
bits into a 24-bit index. Split it into ten high bits \(h\)
and 14 low bits \(l\). Independently draw a uniform binary
\(10\times14\) matrix \(R\). Use bucket \(h\oplus Rl\).
Two distinct indices collide with probability at most
\(1/B,\ B=1024\), since their low parts either agree or
give a nonzero input difference.

1. Read all \(B\) bucket parities, each the XOR of thinned
   marks at the specified physical indices.
2. Select up to eight odd buckets uniformly without replacement.
   For each, read the XOR of the 14 low index bits over its
   marked positions. The bucket and this tag determine one
   candidate index by the inverse linear map. A zero tag is valid.
3. Check the proof guard and run the deterministic primary
   on each proposal in selection order. Stop at the first
   passing primary and require independent replay. A multiple
   occupancy can give a wrong candidate and uses a proof slot.

For the collision debit, condition on the complete bitmap with
\(M\) marks, of which \(T_*\) are true. If \(T_*>0\), let \(U_*\)
count true marks sharing a bucket with any other mark. Their
conditional mean is at most \(T_*(M-1)/B\). Among the odd buckets
the guaranteed good fraction is at least \((T_*-U_*)/M\), using
zero when no odd buckets remain. For \(f(p)=1-(1-p)^m\),
concavity gives \(f((T_*-U_*)/M)\ge(1-U_*/T_*)f(T_*/M)\).
Thus the expected loss from hashing is at most
\(\mathbb E[M f(T_*/M)]/B\), with zero for empty inputs.
The perspective \(M f(T_*/M)\) is concave by weighting its
arguments by their masses \(M\). It is increasing in both
arguments on \(0\le T_*\le M\). Jensen, \(\mathbb E T_*\le G\bar\mu\)
and \(\mathbb E M\le G(\bar\mu+u)\) give a debit of at most
\[
        \frac{G(\bar\mu+u)}B
           f\left(\frac{\bar\mu}{\bar\mu+u}\right)
                      < .01159796 .
\]
All repeated labels on independent draws count as separate
physical slots. Selection charges their full index multiplicity.

## Independent buckets and a finite collision bound

Draw one fresh independent uniform byte per slot, using its
low five bits for a bucket in \(0,\ldots,31\). Read 32 bucket
parities and select up to eight odd buckets by the same rule
as above. For each selected bucket obtain the full 24-bit XOR
of its marked indices. Verify membership before attempting the
proof. Count a guaranteed win only for a selected bucket that
contains exactly one mark, a prime. This method needs an
evaluator for masks supplied by the random byte array.

### Counting the selected singletons

Condition on the complete bitmap, with \(M\) marks and \(t\)
true marks. Denote the number of selected singleton buckets
by \(R_*\). Conditional on \(R_*\), their indices form a uniform
subset of the \(M\) marks by exchangeability. In particular
the true marks may have arbitrarily dependent original locations.
The chance of a win given \(R_*=j\) is
\[
               1-\frac{\binom{M-t}{j}}{\binom Mj}.
\]
This is concave in integer \(j\). The gain of a further draw
is the probability of a sequence of failures followed by one
success, decreasing in the sequence length.

Take \(B=32\). To count \(R_*\), distinguish one ball and
require its bucket to be a singleton. Let \(D_l(o)\) count
assignments of \(l\) balls to the **other** \(B-1\) buckets
with \(o\) odd buckets. Start at \(D_0(0)=1\). Each assignment
gives \(B-1-o\) extensions to \(o+1\) and \(o\) to \(o-1\).
The distinguished ball, if alone, is selected with probability
\(\min(1,8/(o+1))\). Consequently
\[
  c_M=\mathbb E[R_*/8\mid M]
       =M B^{1-M}\sum_o \frac{D_{M-1}(o)}{\max(8,1+o)} .
\]
For \(M\ge10\), use the chord between zero and eight draws.
This gives the lower bound
\[
            Q(M,t)=c_M\left(1-\frac{\binom{M-t}{8}}{\binom M8}\right).
\]
It is concave in integer \(t\), by decreasing increments of
the chance that the subset intersects the first \(t\) balls.

For \(M\le9\) use exact singleton credit. The chance of **no**
true singleton is
\[
             B^{-M}\sum_{j=0}^t(-1)^j
                  \binom tj (B)_j (B-j)^{M-j}
\]
by inclusion-exclusion, with falling factorials. For at most
eight marks every odd bucket is selected. At nine marks any
collision leaves at most seven odd buckets. If all nine marks
are separate, an existing true singleton can be missed only
at \(t=1\). Add \((B)_9/(9B^9)\) to the loss just in that case.
Use \(Q(M,t)\) equal to one minus this total loss.

### Comparing to both supporting-line endpoints

Put \(L_{x_w}(y)=c_w'-a_w'y\) with \(a_w'>0\), and use the same
\(x_w\) as in the two unbucketed endpoints. Given \(W_*=w>0\)
we have \(M\ge t\ge w\) and \(F_*\ge M-t\). With \(\beta=.015\)
the following inequality holds for all such integers:
\[
 L_{x_w}((M-t)/w)-Q(M,t) \ \le\ \gamma_w+\beta(t-w).
\]
For \(w=1,\ldots,12\) in order, the upper bounds in thousandths are
\[
  1000\gamma_w=(-69,-11,22,89,154,215,271,320,363,402,436,467).
\]
The negative entries credit sampling without replacement. For
\(w\ge13\) use \(\gamma_w=1\), since every tangent intercept
is at most one. At \(w=0\) give zero credit and put \(\gamma_0=0\).

The exact replay checks all \(w\le12\) with \(w\le M\le142\).
For \(M\le9\) it checks every \(t\). For \(M\ge10\) the left
side less the linear penalty is convex in \(t\), so the two
endpoints \(w,M\) suffice. For **all** \(M\ge143\), give zero
credit to hashing. The same replay verifies
\[
 c_w'-\min(a_w'/w,\beta)(143-w)\le\gamma_w
                    \qquad(1\le w\le12).
\]
This proves the inequality outside the finite range. In particular
only joint bucket assignments on up to 142 slots enter the proof.

The tangents decrease, so they can be evaluated at \(F_*/w\)
in this inequality. With \(p_w=\Pr(W_*=w)\), the additional
debit over the unbucketed endpoints is at most
\[
 \sum_{w=1}^{12}p_w\gamma_w+\Pr(W_*\ge13)+\beta G(\bar\mu-s)
       < .003387052 .
\]
The three terms use \(-.00023261195652\) rounded,
\(.00000013719752\) rounded and the unconditional upper
bound on \(\beta\mathbb E[T_*-W_*]\). Applying the debit to
both .51903977869259 and .51920102492200 and taking the lower,
then charging execution, original false marks and the guard
tails, leaves **.5136504589684** rounded. This option replaces
the linear-map collision charge.

## Calendar and replay

Use the original 100-million-digit range \(T^2<N<2T^2\).
The [Euler proof](prime_norm_window_translates.md) uses
\(D=2^{110730965}\), the exact two-part of \(N-1\), and
\(H_0=2r+1\). Skip a remainder \(((N-1)/D)\bmod D\) at most
\(2^{H_0-2\log_2D}\). Require \(3^{(N-1)/2}=-1\bmod N\) and
independently replay with base 6. Each pass forces every prime
divisor to be one modulo \(D\). A composite would have
\(N=(1+Dx)(1+Dy)\), with \(x+y\le xy+1\le2^{H_0-2\log_2D}<D\),
already excluded by the guard. The prime residues are
17 modulo 24 so both bases work on primes.

The 128 independent mixed-radix starts take at most
3,539,676,800 bytes including the 86 surplus bits per draw.
Each selection of a rank among the remaining odd buckets uses
the shortest covering binary range, rejecting the excess.
Cap each of eight draws at 96 attempts. Selection failure
costs at most \(8\cdot2^{-96}\).

* The linear map uses 140 random matrix bits and at most
  \(8\cdot96\cdot10\) selection bits, 978 extra bytes after
  padding for a total of 3,539,677,778.
* The independent version uses **16,777,216 fresh bytes** and
  at most \(8\cdot96\cdot5\) selection bits, a total of
  3,556,454,496 bytes.

The [carry and digit bounds](prime_norm_window_strips.md)
with 128 groups give total seed, selection and proof-guard risk
below \(2^{-75}\), and digit overflow below \(2^{-250}\),
including every slot before any adaptive choice. The replay
recomputes the bounds. With the global execution charge .002002,
full false-mark debit \(G\bar\mu 2^{-23}<.000000269\) and
\(2^{-74}\) for all the small tails, the net exceeds .50543955
provided all responses and computations meet the calendar.

With 332,192,807 squares and at most 110,890,419 small products
per power, use .0066899224 seconds per square, .002 per
primary product and .003 per replay product, plus a handoff
second per power. The single T4 projection charges

| Item | Seconds |
| --- | ---: |
| 365.25 days | 31,557,600 |
| Reserve of 75 days | 6,480,000 |
| 512 real starts at 4,700 each | 2,406,400 |
| 16,777,216 slots at .0010003 | 16,782.2491648 |
| Eight base-3 primaries | 19,553,007.5093454 |
| One independent base-6 replay | 2,555,016.3576682 |
| Additional CPU charge | 1 |
| Remaining | 546,392.8838216 |

The remaining time covers 1,024 parity and 112 tag bits with
the matrix, or 32 parity and 192 tag bits with independent
buckets. It also covers input handling, code generation, omitted-input processing,
retrieval, decoding, transfer, records, retries and overruns.
There is no trained model. The response times are requirements
on a future exact evaluator. No target acquisition or proof
was run. The [EFF rules](https://www.eff.org/awards/coop/rules)
still require priority, reproducible verification and publication.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_window_thinning.py
~~~

The [small replay](prime_norm_window_thinning.py) verified
1,024 norm coefficients, 24 and 21 prime sites in the two
branches, and 14 split semiprimes with both branches odd.
Seven local densities and four exact Selberg forms passed.
There were 224 miniature hash draws, 15 failed fixed-hash
controls and 530 tangent and dependence checks. The two
binomial sums and the collision debit use rational arithmetic.
The independent option matched exact mean selected singleton
counts on 1,727 miniature bucket assignments. All 30 singleton
credit comparisons, 3,351 finite comparisons and 12 separate
above-cap bounds passed.
The final low-priority replay took .09 CPU seconds and .10 wall
seconds. Nine timed runs including the original two controls
and six exploratory occupancy calculations used 2.57 total
CPU seconds and 2.70 summed wall seconds, peak 18,300,928
bytes RSS. No GPU, cloud, predictive holdouts or physical
labels were used.
