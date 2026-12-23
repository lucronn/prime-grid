# A weighted product for one signed digit

## Protocol before the checks · December 21, 2026

Use the [long interval of starts](gfn_theta_line_circle_cofactor.md#a-longer-interval-of-starts)
and the [mixed sieve](gfn_theta_line_circle_project.md#a-mixed-large-sieve-for-the-same-start)
for one prime and one rank all of whose factors are one
modulo eight. In the reciprocal product for the second
rank, try charging the remaining log length after each
allowed divisor. Integrate the harmonic sum over the
forbidden primes once. Convexity should justify replacing
the ordinary Euler factor with one that discounts the
reciprocal weight of p by \(1-\log p/\log X\). Predict a
factor below 38.162 using the existing 49 bound and only
elementary estimates for a weighted prime sum.

Test **14 parity calls and one signed ten-bit call on
512 slots**. Charge every companion, including one with
address zero. Require .500087571661 at .99 density with
the same .34 concentration, sampling, gate, square and
execution debits. Include the old product and a 1,024-slot
control. Price the fixed and per-rank work against the
23-call parity route and the two-digit 15-call route.
Carry proof and independent replay. Require rational
checks on tiny weighted sieve denominators for all
allowed sets, including powers, the full product and
the empty product. Check both strict inequalities and
a counterexample to reversing the discount bound.
Check the elementary prime-sum bound separately. Aim
at under .5 CPU second on one low-priority M4 thread.
No fitted rates, target labels, GPU or cloud use.

## Retaining the remaining length in the mixed sieve

Put \(Y=2^{25}, B=85849936, X=2^B,\lambda=.0224,\)
\(D=\lambda B,L=1+2^{-128}\). In a fixed ordered pair
of distinct ranks let i be prime and j have prime
divisors only in the allowed set \(\mathcal A\) above Y.
Only primes through X enter the sieve. For i forbid
all those primes and for j forbid their complement
to the allowed set. Each prime with two exclusions
has two distinct forbidden residues on the uniform
starts. By the [mixed sieve](gfn_theta_line_circle_project.md#a-mixed-large-sieve-for-the-same-start)
the probability of this event is at most L divided by
a denominator that dominates
\[
 U=\sum_{\substack{ab\le X\\a\ {\rm rough},\ b\ {\rm forbidden}}}
                   \frac1{ab}.
\]
Here rough means supported on primes above Y, forbidden
means supported on forbidden primes for j, and one
belongs to both sets. The support conditions allow
prime powers. Write \(T(x),H(x)\) for the harmonic
sums through \(2^x\) on the two sets, respectively.
The [rough harmonic bound](gfn_theta_line_hit_volume.md#harmonic-bounds)
gives \(T(x)\ge\lambda x\) for \(0\le x\le B\).
Consequently
\[
 F(v)=\int_0^v H(x)\,dx
    =\sum_{b\ {\rm forbidden}}\frac{(v-\log_2 b)_+}{b},
 \qquad U\ge\lambda F(B).
\]

Every rough integer factors uniquely as a forbidden
part times a part supported on \(\mathcal A\). Thus
\[
 \frac{\lambda B^2}2\le\int_0^B T(x)\,dx
    =\sum_{\substack{c\le X\\c\ {\rm allowed}}}
              \frac{F(B-\log_2 c)}c
    \le F(B)\sum_{\substack{c\le X\\c\ {\rm allowed}}}
                    \frac{1-\log_2 c/B}{c}.
\]
The last inequality is the chord bound for the convex
function F with \(F(0)=0\). Set \(x_p=\log p/\log X\).
For each c the linear weight is at most the product
of \(1-x_p\) over its prime factors with multiplicity.
Indeed \(1-\sum x_p\le\prod(1-x_p)\) for \(0\le x_p\le1\).
Extending the product sum to arbitrary powers on
allowed primes through X gives
\[
 C_*=\prod_{\substack{Y<p\le X\\p\in\mathcal A}}
       \left(1-\frac{1-x_p}p\right)^{-1},
 \qquad U\ge\frac{D^2}{2 C_*}.
\]
The probability of the ordered pair is therefore at
most \(2LC_*/D^2\). This argument only needs one of
the two slots to forbid every prime in the range.

## Elementary discount for primes one modulo eight

For a [signed Gaussian count](gfn_theta_line_circle_local.md#alternating-the-sign-on-an-ordinary-circle)
or the [signed minus-eight count](gfn_theta_line_circle_euler.md),
after the nonsquarefree debit use
\(\mathcal A=\{p>Y:p\equiv1\bmod8\}\). Let C be the
same Euler product without the \(x_p\) discount.
The [ordinary product bound](gfn_theta_line_circle_local.md#an-explicit-product-bound-for-the-second-digit)
gives \(C<49\) and
\[
 \log(C/C_*)=\sum_{p\in\mathcal A,\ p\le X}
       \log\left(1+\frac{x_p}{p-1}\right)
       \ge\sum_{p\in\mathcal A,\ p\le X}\frac{x_p}p
\]
by \(\log(1+z)\ge z/(1+z)\) for \(z\ge0\).

For integral \(v\ge2\) expand \(\log(v!)\) as
\(\sum_{d\le v}\Lambda(d)\lfloor v/d\rfloor\).
Since \(\psi(v)\le2v\), this gives
\[
 \log v-1\le\sum_{d\le v}\frac{\Lambda(d)}d\le\log v+2.
\]
The lower bound uses the integral of the logarithm.
Over \(Y<d\le X\) removing powers of two costs less
than one. Each of the three nonprincipal real characters
modulo eight has signed sum over this interval at least
−16 by the same endpoint estimate \(|\sum_{d\le v}
\chi(d)\Lambda(d)/d|<8\) used for C. Adding all four
sums and dividing by four selects \(d=1\bmod8\).
All prime powers of exponent at least two together
cost at most
\[
 \sum_p\frac{\log p}{p(p-1)}
 \le 2\sum_{m\ge2}\frac{\log m}{m^2}
 \le 2\left(\frac{\log 2}4+\frac{\log 2+1}2\right)<3.
\]
Combining the four losses gives
\[
  \sum_{p\in\mathcal A,\ p\le X}\frac{\log p}p
     \ge\frac{\log(X/Y)-64}4,\qquad
  C_*<49\exp\left(-\frac{1-25/B-64/(.69314 B)}4\right)
     \le38.161251780980 .
\]
The [checker](gfn_theta_line_circle_weighted.py)
uses the reciprocal of the exponential series through
degree six at the positive exponent magnitude and
rounds the result up to a multiple of \(10^{-12}\).

## One signed call after parity

Use \(n=2^{23}\) distinct slots per start from the
same \(W>2^{171700000}\) choices. Select a 512-slot
block by [14 parity requests](gfn_theta_line_circle_project.md#selection-costs-and-evidence).
A signed count J has prime values \(\pm1\), and off
the charged square event its nonzero composite values
are even, with all prime factors one modulo eight.
Read one ten-bit value
\[
 R=\sum_{a=0}^{511} aJ(N_a)\bmod1024
\]
in this block. Return \(\min(R,(-R)\bmod1024)\),
rejecting 512. For every possible prime slot charge
all 511 other slots in its block that have only
allowed primes, even at zero weight. Outside those
events any prime-bearing block has just that prime
contributing a possibly nonzero weighted value.
The decoder works also when the prime has address zero.
Counting the whole panel in advance covers adaptivity.
For block size m the pair debit is \(2Ln(m-1)C_*/D^2\).

Use the [same conditional model](gfn_theta_line_circle_local.md#fifteen-sequential-calls-and-prices)
with fresh columns, independent terminal decisions,
total prime mean between \(np_{25}\) and 1.2, and
squared all-even-path group masses totaling at most
.34 times the squared mean. Assume no prior exclusions.
Charge .0040042001 for execution, \(1.2^2/(Y-1)\) for
the shared gates, \(2^{-127}\) for sampling and .000291
for any positive nonsquarefree Gaussian count. The
probability transfer remains an assumption even with
the unconditional arithmetic bound on the pair event.

| Block | Product upper | Pair loss upper | Nominal net lower | .99 net lower |
| ---: | ---: | ---: | ---: | ---: |
| 512 | 49 | .113595438 | .478053961 | .475234279 |
| 512 | 38.161252 | .088468247 | .503181152 | .500361470 |
| 1,024 | 38.161252 | .177109621 | .414539777 | .411720096 |

The second row clears .500087571661 by about .000274
at .99. The pair bound drops 22.12% on identical
slots. The call count is 15 with 24 answer bits.
Against 23 parity calls this saves 34.78% of sequential
calls (1.5333×). Against the two-digit route this saves
no calls and allows every request at stride one.

Let Q and V be fixed and per-rank parity prices and
\(J_{10}(512,1)\) the whole signed call price on 512
successive slots. With 75 days for generation, retries,
checkpointing and handoff and 7,390,834.534344016
seconds each for proof and independent replay, require
\[
    E+14Q+(n-512)V+J_{10}(512,1)\le10295930.931
\]
seconds, including all additional costs E. At equal
parity prices this beats 23 parity calls when
\(J_{10}(512,1)<9Q+511V\). Compared with 13 parity
calls, a first digit costing A, and a final nine-bit
signed call costing Z, require
\(Q+512V+J_{10}(512,1)<A+Z\). Real prices for these
coefficients remain unknown. Count 0% end-to-end
saving, 1.0000× against the [matched campaign](gfn_wave_dispatch.md#repricing-on-the-same-valuations).

## Checks

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_circle_weighted.py
~~~

For exact finite controls replace prime log lengths
by the positive integer degrees \(\lfloor\log_2p\rfloor\)
and extend by addition. Use primes 5, 7, 11, 13 and
17, every allowed subset and degree budgets 5, 9 and
13. Recompute the largest lower slope of the rough
step function in each toy problem. Compare direct
radical sums with harmonic convolutions, the integrated
factorization and the two discounted sums. All 96
denominators and 960 chord inequalities passed. In 93
nonempty cases the exact discount sum is strictly
below the discounted product, itself below the full
product. The reverse product inequality already fails
for a repeated prime with \(0<x_p<1/2\), since
\(1-2x_p<(1-x_p)^2\). Nine floating checks through
\(2^{13}\) compared prime sums with character sums
after removing higher powers. The physical prime-sum
estimate follows from the inequalities above.

The first M4 run used .08 CPU / .11 elapsed seconds,
peak 21,413,888 bytes. The next test is to retain this
discount on the residual product after conditioning on
small allowed divisors. An improvement of the model
floor alone does not price the coefficient reader.
