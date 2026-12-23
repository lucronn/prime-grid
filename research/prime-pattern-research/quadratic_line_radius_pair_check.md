# Independent check of the full-range prime-pair bound

## Protocol · 2026-12-18

Test the proposed radius schedule using only exact integers,
rational bounds and a standalone standard-library replay.
Take \(z=2^{41146000}\), wheel bound \(2^{20}\), index
widths 4096, 8192 and 16384, and \(W=2^{23}\) slots.

* Check the ideal convolution on the full triangle. Use
  the divisor formula for the local coefficients and
  independently multiply the Euler factors. Group by
  the surviving squarefree radical through 2047. Test
  the local bound \(4/(q-4)\) and the failure of
  retaining only \(4/q\).
* Rebuild the split-prime constant through \(2^{20}\).
  Check the absence of divisors through \(2^{25}\)
  by possible multiplicative orders, using only small
  modular residues. Enclose the exceptional mass, deleted
  factors and endpoint error. Reject a cap of
  \(1.5\cdot10^{-12}\) if the upper bound crosses it.
* Recompute the complete list, one-word and parity
  schedule floors at normalized mean .87, including the
  .0004 composite allowance per \(W\). Check both sides
  of every first crossing, the 8192-slope critical means
  and the proof/replay budget. Also test tightening the
  false-pair loss by requiring that all other draws have
  no singleton. Use a single low-priority CPU pass with
  no target-sized powers, GPU, cloud or fresh labels.

### Three-prime extension before the second pass

Repeat the independent convolution and radical checks
with three ideal factors. Use the cubic simplex with
cutoff exponent \(41146000-60\), divide by six, and
charge the larger endpoint term. Require the simultaneous
cap \(3.897\cdot10^{-18}\) and an error below \(2^{-470}\).
Test the new false-pair debit using that cap and the
no-singleton factor. Predict first crossings at 463
batches of 16,384 or 868 batches of 8192.

## Lower bounds for the normalizations

Write \(B=2^{20}\), \(\ell=\operatorname{asinh}(1)/\sqrt2\),
\(z=2^{41146000}\), and let \(\chi=\chi_8\) be the quadratic
character of two. The [ideal coefficients](quadratic_line_triple_sum.md)
are \(c_n=n^{-1}\sum_{d\mid n}\chi(d)\) on odd integers,
zero on even integers. They are nonnegative by their local
factors. For \(C(y)=\sum_{n\le y}c_n\), put \(K_0=\ell/2-1/B\).
Then
\[
 C(y)\ge K_0\log_+(y/B).
\]
Indeed the character partial sums have absolute value at most
one, so truncating its reciprocal sum at an integer \(m\)
costs at most \(2/m\). The infinite value is
\(\int_0^1(1-x^2)/(1+x^4)\,dx=\ell\). Every truncation is
positive, by direct inspection for \(m\le3\) and the tail
bound thereafter. In the convolution with odd reciprocals
retain the odd outer indices \(r\le y/B\). Their harmonic sum
is at least half the logarithm of \(y/B\).

Let \(C_j(y)\) sum the products of \(j\) copies of these
coefficients over \(n_1\cdots n_j\le y\). The identity
\[
 \sum_{d\le Y}c_d\log^k(Y/d)
   =k\int_1^Y C(u)\log^{k-1}(Y/u)\,\frac{du}{u}
\]
for \(k\ge1\) gives by induction
\[
 C_j(z)\ge \frac{K_0^j}{j!}\log^j(z/B^j),\qquad j=2,3 .
\]
Thus repeated prime factors and unequal factors throughout
the simplex are included before removal.

At an inert prime the single-copy Euler series at one is
\((1-q^{-2})^{-1}\), and at a split prime it is
\((1-q^{-1})^{-2}\). Delete every inert prime, every split
prime through \(B\) and every prime divisor of
\(A=2^{166096417}-1\). The deletion product per copy is
bounded above by
\[
 D=\frac{\ell}{2}\,24.69559772896267\,
       \exp\!\left(\frac{2\cdot.00003714}{1-1/B}\right).
\]
To see the constant, use the [wheel product](quadratic_line_proth_density.md)
\(C_B=\pi^2/(4\ell)\prod_{q\le B,\ \chi(q)=1}(q+1)/(q-1)\).
Then \(\ell C_B/2\) includes the desired inert and small split
factors and an extra \((1-q^{-2})^{-1}\) at every split prime
above \(B\). At primes of \(A\) charge the entire split factor
again using \(-\log(1-1/q)\le1/(q-1)\).

The [standalone check](quadratic_line_radius_pair_check.py)
counts 41,003 split primes by a byte sieve and obtains
\(24.69559772896266<C_B<24.69559772896267\).
It brackets the prime product after every multiplication on
a \(10^{-42}\) grid. Machin's formula for \(\pi\) uses alternating
series, and
\(\ell=\sum_{i\ge0}1/((2i+1)2^{i+1})\) uses a geometric
remainder. For \(\log x\) on \([1,2]\) use the positive
series in \((x-1)/(x+1)\) with its geometric remainder.
The exponential upper bound uses six positive Taylor terms
after the constant and bounds the tail from degree seven.

The [order bound](quadratic_dyadic_choice.md) is checked
independently. Each possible order \(e>1\) divides
\(67\cdot751\cdot3301\), all three factors prime.
A prime of order \(e\) is \(1\bmod 2e\) and splits two.
Testing all 139,118 candidate integers in these classes
through \(2^{25}\) eliminates every one, including composites.
Only proper orders can occur at that size. The number of
distinct prime factors at each order is therefore at most
\(k_e=\lfloor e/25\rfloor\) by their product. For \(R=2^{25}\)
the reciprocal mass is bounded by
\[
 \sum_{e>1,\ e\mid 166096417}
 \min\left(\frac{k_e}{R},
           \frac1R+\frac{\log(1+2e k_e/R)}{2e}\right)
 <.00003714 .
\]
This uses the minimal spacing \(2e\) and integral comparison.

For each active split prime collapse its remaining powers in
all \(j\) copies to one occurrence in a squarefree radical.
The radical is at most the original product. Extending the
removed factors and each occupied prime's powers to infinity
only increases the sum. The new occupied mass is at most
\[
 (1-1/q)^{-2j}-1\le\frac{2j}{q-2j}
\]
by Bernoulli's inequality. Thus for the Selberg sum with
these weights \(G_j(z)\ge C_j(z)/D^j\). This counts overlaps
between the copies without a separate coprimality loss.
Direct convolution through 2047 reproduced all 1024 odd
coefficients for each power and bounded the 157 surviving
radical masses in a toy sieve. At radical 23 the single
prime-power term alone understates both sums.

## Finite joint cap

For \(j\) distinct slopes the \(2j\) roots at an active split
prime are disjoint since \(q>B>4n\), \(q\nmid AL\), and no
two slopes are equal up to sign modulo \(q\). The labels
exceed \(z\). The [finite Selberg estimate](quadratic_line_pullback.md)
therefore gives
\[
 \Pr(\text{all }j\text{ prime})\le
   \frac1{G_j(z)}+
   \frac{z^2(1+\log z)^{4j-2}}{J}.
\]
For the endpoint term use
\((2j)^{\omega(d)}\le\tau_{2j}(d)\) on squarefree \(d\).
Fixing all but the final factor bounds its sum by
\(z(1+\log z)^{2j-1}\). Squaring bounds the error over
all pairs of Selberg divisors. The three seed exponents
\(\log_2 J\) are 82292724, 82292722 and 82292720.
Since \(1+\log z<2^{25}\), the respective pair errors are
below \(2^{-574},2^{-572},2^{-570}\) and triple errors
below \(2^{-474},2^{-472},2^{-470}\).

The rational bounds give \(D<7.696031553058\) and

| Simultaneous primes | Lower bound on \(G_j(z)\) | Upper bound including endpoint | Cap used |
| ---: | ---: | ---: | ---: |
| 2 | 666759272324.223267873803 | \(1.499791666210\cdot10^{-12}\) | \(1.5\cdot10^{-12}\) |
| 3 | 256653213139751937.1032 | \(3.896308126311\cdot10^{-18}\) | \(3.897\cdot10^{-18}\) |

## Conditional cost of one scalar

Use \(M\) independent batches, \(W=2^{23}\),
\(\lambda=\mu n/W\), \(\beta=\binom n2\pi_2\) and
\(\gamma=\binom n3\pi_3\), with the caps above.
The [radius proof](quadratic_line_radius.md) charges
\(.0004Mn/W\) for composite marks. The only lower mean
assumption here is \(\mathbb E C\ge\lambda\) for the
number \(C\) of genuine primes in a batch.

The complete-list floor is
\[
 F(a)=1-(1-a)^M-.0004Mn/W,\qquad a=\lambda-\beta.
\]
Parity with descent uses \(a'=\lambda-2\beta\).
The [32-bit decoder](quadratic_line_radius_code.md) accepts
singles and pairs and gives singleton reports priority.
The tag exponents are distinct through width 16384 by
the bound on the sum and difference of any two odd slopes
modulo 65537. The replay independently checks all addresses.

If \(f\) is the probability of a false singleton on true
prime flags, then \(f\le\beta/6\) and the probability of
a genuine set of size one or two is at least \(a+2f\).
The lower bound
\((1-Mf)[1-(1-a-2f)^M]\) for seeing a good set and no
false singleton is increasing on this interval. The replay
checks its derivative at the worst endpoint through \(W/n\)
batches and normalized mean .95. The derivative divided by
\(M\) is bounded below by
\(2(1-M\beta/6)h^{M-1}-(1-h^M)\), \(h=1-a-\beta/3\).

For a false pair to spoil that event it must precede a
genuine pair and there must be **no genuine singleton in
any other batch**. A true singleton has probability at
least \(\lambda-2\beta\) since
\([C=1]\ge C-2\binom C2\). Multiply the ordered-pair
loss by \((1-\lambda+2\beta)^{M-2}\) by independence.
An apparent false pair requires at least three primes.
The genuine and false pair probabilities are bounded by
\(\beta\) and \(\gamma\), respectively. Thus for \(M\ge2\)
the scalar floor used below is
\[
 F(a)-\binom M2\beta\gamma(1-\lambda+2\beta)^{M-2}.
\]
The earlier pair-only proof bounds the product of genuine
and false pair probabilities by \(\beta^2/12\) since their
probabilities \(b,f_2\) satisfy \(b+3f_2\le\beta\).
The replay compares this earlier debit with and without
the no-singleton factor. In all cases \(12\gamma<\beta\).
For the first-crossing search each additional loss is at
most \(M\beta^2/12\), which the increase of \(F\) exceeds
through the bracket. Powers use integer interval arithmetic
with outward rounding to 42 decimal places at each step.

### Results at \(\mu=.87\)

The full schedule uses \(W/n\) batches. Probabilities in
the table round down. The last column gives seconds per
acquisition at the first crossing, from the slowest through
the fastest doubling model. Charge 75 days of reserve,
1 ms per slot, and two proof paths each costing
\((4k-1)\cdot.0066899224+2k\,d\) seconds, for
\(k=83048208\) and \(d=0,.001,.0066899224\).
Parity also pays \(\log_2 n\) descent calls.

| Width | Output | Full floor | First batches | Before | At crossing | Seconds |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 4096 | List | .569789361617 | 1683 | .499850433736 | .500056277080 | 10922–12242 |
| 4096 | Scalar | .569788842517 | 1683 | .499850028475 | .500055871499 | 10922–12242 |
| 4096 | Parity | .558567437444 | 1736 | .499848846628 | .500048398801 | 10515–11787 |
| 8192 | List | .558636843295 | 868 | .499715838539 | .500115046280 | 21177–23737 |
| 8192 | Scalar | .558632468328 | 868 | .499712311401 | .500111513644 | 21177–23737 |
| 8192 | Parity | .535298295047 | 927 | .499962232070 | .500336078003 | 19554–21918 |
| 16384 | List | .535428898884 | 463 | .499340718748 | .500089336612 | 39700–44500 |
| 16384 | Scalar | .535390090406 | 463 | .499307009271 | .500055524786 | 39700–44500 |
| 16384 | Parity | .484958582974 | 535 | .499423391902 | .500071112426 | 33479–37527 |

At width 16384, using just the pair cap with the
no-singleton correction gives .535200937883 at the full
schedule and .499890725949 at 463 batches. The triple
bound saves one batch there. A scalar at the new crossing
requires 7,585,792 slots. The comparable 8192-slope plan
requires 7,110,656.

### Critical normalized mean at 8192 slopes and 1024 draws

The first passing grid value is one unit of \(10^{-18}\)
above each displayed lower endpoint. The brackets concern
the indicated probability bounds.

| Output and debit | Lower endpoint |
| --- | ---: |
| Complete list | .745245731685211609 |
| Scalar, pair bound only | .745466874012622132 |
| Scalar, pair bound and no singleton | .745362187506393482 |
| Scalar, triple bound and no singleton | .745255643822837438 |
| Parity | .796779047781211609 |

There is also a sharpness check under only the given
moment constraints. Put mass \(\beta\) on two marks,
\(\lambda-2\beta\) on one and \(1-\lambda+\beta\)
on zero, choosing the marked sets uniformly within each
size. This law saturates every pair cap, incurs no
triple and gives the list probability exactly for the
scalar before the common composite debit. Consequently
the scalar's worst-law threshold with that debit lies
between .745245731685211609 and .745255643822837439.
With zero pairs the list threshold would instead be
.693712415589211609 to the displayed precision.
These are sensitivity bounds. The actual mean for the
radius family remains unverified, and the price of
acquiring the scalar remains open.

## Reproduction

The pair-only pass used .12 CPU seconds, .19 wall
seconds and 19,890,176 bytes peak RSS on the M4.
The extended pass used .09 CPU seconds, .10 wall
seconds and 19,496,960 bytes peak RSS.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --python 3.12 python -B quadratic_line_radius_pair_check.py
~~~
