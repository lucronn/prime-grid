# Choosing a prime after jointly compressing the outer bits

## Result and observation model

On the [three independent equal rows](prime_norm_prefix.md)
with the wheel through \(2^{25}\), take 128 positions in
each row split in any fixed way among the low and high ends
of its anchor and slope words. Allow **one joint encoder**
of all 384 outer bits, before reading the middle bits.
Grant its output, every middle bit and unlimited computation
to a selector of one row and slot. This includes arbitrary
evaluation of potential completions. Only after the choice
can the actual hidden bits be used for identification and
proof. Assume Dirichlet GRH. Even granting free proof, the
success probability is bounded as follows.

| Information retained from the 384 bits | Prime proposal upper |
|---|---:|
| Arbitrary 100-bit message | .002215 |
| Arbitrary 378-bit message | **.496082** |
| All but one prescribed anchor bit per row, directly visible | .458399 |

The last estimate concerns a specific 381-bit encoding.
These are bounds on the **final proposal**, including policies
that change course after an inaccurate intermediate answer.
They complement the [root error test](prime_norm_section_shift.md).
The restrictions on which bits are processed first and what
is carried forward matter. Storing all 384 bits takes 48 bytes.
The result rules out specific ways of identifying or ignoring
sections. It leaves arithmetic that uses all the inputs open.

## A diagonal and an off-diagonal estimate

Put \(L=2^{21},\ v=.281715,\ K=2^{k+400},\ k=166096420\).
For a fixed context \(x\) of one row, write \(P_i(x,z)\)
for the actual prime indicator at slot \(i\) under middle
words \(z\). For every context
\[
             \Pr_z(P_i(x,z)=1)\le v/L .
\]
Indeed the fixed-slope argument in the [protocol](prime_norm_prefix.md)
still applies with step \(m2^u\), where \(u\) low anchor
bits are fixed. There are \(K'\ge K/2^{128}\) consecutive
middle-anchor indices, so the two-endpoint error is at most
\(2^{-243}\). The same upper logarithmic bound applies,
including an extra progression step at the end.

Two distinct contexts \(x,y\) under the same middle words
give label differences \(mh_i=m(h+it)\). At most one
slot has zero shift. Otherwise \(0<|h_i|<2^{k+401}\).
Fix the middle slope. In the middle anchor the two labels
are affine with the same step \(m2^u\). Take
\(Q=2^{83048000}\). At each prime \(2^{25}<p\le Q\)
simultaneous primality forbids \(\nu_p=2\) residues of
the middle anchor index, or one when \(p\mid h_i\).
Every label is larger than \(Q\).

For squarefree \(d\le Q\) supported on those primes, set
\(g(d)=\prod_{p\mid d}\nu_p/(p-\nu_p)\) and \(G=\sum_d g(d)\).
The [additive large sieve](https://doi.org/10.1112/S0025579300004708)
bounds the fraction of simultaneous primes by
\[
                       (1+Q^2/K')/G .
\]
To see the normalization, at \(p\) use the function one on
the allowed classes and \(-(p-\nu_p)/\nu_p\) on the others.
It has mean zero and mean square \(1/g(p)\). The product
over \(p\mid d\) is supported in Fourier space on primitive
frequencies of denominator \(d\), with total squared
coefficient norm \(1/g(d)\). On the set of simultaneous
primes it sums to that set's cardinality. Cauchy–Schwarz
therefore gives at least \(g(d)\) times the squared
cardinality in the frequency energy of the set. Include
\(d=1\) with the constant function. All frequencies are
separated by \(1/Q^2\) on the circle. The large sieve gives
the asserted bound.

For a short lower bound on \(G\), start with the sum of
\(1/(ab)\) over \(ab\le Q\). It is at least
\(\frac12\log^2 Q\) by summing \(\log(Q/a)/a\) and using
the integral. Impose \((a,m)=1,\ (b,mh_i)=1\).
Removing the disallowed prime powers in each variable
and summing them without the cutoff costs at most
\[
 (m/\varphi(m))^2
  \prod_{\substack{p\mid h_i\\p>2^{25}}}(1-1/p)^{-1}
 <31^2\exp\left(\frac{k+401}{25(2^{25}-1)}\right)<31^2(1.23).
\]
Group the remaining terms by the radical of \(ab\).
At a prime of \(h_i\) the local positive-exponent sum is
\(1/(p-1)\). Elsewhere it is
\((p/(p-1))^2-1\le2/(p-2)\). Thus the restricted sum
is at most \(G\). As \(Q^2/K'\le2^{-692}\), at every
nonzero shift the pair probability is below
\(b_*=7.15\cdot10^{-13}\). It follows for \(x\ne y\) that
\[
 E_z\sum_{i<L}P_i(x,z)P_i(y,z)\le
 B=v/L+Lb_*<.000001634 .                                  \tag{1}
\]
The possible coincident slot costs the first term.
This pair sieve itself uses no prime distribution assumption.

## Small summaries and omitted bits

Fix all independent coins. Given a message with preimage
of size \(s\), the actual outer triple is uniform in that
preimage. The three middle words are still independent of
one another and of this triple. Let \(p_j(x)\) be the
conditional marginal of context \(x\) in row \(j\).
For the observed middles the best possible success equals
the maximum over row and slot of
\[
                    q_{ji}=\sum_x p_j(x)P_i(x,z_j).
\]
By (1), after averaging over middles,
\[
             E\sum_i q_{ji}^2\le v\sum_x p_j(x)^2+B.
\]
With \(M\) possible messages and \(R=2^{128}\), the
message-averaged sum of squared marginals is at most
\(M/R\) per row. Indeed a fixed row value occurs in at
most \(R^2\) tuples in each cell, giving
\(\sum_x p_j(x)^2\le R^2/s\), and the cell weighs
\(s/R^3\). Cauchy–Schwarz now gives
\(\sqrt{3(vM/R+B)}<.002215\) at \(M=2^{100}\).

If just one fixed anchor bit per row is omitted, each
row has two contexts, and their difference is nonzero
at every slot. The best conditional score is at most
one half unless a slot is prime under both alternatives.
The probability of any possible prime is at most
\(1-(1-2v)^3\) by row independence. The probability of
a double hit is at most \(3Lb_*\). Thus the ceiling is
\((1-(1-2v)^3+3Lb_*)/2<.458399\). Here the missing bits
are chosen from the specified outer anchor positions.

## Joint encoding with six missing bits

Consider any one cell again. Define
\[
 Z_j=\max_x p_j(x)\,[\text{some slot is prime in row }j
                          \text{ under context }x].
\]
For any slot, if the largest live summand in \(q_{ji}\)
has size \(a\), then
\[
 (q_{ji}-a)^2\le q_{ji}^2-\sum_x p_j(x)^2 P_i(x,z_j)
\]
because the sum of squares is at most \(a q_{ji}\).
The right side counts only different-context coincidences.
By (1) its expected sum over all rows and slots is at
most \(3B\). Therefore
\[
             E\max_{j,i}q_{ji}\le E\max_j Z_j+\sqrt{3B}.
\]

Sort the conditional masses in each row in descending
order, appending zeros as needed. The probability \(Z_j\)
exceeds a threshold is bounded by \(v\) times the number
of masses above it, clipped at one. Thus \(Z_j\) is
stochastically dominated by a draw of the first four
masses with probabilities \(v,v,v,1-3v\), respectively.
The three draws can be independent because the actual
\(Z_j\) use independent middles conditional on the message.

Interleave the three sorted lists of four in descending
order, breaking ties consistently. Write \(c_{jr}\) for
the probability that row \(j\) at rank \(r\) wins the
three-way draw. It is that rank's probability times
the remaining probability in each other row just before
that entry. Set the coefficients outside the first four
to zero. The expected winning value equals
\(\sum_{j,r} c_{jr}p_j(r)\), or the average over the
\(s\) distinct outer triples in the cell of the sum
of their three coefficients.

For any two specified entries of different rows their
winning probabilities sum to at most \(P=1-(1-v)^2\).
Their win events are disjoint and contained in the
union of the two specified rank draws. Thus a triple
can exceed \(P\) only inside the \(4^3\) box. For every
interleaving, the [integer calculation](prime_norm_prefix_message.py)
gives
\[
 \sum_{r,t,u=1}^4(c_{1r}+c_{2t}+c_{3u}-P)_+
       \le 2(1-v)(1-2v)=.6271633649.
\]
Enumerate the \(12!/(4!^3\,3!)=5775\) words up to row
renaming. All probabilities have denominator dividing
\(10^{18}\). A maximizing order is 011222200011,
also found by an independent prime-researcher.

Each cell therefore contributes at most
\(P+.6271633649/s+\sqrt{3B}\) conditionally. Weight
by cell size and use at most \(2^{378}\) cells out of
\(2^{384}\) inputs. The result is
\[
          P+.6271633649/64+.002215<\mathbf{.496082}.
\]
A product cell with 1, 2 and 16 possible contexts in the
three respective rows has the maximizing order with
ties among its zeros. Its categorical comparison already
gives \(P+.6271633649/32>.50366\) before the collision
debit. This limits the five-missing-bit argument. It
does not show that any such message achieves half odds.

## Checks

The 24 small sieve comparisons included 23 single-root
cases, 198 radical groups and 1,428 simultaneous primes.
The 28 pairs of toy contexts had ten coincident slots
and 648 paired hits over the common completions. Ten
joint buckets of sizes 27, 53 and 54 passed 3,840
weighted collision checks. Revealing a row's prime
presence as a message after seeing the middles changes
the conditional law, demonstrating where the order of
observations enters. The repetition used for these
checks estimates no physical prime rates.

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_prefix_message.py
~~~

One low-priority M4 run used .16 CPU seconds, .23 wall
seconds and 28,557,312 bytes peak RSS.
