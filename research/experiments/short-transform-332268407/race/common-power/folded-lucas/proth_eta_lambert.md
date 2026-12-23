# One five-bit divisor sum per candidate

A common random seed and one coefficient modulo 29 per candidate
suffice for a one-sided search of the [5,826,647 clean labels](proth_eta.md).
Every prime passes. With a squarefree mask the chance **over the seed**
of even one composite passing anywhere on this fixed list is below
**2.171%**, without a factor-distribution hypothesis. The ordinary
version uses two periodic Jacobi weights and incurs a separate risk
from repeated factors.

The coefficient is still expensive. The current direct extraction
requires enumeration or factorization. The 4.5-second allowance per
label below is a performance requirement. [Replay](proth_eta_lambert.py)

## One seed for every position

Take \(n=1+2^m(2+3t)\), \(m=332192807,\ 0\le t<2^{26}\).
Draw one integer \(s\) uniformly from \([0,2^{m+28+64})\) and put
\(B=4s+1\). Compute
\[
 L_B(n)=\sum_{\substack{d\mid n\\ (3/d)=1}}
                \mu^2(d)\,(-B/d)\pmod {29},                         \tag{1}
\]
using Jacobi symbols. The ordinary variant omits \(\mu^2(d)\).
Keep only value 1, and reject any resulting label with
\(1<\gcd(B,n)<n\). The gcd can wait until after the coefficient.
Since \(n=17\bmod24\), \((3/n)=-1\). For a prime only \(d=1\)
contributes, even if \(n\mid B\).

This follows from the [randomized signed probes](proth_eta_probes.md)
by summing over the kernel of a character. At any odd target
coprime to 3 the ordinary coefficient equals \([q^n]\) of
\[
 \frac12\sum_{d\ge1}
       \left((-4B/d)+(-12B/d)\right)\frac{q^d}{1-q^d}.
\]
Here the symbols are Kronecker symbols, zero at even denominators.
Each odd coefficient is the sum of two periodic divisor weights
divided by two. For the masked form multiply each row by \(\mu^2(d)\).

## Why the first possible collision needs 29 different primes

Write \(n=\prod_{j=1}^r p_j^{e_j}\) and first assume \(\gcd(B,n)=1\).
The \(r\) signs \(z_j=(3/p_j)\) are not all positive since
\(\prod z_j^{e_j}=-1\). The squarefree divisors in (1) are precisely
the binary vectors \(v\) with \(\prod z_j^{v_j}=1\). This is a
hyperplane of dimension \(r-1\). Put \(w_j=(-B/p_j)\).
Summing \(\prod w_j^{v_j}\) over that hyperplane gives the exact integer
\[
 \begin{cases}
 2^{r-1}, & w=(1,\ldots,1)\ \text{or}\ w=z,\\
 0, & \text{otherwise}.
 \end{cases}
\]
Indeed, in the second case translation by a vector with negative
sign pairs all terms with opposite signs. Since 2 has order 28
modulo 29, acceptance requires \(r=1\bmod28\).
A proper prime power is impossible on the batch. A square is
excluded modulo 3. For an odd power \(p^e\), the quotient
\((p^e-1)/(p-1)\) is odd, so \(2^m\mid p-1\), impossible for
\(e\ge3\) because \(n<2^{2m}\).

For a uniform seed modulo \(n\), conditional on a unit \(B\),
the signs \(w_j\) are independent fair signs by CRT. Thus any
composite with a chance to pass has \(r\ge29\) and probability at
most \(2^{1-r}\le2^{-28}\). The event \(n\mid B\) adds at most
\(1/n<2^{-100}\). The actual common draw is within \(2^{-64}\)
of uniform modulo each \(n\), by counting the lengths of the
residue progressions and using invertibility of 4. A union bound
gives
\[
 5826647(2^{-28}+2^{-64}+2^{-100})<0.02171 .
\]
This estimate permits arbitrary dependence between labels.
For the ordinary sum it applies to squarefree candidates. The mask
removes repeated-factor errors. If binary parity can be computed
directly, the unweighted masked divisor count modulo two is already
exact. The randomization supplies an odd-characteristic alternative.

## Time and probability assumptions

The [prime-density and joint bounds](proth_eta.md) through order
12 give probability above 0.58028 of a prime in the clean list
by the same Bonferroni calculation as the
[signed test](proth_eta_probes.md). Subtracting the seed risk gives
a modeled floor of **55.85%**. In the ordinary version charge all
repeated factors on the clean list at the modeled rate
\(5826647/(7\cdot2^{28})\), leaving **55.54%**. These two discovery
estimates depend on the corresponding hypotheses for the fixed list.
The seed bound for (1) does not.

At 4.5 seconds per candidate inclusive of overhead, selection plus
1,000 seconds of setup and two projected proof slots of 2,256,001
seconds costs 30,732,913.5 seconds. On the event counted above any
survivor is prime, so the slots suffice for a Proth proof and its
independent repetition. Hardware timing at full size remains open.

## Controls

The replay expanded both Lambert sums through the first 10,000
indices \(24k+17\) and compared them with independent divisor
enumeration. They retained all 2,657 primes. Among coprime inputs
the ordinary sum retained 209 composites. The masked sum retained
the two proper prime powers \(17^3,41^3\), which are outside the
Proth batch. It also tried all 32 sign patterns on a five-prime
example. Two collide modulo 5 and none modulo 29. A two-state
recurrence checked 32 chosen patterns on a 29-prime product,
including both exceptional patterns. Small checks used about
0.62 CPU seconds in a low-priority Mac process.

~~~sh
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_lambert.py
~~~
