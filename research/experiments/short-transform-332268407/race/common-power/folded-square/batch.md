# One modulus and at most 28 parity queries for a Riesel block

Use
\[
 m=332192808,\quad H=m+30,\quad
 n_j=(2^{30}+1+6j)2^m-1,\qquad 0\le j<L=2^{27}.
\]
Each input lies strictly between \(2^H\) and \(2^{H+1}\) and has
**100,000,009 decimal digits**. A single integer \(M\), specified
below, gives an exact parity query for every suffix:
\[
 \boxed{ C_M(\lfloor M/n_j\rfloor)\bmod2
   =\#\{i\ge j:n_i\ {\rm prime}\}\bmod2 . }
\]
Here \(C\) counts [squares in a band around zero](proof.md). This
reduces the number of answers required. The cost of obtaining those
answers at scale is open.

## Forming the modulus without knowing any factors

Let \(D\) be \(L!\) with all factors of 2 and 3 removed. Set
\[
 M=\frac{\prod_{j=0}^{L-1} n_j}{D}.
\]
The same construction works on any contiguous subinterval, replacing
\(L\) by its length. All inputs are 7 modulo 24. For a prime \(q\ge5\)
and each exponent \(a\ge1\), the indices divisible in value by \(q^a\)
occupy one residue class since the step \(6\cdot 2^m\) is a unit.
Their count differs from \(\lfloor L/q^a\rfloor\) by zero or one.
Summing those differences proves both integrality and
\[
 0\le v_q(M)\le \max_j v_q(n_j).
\]
Thus \(M\) divides the least common multiple. A prime input occurs
exactly once in \(M\) since it exceeds \(L\) and no other input in
this size interval is its multiple.

The inputs cannot be proper prime powers. Even powers conflict with
7 modulo 8. For \(q^e=n_j\) with \(e>1\) odd, the quotient
\((q^e+1)/(q+1)\) is odd, giving \(2^m\mid q+1\). But
\(2^m-1>\sqrt{n_j}\). Every prime power dividing a composite input
is therefore at most \(n_j/5<2^H\). The prime powers dividing \(M\)
above the cutoff \(2^H\) are precisely the prime inputs, all 3 modulo 4.
Applying the interval identity with \(b=n_j\) gives the boxed result.
The same proof works with the LCM of a subset in place of \(M\).

## Selecting an index

Divide the block into the following 28 groups in order from right to left:
\[
 2^{25}+1,\quad 2^{25},\quad 2^{25},\quad 2^{24},\quad 2^{23},\ldots,2,1 .
\]
Query the suffix at the start of each group until the response is odd.
The group just added must then be odd. If every response is even, the
block is inconclusive. With an odd interval in hand, the suffix starting
at its right boundary has even parity.
The suffix at its midpoint therefore gives the parity of the right
half. Keep that half if odd, otherwise keep the left half, preserving
the invariant. The group at probe \(i\) has at most \(2^{28-i}\)
positions, so bisection needs at most \(28-i\) additional answers.
The sole remaining index is prime if the answers were exact.
The procedure uses at most 28 answers
from the same modulus. An interval with two primes can be missed when
both are in the same group.

With independent probability \(p_0\) per input the chance of at least
one odd group is
\[
 1-\prod_i \frac{1+(1-2p_0)^{s_i}}2
\]
for group sizes \(s_i\). At \(p_0\approx3/\log n_j\) for candidates
coprime to six it lies between **76.2848% and 76.2849%** using the
two size endpoints. Two equal halves would give 65.54% at the same
worst-case query budget. Smaller groups separate more pairs of primes.
The model assumes independent
prime events, exact queries and enough time to run all of them.
Correlations or a different density can change the estimate.

For this fixed rule of probing consecutive groups until the first
odd answer and then bisecting, the sizes maximize that model probability.
Indeed the log of the even probability is strictly convex in group size
for \(0<p_0<1/2\). Transferring one position from a larger group to a
smaller one lowers the total log miss probability whenever they differ
by at least two and the smaller group has capacity. The above sizes
equalize all groups up to rounding or their individual capacities.

## Independent proof for a selected index

Set \(V_0=2,\ V_1=4,\ V_{s+2}=4V_{s+1}-V_s\). For a selected input
\(n=n_j\), a deterministic Lucas test is
\[
 \boxed{n\text{ prime}\ \Longleftrightarrow\
           V_{(n+1)/4}=0\bmod n.}
\]
Write \(\alpha=2+\sqrt3\), with inverse \(2-\sqrt3\), so
\(V_s=\alpha^s+\alpha^{-s}\). For prime \(n\equiv7\bmod24\),
\((3/n)=-1,\ (2/n)=1\). Thus \(\alpha^n=\alpha^{-1}\) and
\((\alpha+1)^2=6\alpha\). Taking powers gives
\(6=(\alpha+1)^{n+1}=6^{(n+1)/2}\alpha^{(n+1)/2}\),
so \(\alpha^{(n+1)/2}=-1\). Conversely a zero trace forces the
same equality at every prime divisor \(q\). The order of \(\alpha\)
there has 2-part \(2^m\) and divides \(q-(3/q)\) by Frobenius.
Hence \(q\ge2^m-1>\sqrt n\), proving primality.
The initial odd multiplier can be processed by a Lucas ladder, then
each remaining doubling is \(V_{2s}=V_s^2-2\). Timing this single
proof on prize-size Riesel inputs remains open.

## A shared calculation without the large product

There is a way to obtain every suffix bit using one output bit per
candidate plus a few ordinary candidate-sized integers. For \(n_i\)
the number of unordered coprime factorizations is
\(2^{\omega(n_i)-1}\), since a whole prime power must go to one side.
The parity is the prime indicator here by the exclusion of proper
powers. This is also \(C_{n_i}(1)\bmod2\) by the Chinese remainder
theorem applied to the roots of unity. Thus the aggregate answer
at \(n_j\) is the XOR of these bits from position \(j\) to the end.

Write \(Q=2^m,\ k_{\min}=2^{30}+1,\ k_{\max}=k_{\min}+6(L-1)\).
Initialize all bits to one for the trivial pair. For every \(a>1\)
coprime to six and below \(\sqrt{k_{\max}Q-1}\), form
\[
 b_0=-a^{-1}\bmod Q,\qquad k_0=(ab_0+1)/Q.
\]
All possible \(b,k\) with \(ab=kQ-1\) have
\(b=b_0+tQ,\ k=k_0+ta\). Restrict \(k\) to the allowed interval
and \(k\equiv5\bmod6\), giving a single progression of step \(6a\).
For each occurrence with \(b>a\) and \(\gcd(a,b)=1\), toggle the
bit at \((k-k_{\min})/6\). Every nontrivial coprime factorization
appears once. The inverse uses \(x\gets x(2-ax)\) with successively
doubled precision starting at \(x=a\bmod8\) for odd \(a\).

The [bounded implementation](stream.cpp) uses \(m=26,\ k_{\min}=2^{24}+1\)
and \(L=2^{21}\), so every input has 51 bits. It checked 14,796,112
possible smaller factors and toggled 10,336,288 times. Its 256 KiB
bitmap matched **all 2,097,152 independent FLINT decisions** including
179,470 primes. In groups of 16, 101,544 groups contained primes.
The selection rule identified one in 95,146 groups, each independently
proved with the Lucas test. On the recorded run the scan took 0.357 s
and the separate FLINT pass took 0.505 s, with compilation and the
selection checks outside those times. [Replay](stream.py) · [Record](stream.json)

## Cost and checks

The modulus has more than \(L(H-27)\) bits because \(D<L^L\) and
fewer than \(L(H+1)\) bits. Just storing it densely would take over
**5.57 petabytes**. Direct enumeration would visit \((M-1)/2\)
indices per pass. Even with free final verification, the one-year
target at 28 queries allows roughly 13 days per answer. The shared
scan replaces the dense product with a 16 MiB target bitmap plus
arithmetic workspace. It still visits over \(2^{166096417}\)
possible smaller factors since \(H/2=166096419\) and one third of
integers are coprime to six. The open operation is evaluating the
aggregate parity without enumerating those factors.

[batch.py](batch.py) checks all 1,019 contiguous blocks at four
small heights, comparing 14,487 suffix answers by the prime-power
formula against independently tested inputs. It directly enumerates
squares for the 60 block moduli below three million. The fixed Lucas
test agreed with FLINT on 58 candidates, including 15 primes. Four
further LCM examples directly exercise selection and missed even
groups. Exhaustive checks of all 65,812 occupancy patterns on two,
four, eight and sixteen positions verify the query bound and
selection rule. [Results](batch.json)

~~~sh
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B batch.py
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B stream.py
~~~
