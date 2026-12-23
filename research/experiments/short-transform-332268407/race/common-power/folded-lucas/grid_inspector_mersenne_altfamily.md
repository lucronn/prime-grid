# A 27-round primorial certificate and its cost

Let \(Q\) be the product of all primes through 76,800,000.
The \(2^{27}\) candidates
\[
           N_j=1+Q^2(Q-j),\qquad 1\le j<2^{28},\quad j\text{ odd}
\]
all have more than 100 million decimal digits. A deterministic
primality certificate for any one of them takes **27 parallel
rounds of full-width modular products**, then one gcd. It assumes
the candidate and residues are already available.

The verifier performs **221,573,523 products**. Its supplied
residues in fixed-width format take at least 186.65 TB. In the
direct-power model below even the best depth-27 schedule forcing
an order above the cube root requires over 170 TB in that format.
Ordinary witness production takes a full-length powering path.
These costs rule out using the short parallel depth as the
discovery speedup.
[Replay](grid_inspector_mersenne_altfamily.py) ·
[Earlier witness list using 23 large primes](grid_record_gfn.md)

## The order test

Write \(N=N_j\). Supply one residue \(0\le y_q<N\) for each
odd prime \(q\mid Q\). Accept exactly when
\[
       y_q^q=1\bmod N\quad\text{for every q},\qquad
       \gcd\left(N,\prod_q(y_q-1)\right)=1 .
\]
At each prime divisor of N, each residue has order q.
The prime divisor is odd, so it is one modulo the full Q.
This holds also for every product of prime divisors, with
multiplicities. A composite would then require
\[
 N=(1+aQ)(1+bQ),\qquad
 abQ+a+b=Q(Q-j),\qquad a,b\ge1 .
\]
But \(a+b\) would be a positive multiple of Q and
\(a+b\le ab+1\le Q-j<Q\). Conversely, at a prime N the cyclic
unit group has order divisible by Q and supplies the witnesses.
The criterion needs only the given list of small primes and the
candidate formula.

For odd q of bit length l, compute adjacent powers of \(y_q\).
Start with the powers one and two. At each internal exponent bit,
from powers b and \(b+1\) compute power \(2b+1\) by multiplication
and either \(2b\) or \(2b+2\) by a simultaneous square. The final
bit is one, requiring just the middle product. This takes l rounds
and \(2l-2\) products. Independently reduce the product of all
differences modulo N in a balanced tree. With 4,493,462 leaves its
depth is 23. The longest q has 27 bits. The product count includes
all internal nodes in the tree. Reconstructing N, input checks,
communication and the terminal gcd are additional.

## A lower bound within this certificate format

Consider independent power checks \(z_i^{e_i}=1\bmod N\) on
supplied residues. Permit further checks confirming exact order.
Suppose the combined order used in the proof must exceed
\(N^{1/3}\). Each power is built from its base and the identity
by binary products. A depth d circuit has exponents at most \(2^d\)
by induction. This model allows repeated uses of computed powers.
Extra supplied checkpoints connected by separate local identities,
other primality criteria and compressed witness formats fall outside
the bound.

At depth 26 the joint order divides
\(\operatorname{lcm}(1,\ldots,2^{26})\). The largest contributing
power of each prime is at most \(2^{26}\). The sieve therefore
bounds the base-two logarithm by
\[
        26\,\pi(2^{26})=26\cdot3,957,809=102,903,034.
\]
It falls below \(\log_2(N)/3\). Our Q exceeds the cube root
because \(N=Q^3-jQ^2+1<Q^3\). Thus 27 rounds are optimal in
this model. At depth 27, w independently supplied order witnesses
give joint order at most \(2^{27w}\). Consequently
\[
 w>\frac{332317346}{81},\qquad w\ge4,102,684 .
\]
At one full residue per witness this is at least
170,424,132,294,583 bytes. The actual list takes at least
186,656,920,773,981 bytes. These count bits delivered to the
verifier, even if it streams the list.

## Size and discovery cost

The replay sieves the full interval, including 4,493,462 odd
primes ending at 76,799,971. To enclose the size of their product
it bins the primes in each dyadic interval \([2^k,2^{k+1})\),
\(k\ge8\), into 256 intervals with endpoints \(i2^{k-8}\).
At either endpoint \(\lfloor512\log_2 i\rfloor\) is obtained
from the bit length of \(i^{512}\). Round lower endpoints down
and upper endpoints up in these units, count small primes
individually and include two. This proves
\[
 110772449\le\log_2 Q<110799522,\qquad
 332317346<\log_2(N-1)<\log_2 N<332398566 .
\]
Here \(Q-j>Q/2\), and \(10^{500}<2^{1661}\) certifies the size.

For a prime N and a uniform base z in its unit group, take
\(y_q=z^{(N-1)/q}\). The failure probability at q is \(1/q\).
Using 48 independent bases and retaining any success separately
at each q bounds the chance of a missing witness by
\(\sum_{r\ge2} r^{-48}\le2^{-48}(1+2/47)\).
Even if bases and intermediate values are shared, any ordinary
addition chain explicitly reaching a single exponent \((N-1)/q\)
needs at least 332,317,320 products since \(q<2^{27}\).

All labels are one modulo Q. As a scale estimate, assume independent
prime probabilities \(1/(V\log N)\) with
\(V=\prod_{q\le76800000}(1-1/q)\approx0.03092278\).
At the two size bounds this gives 4,937,220 to 4,938,427 trials for
50%, about 6.39 seconds each in one year before confirmation.
The probability assumption is heuristic. The witness production and
verification counts explain why parallel depth alone cannot justify
a full-size search here.

## Controls

For primorials through 11, 17, 23 and 29 the replay tested every
odd j below 512. It tried bases 2 through 33 for the supplied powers.
All 1,024 decisions agreed with FLINT, including 131 primes.
Replacing a single witness by one caused 800 rejections across the
accepted lists. The size sieve, arithmetic and controls took 0.248
CPU seconds excluding imports on one low-priority M4 thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_mersenne_altfamily.py
~~~
