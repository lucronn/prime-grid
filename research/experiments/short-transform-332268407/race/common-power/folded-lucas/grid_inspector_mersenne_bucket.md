# One rational window rejects over 97.2% of composites per draw

For each fixed screened composite \(M=2^p-1\), a fresh draw gives a
zero with probability above 97.2%. Every prime gives one on every
draw. This is a one-sided rejection test on the
[folded subset row](grid_inspector_mersenne_subset.md). Its window
needs only two integers of at most **94 bits**. The proof covers
repeated prime factors and uses the recorded trial-depth bound.

The window sum is the expensive step. I evaluated it without
constructing the row by using four quadratic floor sums. At the
inspector exponent **334,424,399** this algorithm would require
\(2^{222949599}\) blocks. An implementation costing 12.8 seconds
per draw including setup would fit the [one-year model](grid_inspector_mersenne_budget.md)
with adaptive stopping and two proof runs. This is a target.
[Replay](grid_inspector_mersenne_bucket.py)

## The test

Take \(332192831\le p<10^9\) prime. Choose \(\ell\) uniformly from
the primes in \([2^{63},2^{64})\), then b uniformly from
\(1,\ldots,\ell-1\). With braces denoting fractional part, put
\[
 h(d)=\left\lfloor p\{bd/\ell\}\right\rfloor,\qquad
 c=p-1-h(M),\qquad x=\{b/\ell+c/p\}.
\]
Only \(M\bmod\ell\) is needed to choose x. Write \(D=p\ell\) and
\(s=Dx\). Compute the XOR of the binary row \(R_p\) over addresses r
with \(r/M\) in the cyclic interval \((x,x+1/p]\).
The endpoints are off the address grid since \(\ell\nmid bM\).
Set
\[
 u=\lfloor Mx\rfloor,\qquad v=\lfloor M(x+1/p)\rfloor .
\]
The window is \(u+1,\ldots,v\) modulo M. It contains
\(L=(M-1)/p+1\) addresses, an odd number. In particular a prime
always passes.

### Why a composite almost always fails

Use the exact subgroup decomposition of the row. Let \(\mathcal D\)
contain each \(d=q^i\) with \(q=3\bmod4\) prime and \(1\le i\le v_q(M)\).
For each d the contributing points are \(j/d\) on the circle. All
these d and M are one modulo \(2p\) by the order of two. Therefore
\[
 \begin{aligned}
 \lfloor d(x+1/p)\rfloor-\lfloor dx\rfloor
 &= (d-1)/p + [\{dx\}\ge1-1/p],\\
 [\{dx\}\ge1-1/p]&=[h(d)=h(M)].
 \end{aligned}
\]
The base term is even. Thus the answer is precisely
\(\bigoplus_{d\in\mathcal D}[h(d)=h(M)]\). The same formula at
\(d=M\) establishes the window length. Only the proof uses
\(\mathcal D\).

At a composite every d is proper by the Mersenne prime-power
exclusion. There are at most \(p/76\) terms since each prime divisor
exceeds \(2^{76}\). For any one d fewer than \(p/63\) primes in
the draw range divide \(M-d\). The
[Rosser–Schoenfeld inequalities](https://doi.org/10.1215/ijm/1255631807)
give more than
\[
       \frac{2^{64}}{\log(2^{64})}-
       \frac{1.25506\cdot2^{63}}{\log(2^{63})}>1.5\cdot10^{17}
\]
primes there. For every other draw of the prime,
\(b(M-d)\bmod\ell\) is uniform among nonzero residues. A bucket match
forces distance below \(\ell/p\) to a multiple of \(\ell\), with
probability at most \(2/p\). A union bound on all d gives
\[
 \Pr(\text{composite passes})
 \le\frac{2}{76}+\frac{10^{18}}{76\cdot63\cdot1.5\cdot10^{17}}
 <0.028 .
\]
This is over the random choices for a fixed candidate. It requires
no heuristic about the distribution of the divisors. The recorded
trial depths enter the probability bound. Primes pass independently
of those depths.

## Three ways to read the bit

1. Sum the folded row on the circular interval. The direct
   implementation uses one bit per address.
2. Group the **already folded** coefficients by
   \(j=(-M)^{-1}r\bmod D\). Then XOR the bins
   \(s,\ldots,s+\ell-1\bmod D\). Indeed the row is invariant under
   the unit multiplier D by its subgroup formula. On writing
   \(r=[Da]_M\) we have \(j=\lfloor Da/M\rfloor\), which selects
   exactly the desired addresses a. This only needs the canonical
   coefficients reduced to D bins. Reducing the unwrapped polynomial
   directly uses a different wrap rule.
3. For any integer z write
   \[
         B(z)=\sum_{j=0}^{(M-1)/2}\left\lfloor (j^2+z)/M\right\rfloor.
   \]
   The answer is
   \[
   [v\ge M]+B(v)-B(u)+B(-u-1)-B(-v-1)\pmod2.
   \]
   The first difference counts negative squares and the second
   counts positive squares. The \(j=0\) terms cancel and the leading
   bit accounts for the constant coefficient in the signed square
   formula. The [tangent block routine](principal_mersenne_parity_blocks.py)
   takes the four offsets at once on blocks of \(2^{\lfloor p/3\rfloor}\)
   consecutive j, with a rational approximation to the slope and
   quadratic boundary corrections. It visits exactly
   \(2^{p-1-\lfloor p/3\rfloor}\) blocks, even on a composite.

An evaluation based on sparse Fourier support also faces a limit.
For \(a=u+1\) the window polynomial
\(W(X)=X^a(1+\cdots+X^{L-1})\) is nonzero on all M-th roots in
characteristic two because L is odd and \(pL=M+p-1\) is coprime
to M. On reflection \(W(X)+W(X^{-1})\) vanishes only at one.
Indeed put \(r=[pbM]_\ell\), so
\(\{Mx\}=(p-1+r/\ell)/p\). Then
\[
 D(2a+L-1)-M(2s+\ell)=\ell-2r.
\]
This nonzero integer has absolute value below \(\ell\), smaller
than every prime divisor of M. Hence \(2a+L-1\) is coprime to M,
and the new multiplier \(1+X^{-(2a+L-1)}\) kills just that root.
This only bounds a method that prunes zero frequencies.

## Early stopping and the budget

Take the 2,032,620 [selected exponents](grid_inspector_mersenne_budget.md)
in descending order. Stop each composite on its first zero. After
ten consecutive ones perform Lucas–Lehmer verification and an
independent repeat for a prospective prime. Use fresh independent
randomness across draws and candidates. For the budget calculation
charge any composite reaching ten draws with ten ones as a schedule
failure. A union bound puts that probability below
\(2032620\cdot0.028^{10}<6.1\cdot10^{-10}\).

At any prefix of i candidates before a prime, extra draws beyond one
per composite are dominated by a sum of i independent geometric
failure counts at pass probability \(f=0.028\). The log moment
generating function per candidate at \(t=0.2\) is
\(\log((1-f)/(1-fe^t))<0.032t\). Except with probability
below \(2032620e^{-80}<4\cdot10^{-29}\), every prefix uses at
most \(1.032i+400\) draws by the exponential Markov inequality.
Allow ten more for the first prime. At 12.8 seconds each,
\(12.8\cdot1.032<13.28\) and the extra 410 draws cost 5,248
seconds. The original schedule had at least 97,517 seconds spare
after two modeled confirmation runs, leaving over a day.

Subtracting the two schedule risks from the reference discovery
probability 0.500000124861 gives over 0.5000001242. This conditional
forecast is highly sensitive to the prime probabilities, throughput
and the assumed availability of an evaluator. No complete window
evaluation at prize size has reached that runtime.

## Small checks

The deterministic replay uses pseudorandom draws for reproducibility.
All 1,536 draws across the six small Mersenne primes passed. At p = 11
the composite passed 24 of 256 draws and at p = 23 it passed 11.
These smaller examples have different trial depths. All 2,048
readings matched the independent bucket formula. There were 43
block evaluations and 648 projection comparisons with full rows.

At p = 23 one block-based reading took 308.17 ms on one low-priority
M4 thread. The Lucas–Lehmer decision took 1.18 microseconds averaged
over 10,000 repetitions. Setting up the 94-bit endpoint at exponent
334,424,399 averaged 19.42 microseconds over 1,000 trials, including
prime selection. The replay including the following controls took
2.83 CPU seconds.

## Why reducing the squares directly to D fails

For a signed square \(z=\pm j^2\), write \(z=qM+r\) with \(0\le r<M\).
The exact bin is \((-M)^{-1}r=(-M)^{-1}z+q\bmod D\). Dropping the
quotient q looks attractive. Both signs repeat after D steps, and
every full period cancels by pairing j with \(-j\) and cancelling
the two zero terms. Only \(((M-1)/2)\bmod D\) pairs would remain.

I compared this shortcut with the correct cyclic row at all prime
exponents from 3 through 23, all odd primes \(\ell\le31\) coprime to
pM and every allowed b. The shortcut **rejected 401 of 794 prime
readings**. It changed 117 of the 232 correct composite rejections
into passes, and one of the ten composite passes into a rejection.
These small examples test the algebra rather than the probability
bound. A full-width choice of \(\ell=2^{64}-59\) also fails. With
\(p=13\) and \(b=17076269985196678494\), chosen to make
\(bpM=-2\bmod\ell\), the shortcut returns zero at the prime 8191.
The quotient correction is essential.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_mersenne_bucket.py
~~~
