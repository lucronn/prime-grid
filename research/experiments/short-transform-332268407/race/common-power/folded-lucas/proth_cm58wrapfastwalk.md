# Fast-forwarding a random product modulo a Proth label

For the chain
\[
 B(x,y)=\frac{\gcd(x,n)}n[\gcd(x,n)\mid y],
\]
one step multiplies by a uniform independent residue modulo \(n\).
There is a time-compressed sampler **given the prime factors**.
On a [sieved prize-size label](proth_cm58wrapchirp.md), two
Poisson means per distinct prime give an endpoint within
\(4.25\cdot10^{-12}\) total variation at every dyadic time.

The converse gives a computational target. If one could sample
the same endpoints without the factors to even \(1/1024\) total
variation, **at most 30 adaptive samples would find a proper
factor of any composite in the pool with probability above
two thirds**. A trial returns a checked divisor or is inconclusive.
[Replay](proth_cm58wrapfastwalk.py)

## One sample per search node

Start at one and write \(X_t\) for the product of \(t\)
multipliers. Define
\[
 A(t)=\Pr(\gcd(X_t,n)=1)=(\varphi(n)/n)^t,\quad
 Z(t)=\Pr(X_t=0),\quad S(t)=1-A(t)-Z(t).
\]
Assume odd \(n\) has at least two distinct prime factors.
This covers the composite labels \(n=1+29s^2 2^M\) with
\(s\equiv1\bmod6,\ 29s^2<2^M\). Squares are impossible modulo
three. If \(n=a^b\) with odd \(b\ge3\), the quotient
\((a^b-1)/(a-1)\) is odd, giving \(a\ge1+2^M\) and hence
\(a^b>n\).

Partition the prime divisors into two nonempty groups. The
events of staying a unit on the two groups are independent
by CRT. If their probabilities are \(u,v\), then \(uv=A\).
Reaching zero requires losing unit status on both groups, so
\[
          Z\le(1-u)(1-v)\le(1-\sqrt A)^2,\qquad
          S\ge2\sqrt A(1-\sqrt A).                          \tag{1}
\]
The inequalities allow repeated prime divisors.

Let \(J=\lceil\operatorname{bitlength}(n)/2\rceil\). Search the
integer interval \([0,J]\) using the following rule.

1. At midpoint \(j\) draw one endpoint at time \(2^j\). Return
   its GCD with \(n\) immediately when proper.
2. A unit moves the lower endpoint to \(j+1\). A zero moves
   the upper endpoint to \(j-1\). Continue on the reduced
   interval.
3. When the interval is empty, try one fresh sample at each
   of the two adjacent endpoints that lie in \([0,J]\).
   Return a proper GCD if obtained.

To bound success, define the hidden target \(j_*\) as the last
\(j\) with \(A_j=A(2^j)\ge9/64\), or zero if none qualifies.
Since the least prime divisor is at most \(\sqrt n\),
\[
       A_{J+1}\le\exp(-2^{J+1}/\sqrt n)\le e^{-2}<9/64.
\]
Using \(A_{j+1}=A_j^2\), the target has \(9/64\le A_{j_*}<3/8\)
when the qualifying set is nonempty. Equation (1) gives
\(S_{j_*}\ge s_0=15/32\) by the endpoints of this interval.
In the empty case \(S(1)=1-A(1)-1/n>55/64-1/n\) is even
larger since \(n\ge15\).

For \(j<j_*\) write \(x=\sqrt{A_j}>\frac35\). At this early
time, \(S_j/(1-A_j)\ge2x/(1+x)>3/4\).
For \(j>j_*\) we have \(x<3/8\). At this late time,
\[
 \frac{S_j}{1-Z_j}=1-\frac{A_j}{1-Z_j}
       \ge\frac{2(1-x)}{2-x}>\frac34 .
\]
Thus at either kind of non-target node, if the desired branch
has probability \(q\) (unit when early, zero when late), the
immediate chance of a factor is at least \((3/4)(1-q)\).
Any lower bound \(b\le3/4\) on success after the desired branch
therefore propagates back to the current node by
\(S_j+qb\ge b\).

After the target is probed unsuccessfully, it lies just outside
the remaining interval. The desired branches preserve this
adjacency until the final retries. Backwards induction gives
at least \(s_0\) additional chance of success after either
unsuccessful outcome at the target. The bound at the target
is consequently \(1-(1-s_0)^2=735/1024<3/4\). The same
induction propagates this guarantee to the initial node.
The algorithm uses no estimates of \(A_j,Z_j\) or \(j_*\).

For the prize labels \(M=332192807\) and
\(\operatorname{bitlength}(n)\le M+63\). This gives
\(J\le166096435\) and at most
\(\operatorname{bitlength}(J+1)+2=30\) samples. With fresh
randomness and endpoint error at most \(1/1024\) for every
query, sequential coupling costs at most \(30/1024\) in
success probability, leaving at least \(705/1024>2/3\).
A true prime can never yield a proper GCD.

For a semiprime \(n=pq,\ p<q\), even a single sample at
\(t=\lfloor\sqrt n\rfloor\) succeeds with probability at least
\(1/e\). At this time \(p\le t\le q-1\), so
\(u=(1-1/p)^t\le1/e\) and \(v=(1-1/q)^t\ge1/e\).
The exact success \(u+v-2uv\) is increasing in \(v\) over
this range, and at \(v=1/e\) it is at least \(1/e\).

## A fast-forward sampler given the factors

For \(p^a\parallel n\), let \(V_p\) be the exponent of \(p\)
in \(\gcd(X_t,n)\). A single multiplier contributes an exponent
with tail \(p^{-j}\) through \(j=a\). Equivalently add independent
geometric counts, then cap their sum at \(a\). The local counts
for different primes are independent. For \(v<a\),
\[
 \Pr(V_p=v)=\binom{t+v-1}{v}(1-1/p)^t p^{-v}.
\]
The remaining mass is at \(a\). Given \(d=\prod p^{V_p}\),
sample the endpoint as \(d u\), where \(u\) is a uniform unit
modulo \(n/d\), returning zero when \(d=n\). This follows from
invariance of the product law under multiplication by a unit,
which acts transitively within each GCD class.
For a general initial \(x\), set \(d_0=\gcd(x,n)\); simulate
modulo \(n/d_0\) from one and multiply the result by \(d_0\)
for any \(t\ge1\).

To skip the \(t\) draws, expand the probability generating
function of the uncapped sum,
\[
 \left(\frac{1-p^{-1}}{1-z/p}\right)^t
     =\exp\left(\sum_{r\ge1}\frac{t}{r p^r}(z^r-1)\right).
\]
Hence \(V_p=\min(a,\sum_{r\ge1}rZ_r)\) in distribution for
independent Poisson variables with means \(t/(r p^r)\).
Let \(\mu=t/p\). Keeping only \(Z_1, Z_2\) can change the
capped answer only if an omitted variable is positive and
\(Z_1<a\). By independence this probability is at most
\[
 \Pr(Z_1<a)\frac{\mu}{3p(p-1)}
     \le \frac{a}{3p(p-1)},
\]
since \(\mu\Pr(Z_1<a)=\mathbb E[Z_1[Z_1\le a]]\le a\).
This error bound is uniform in elapsed time. Keeping the first
\(R\ge1\) terms gives \(a/((R+1)p^{R-1}(p-1))\) by the same
argument.

### Finite arithmetic for dyadic times

For \(t=2^j\) the replay implements the following shortcuts.

* If \(j\ge\operatorname{bitlength}(p(2a+512))\), return \(a\).
  Then \(\mu\ge2a+512\). The lower-tail Poisson Chernoff bound
  gives \(\Pr(Z_1<a)\le e^{-\mu/8}\le e^{-64}<2^{-92}\).
* Otherwise form the two means by dividing \(2^{j+96}\)
  by \(p\) and \(2p^2\), rounding down to integers and interpreting
  these with 96 fractional bits. The numerator has at most the
  bit length of \(p(2a+512)\) plus 96 bits. Coupling by an
  independent Poisson increment costs at most \(2^{-96}\) per
  rounded mean.
* Split a mean into unit chunks and a remainder. The sum of
  independent Poisson counts has the desired mean. The earlier
  bit-length cutoff ensures \(\mu<2a+512\) on this branch,
  so at most \(O(a+1)\) chunks are needed. Stop upon saturation.
* For a chunk mean \(0<u\le1\), propose \(k\ge0\) with probability
  \(2^{-k-1}\) and accept with probability \(2^{k-1}u^k/k!\).
  This is at most one, and the joint mass is \(u^k/(4k!)\).
  Conditional on acceptance the law is Poisson, with acceptance
  probability \(e^u/4\ge1/4\). The dyadic mean makes the
  acceptance test an exact integer comparison.

Each surviving prime divisor exceeds \(Y=947918838>2^{29}\),
so \(\Omega(n)=\sum a\le11454926\). The total error at a
prize-size label is at most
\[
 11454926\left(\frac1{3Y(Y-1)}+2^{-92}+2^{-95}\right)
 < 4.25\cdot10^{-12}<2^{-37}.
\]
The work depends on the known prime powers, with no iteration
over \(t\) or its binary digits. Producing those factors is
the outstanding cost. A factor-free approximation at early
times is simply a uniform residue. Coupling on the first
\(t-1\) multipliers being units gives error at most
\(1-(\varphi(n)/n)^{t-1}\); this guarantee deteriorates precisely
as the walk becomes likely to hit a factor.

## Controls

Direct multiplication counts on every odd modulus from 3
through 45, every starting residue and steps 1 through 5
matched 81,070 endpoint entries from the independent
negative-binomial calculation. Exact rational recursion over
all branches and retries checked 1,455 odd composites with
at least two distinct factors through 4,095. The smallest
success probability was \(0.9116610200\) at \(4087\).
A separate 90-digit computation checked the two-term Poisson
bound at 100 combinations of primes, powers and times.

The [129-bit control](proth_cm58wrapradix.md) at exponent 67
and index 54,850,605 has the known factors
146830489892078467 and 3156929730588544394027. The endpoint
sampler was supplied both. Across 512 bisections the GCD
decoder returned the smaller factor every time, using 1,733
calls in total. This measures the decoder on simulated endpoints.

The replay took 0.317 internal CPU seconds, 0.35 seconds elapsed
and 18,857,984 peak resident bytes on one low-priority thread.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B proth_cm58wrapfastwalk.py
~~~
