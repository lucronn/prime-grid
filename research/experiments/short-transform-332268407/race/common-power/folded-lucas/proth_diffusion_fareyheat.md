# Can a random walk on the norm equation predict primes?

## Protocol before checking the held-out answers

Use the [quadratic pool](proth_diffusion_fareypool.md) at smaller
exponents. Set \(s=3073+6i,\ S=2^u s,\ L=S/4,\ n=1+58S^2\).
Starting from the known point \((1,S)\), take the displacement
\((58a,2b)\) where \(a\) is a difference of two independent uniform
integers in \([0,L)\) and \(b\) an independent difference on
\([0,2L)\). This can be run by adding the differences of pairs of
random bits at successive scales with one final pair of base-\(s\)
digits per axis. The exact event of reaching a different point of
norm \(n\) detects composites. Approximate that event using the
return rates modulo small primes.

For each prime \(5\le p\le251,\ p\ne29\), take all residue pairs
\((a,b)\) satisfying \((1+58a)^2+58(S+2b)^2=n\bmod p\).
Set \(d_{m,p}(h)=p[(r-h)_++(r+h-p)_+]-r^2\) with
\(r=m\bmod p,\ 0\le h<p\). Here \(v_+=\max(v,0)\).
Score each candidate by the integer
\[
   \sum_p\sum_{(a,b)} (4d_{L,p}(a)+d_{2L,p}(b)).
\]
This is the first varying term of the summed modular return rates
weighted by \(p^2\), with the common scale removed. Rank ascending,
breaking ties by increasing label. No model fitting.

| Split | Exponents, inclusive | First label | Consecutive labels per exponent |
|---|---|---:|---:|
| Test | 120–143 | \(2^{22}+2^{18}\) | 4,096 |
| Replication | 160–183 | \(2^{23}+2^{19}\) | 4,096 |

All rankings start with survivors through \(2^{17}\).
Use 12 proof attempts per exponent. Hash the rankings on both
sets before obtaining any primality outcomes. Compare the prime
count with the conditional distribution for uniform selection
without replacement at each exponent. Report recall, lift, the
central 95% null interval, the one-sided upper tail and the 95%
percentile interval for lift resampling whole exponents 20,000 times.
Require at least 1.5× lift, lower bootstrap endpoint above one
and upper tail at most 0.01 on each set to advance. The two
sets are disjoint. Keep \(u=208\) through 231 and first label
\(2^{24}+2^{20}\) in reserve for any independent follow-up.

Diagnostics use one within-exponent random permutation and
its first twelve survivors through \(2^{18}\) as a deeper sieve
comparison. Use PCG64 seed 2026121706 for permutations and
separate streams for resampling. Evaluate every label by the
base-three Proth criterion and independently check every selected
candidate with FLINT. Verify the score against direct weighted
enumeration on small inputs. [Replay](proth_diffusion_fareyheat.py)

## Held-out result

The walk found **52 primes in 576 selections** from 57,525 sieved
numbers. Random ordering within the same exponents has mean 49.1831,
central 95% range 37–63 and probability 0.35749 of finding at least
52. The two prespecified tests both missed the thresholds. The
pooled comparison is descriptive. Retire this ranking.

| Split | Bits | Survivors | Primes | Hits / picks | Uniform mean (95% range) | Recall | Lift (95% bootstrap) | Upper tail |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Test | 296–342 | 28,730 | 2,746 | 30 / 288 | 27.535 (18–38) | 1.0925% | 1.090 (0.746–1.441) | 0.33796 |
| Replication | 378–424 | 28,795 | 2,165 | 22 / 288 | 21.648 (13–31) | 1.0162% | 1.016 (0.635–1.438) | 0.50076 |

The shuffled control found 26 and 23 primes. Extending the sieve
to \(2^{18}\) retained 27,178 and 27,176 labels, including all the
primes. The first twelve deeper survivors per exponent in the same
permutations found 27 and 24 against expectations 29.108 and 22.937.
All three methods paid for the same number of final selections.
The bootstrap describes sensitivity to the choice of exponent groups
under a representative-group assumption. The exact random comparison
conditions on each group's observed prime count. The pooled check uses
integer convolutions of the hypergeometric numerators.

## What the score measures

Every positive solution of \(x^2+58y^2=n\) has even \(y\) and
a unique \(a\) with \(x=|1+58a|\). We have \(|a|<L\) because
\(\sqrt n<32L\), and \(0<y\le S\) gives \(-2L<b\le0\) for
\(y=S+2b\). Hence the walk reaches every positive solution with
positive probability. After removing \(a=b=0\), the exact integer
event has positive mass precisely for composites by the
[divisor bijection](proth_diffusion_fareywhole.md).

For any odd \(q\) and \(m>0\), two uniform draws from
\([0,m)\) have difference \(h\bmod q\) with probability
\[
      \frac1q\left(1+\frac{d_{m,q}(h)}{m^2}\right).
\]
Indeed the \(m\) elements give full periods and \(r\) extra
residues. Overlapping the two extra intervals gives the two
positive parts in the protocol. In particular
\(|d_{m,q}(h)|\le q^2/4\) by the bounds
\(\max(0,2r-q)\le\text{overlap}\le r\).

Let \(C_q\) count the modular conic and \(P_q\) be the return
probability including the start. Multiplying the two kernels gives
\[
 q^2P_q=C_q+\frac{A_q}{4L^2}+\frac{B_q}{4L^4},
 \quad
 A_q=\sum(4d_{L,q}+d_{2L,q}),\quad B_q=\sum d_{L,q}d_{2L,q},
\]
with both sums over the conic. For \(p\nmid 58n\) odd,
\(C_p=p-(-58/p)\), using the Legendre symbol. Counting first in
\(x\) reduces this to \(\sum_y ( (y^2-c)/p)=-1\) for \(c\ne0\),
since \((y-z)(y+z)=c\) has \(p-1\) solutions.
Every sieved input therefore has the same leading constant.
The protocol ranks the numerator \(\sum_p A_p\). This scales
the first correction by each candidate's own \(4L^2\).
Removing the start subtracts \(1/(2L^2)\) from \(P_q\), hence
a label-independent \(2q^2\) from that numerator at modulus \(q\).

For \(b\ne0\bmod p\), the table assigns each displacement to
\(S=-b-a(29a+1)/(2b)\bmod p\). For \(b=0\), both \(a=0\)
and \(a=-1/29\bmod p\) work at every \(S\). After this shared
setup the ranking uses 51 table lookups per input. The replay
verified the identity by direct integer weights on 1,989 conics
and checked 39 complete small walks against point enumeration
and FLINT.

## Even a joint return has a sampling limit

Taking the product of the individual return probabilities would
assume independent events for the **same** displacement. Their true
joint probability is the walk modulo the product \(q\) of the primes.
For the 51 primes this is a 328-bit modulus. In fact at exponents
120 through 134 it already exceeds the maximum absolute norm error
throughout each block, so a joint return there would be exact.
The evaluated ranking uses the cheaper marginal probabilities.

At the prize exponent, take any product of distinct odd primes
through \(2^{17}\) excluding 29. On the original trial survivors,
\(C_q=\prod_{p\mid q} C_p\ge1\) by CRT, independent of the label.
Write \(P_q^*=P_q-1/(2L^2)\). With \(z=q^2/L^2<1\),
\[
 \left|\frac{q^2P_q^*}{C_q}-1\right|
 \le z/4+z/16+z^2/64+z/(2C_q)<z<2^{-331\,668\,536}.
\]
Here \(L>2^{166096412}\) and \(q\le2^{262144}\) by the
[dyadic binomial bound](proth_diffusion_fareybudget.md).
Consequently sampling by these raw rates or their reciprocals
changes the relative odds between any two labels by at most
\((1+z_{\max})/(1-z_{\max})\) with \(z_{\max}=2^{-331668536}\)
for a common modulus. **Sorting the small differences** can amplify
them arbitrarily. This is why the test evaluates the integer scores.

An individual displacement has unconditional mass at most
\(1/(2L^2)\). Even given a free draw conditioned on a modular
return away from the start, its mass is below \(q^2/L^2\),
since \(P_q^*>1/(2q^2)\). There are at most \(2^{19540757}\)
genuine points per original survivor by the
[roughness bound](proth_diffusion_fareybudget.md). Even \(2^{100}\)
such draws per label on all \(2^{26}\) labels that could survive
give probability below \(2^{-312127653}\) of any extra integer
point by a union bound. The draw rule may choose the modulus
adaptively if the conditional kernel at each step has this bound.
This result concerns sampling actual displacements from that law.

## An exact signal at the full modulus

With a uniform endpoint \((x,y)\bmod n\) in a different walk,
\(w=58S\) satisfies \(w^2=-58\bmod n\). The invertible map
\((x,y)\mapsto(x+wy,x-wy)\) converts returning to norm zero
modulo \(n\) into a product equal to zero. Thus the number of
returns is
\[
 T(n)=\sum_{r\bmod n}\gcd(r,n)
     =n\prod_{p^e\parallel n}(1+e(1-1/p)).
\]
The last identity follows by counting the \(r\)'s with each gcd,
then summing \(\varphi(d)/d\) over \(d\mid n\). A prime gives
\(T(n)/n=2-1/n\). A composite prize-pool survivor has at least
two distinct primes by the [power argument](proth_diffusion_fareyfirst.md),
so \(T(n)/n>(2-2^{-17})^2\).
The normalized separation is substantial, but sampling the event
itself has probability \(T(n)/n^2\le\tau(n)/n\), below
\(2^{-312652078}\) since \(n>2^{332192835}\) and \(\tau(n)\le2^{19540757}\)
on the original survivors. Computing the product directly requires the factorization. The
[second replay](proth_diffusion_fareyheatcheck.py) checked 25 full
moduli by counts of square residues, direct gcd sums and the product.
The [block polynomial method](proth_diffusion_fareygrid.md) tests
existence of an extra integer point deterministically.

## Reproduction and cost

Before running the test, the protocol and script respectively had
the following SHA-256 digests. The final two lines are the test and
replication rankings, each in exponent order with diffusion,
shuffled and deeper lists, each prefixed by exponent and length
and encoded as little-endian unsigned 32-bit integers.

~~~text
042b6969f2ae8c38a637a30c818d50033ed9fe39f2ed7f3c58079883579582af
6ff188aa74ed12972ab6be5f5e4e30973dfebff944df559d8ec98cd2b48fdec3
e507874fbf25e3a0596ee4b7db046f0174dedf9e7140ffb469393a3165f0bf17
c7a6e4f9629226cd7179211d45e3576fd793662a8e222a25d262d48a7fde1470
~~~

An independent computation built the sieve from modular square
roots and the two marginal counts from quadratic residue tables.
It reproduced both ranking digests, all 1,728 chosen outcomes,
both prime counts and both random tails. It used FLINT primality
on selections and the exact Proth criterion on probable primes.

The primary one-thread low-priority M4 replay used 1.8831 internal
CPU seconds, 2.37 elapsed seconds and 110,788,608 peak resident
bytes. The initial sieve cost 0.3414 CPU seconds including setup
and shuffling. The diffusion tables and rankings cost 0.0396,
the deeper sieve 0.2433 and all labels and selected checks 1.1659.
The independent check used 2.3373 CPU seconds, 2.64 elapsed and
61,030,400 peak resident bytes. The second replay used 1.3422 CPU
seconds, 1.71 elapsed and 62,537,728 peak resident bytes.
GPU and Colab usage was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_fareyheat.py
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_fareyheatcheck.py
~~~
