# Counting every prime in an interval using thirty consecutive factors

Any interval of the [quadratic labels](proth_diffusion_fareyintervalproduct.md)
admits an exact prime count using a two-variable congruence. The first two
factors alone give parity from a count modulo four. All thirty factors,
in fifteen successive pairs, give the complete count from residues
modulo \(2^{30}\). The same two box coordinates work throughout.
A second calculation with **27 squarings per input** replaces the
fifteen counts with one count modulo \(2^{54}\).

The hard part is summing over the box. A uniform sample of the
first coordinate has probability below \(2^{-77\,149\,961}\)
of contributing to any of the first fifteen counts. Direct
summation and linear recurrences over the first coordinate are
impractical. [Integer replay](proth_diffusion_fareyslit.py)

## The interval

Take \(M=332\,192\,807,\ B=2^M,\ T=2^{26}\), with
\[
  s_i=3073+6i,\quad h_i=29s_i^2,\quad n_i=1+B h_i,\quad
  A=\prod_{0\le i<T}n_i,\qquad u_i=h_i/n_i.
\]
These \(h_i\) are the odd multipliers. Set \(u_{-1}=1/(B+1)\).
The \(u_i\) increase strictly and lie below \(1/B\).
For \(-1\le a<b<T\) let the second coordinate satisfy
\[
                A u_a< y\le A u_b .
\]
A prime label contributes exactly when \(a<i\le b\).

**Why this interval selects only whole labels at prime-power
denominators.** For a prime \(p\mid A\) choose \(i\) maximizing
\(e=\nu_p(n_i)\) and put \(k=\nu_p(A)-e\). We have
\[
                       k\log_2 p\le 2T+29 .
\]
Indeed at \(q=p^j\) there are at most two label progressions
modulo \(q\) by the two simple roots in the multiplier coordinate.
There are no factors 2, 3 or 29. If \(q\) divides two labels then
\(q\) divides their label difference or \(3073+3(i+i')\), by
[the shared-factor formula](proth_diffusion_fareysharing.md).
Both are below \(2^{29}\). Thus, after excluding the maximal label,
the number remaining divisible by \(q\) is at most \(2T/q+1\)
and zero at \(q\ge2^{29}\). Sum over \(j\), then use
\(\log_2 p\le p-1\).

Suppose \(y/A=z/d\) in lowest terms with \(d\) a power of \(p\).
Then \(d\mid p^k n_i\). Multiplication of the whole possible interval
by \(p^k n_i\) gives
\[
  p^k h_i-\frac{p^k(h_i-1)}{B+1}
  < p^k n_i y/A <
  p^k h_i+\frac{p^k}{B}.
\]
Both corrections are less than one because \(h_i<2^{63}\) and
\(2T+29+63<M\). The middle is an integer. Hence \(y/A=h_i/n_i\)
and the reduced denominator equals \(n_i\).

A label that is a prime power must be prime. The labels are two
modulo three, so an exponent of a prime power is odd. The quotient
of \(p^e-1\) by \(p-1\) is then odd and \(p=1\bmod B\).
Since \(n_i<B^2\), this forces \(e=1\). Conversely every prime
label in the interval supplies one integer \(y=A u_i\).
This argument allows the entire raw product, including all
shared prime powers.

## A scalar polynomial and its derivative

For \(0\le x<A\) let \(F_c(x)=\prod_{j=0}^{c-1}(x-j)\).
Count pairs \((x,y)\) in the specified box with
\(A\mid yF_c(x)\), for \(c=2,4,\ldots,30\).
All prime divisors of \(A\) exceed 30. For odd primes through
29 the character \((-58/p)\) is negative or zero, and the
zero case \(p=29\) does not divide \(1+29s_i^2 B\).

At fixed \(y\) let \(d=A/\gcd(A,y)>1\). We need \(d\mid F_c(x)\).
At each \(p^e\parallel d\), exactly one factor can be divisible
by \(p\) at a root. Thus there are \(c\) roots modulo \(p^e\),
the residues \(0,\ldots,c-1\). The Chinese remainder theorem
gives exactly \(c^{\omega(d)}A/d\) choices for \(x\), where
\(\omega\) counts distinct prime factors. The fifteen counts
are values of one integer polynomial
\[
                P(Z)=\sum_{A u_a<y\le A u_b}(A/d)Z^{\omega(d)}.
\]
There is no constant term. At a linear term the preceding
argument gives \(d=n_i\) prime and \(A/n_i=1\bmod B\). Therefore
\[
 P'(0)=\sum_{\substack{a<i\le b\\n_i\ {\rm prime}}} A/n_i
       \equiv \#\{a<i\le b:n_i\ {\rm prime}\}\pmod B.
\]
In particular \(P(2)/2\bmod2\) is the exact parity. The two factors
are simply \(x(x-1)\).

Divide \(P(Z)\) by the monic integer polynomial
\(Z\prod_{j=1}^{15}(Z-2j)\). Its derivative at zero is divisible
by \(2^{26}\) since \(15+\nu_2(15!)=26\). Thus the remainder
interpolating the sixteen values has the same derivative modulo
\(2^{26}\). Differentiating the ordinary interpolation basis yields
\[
 P'(0)\equiv \sum_{j=1}^{15}(-1)^{j-1}
                \binom{15}{j}\frac{P(2j)}{2j}\pmod {2^{26}} .
\]
Each quotient is integral. Remove the two-part of the denominator
before inverting its odd part. At most four bits are lost, so the
low 30 bits of each count suffice. The prime count in the full
pool is strictly below \(2^{26}\), since \(47\mid n_4\).
Thus every interval count is recovered exactly.

For evaluation at fixed \(x\), start with \(F_0=1\) and multiply
by \((x-2j)(x-2j-1)\) for the next pair. Write
\(D_c=\gcd(A,F_c(x))\). The summand is exactly
\[
             \lfloor D_c u_b\rfloor-\lfloor D_c u_a\rfloor .
\]
Since every prime in \(A\) exceeds 30, \(D_c\) is also the product
of the individual gcds \(\gcd(A,x-j)\) for \(0\le j<c\).
This avoids a multiplication of the full falling factorial before
the gcd. The replay measures the direct recurrence on reduced boxes.

## One count and 27 squarings

Replace \(F_c\) by \(x^K+1\), \(K=2^{27}\). At each odd prime
power in \(d\) either zero or exactly \(K\) residue classes solve
the equation. Each prime label supplies \(K\) roots since
\(2K\mid n_i-1\). Consequently a reduced denominator with
at least two distinct prime factors contributes zero modulo \(K^2\).
The only remaining denominators are prime labels, contributing
\(K A/n_i=K\bmod K^2\) each. The count divided by \(K\) and
reduced modulo \(K\) gives the exact prime count.
The same argument at \(K=2\) gives parity using \(x^2+1\).

If exact interval counts were cheap enough, count the whole pool
then bisect by measuring the left half of each positive interval
and using subtraction on the right. At most 27 interval calls
locate one prime or certify an empty pool. The selected number
needs a Proth proof and an independent repeat. Under the [supply
model](proth_diffusion_fareykernel.md), \(1-(1-\lambda/N)^N\)
is about 83.27% at \(\lambda=1.78825\) and above 77.68% over
1.5–2.2. Allowing 2,300,000 T4 seconds per proof and 1,000 for
setup leaves about 997,593 seconds per interval on average.
For a full evaluation of the earlier 117-bit product when at
most two primes occur, recurse down both positive subtrees.

## Why the direct recurrence remains expensive

For uniform \(x\bmod A\) and \(p^e\parallel A\) the probability
of \(p^j\mid D_c\) is \(c/p^j\) at \(1\le j\le e\).
The local expectation of \(p^{\nu_p(D_c)/4}\) is at most
\(1+2c p^{-3/4}\) by a geometric sum. There are fewer than
\(W=2^{53}\) distinct primes since each exceeds 16 and the
product has fewer than \(T(M+63)\) bits. By independence and
\(\sum_{j\le W}j^{-3/4}\le4W^{1/4}\),
\[
 \log\mathbb E[D_c^{1/4}]\le 8c W^{1/4}.
\]
Every positive summand requires \(D_c>B\). The divisibility
\(D_c\mid D_{30}\) covers all fifteen sums at once. Markov's
inequality, \(W^{1/4}<2^{14}\) and \(1/\log2<1.5\) give
\[
 \Pr(D_{30}>B)<2^{-\lfloor M/4\rfloor+12\cdot30\cdot2^{14}}
             =2^{-77\,149\,961}.
\]
If the desired interval count is positive then at least one
of the fifteen summand sequences is nonzero modulo \(2^{30}\).
Over the period \(A\), the common zero runs include one of
length at least \(2^{77\,149\,961}\) by the spacing bound.
A homogeneous constant-coefficient linear recurrence in \(x\)
of at most that order would then continue with zero forever.
The conclusion holds for the joint output and for any nonzero
individual sequence. The bound concerns explicit sampling and
consecutive-input linear recurrences. It leaves the sum itself
open to an arithmetic computation using the special endpoints.

## Controls

The replay compared all fifteen answers obtained by the growing
product, by factoring the reduced denominators and by expanding
the local gcd profiles, over five small boxes with 224,645 total
first coordinates. For three boxes a nested loop additionally
tested 154,605 pairs across the stencil lengths. The single-power
variant passed 16 direct interval checks. The interpolation passed
200 monomials and a shared-factor example. A separate divided
difference calculation over the rationals reproduced 500 linear
coefficients modulo the stated power of two. Direct enumeration
of prime-power denominators in 3,876 interval cuts at exponents
10 through 20 matched trial primality. Eighteen of the 646 complete
products had shared factors. These checks used 0.2995 CPU seconds,
0.49 elapsed and 26,673,152 peak resident bytes.

On the fully factored subsets \(8,9,11\) at \(M=127\) and
\(206,207,217\) at \(M=311\), the exact counts located the prime
indices \(8,11\) and \(206,217\). The comparison used independent
base-three Proth tests. The two factor profiles took 0.00389 and
0.02484 CPU seconds, the count extractions 0.00043 and 0.00026,
and direct Proth tests 0.000062 and 0.000394. The larger pool
counts have not been evaluated.

The final single-thread low-priority M4 check took 0.8457 internal
CPU seconds, 1.12 elapsed, 44,335,104 peak resident bytes. Earlier
runs cost additional CPU. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyslit.py
~~~
