# At least four extra gates for a universal multiple

For any integer \(B\ge35\), put \(X=2^B\). Starting with 0 and 1,
producing a nonzero integer divisible by **all primes in**
\((X/16,X]\) takes at least **\(B+4\) binary gates** over the
integers. A gate can add, subtract or multiply any two available
registers, including a register with itself. Reuse is free.

At the [first proposed checkpoint](proth_eta_gates.md), \(B=48\),
this requires at least 52 gates. The argument covers screening only
the new primes above \(2^{31}\) as well as covering all the primes
through the cutoff. It concerns programs producing one common
integer. Modular computations that depend on the candidate can use
other information. [Integer checks](proth_eta_gate_bound.py)

## Prime mass in the last four bits

Write \(\theta_2(x)=\sum_{p\le x}\log_2 p\) over primes.
At \(X\ge2^{35}>8\cdot10^9\), each odd residue class modulo 8
contributes more than
\[
 \frac{X}{\ln 2}\left(\frac14-\frac{1}{160\ln X}\right)
\]
to \(\theta_2(X)\). This follows from the explicit progression
estimate with \(q=8\), using the weaker of the two stated error
constants. [Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.2
and equations (1.10)–(1.11)](https://arxiv.org/pdf/1802.00085#page=5)

Each prime in \((u,2u]\) divides \(\binom{2u}{u}<2^{2u}\) for
integer \(u\ge1\). Summing down the dyadic intervals gives
\(\theta_2(X/16)<X/8\). Using \(2/3<\ln 2<7/10\) and \(\ln X>20\)
gives
\[
 \theta_2(X)-\theta_2(X/16)>
 X\left[\frac{40}{7}\left(\frac14-\frac1{3200}\right)-\frac18\right]
 >1.30X .
\]
In particular the interval has more than \(X/B\) primes and includes
a prime \(5\bmod8\), since this class alone contributes more than
\(X/8\) through \(X\).

## Tracking introduced primes

Let \(H_t\) be the base-two logarithm of the largest absolute value
available after \(t\) gates. Let \(R_t\) be the base-two logarithm of
the product of **distinct** primes above 16 dividing any nonzero
register so far. A multiplication cannot introduce such a prime.
An addition or subtraction increases \(H\) by at most one and adds
at most \(H_t+1\) to \(R_t\) in the step from \(t\) to \(t+1\).
We have \(H_t\le2^{t-1}\) for \(t\ge1\). In fact
\[
 V_t=H_t+R_t-2[R_t>0]\le2^{t-1}.
\]
Until the first introduction this is the height bound. At that
introduction \(V_{t+1}\le2H_t\). Subsequently \(R_t\ge\log_2 17>4\),
so \(V_{t+1}\le2V_t\) for either type of step. Looking at the last
introduction gives \(R_t\le2^{t-2}+3\) for \(t\ge2\).

Suppose an output is available within \(g=B+3\) gates. By gate
\(g-1\), \(R_{g-1}\le X+3\), below the required mass. The last gate
must be additive. Its operands require
\[
 H_{g-1}>1.30X-1>0.647\cdot2^{g-2}.
\]

## The only prefixes of sufficient height

Once \(H_t\ge1\), \(H_t/2^{t-1}\) never increases. Thus the first
gate must make 2 and the second must attain magnitude 3 or 4.

* If the second gate attains 4, consider the first nonzero register
  whose magnitude is not a power of two. Its gate \(t\ge3\) combines
  distinct powers of two additively. Its magnitude is at most \(3/2\)
  times the previous maximum. The normalized height is at most
  \(1/2+\log_2(3/2)/4=\log_2(6)/4<0.647\). Thus through gate
  \(g-1\) all nonzero magnitudes are powers of two.
* If the second attains 3, the third must square it, since all other
  choices have magnitude at most 6. From a largest magnitude \(M\ge9\)
  obtained by repeated squaring of 3, the first departure from squaring
  gives magnitude at most \(M^{3/2}\). Every older magnitude is at
  most \(\sqrt M\) and \(2M\le M^{3/2}\). This would reduce the
  normalized height to at most \(3\log_2(3)/8<0.647\).
  The available nonzero magnitudes are therefore 1, 2 and
  \(3,3^2,3^4,\ldots,3^{2^B}\).

The final gate must combine distinct nonzero magnitudes, since
doubling introduces no prime above 16. In the second case, combining
2 with a power of 3 requires the highest power to reach the required
height. At a prime \(p=5\bmod8\) from the interval, both 2 and
\(-2\) are nonsquares, whereas \(3^{2^B}\) is a square. This excludes
that choice.

## A bound for differences of powers

All remaining possibilities combine two powers of a common base
\(a=2\) or 3, including the zeroth power. If their exponents are
\(u>v\), every prime in the interval would divide \(a^D-1\) with
\(D=2(u-v)\le4X\), covering either sign.

For each \(d\mid D\), primes with multiplicative order \(d\) for
\(a\) satisfy \(p=1\bmod d\) and divide \(a^d-1\). The number of
these primes in the interval is at most
\[
 \min\left(\frac Xd,\frac{2d}{B-4}\right)
 \le\sqrt{\frac{2X}{B-4}} .
\]
For any \(D\ge1\), \(\tau(D)<9D^{1/4}\). Indeed the local ratio
\((e+1)/p^{e/4}\) is at most one for \(p\ge17\). For
\(p=2,3,5,7,11,13\) its maxima occur at \(e=5,3,2,1,1,1\),
respectively, by comparing consecutive ratios. The product of these
six maxima is below nine. Summing over orders therefore bounds the
number of covered primes by
\[
 \frac{18X^{3/4}}{\sqrt{B-4}}<\frac XB .
\]
The last inequality is equivalent to \(324B^2<(B-4)\sqrt X\).
It holds at \(B=35\) and the right side grows faster thereafter.
This contradicts the prime count.

The same counting step applies to \(a^D-b^D\) for coprime nonzero
integers with \(|a|\ne|b|\). Use the order of \(a/b\bmod p\) and
replace \(2d\) in the minimum by \(1+d\log_2\max(|a|,|b|)\).

## Checks

The replay checks the constants by integer and rational comparisons
and enumerates all sets of register magnitudes through five gates.
There are 734 such sets at five gates. It also gives a separate
48-bit check of the final additive obstruction. Both
\(17,592,186,046,427\) and \(17,592,186,047,027\) are primes of
the form \(2q+1\) with \(q\) prime. At each, the orders of 2 and 3
are multiples of \(q\), since neither base squares to one. The two
distinct \(q\)'s have product above \(4\cdot2^{48}\). The prime
\(17,592,186,044,437\) supplies the nonsquare check. Trial division
certifies all five primes.

~~~sh
rtk proxy nice -n 19 python3 -B proth_eta_gate_bound.py
~~~
