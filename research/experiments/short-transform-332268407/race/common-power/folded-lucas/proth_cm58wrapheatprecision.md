# Gaussian return probabilities and the shared binomial product

For a symmetric one-dimensional walk of \(K=2^b\) steps its
return probability is \(r_K=2^{-K}\binom{K}{K/2}\). The odd
part \(C_K=2^{K-1}r_K\) starts the
[shared product](proth_cm58wrapshared.py). Its exact divisibility
over \(K/2<p\le K\) for prime \(p\) matters because all later
factors have smaller upper arguments.

I tested the Gaussian approximation and its fourth-order
correction. I gave both the true low 128 bits and the exact
valuation at **every** smaller prime. The Gaussian retained zero
of 4,232 required primes. The correction retained one.

The exact residue of the **whole normalized shared product** at
\(b=166096435\) modulo \(2^{128}\) is

~~~text
813fdbd51cfc6b9c60669f220d7959a1
~~~

This residue costs little to obtain. In fact it varies only
by sign for every \(b\ge149\). [Replay](proth_cm58wrapheatprecision.py)

## Precision experiment

The lattice spacing is two, so the Gaussian approximation to
the probability is \(g=\sqrt{2/(\pi K)}\). The corrected value was
\[
 g\left(1-\frac1{4K}+\frac1{32K^2}+\frac5{128K^3}
                         -\frac{21}{2048K^4}\right).
\]
For an estimate \(x\), the reported precision is
\(\lfloor-\log_2|x/r_K-1|\rfloor\). Computations used ball
arithmetic at \(K+96\) bits so that rounding could be certified.

Write \(C_K=S R\), where \(R\) is the product of primes in
\((K/2,K]\). Each occurs once by the factorial formula. \(S\)
is the known smaller-prime part supplied to the estimator.
Divide \(2^{K-1}x\) by \(S\). Choose the nearest integer \(u\)
congruent to \(R\bmod 2^{128}\) and coprime to every prime
through \(K/2\). The low bits of \(R\) follow from those of
\(C_K\) since \(S\) is odd. The GCD of \(u\) with \(R\) measures
exact retention of the required primes.

| Steps | Required primes | Gaussian bits | Gaussian GCD | Corrected bits | Corrected GCD |
|---:|---:|---:|---:|---:|---:|
| 1,024 | 75 | 11 | 1 | 54 | 1 |
| 4,096 | 255 | 13 | 1 | 64 | 1 |
| 16,384 | 872 | 15 | 1 | 74 | 12,379 |
| 65,536 | 3,030 | 17 | 1 | 84 | 1 |

## How much precision would resolve the arithmetic?

With just the 128 known low bits, absolute probability error
below \(2^{128-K}\) suffices for unique rounding to that residue
class. Even with all the smaller-prime valuations available,
nearby integers can have opposite divisibility throughout the
new interval.

For \(Q=2^{128}\), replace \(C_K\) by \(S(R+Qt)\), choosing
the least \(t\ge1\) for which \(R+Qt\) is coprime to all primes
through \(K\). Then every supplied valuation and low bit is
preserved. None of the primes in the upper interval divides the
new value. The relative change in the entire shared product,
holding the other terms fixed, is \(Qt/R\).

| Steps | Bits of \(R\) | Least \(t\) | Relative change below |
|---:|---:|---:|---:|
| 1,024 | 717 | 10 | \(2^{-585}\) |
| 4,096 | 2,946 | 3 | \(2^{-2816}\) |
| 16,384 | 11,818 | 6 | \(2^{-11686}\) |
| 65,536 | 47,118 | 7 | \(2^{-46986}\) |

In general each odd prime through \(K\) forbids one residue
of \(t\). By inclusion-exclusion the number allowed through
\(H\) is at least
\[
 H\prod_{3\le p\le K}(1-1/p)-2^{\pi(K)-1}\ge H/K-2^{\pi(K)-1}.
\]
Thus \(H=K2^{\pi(K)}\) suffices. The prime number theorem gives
\(\log R=K/2+o(K)\), hence an ambiguity at relative distance
\[
                       2^{-K/(2\log 2)+o(K)} .
\]
This is a limit on inferring divisibility from an interval,
the low bits and the smaller-prime valuations. It concerns
alternative integers satisfying those observations. An exact
algorithm can also use the binomial structure.

## Exact stabilization of the low bits

For \(t,e\ge1\) put
\[
 U(t,e)=2^{-e}\binom{2^{t+e}}{2^t}
       =\prod_{i=1}^{2^t-1}\left(\frac{2^{t+e}}{i}-1\right).
\]
The binomial has valuation \(e\) by Kummer's theorem. In the
product each factor is odd in the 2-adic integers. For \(t\ge2\)
we have the exact relation
\[
       \nu_2(U(t,e)-U(t-1,e))=3t+e-2.                         \tag{1}
\]
In fact the even indices give \(U(t-1,e)\). Put \(h=2^t\),
\(A=2^{t+e}\), and pair the odd indices \(i,h-i\). Their
product is
\[
               1+\frac{A(A-h)}{i(h-i)} .
\]
The numerator of the correction has valuation \(2t+e\).
The sum of the reciprocal denominators over odd \(0<i<h/2\)
is congruent to minus the sum of the odd inverse squares
modulo \(h/2\). Inversion permutes the odd residues. The sum
of the first \(u=2^{t-2}\) odd squares is
\(u(4u^2-1)/3\), of valuation \(t-2\). Thus the linear
correction has valuation \(3t+e-2\), and all higher products
have valuation at least \(4t+2e\). This proves (1).

When \(e\ge127\) the displayed product for \(U\) has an odd
number of factors each congruent to \(-1\bmod Q\). Otherwise
(1) lets us replace \(t\) by
\(\min(t,\lceil(127-e)/3\rceil)\). The largest required
reduced \(t\) is 42.

The [schedule](proth_cm58wrapshared.py) starts at \(r=0\).
While \(2r<b\), take \(s=\max(1,2r)\), multiply by
\(U(b-s,s-r)\), and set \(r=s\). It has
\(m=\operatorname{bitlength}(b-1)\) terms for \(b\ge2\).
The normalization divides out the power of two of the full
product, since the \(s-r\) telescope. At \(b\ge149\) the first
eight gaps \(e=1,1,2,4,8,16,32,64\) all reach their
stabilization threshold in \(t=b-s\). The last of these has
\(t\ge21\). Each additional term contributes \(-1\bmod Q\).
Hence the normalized product is \((-1)^m\) times the residue
shown at the start.

At \(b=166096435\), \(m=28\). The first factor, the central
odd part, is

~~~text
b99af29950dbc8a484c48f02875a2123
~~~

At \(b=332192807+11\) or \(332192807+37\), \(m=29\), giving

~~~text
7ec0242ae30394639f9960ddf286a65f
~~~

## Checks and cost

Direct integers verified 77 valuations in (1), including gaps
through 128. Direct binomial products checked all cutoffs from
2 through 15. The [odd factorial interpolation](proth_cm58wrapcolumn.md)
used two block sizes, 128 and 16. In addition to the shortened
calculation the replay evaluated all seven distinct small gaps
at \(t=128\) and compared their residues.

The final single-thread nice-19 run used 0.072629 internal
CPU seconds, 0.49 elapsed and 57,802,752 peak resident bytes.
Earlier trials were additional. GPU and Colab usage was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint --with numpy --python 3.12 python -B proth_cm58wrapheatprecision.py
~~~
