# When 14 weighted proposals fall below 50%

Give each screened integer n whose prime factors are all one modulo
256 the weight \(c^{\omega(n)-1}\), where \(\omega(n)\) counts
distinct prime factors. A proposal samples proportionally to these
weights. Write R for total weight divided by the number of primes.
The bounds below include a \(2^{-60}\) allowance in the probability
column for a bad draw of the common step.

| Trial depth b | Residual weight c | R above on a good step | Chance of a prime in 14 draws below |
|---:|---:|---:|---:|
| 22 | 24 | 20.93889074 | 49.59629% |
| 76 | 26 | 20.92022805 | 49.62786% |

In either row **at least 15 proposals are necessary for 50%**, even
with free recognition of primes. For larger c the same conclusion
holds since each prime has weight one and all composite weights are
nondecreasing. These bounds apply when each new proposal, conditional
on the past and the step, has the stated sampling law.
[Interval replay](grid_affine_weight_floor.py)

## Input from the progression estimate

Set \(N=332192810,\ X=2^N,\ B=34000000,\ T=N-B,\ Z=2^T\).
Use the [lower bound for a family of products](grid_affine_weighted.md#lower-bound-for-a-family-of-products)
for the progression of modulus \(Mq\), where M is 256 or 1,241,560,320
and q is the random product of certified 512-bit primes. The residue
is reduced and one modulo \(256q\). The interval \((u,v]\) has
\(X\le u<v\le 3X,\ v-u\ge X\).

Let \(\mathcal P\) consist of primes \(2^b<p\le Z\) that are one
modulo 256, omitting every 512-bit prime. Let \(\mathcal D\) consist
of the squarefree products of these primes, including one, subject to

* \(d\le Z\),
* no \(p\mid d\) satisfies \(X<dp\le3X\).

The progression estimate gives, on the good event,
\[
 R\ge(1-2^{-25})\sum_{d\in\mathcal D}\frac{c^{\omega(d)}}d .
\]
The second restriction ensures that a prime P with \(u<dP\le v\)
is distinct from every prime dividing d. Both restrictions are
independent of q. It remains to bound the sum over \(\mathcal D\).

## The unrestricted product

Put \(\alpha=c/128,\ a=\max(33,b)\). Use natural logs unless the
base is specified. For \(t\ge s\ge33\) the
[theta estimate and partial summation](grid_affine_distinct.md#a-selberg-bound-at-the-finite-prize-size)
give, over all primes one modulo 256 in \((2^s,2^t]\),
\[
 \left|\sum 128/p-\log(t/s)\right|
 \le D(s)=\frac{128}{840}\left(\frac1{s\log2}
                    +\frac2{(s\log2)^2}\right),
\]
\[
 \left|\sum 128\log_2(p)/p-(t-s)\right|
 \le E(s,t)=\frac{128}{840\log2}\left(\log(t/s)+\frac2{s\log2}\right).
\]
For \(b=22\), the [exact sieve](grid_affine_distinct.py) finds
3,072,001 primes in the class between \(2^{22}\) and \(2^{33}\).
Let A be its lower bound on their sum of \(128/p\), obtained by
rounding each reciprocal down to a multiple of \(2^{-60}\).
It gives \(A>0.4056874\) and the sum is below 0.406. For \(b=76\)
take \(A=0\). Removing the band from \(2^{511}\) to \(2^{512}\)
gives
\[
 \sum_{p\in\mathcal P}128/p\ge H
 = A+\log(T/a)-D(a)-\log(512/511)-D(511).
\]
The spacing of at least 256 gives
\(\sum_{p\in\mathcal P}1/p^2\le2^{-2b}+2^{-b}/256\)
by bounding the first term separately and integrating the decreasing
function \(1/y^2\). Thus \(\log(1+x)\ge x-x^2/2\) for \(x\ge0\)
gives
\[
 Q=\prod_{p\in\mathcal P}(1+c/p)
 \ge\exp\!\left(\alpha H-\frac{c^2}2(2^{-2b}+2^{-b}/256)\right).
\]

## How much mass can exceed Z?

Normalize the full product by Q. Each p is independently included in
d with probability \(\pi_p=c/(p+c)\). Set \(x_p=\log_2(p)/T\),
\(Y=\log_2(d)/T\), and \(\epsilon=20/T\). For \(y\ge0\),
\[
 G(y)=\sum_{x_p>1-y}\pi_p x_p
 \le\alpha(\min(1,y)+\epsilon).
\]
Indeed the portion above \(2^a\) is bounded using \(\pi_p\le c/p\)
and the log-weighted estimate starting at \(\max(a,T(1-y))\).
Its interval in bits has length at most \(T\min(1,y)\). The earlier
primes contribute at most \(33\cdot0.406\) in the units of that
estimate, and \(E(33,T)+33\cdot0.406<20\).

Delete p from the random product to obtain the log variable \(Y_p\).
It is independent of the inclusion of p, and \(Y_p\le Y\) on every
draw. Since \(\mathbb E Y=G(1)\),
\[
 \begin{aligned}
 \Pr(d>Z)&\le\mathbb E[Y\,\mathbf1_{Y>1}]\\
 &=\sum_p\pi_p x_p\Pr(Y_p>1-x_p)\\
 &\le\mathbb E G(Y)
 \le\alpha\big(\alpha(1+\epsilon)+\epsilon\big).
 \end{aligned}
\]
This costs less than 3.516% of the product at \(c=24\) and 4.127%
at \(c=26\).

## Removing possible repeated prime factors

If \(d\le Z,\ p\mid d,\ X<dp\le3X\), then \(p>2^B\).
Writing \(d=ep\) gives \(\sqrt{X/e}<p\le\sqrt{3X/e}\).
For fixed e let \(h=\max(2^B,\sqrt{X/e})\). All these p are
in \((h,2h]\), so
\[
 \sum_p c/p\le\frac{c\,\theta(2h;256,1)}{h B\log 2}
 \le\frac{2c}{B\log 2}.
\]
The last step uses the same theta estimate at \(2h\).
Summing over all e with weight \(c^{\omega(e)}/e\) bounds the
discarded fraction of Q by \(2c/(B\log2)\).

Combining the two losses gives
\[
 R\ge(1-2^{-25})Q\left(1-\alpha(\alpha(1+\epsilon)+\epsilon)
                       -\frac{2c}{B\log2}\right).
\]
The table uses \(1-(1-1/R)^{14}+2^{-60}\) with this lower bound.
The replay also checks the deletion inequality for each of 13 small
primes and the repeated-factor bound on all 8,192 subsets using exact
integer weights.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_weight_floor.py
~~~
