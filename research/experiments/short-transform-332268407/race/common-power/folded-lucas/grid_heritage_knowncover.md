# A single exclusion product for all 9,708,235 radices

One common integer gives an exact primality decision for every cell of the
[80-bit radix grid](grid_heritage_menu.md). Two versions agreed with
individual Proth and FLINT tests on **351 distinct reduced numbers including
57 primes**. The arithmetic cost rules out direct powering with this common
integer. Even choosing flexibly among all signed products of 5,000 public
primes, a list of powers covering every trial prime in the required progression
must have **over \(2^{36730000}\) bits of exponents**. This is a lower bound
for a universal cover. A proof exploiting which primes actually occur on
the grid could use less. [Offline replay](grid_heritage_knowncover.py)

## Exact common test

Write \(D=2^{22}\), \(M=2D\), \(B=2^{40}ab\), \(N=1+B^D\) as in the grid.
Let \(P_i\) be the [23 recorded primes](grid_record_gfn.md) and take
\[
 A=3\prod_i P_i^2,\qquad
 J=\left\lfloor\frac{\lfloor\sqrt{N_{\max}}\rfloor-1}{M}\right\rfloor,\qquad
 E=M\operatorname{lcm}(1,\ldots,J).
\]
Then for every label
\[
             N\text{ prime}\quad\Longleftrightarrow\quad
             \gcd\big(N,A(A^E-1)\big)=1 .
\]

If N is prime, all the public primes are smaller. Three is a nonsquare
since \(N\equiv5\bmod12\), so A is a nonsquare too. Its order contains
\(2^{40D}\). But \(v_2(E)\le\lfloor\log_2\sqrt{N_{\max}}\rfloor
=167771559<40D\). The replay checks the endpoints using interval logs
and \(\lfloor\sqrt{1+B^D}\rfloor=B^{D/2}\).

If N is composite, its least prime divisor q satisfies \(q\le\sqrt{N_{\max}}\).
Modulo q, B has order M, so \(q-1=Mj\) with \(1\le j\le J\).
Thus \(q\mid A\) or \(A^E=1\bmod q\). The same proof works with just
the LCM of eligible \(q-1\) through the square-root cutoff. Taking \(A=3\)
alone also suffices. The extra public primes supply more possible
congruences at shorter exponents.

The replay tests \(N=1+(2^h t)^d\), odd \(1\le t<2^h\) coprime to
three. For each \((d,h)\) it takes the product of all labels as a modulus,
computes the shared integer modulo that product and checks each gcd.
All public inputs exceed the reduced labels. Both exponent choices
gave the correct answer in 361 positions, including 62 prime positions.
Some positions across different degrees repeat. The first common
calculation, including setup, took 0.46 CPU seconds versus 0.00012 for
the individual base-three powers on one run. The reduced direct powers
are very short.

| d | h range | Interval exponent bits at maximum h | Restricted bits |
|---|---|---:|---:|
| 2 | 2–9 | 94,290 | 29,011 |
| 4 | 2–5 | 177,474 | 52,286 |
| 8 | 2 | 23 | 13 |

## Allowing a different match at every trial prime

Give the method all rational bases \(r=3\prod_i P_i^{2s_i}\) with each
\(s_i\in\{-1,0,1\}\). For \(r=u/v\) in lowest terms, test the factors
\(u^e-v^e\) at arbitrary positive exponents e. When \(v_2(e)<40D\)
the prime labels cannot be rejected. For each q a different base and
exponent can supply the hit. Even a match to an arbitrary power of B
at a divisor q implies \(r^{Me}=1\bmod q\), so it can be included
by charging Me as the exponent.

Let K be the LCM of all charged exponents. Apart from primes dividing
the bases, a covered q must have some \(r^K=1\bmod q\). This necessary
condition includes accidental matches where \(q-1\) does not divide K.
At stride 16 the replay compared the product of 81 signed differences
using four actual public primes and \(e=16\cdot3\cdot5\cdot7\) with direct
powers to \(\gcd(e,q-1)\). Both found 93 of the 235 eligible q through
16,384.

Define the total height \(H_0=\sum_r\log_2\max(u,v)\). For 5,000
primes of at most 136,279,841 bits, \(H_0<2^{7966}\), since
\(3^{5000}<2^{7925}\) and each height is below \(2^{41}\).
For the recorded 23, \(H_0<2^{65}\). No r equals one by parity of the
valuation at three. Thus for \(z\ge1\) all primes where some base
has order at most z have total base-two log at most \(H_0z^2\).
Indeed they divide the nonzero product of all \(u^j-v^j\) over the
bases and \(1\le j\le z\).

## An unconditional cost bound for complete coverage

Use natural logs below. Put \(x=2^{166096400}\), below the smallest
square root on this grid, and take primes \(q\equiv1\bmod M\) in
\((x/2^{32},x]\). Every such q admits exactly D roots of \(X^D=-1\).
Their total log is at least
\[
 (1-\epsilon-(1+\epsilon)2^{-32})x/D,\qquad \epsilon=2^{-4000}.
\]
For either endpoint w the explicit progression estimate gives relative
error at most
\(1.4579D t e^{-t}+1.001D/\sqrt w\), \(t=\sqrt{\log w/9.645908801}\).
The conditions \(\log w>500\log10\) and
\(\log w>4\cdot9.645908801\log^2 M\) hold. No exceptional real zero
occurs here. A nonprincipal real character at this power of two is
induced from conductor four or eight. In each four consecutive odd slots
starting at \(8j+1\), its signs are \(+-+-\), \(++--\) or \(+--+\).
The sum against \(n^{-s}\) is positive for real \(s>0\) by strict decrease
and convexity. [Progression estimate and hypotheses](grid_radial_smooth_pnt.md#the-modulus-and-zero-bounds)
· [Bennett, Martin, O'Bryant and Rechnitzer, Lemmas 6.10–6.11](https://arxiv.org/pdf/1802.00085v3#page=73)

Put \(W=\sum_q\log\gcd(q-1,K)\) over this interval. The primes dividing
the bases are below the interval. Take \(z=x^{0.4999}\). The height
bound removes at most \(2^{-20000}x/D\) of total log. For all other q
covered, \(\log\gcd(q-1,K)>0.4999\log x\). Thus a complete cover requires
\(DW/x>0.49989999\). Requiring \(q-1\mid K\) directly gives
\(DW/x>0.99999899\), since \(\log(q-1)>0.999999\log q\).

For the upper bound put \(X=x/M,\ y=X^c\). Charge \(\log M\) per prime
and sum over prime powers \(d=p^a\mid K\) dividing \((q-1)/M\).
Each \(d\le y\) costs at most
\(2x\log p/(D\varphi(d)\log(X/d))\) by Brun–Titchmarsh on the class
\(1\bmod Md\), using \(\varphi(Md)\ge D\varphi(d)\). Larger powers
cost at most \(x\log K/(My)\) in total by counting integers.
[Montgomery and Vaughan](https://doi.org/10.1112/S0025579300004708)

For \(t\ge1\), \(\left|\sum_{p^a\le t}\log p/\varphi(p^a)-\log t\right|<6\).
With denominator \(p^a\), compare with \(\log(n!)/n\), \(n=\lfloor t\rfloor\).
Replacing floors by real quotients costs at most
\(\log\operatorname{lcm}(1,\ldots,n)/n\le\log4\). The lower estimate uses
\(\log(n!)/n\ge\log n-1\). Changing the denominator adds at most
\(\sum_{k\ge2}\log k/(k-1)^2\le3\sqrt2\).
[Elementary LCM bound](proth_eta_binomial.md)

Partial summation against the increasing \(1/\log(X/t)\) now gives
\[
 \frac{DW}{x}\le
 \frac{23(1+\epsilon)}{166096400-32}
 +2\left[-\log(1-c)+\frac{12}{(1-c)\log X}\right]
 +\frac{\log K}{2y}.
\]
The first term uses the upper estimate on total log through x.
For \(c=0.22115\), \(\log_2K\le2^{36730000}\) would make the right side
below 0.499875. For \(c=0.39346\), \(\log_2 K\le2^{65350000}\) gives
less than 0.999970. Both contradict the respective requirements.
The sum of the bit lengths of the exponents is at least \(\log_2 K\).
This bound covers the exponent representation and ordinary powering.
It leaves compressed evaluations and other proofs open.

## What a partial cover can buy

Grant \(\log_2K\le2^{128}\) and all eligible primes in
\(2^{45}<q\le Z=2^{2^{28}}\), well past the largest square root.
For each covered q allow the maximum local survival gain
\(1/(1-D/(q-1))\), using a uniform nonzero radix modulo q. The product
of these gains is the screening credit. Connecting it to primality
assumes independent local effects and the grid's rough-number model.

Let \(L=2^{45},\,T=2^k,\,b_0=b\log2,\,m=163\log2\), using
\((b,k)=(126,585)\) for 23 records and \((8028,8378)\) for 5,000.
For \(L<q\le T\) charge every eligible q. Partial summation of
Brun–Titchmarsh gives
\[
 D\sum_{L<q\le T}\frac1q
 \le 2\left(\frac1{\log(T/M)}+\log\frac{\log(T/M)}{\log(L/M)}\right).
\]
For \(T\le t\le Z\), let C(t) count covered progression primes up to t
excluding primes dividing the bases. Using \(z^2=t/2^b\), at most
\(2^{-60}t\) primes have an order up to z. Each other covered prime
contributes more than \(\log z\) to the gcd sum through t. Repeat the
upper bound at t with fixed \(y=2^{140}\), charging \(\log M\)
per prime by Brun–Titchmarsh and bounding all smaller d by the
largest reciprocal log. With \(u=\log t\) this gives
\[
 \frac{D C(t)}{t}\le A(u)=D2^{-60}
       +\frac{4(m+6)}{(u-b_0)(u-m)}+\frac{2^{-12}}{u-b_0}.
\]
Thus the remaining reciprocal sum times D is at most
\(A(\log Z)+\int_{\log T}^{\log Z} A(u)\,du\). The middle term integrates
even to infinity as \(4(m+6)\log((\log T-m)/(\log T-b_0))/(b_0-m)\).
Allow another \(D/L\) per public prime for possible zero residues.
Divide the combined sum by \(1-2^{-22}\) to bound the log credit,
since \((D+1)/L<2^{-22}\).

| Public input set | Local credit below | Modeled chance in 14 independent trials below |
|---|---:|---:|
| 23 saved records, all signed products | 3,133× | 1.053% |
| 5,000 records, all signed products | 190,915× | 48.33% |

The last column gives every candidate the favorable probability
\(e^\gamma45/(2\cdot166096400)\) times the computed credit bound.
Fourteen trials use the [borrowed Mersenne rate](grid_heritage_menu.md#discovery-model).
The bounds deliberately grant free construction and screening. They give
no measured prime rates on the actual large grid.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_knowncover.py
~~~
