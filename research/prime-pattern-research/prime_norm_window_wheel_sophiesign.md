# Earlier composite rejection by reciprocal polynomial factors

## Protocol · December 20, 2026

The [binomial signs](prime_norm_window_wheel_binomialsign.md)
work only one step from the end. Test the prime-researcher
agent's proposal to compare characters of *linear combinations*
of powers already available. Put \(A=2^s,\ y=3^{(N-1)/(2A)}\)
and \(H=A/2\). At a prime, \(y^A=-1\).
Consider the two reciprocal factors \(Y^H-q,\ qY^H-1\).

1. Test \(q=-4b^4\) and \(q=16b^8\) using the Sophie
   Germain identity and a second factorization, with
   \(b=1,\ldots,8\) in order. Target four Jacobi symbols
   two squares before the end, and eight symbols three
   squares before the end, with one cheap known character
   per group. Require exact integer identities for signed
   toy values and direct modular checks. Reject on a
   proper gcd or a nonzero sign disagreement. If a symbol
   is zero with gcd equal to the whole modulus, skip its
   group. Stop after the first rejection. Verify all
   decisions independently. Test whether the rational
   reciprocal-binomial family can save more by using
   more factors or larger rational scalars.
2. Use \(s=8\). Reuse the prior small 407 labels at the
   same depth 1,024 for the direct comparison. Also test
   \(448\le r<480,\ u=3,9,\ldots,225\), removing the
   \(u=123,\ 5\mid r\) case, then dividing through
   \(2^{17}\). Leave \(320\le r<448\) untouched.
   Verify both Euler endpoints plus FLINT primality and
   direct gcd flags. Any prime rejection fails. Report
   actual rejections, zero cases, all symbol counts,
   survivor work, replay, break-even costs and an
   end-to-end price sensitivity with measured local
   Jacobi timings kept separate from projected T4 prices.
   Compare the exact same proof labels per panel.
3. For the broader family, seek factors via
   \(c=H-\delta\) divisible by many small primes.
   Test whether an arbitrarily small maximum degree
   also gives a large reduction in product gates after
   charging the full number of Jacobi symbols. Account
   for the number of distinct factor values actually
   required. Keep the scope of any lower bound explicit.
   No production search or new GPU or cloud allocation.
   Aim below three CPU seconds for a first local check.

## Result

On the new 196 screened inputs, the three-square rule
rejected all 189 composites and retained seven primes.
On the earlier panel, three composites escaped that rule.
The two-square rule missed one in the new sample.
Both tests cost more than the potential saving at the
131,072-bit local Jacobi pilot price. Even a free
three-square rejection saves at most .4475 T4-day
over the modeled ideal primary workload.

### Four or eight linear forms

The prime-researcher agent proposed the identities.
For \(Z=Y^H\), use
\[
       (Z-q)(1-qZ)=(1+q^2)Z-q(Z^2+1).
\]
At a prime, \(Z^2=-1\) and \(Z\) is a square.
So the product of the characters on the left must
equal \(\chi(1+q^2)\). The small integer on the right
is one modulo four for both proposed \(q\), so use
reciprocity and \(L=2^r\bmod(1+q^2)\) to evaluate
its symbol. A mismatch of nonzero signs or a proper
gcd proves compositeness. All other cases continue.

When \(q=-4b^4\), put \(x=y^{A/8}\). Then \(Z=x^4\).
Sophie Germain factorization gives the four values
\[
      x^2\pm2bx+2b^2,\qquad
      2b^2x^2\pm2bx+1.
\]
They require only \(x,x^2\), small scalar products
and additions. The last available power is \(y^{A/4}\).
For \(q=16b^8\), instead put \(x=y^{A/16}\), so \(Z=x^8\).
Keep those four values and append
\[
             x^2\pm2b^2,\qquad 1\pm2b^2x^2 .
\]
Now the last power is \(y^{A/8}\). These values
multiply to the stated left side in the integers.
Use \(b=1,\ldots,8\) in order. A survivor continues
from the last power, without repeating the prefix.

For this particular reciprocal pair, three saved
squares are optimal over rational coefficients. Assume
\(s\ge4,\ q\in\mathbb Q\setminus\{0,1,-1\}\).
The two binomials have no common roots. By the
binomial irreducibility criterion, \(X^H-q\) is
irreducible unless \(q\) is square or \(-4b^4\).
In the latter case the two factors of degree \(H/2\)
are irreducible. Over \(\mathbb Q(i)\) the subsidiary
equations \(X^{H/4}=b(1\pm i)\) and their negatives
have right side of odd valuation at \(1+i\).
Conjugate pairs give degree \(H/2\) over the rationals.
For \(q=a^2,\ a>0\), consider \(X^{H/2}\pm a\).
For both to reduce, \(a\) must be a square and
\(a=4b^4\). The plus half then has irreducible
factors of degree \(H/4=A/8\) by the same argument.
Thus some required factor always has degree at least
\(A/8\). An ordinary polynomial circuit starting with
\(Y\) needs at least \(s-3\) product gates to reach it.
At \(q=\pm1\) the relation becomes a repeated factor.
The degree argument concerns computing the displayed
rational factors. It is not a lower bound on every
Jacobi procedure.

### Matched controls

The [replay](prime_norm_window_wheel_sophiesign.py)
verified 624 signed integer products, with 608 failures
of the wrong scalar. At every group it checked the
product of all evaluated forms against a separate
modular quarter power, and the product of FLINT
symbols against a direct Jacobi implementation. The
small character was checked independently. Direct
primorial gcd and FLINT agreed on both sieves, and
base three, base six and FLINT primality agreed on
all 603 survivors.

| \(r\) | Raw | Eligible | Screened | Primes | Primary squares | Positive replay squares |
|---|---:|---:|---:|---:|---:|---:|
| 20–63 | 1,672 | 1,663 | 407 | 97 | 33,651 | 6,857 |
| 448–479 | 1,216 | 1,210 | 196 | 7 | 181,746 | 6,475 |

The first set has a full sieve to 1,024 and the second
to 131,072. Both remove the fifth-power exception first.
Each matched price includes every surviving primary and
one full independent replay for each prime. Shared input
generation, algebra, division and handoffs are common to
the two sides. The table gives gross savings in this
proof component at free symbol and linear prices.

| Panel | Remaining | Rejected | Groups | Large symbols | Squares saved | % saved | Speed | Break-even µs |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| First | 2 | 310/310 | 1,385 | 5,540 | 620 | 1.531 | 1.01554× | 748.69 |
| First | 3 | 307/310 | 1,357 | 10,856 | 921 | 2.274 | 1.02327× | 567.56 |
| Second | 2 | 188/189 | 435 | 1,740 | 376 | .200 | 1.00200× | 1,445.64 |
| Second | 3 | 189/189 | 409 | 3,272 | 567 | .301 | 1.00302× | 1,159.29 |

The first panel had one proper gcd per method and the
second had none. All other rejections were nonzero sign
disagreements. The three-square escapees were
\((31,177),(41,153),(47,39)\). The two-square escapee
was \((470,165)\). Neither rule missed a prime. No
heuristic interpretation of a pass is needed.

For prices \(J\) per large symbol, \(C\) per group for
linear arithmetic, reads, small symbol and checks, and
\(V\) for any extra setup, the incremental seconds saved
are \(.0066899224\,S-J\,n-C\,g-V\) with table counts
\(S,n,g\). The last column grants free \(C,V\).
At the [local median prices](prime_norm_window_wheel_binomialsign.md)
of 40, 278, 2,124 and 15,816 µs, the three-square
method on the second panel saves .291%, .229%, −.251%
and −3.809% respectively at those same free prices.
The two-square comparator gives .194%, .161%, −.094%
and −1.986%. These are price sensitivities applied
to the control counts. Actual target symbol prices
and rejection rates are unknown.

### Smaller factors alone do not scale

There is no universal positive degree fraction for
arbitrary rational factorizations of prime-specific
sign relations. The following construction and circuit
bound are due to the prime-researcher agent.
Take odd squarefree \(P>1\) below \(H\) and write
\(H=kP+\delta,\ c=kP,\ 0<\delta<P\). At a prime
endpoint,
\[
       (1-y^{2c})(1+y^{2\delta})
       =y^{-2\delta}(1+y^{2\delta})^2 .
\]
The two factors on the left share no complex root:
\(c,\delta\) have the same two-adic valuation and
a root of the second factor requires one extra two
in its order. Factor the first up to sign as
\(\prod_{d\mid2P}\Phi_d(Y^k)\). With \(F=\varphi(P)\)
the maximum degree, including the residual factor,
is \(\max(kF,2\delta)\). For products of increasing
odd primes \(F/P\) tends to zero. Taking \(H\) large
enough compared to \(P\) makes this degree an arbitrarily
small fraction of \(A\). For example the odd primes
through 89 give an upper fraction .121571 at the
production depth \(s=83047170\), with **16,777,216**
cyclotomic outputs and one extra factor. The number
through 199 is already 70,368,744,177,664 outputs.

Here is a stronger price bound for evaluating that
full list. A polynomial circuit with free linear
combinations and \(g\) multiplications that spans
\(r_0\) distinct degrees at least \(D_0\ge1\) needs
\(2^g\ge2^{r_0-1}D_0\). Indeed the first value reaching
\(D_0\) requires at least \(\lceil\log_2 D_0\rceil\)
products, counting the input as degree one. Each
subsequent product can increase the dimension modulo
degrees below \(D_0\) by at most one.

Suppose \(P=p_1\cdots p_h\) with \(h\ge2\) and primes
increasing. For \(d=P\) and \(d=P/p_i\), the pair
\(\Phi_d(X^k),\Phi_{2d}(X^k)=\Phi_d(-X^k)\) spans
degrees \(k\varphi(d)\) and \(k(\varphi(d)-1)\).
The second coefficient is \(-\mu(d)\ne0\).
These degrees are all distinct since the totients
are distinct positive even integers. For the first
pair alone the dimension bound gives
\(2^g/(kF)\ge2(1-1/F)\ge7/4\). Through the \(j\)-th
prime it gives at least \(4^j/(p_j-1)\), using
\(\varphi(P/p_j)-1\ge\varphi(P/p_j)/2\).
Let \(M\) be the maximum of the latter bounds. Then
\[
 \frac{P}{F}=1+\sum_j\frac{\prod_{i<j}p_i/(p_i-1)}{p_j-1}
 \le 1+M\sum_{j\ge1}\frac{(3/2)^{j-1}}{4^j}
 =1+2M/5\le\max(7/4,M).
\]
Hence \(2^g\ge kP>H/2\), so \(g\ge s-1\).
For a single prime \(P\ge5\) the first pair gives
\(2^g\ge2k(P-2)\ge kP\). At \(P=3,\ H\ge16\),
the maximum degree already exceeds \(H/2\).
The replay verified 76 explicit products and 1,474
dimension lists. This closes the full-list method
at the same gate count as the last binomial pair,
before paying for its additional symbols.

Even arbitrary regrouping of that squarefree polynomial
into rational factors leaves \(\Phi_{2c}\) as a compulsory
irreducible constituent of degree \(\varphi(2c)\).
The standard bound \(\varphi(n)\gg n/\log\log n\)
then gives \(g\ge s-\log_2\log s-O(1)\). Passing to
a fixed coefficient field of degree at most eight
can reduce an irreducible degree by at most eight.
This last bound concerns ordinary polynomial factors
of the specified identity. Other joint sign relations
remain possible.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u prime_norm_window_wheel_sophiesign.py
~~~

One M4 thread used 1.73 CPU and 1.82 wall seconds,
peak 50,020,352 bytes. No GPU, training or cloud.
The [direct .50 model](prime_norm_window_queueprice.md)
retains the staggered sieve, handoffs, 75 reserve
days, independent replay and about 138,000 years.
No price advantage is credited from the small tests.
