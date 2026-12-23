# A shared product of 28 binomial coefficients

Use \(M=332192807,\ s_i=3073+6i,\ n_i=1+29s_i^2 2^M\) with
\(0\le i<2^{26}\). For \(J=166096435\), **one common integer**
\(C_J\) with 28 binomial factors gives
\[
                   n_i\text{ prime}\quad\Longleftrightarrow\quad
                   \gcd(n_i,C_J)=1 .
\]
Indeed \(2^{M+28}<n_i<2^{M+63}=2^{2J}\) and \(2^J<n_i\).
The first binomial by itself is larger than \(2^{2^J}/(2^J+1)\),
so explicit evaluation is infeasible. This is a reduction in the
number of expressions relative to the [dyadic screen](proth_cm58wrapfirst.md).
A small-cutoff comparison found the ordinary sieve faster.
[Arithmetic replay](proth_cm58wrapshared.py)

## Construction and proof

For a positive integer \(b\), let \(K=2^b\). Start at \(r=0\).
While \(2r<b\), take \(s=\max(1,2r)\), record the pair \((r,s)\),
and replace \(r\) by \(s\). With final shift \(R\), set
\[
             C_b=2^{-R}\prod_{r\to s}\binom{K/2^r}{K/2^s}.
\]
Each binomial has valuation \(s-r\) at two by pulling out the
ratio of its arguments. The remaining binomial has top row
one less than a power of two, hence is odd. Thus \(C_b\) is an
odd integer. Every prime dividing it is at most \(K\).

In fact **every odd integer through \(K\) divides \(C_b\)**.
For any odd \(3\le d\le K\), write \(K=qd+u\), with \(0<u<d\).
Set \(v=\nu_2(q)\). Since \(2^v\mid u\), we have \(2^v<d\)
and \(2^{2v}<K\). Thus \(v<R\). Consider the pair with \(r\le v<s\).
For \(U=K/2^r,\ V=K/2^s\) the contribution at divisor \(d\) is
\[
             \lfloor U/d\rfloor-\lfloor V/d\rfloor
                        -\lfloor (U-V)/d\rfloor
               = [\{V/d\}>\{U/d\}].
\]
With \(\epsilon=u/d\), the two fractions on the right are
\(((q\bmod 2^s)+\epsilon)/2^s\) and \(\epsilon/2^r\).
The former is larger because \(q\bmod 2^s\ge 2^r\) and
\(s\le2r\) for \(r\ge1\). At the first step with odd \(q\),
\((1+\epsilon)/2>\epsilon\). Earlier steps have \(2^s\mid q\)
and contribute zero. Apply this at each prime power
\(d=p^j\le K\). Legendre's factorial formula adds at least one
copy of \(p\) for every such \(j\). This proves the divisibility.

For \(b=J\), the last shifts are \(67108864\to134217728\).
The entropy bound on each binomial gives
\[
  \log_2 C_J\le 2^J\sum_{r\to s} 2^{-r} H_2(2^{r-s})<1.725\,2^J .
\]
The replay bounds terms starting at \(r=64\) by a geometric series.
The lower bound on the first binomial follows by comparing the
largest coefficient with the average of the \(K+1\) coefficients.
The [19-factor criterion](proth_cm58wrapdet.md) uses much larger,
input-dependent indices.

## Extracting the product of the prime inputs

Suppose all primes through \(B=2^{26}\) have been sieved. A label
cannot be a proper power. Modulo three it is two, excluding even
powers. An odd exponent \(h>1\) in \(n_i=z^h\) gives \(2^M\mid z-1\)
by the odd geometric sum, contradicting \(z\le\sqrt{n_i}<2^M\).

Choose any subset on one side of the split below and let \(P\)
be its product, using each index at most once.

| Side | Cutoff \(K=2^b\) | Binomials |
|---|---|---:|
| \(n_i<2^{M+37}\) | \(2^{M+11}\) | 29 |
| \(n_i>2^{M+37}\) | \(2^{M+37}\) | 29 |

In both cases \(K<n_i<KB\). At any composite input, every
exact prime power \(p^e\parallel n_i\) has complementary factor
greater than \(B\) and so \(p^e<K\). For each \(p>B\) the quadratic
has at most two roots over \(\mathbf F_p\), and the index range
has length \(B<p\). Therefore
\[
       \frac{P}{\gcd(P,C_b^2)}
                =\prod_{\substack{i\text{ in the subset}\\ n_i\text{ prime}}}n_i .
\]
The large product and the binomial evaluation both pose costs.

A smaller correction suffices. If two distinct labels share \(p\),
then \(p\mid3073+3(i+j)\) since \(p\nmid 6(i-j)\). Their common
valuation is one since
\(3073+3(i+j)\le H=6B+3064<B^2\).
Hence one may replace \(C_b^2\) by \(C_b D\) with
\[
                   D=\binom{H}{H/2}\binom{H/2}{2B}.
\]
For \(B<p\le H\), the first binomial covers odd \(\lfloor H/p\rfloor\).
For even values \(2,4,6\), compare the floors of \(2B/p\) and
\((B+1532)/p\) with \(\lfloor H/(2p)\rfloor\).
At 2 both floors are zero since \(p>H/3>2B\). At 4 they sum to
at most one since \(p>H/5>B+1532\). At 6 their sum is at most
two. The second binomial supplies the carry in each case.
All primes introduced by \(D\) are below both cutoffs.

The extra copy can matter in reduced examples. For \(b=17\),
\(1+575\cdot2^{13}=389\cdot12109\) and
\(1+2909\cdot2^{13}=389\cdot61261\). Their product divided by its
GCD with \(C_{17}\) leaves 389. Squaring the cover gives quotient one.

## Checks and timings

The first carry was checked for 65,519 odd divisors through \(b=16\).
At \(b=12,16,18,20\), the normalized products contained the full
odd LCM and their prime supports were verified using primorials.
FLINT agreed with all 2,158 reduced decisions, including 397 primes.
For \(B=64,\ s_i=13+6i,\ M=1,2,3\), six groups after filtering
had 100 labels, 57 prime inputs and three shared factors. Both
corrections gave the exact products of prime labels.

For a small cutoff and the actual exponent put \(x=2^M\bmod C_b\),
\(a_i=29s_i^2\) and \(G=\gcd(C_b,\prod_i(1+a_ix))\). Every
individual GCD divides \(G\), so recomputing the individual GCDs
against \(G\) recovers them exactly. Direct GCDs and a separate
sieve using modular powers gave the same prime supports.

| \(b\) | Raw indices | Cover bits | Nonunit GCDs | Build, s | Pooled, s | Direct GCDs, s | Sieve, s |
|---|---:|---:|---:|---:|---:|---:|---:|
| 18 | 128 | 451,897 | 84 | 0.0037 | 0.623 | 4.238 | 0.0164 |
| 20 | 10 | 1,807,736 | 5 | 0.0211 | 0.534 | 2.294 | 0.0204 |

The first batch used indices 0 through 127. The second used
0 through 7, 10,988,687 and 58,853,637. Both lie within the
completed factor range. These CPU timings include modular powering
in each comparison. The whole replay used 7.95 internal CPU seconds,
11.04 seconds elapsed and 62,914,560 peak resident bytes on one
low-priority thread. Earlier trials were additional.

[Low bits and Gaussian estimates](proth_cm58wrapheatprecision.md) ·
[Exact cyclic diffusion tests](proth_cm58wrapwalk.md)

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapshared.py
~~~
