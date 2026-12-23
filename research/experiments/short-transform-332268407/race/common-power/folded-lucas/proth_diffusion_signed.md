# Signed diffusion within one candidate

One complete signed average produces the sign required at depth one
of the [relative-sign test](proth_walk.md) on both prime cosets.
The direct implementation costs \(n\) terms. With 255 sampled nonzero
terms, expected sign accuracy fell from 85.33% at \(p=353\) to 51.67%
at \(p=163841\). A bound below shows the sampling cost grows at least
linearly in \(p\) for any fixed accuracy above chance in this observation
model. [Replay](proth_diffusion_signed.py)

## One step with every square multiplier

Let \(n=17\bmod24\), and write \(\chi\) for its Jacobi symbol.
From \(z\), move to \(zs^2\bmod n\) for a uniform unit \(s\), weighting
the transported value by \(\chi(s)\). Apply that operator to the seed
\(F(y)=\chi(y-1)\). Restoring the factor \(\varphi(n)\) gives

\[
 S_n(z)=\sum_{s\bmod n}\chi(s)\chi(zs^2-1)
       =\sum_{s\bmod n}\chi(zs^3-s).
\]

Nonunits contribute zero. Substitution \(u=st\) gives
\(S_n(zt^2)=\chi(t)S_n(z)\) for each unit \(t\).

For a prime \(p\), 1 and 3 represent the two square classes. Within
each class the absolute value is constant. In fact

\[
                 S_p(1)^2+S_p(3)^2=4p .
\]

To see this, sum \(S_p(z)^2\) over all \(z\). Each pair of nonzero
indices \(s,t\) contributes \(\chi(st)\) times the sum over \(z\)
of \(\chi((z-s^{-2})(z-t^{-2}))\). This inner sum is \(p-1\)
for \(s=\pm t\) and \(-1\) otherwise, by the fractional linear
change of variable \((z-s^{-2})/(z-t^{-2})\) in the latter case.
The common \(-1\) contribution cancels. Each of the \(2(p-1)\)
exceptional pairs adds \(p\), since \(\chi(-1)=1\). Also \(S_p(0)=0\).
Grouping by the two square classes proves the formula. Neither trace
can vanish since \(4p\) is not a square. Their ratio modulo \(p\)
is a square root of \(-1\).

## What survives modulo four

The [earlier three-factor test](proth_eta_shifted.md) gives the
prime bit from \(S_n(1)\) on this family. Extending the probe to any
\(z\) gives

\[
 S_n(z)\equiv [\chi(z)=1]S_n(1)\pmod4,\qquad
 S_n(1)\equiv\#\{u\bmod n:u^2=-1\bmod n\}\pmod4 .
\]

Pair \(s\) with \(-s\). Each nonzero pair contributes 2 modulo 4.
At a prime power \(q^e\parallel n\), the number of supported residues
is \(q^{e-1}(q-3)\) when \(z\) is a nonzero square modulo \(q\),
and \(q^{e-1}(q-1)\) otherwise. Both are even, so the support size
is divisible by four for two or more distinct prime factors.
For a prime power \(n=q^e\) here, \(e\) must be odd by \(n\bmod3\)
and \(q\equiv1\bmod4\). The support size is then 2 modulo 4 precisely
when \(\chi(z)=1\). Each prime power dividing \(n\) has zero or two
roots of \(-1\), with two at \(q\equiv1\bmod4\), by lifting simple
roots. This gives the second identity by the Chinese remainder theorem.
The [target progression excludes proper prime powers](proth_eta_shift_extract.md).
The direct check on 88 distinct scaled inputs identified all 32
primes and 56 composites. Proth powering and FLINT agreed.

## Cost of sampling

For a fixed prime coset, take uniform \(t\ne0\), \(z=ct^2\), with
\(c=1\) or \(3\). The two possible signs are equally likely.
Draw independent uniform \(s\) until collecting \(T\) nonzero terms.
Grant the scorer the correct orientation in the coset. Each observed
vote agrees with the true sign with probability \((1+b)/2\), where

\[
 b=\frac{|S_p(c)|}{p-2-\chi(c)}\le \frac{2\sqrt p}{p-3}.
\]

For a decoder using only those votes, majority is optimal. The two
product distributions have square-root affinity \((1-b^2)^{T/2}\).
Cauchy–Schwarz bounds their total variation by
\(\sqrt{1-(1-b^2)^T}\le b\sqrt T\). Thus even 65% accuracy requires
\(T\ge0.0225(p-3)^2/p\). This concerns independent sign samples.
An algorithm exploiting the actual modular addresses or a symbolic
sum has a different observation model.

## Measurements

For each odd \(m\) from 5 through 15 take the first prime
\(p=1+k2^m\) with \(5\le k<2^m,\ k=5\bmod6\). Use seed 20261221
and 128 independent draws per coset. The expected accuracy uses the
exact integer binomial tail for \(T=255\), averaged over the two
cosets. The measured counts use fresh modular samples. They measure
relative sign recovery within a known prime.

| \(p\) | \(S_p(1)\) | \(S_p(3)\) | Expected sign accuracy | Correct of 256 |
| ---: | ---: | ---: | ---: | ---: |
| 353 | −34 | 16 | 85.33% | 215 |
| 641 | −50 | 8 | 73.72% | 182 |
| 11,777 | 62 | 208 | 57.24% | 145 |
| 59,393 | 254 | −416 | 53.59% | 149 |
| 40,961 | 62 | 400 | 53.58% | 127 |
| 163,841 | −50 | −808 | 51.67% | 134 |

The replay also tested every \(z\) on all 17 moduli congruent to
17 modulo 24 through 401, totaling 3,553 checks. The separate
88-input test used \(m=5,7,9,11\), \(k=2+3t<2^m\), \(0\le t<32\)
and removed duplicates. Runtime was 3.038 CPU seconds, 3.60 seconds
elapsed, 32,538,624 bytes maximum resident size on one low-priority
Apple M4 thread. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_signed.py
~~~
