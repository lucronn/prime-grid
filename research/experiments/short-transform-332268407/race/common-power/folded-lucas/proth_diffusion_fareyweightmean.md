# Two short means that recover the quadratic prime product

For the [quadratic interval](proth_diffusion_fareyintervalproduct.md)
take \(M=332\,192\,807,\ s_i=3073+6i,\ 0\le i<2^{26}\) and
\[
 n_i=1+29s_i^2 2^M,\qquad A=\prod_i n_i,\qquad
 G=\prod_{n_i\ {\rm prime}}n_i .
\]
The products can also use any subset of the labels. Write \(r\) for
the number of prime labels. Put \(K=2^t,\ d(x)=\gcd(A,x^K+1)\).
A single **118-bit ordinary mean** or **117-bit weighted mean**
recovers all the prime labels when \(r\le2\). Computing either
mean efficiently over \(x\bmod A\) remains open.
[Replay](proth_diffusion_fareyweightmean.py)

## When the means are exact

Require \(0\le t<M\) and that every prime \(p\mid A\) with
\(\nu_2(p-1)>t\) is a prime label. Every prime label qualifies and
occurs once in \(A\), since its size exceeds the difference between
any two odd multipliers and all labels are odd. Locally \(x^K=-1\)
has exactly \(K\) solutions for a qualifying prime and zero for
every other prime by cyclicity. Thus \(d(x)\) is the product of
the independently selected prime labels with fractions \(K/p\).

The largest multiplier \(29s_i^2\) has 63 bits. The
[descent schedule](suffix.py) gives order depth 83,073,797 and
812 steps. The [divisor exclusion](suffix.md) applies because
\(M=2\bmod3\) rules out the cube exception. Therefore
\(t\ge83\,073\,796\) suffices. The first choices in the required
classes are

| Mean | Congruence | First sufficient \(t\) |
|---|---|---:|
| Weighted | \(t=92\bmod184\) | 83,073,884 |
| Ordinary | \(t=184\bmod368\) | 83,073,976 |

Smaller choices in the same classes give the identities under
the stated condition on the prime factors. The schedule alone
leaves that condition open for those choices.

## One extra bit removes the weights

Use \(D=2^{57}\) and
\[
 N=43\,717\,618\,369\cdot3970299567472902879791777
   =173572041301386133847337989070351713 .
\]
Both primes divide \(2^{184}+1\), so \(K=-1\bmod N\) for
the ordinary class and \(2^M D=1\bmod N\) since \(368\mid M+57\).
The larger prime has \((-58/p)=-1\), excluding any divisor
of \(n_i=1+58(2^{(M-1)/2}s_i)^2\). At the smaller prime the
two roots of \(D+29s^2=0\) are 33,127,712,767 and 10,589,905,602.
Both exceed \(s_{\max}=402\,656\,251\). This makes \(A\) a unit.
The ordinary mean is therefore
\[
 H=A^{-1}\sum_{x\bmod A}d(x)
   =\prod_{p\mid G}\frac{p-K+Kp}{p}=G^{-1}\pmod N .
\]

## Weighted version

Put \(U=2^{92}+1,\ V=277\cdot30269,\ R=3UV\).
The distinct prime factors of \(R\) are \(3,17,277,30269\) and
\(291280009243618888211558641\), all with \((-58/p)=-1\).
Consequently \(A\) is invertible. Define \(w(d)\) by CRT
\[
  w(d)=d\bmod U,\quad
  w(d)=\left(\frac3d\right)d\bmod V,\quad
  w(d)=[d=1]\bmod3 .
\]
All three components are multiplicative. Every prime label is
17 modulo 24, hence \((3/p)=-1\). The weighted class gives
\(K=-1\bmod U,\ K=1\bmod V,\ K=1\bmod3\). Thus
\[
 J=A^{-1}\sum_{x\bmod A}w(d(x))
   =\prod_{p\mid G}\frac{p-K+Kw(p)}p
   =\begin{cases}
    G^{-1}&\bmod U,\\
    (-1)^r G^{-1}&\bmod V,\\
    (-1)^r&\bmod3 .
   \end{cases}
\]
This yields \(G\bmod UV\) and the parity of \(r\).
Here \(2^M D=1\bmod UV\) follows from \(184\mid M+57\).

## Distinguishing zero, one and two

Let \(Q=N\) or \(UV\), and \(g=G\bmod Q\). One hit gives
\(Dg\bmod Q=D+29s^2\) as an ordinary integer. Two hits give
\[
 B=(D+29s^2)(D+29z^2)\equiv D^2g\pmod Q,\qquad B=265\bmod696 .
\]
Indeed \(s^2=z^2=1\bmod24\) and \(696=24\cdot29\).
Both moduli are coprime to 696 and
\[
 B\le B_{\max}=(D+29s_{\max}^2)^2
   =23483181253609692626860048442190271801<696Q .
\]
At \(g=1\) the least CRT lift is \(D^2+609Q>B_{\max}\) in
both cases, ruling out a pair. For the ordinary mean, a single
would give the pair lift \(D(D+29s^2)+145N>B_{\max}\).
Here \(145N>B_{\max}\) and \(D(D+29s^2)<5N\), so the
displayed lift lies in the canonical range below \(696N\).
For the weighted mean the sign modulo three already detects a single.

For a genuine pair put \(q=(B-D^2)/29=D(s^2+z^2)+29(sz)^2\).
Then \((sz)^2=(q-2D)/29\bmod2^{60}\) since odd squares are
one modulo eight. Odd roots agree up to sign modulo \(2^{59}\)
and \(sz<2^{58}\), so lifting one root suffices. Subtract its
square times 29 from \(q\) and divide by \(D\) to obtain
\(s^2+z^2\), then recover \(s+z,|s-z|\). More than two hits
fall outside this guarantee.

## Controls

The replay enumerated all 108,618 residues across
\(A=343,257,49\cdot353,257\cdot353\), with \(t=4,\ U=17,\ V=5\)
and ordinary modulus 17. For the quadratic intervals below,
FLINT tested each label. Each \(n_i<2^{2(t+1)}\), so a factor
one modulo \(2^{t+1}\) has cofactor one by the same congruence.
The replay expanded every subset with its exact multiplicity
modulo the readout and checked one actual gcd per subset using
CRT and the roots \(3^{(p-1)/(2K)}\) at selected primes.

| Mean | \(M\) | \(t\) | Interval | Prime multipliers \(s_i\) | Normalized sum |
|---|---:|---:|---|---|---:|
| Weighted | 127 | 92 | [0,12) | 3121, 3139 | 48913198558125797327883611213515660 |
| Weighted | 311 | 276 | [0,12) | none | 1 |
| Ordinary | 311 | 184 | [0,64) | 3385 | 119669434762291540191578717593763719 |
| Ordinary | 679 | 552 | [0,64) | none | 1 |
| Ordinary | 679 | 552 | [69,159) | 3487, 4021 | 128116042195453127591060832972480325 |

Both decoders also recovered 4,096 supplied sets each at the
target spacing and sufficient depths, including the endpoint pair.
These runs used planted prime labels. The final one-thread nice-19
M4 replay used 0.5839 internal CPU seconds, 0.73 elapsed seconds
and 31,948,800 peak resident bytes. Small exploratory checks were
additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyweightmean.py
~~~
