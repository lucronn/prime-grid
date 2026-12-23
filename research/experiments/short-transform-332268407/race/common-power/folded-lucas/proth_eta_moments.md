# Screening the whole list with weighted inverse pairs

A single exact transform can turn 69,206,016 field sums into a
one-sided primality screen for all **5,437,626** current candidates.
It uses 23 shared random weights. Every prime is retained. Each
composite, including one with repeated prime factors, passes with
probability exactly \(1/69206017\) over the weights.

The full-size output stage took **2.35 seconds** with synthetic sums.
Computing the actual input sums is open. Direct enumeration would
start with roughly \(2^{166096417}\) possible odd integers. The
conditional one-year schedule requires an average **0.39047 seconds
per sum** including overhead outside setup and proofs.
[Checks and mask](proth_eta_moments.py) · [Streaming decoder](proth_eta_moments.cpp)
· [Frequency calculation for the open step](proth_eta_traces.md)

## A graph shared by all labels

Use the [30-bit sieve](proth_eta_band.md) with the [700 extra exclusions](proth_eta_poles.md).
Write
\[
 m=332192807,\quad W=2^m,\quad Y=2^{30},\quad H=3\cdot2^{26},\quad
 n_t=1+W(2+3t),\qquad 0\le t<2^{26}.
\]
The refined mask in the replay has SHA-256
`1b89d53d9a403f402947eb37c21437f871b011415ccca6c929e0a74090e57844`.
Use \(p=33\cdot2^{21}+1=69206017,\ g=5,\ L=p-1\).
The replay verifies primality and the generator using the prime
divisors 2, 3 and 11 of \(L\). The only label with \(p\mid n_t\)
is 23,646,604, which the original trial sieve already removed.

For every odd \(Y<a<2^{166096418}\), set \(b=a^{-1}\bmod W\)
in \([1,W)\). Put
\[
 i=\lfloor\log_2 a\rfloor,\qquad
 A=2^{i-5}\lfloor a/2^{i-5}\rfloor,\qquad
 d(a)=\lfloor\log_2(i/30)\rfloor .
\]
Keep the pair precisely when
\[
 b>Y,\qquad A b\le WH,\qquad a b=2\bmod3,\qquad p\nmid ab.
\]
The first six bits of \(a\) and its bit length specify the upper
bound for \(b\). In particular each such interval of \(a\), after
splitting by residue modulo 3, uses one fixed interval for \(b\)
and the opposite nonzero residue. All labels use these same intervals.

Every pair has \(ab=1+Wh\). Since \(a/A<33/32\) and \(W=2\bmod3\),
\[
 0<h<33H/32=3(p-1),\qquad h=2\bmod3.
\]
Hence \(h=2+3t\) for \(0\le t\le p-2\). This slightly larger range
allows the rough upper bound on \(b\). The residues
\(x_t=1+W(2+3t)\bmod p\) are distinct throughout the larger range.
Thus extra pairs cannot contaminate any target bin.

## Why a composite cannot hide in every band

For each of the 23 indices \(0\le d\le22\), independently choose
a uniform \(w_d\in\mathbf F_p\) after fixing the list. Define
\[
 S_j=\sum_{(a,b)\ {\rm kept}} w_{d(a)} a^j b^j\bmod p,
 \qquad 0\le j<L.
\]
For nonzero \(x\), Fourier inversion in the multiplicative group gives
\[
 C(x)=-\sum_{j=0}^{L-1} S_j x^{-j}
     =\sum_{ab=x\bmod p} w_{d(a)}
\]
over kept pairs, since \(L=-1\bmod p\). Retain \(t\) when \(C(x_t)=0\).
For a prime the sum is empty.

Let \(q\) be the smallest prime divisor of a surviving composite.
Then \(Y<q\le\sqrt{n_t}<2^{166096418}\), and \(Y<n_t/q<W\) since
\(n_t<WH\) and \(H<Y\). Thus \(a=q,b=n_t/q\) is a kept pair.
In its band write \(J=30\cdot 2^{d(q)}\). Every \(a\) in this band
has \(2^J\le a<2^{2J}\le q^2\). Any such divisor of \(n_t\) must
itself be prime. Each distinct value occurs once since \(b\) is unique.
Consequently the coefficient of \(w_{d(q)}\) is between 1 and
\(\lfloor(m+28)/30\rfloor=11073094<p\). Fixing all other weights
leaves exactly one bad value of that weight. This argument needs
neither a distribution of the factors nor independent pass events.

## Decoding cost

Write \(R=2^{21},\ j=33r+s,\ x=g^e\). For each \(s=32,\ldots,0\)
the [native program](proth_eta_moments.cpp) takes the unnormalized
radix-two transform
\[
 Y_s(k)=\sum_{r=0}^{R-1} S_{33r+s}(g^{-33})^{rk}.
\]
At each desired \(x\), Horner evaluation at \(x^{-1}\) combines the
33 outputs at \(k=e\bmod R\). Negating gives \(C(x)\). Iterating
the powers of 5 enumerates all nonzero \(x\). The affine map
\(x_t=25122132+3080188t\bmod p\) identifies the desired outputs using
the mask. The program verifies that every selected bit is used once.
The target array, row and twiddle table use about 100 MB in total.

The synthetic benchmark sets \(C(x)=x+5x^{995}\) except at three
selected positions where it sets zero. This polynomial has no nonzero
roots since \(-5\) is a nonsquare and 994 is even. Orthogonality gives
the two nonzero moments of the polynomial directly. Subtracting
the three geometric sequences supplies the changes. The program
checked every decoded value and recovered precisely labels 9,
33,554,444 and 67,108,855. An independent input-file run used
\(C(x)=x-52843824\) with two nonzero moments and recovered just label 9
in 1.77 seconds. Both runs used one low-priority Mac process. The
timing covers the native calculation after compilation. The three
planted positions carry no primality information.

## Cost and discovery assumptions

Use the [density and joint model](proth_eta.md) through order 12
with the [30-bit marginal interval](proth_eta_band.md) of
\(160\) to \(162\) parts per billion. Under that model the extra
198,531 sieving primes increase the marginal estimate by at most
\(\exp(198531/(2^{30}-1))\), keeping it below the upper endpoint.
The joint lower bound still applies when these primes are omitted
from the remaining product. The modeled probability of at least
one prime among \(N=5437626\) labels exceeds 0.58105692.

The probability over fresh weights that any composite passes is at
most \(N/p<0.078572\). This alone gives a modeled discovery floor
above 50.248%. A better rule chooses **one uniformly random zero**
when there is one. Conditional on a list with a prime, fix that
prime and use a uniform random order independent of the weights.
Each composite passes and precedes the fixed prime with probability
\(1/(2p)\). A union bound gives a modeled success floor above
\[
 0.58105692\left(1-\frac{N-1}{2p}\right)>0.55822.
\]
A selected input must pass the base-three Proth proof and an
independent check. With [projected proof slots](proth_root_budget.md)
of 2,256,001 seconds each, 1,000 setup seconds and 0.39 seconds
per moment, the total would be 31,503,348.24 seconds.
Sustained moment generation at this rate remains unverified.

## Small calculations from actual inverse pairs

For the first three controls the label length is \(2^k\), the
field prime is \(33\cdot2^{k-5}+1\) and the cutoff replaces
\(Y\). The last uses a wider field than needed and bands starting
at exponent six. Each uses the corresponding square-root bound.

| \(m\) | Length | Cutoff | Field prime | Pairs | Eligible primes | Eligible composites |
|---:|---:|---:|---:|---:|---:|---:|
| 19 | 64 | 1,024 | 67 | 51 | 12 | 2 |
| 27 | 64 | 1,024 | 67 | 110 | 10 | 8 |
| 23 | 2,048 | 32,768 | 2,113 | 1,335 | 241 | 57 |
| 23 | 32 | 96 | 67 | 87 | 4 | 9 |

Direct inverse-pair moments, inverse transforms and independently
factored inputs agreed on all 2,310 nonzero field bins. A separate
mixed-radix implementation reproduced those comparisons. The 2,048-label
test had 20 pairs in the extra range. All 267 eligible primes passed
and all 76 eligible composites failed for the replay weights. For
\(796917761=127^2\cdot49409\), the value is \(w_0+w_1\). Exactly 67
of 4,489 weight pairs pass. The replay's fixed random stream is for
reproducibility. The probability bound requires fresh uniform weights.

Run in this directory. Omit `--demo` for just the small checks.
The file interface `--moments PATH` expects 33 consecutive rows,
descending \(s=32,\ldots,0\), with \(S_{33r+s}\) in increasing \(r\)
inside each row, as little-endian unsigned 32-bit field elements.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_moments.py --demo
~~~
