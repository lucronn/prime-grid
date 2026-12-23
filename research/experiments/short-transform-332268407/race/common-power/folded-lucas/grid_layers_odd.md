# How much of the odd exponent can a seed skip?

For any prime in the [32 layers](grid_proth_windows.md), even knowing
the exact order of a randomly selected nonsquare for free gives a mean
saving of **under 23.004 bits** in the exponent. For the inputs below,
the fraction saving at least 1,024 bits is **below \(2^{-233}\)**.
The exponents have about 332 million bits. For fixed base 3, the
[grid controls](grid_proth_diagonal.md) give empirical results only.
[Replay](grid_layers_odd.py)

## Scalar generation with inversions

Use \(p=1+2^M h\), where \(M=186964201+2t\), \(0\le t<32\),
\(h=L^2/A,\ A=6j+5,\ 0\le j<2^{23}\) and
\(L=\operatorname{lcm}_{i\le50331647,\ (i,6)=1}i\).
The [lcm check](proth_interval_nodes.py) gives 145,228,641 bits for
\(L^2\). Thus \(h>2^{145228614}\) and \(2^{332192815}<p<2^{332192904}\).

Suppose this label is prime. The seed \(b=3q^2\), \(0<q<p\), is a
nonsquare since \(p=17\bmod24\). Write its order as \(2^M d\) with
\(d\mid h\). The shortest exponent giving minus one is \(2^{M-1}d\),
saving \(\log_2(h/d)\) bits. This includes every choice of exponent
adapted to the seed. For example, suppose a [scalar checkpoint](grid_proth_gap.md)
\(x\) must satisfy \(x^{2^{s-1}}=-1\), \(2\le s\le M\).
A circuit using only \(b,\pm1\), multiplication, squaring and inversion
produces \(x=\pm b^e\). Acceptance requires \(d\mid e\) and
\(v_2(e)=M-s\). At multiplicative depth \(D\), \(|e|\le2^D\) by
induction even with free inversions. Generating and checking together
cost at least \(M-1+\lceil\log_2 d\rceil\) multiplicative levels.
This bound concerns one seed and these operations. It allows a faster
verifier when another source supplies the checkpoint.

## Even a seed-dependent choice of exponent

Choose \(q\) uniformly from \(1,\ldots,X\) with \(X=2^{166098000}\).
Write \(b=g^u\) for a generator of the multiplicative group and set
\(D=h/d=\gcd(u,h)\). For every \(e\mid h\), the condition \(e\mid D\)
picks out one coset of the subgroup of index \(e\) for \(q\), since
twice the exponent of \(q\) plus the exponent of 3 vanishes modulo
odd \(e\). Expanding its indicator in the \(e\) multiplicative characters
trivial on this subgroup gives
\[
 \left|\Pr(e\mid D)-1/e\right|
 \le\delta=\sqrt p(1+\log p)/X<2^{-1519}.
\]
Indeed each nontrivial character has complete additive Fourier sums of
magnitude \(\sqrt p\) at nonzero frequencies and zero at frequency
zero. The magnitude follows by expanding the square and summing over
the ratio of the two field elements. The transform of the interval
has magnitude at most \(p/(2\min(a,p-a))\) at \(0<a<p\) by the
geometric sum. Fourier inversion and the harmonic sum give the bound.

Sum the prime-power divisibility probabilities weighted by \(\log_2 l\).
Extending the geometric series at each prime gives
\[
 \mathbb E\log_2 D\le145228641\delta+
 \sum_{5\le l\le50331647,\ l\ {\rm prime}}
              \frac{\log_2 l}{l-1}<23.004.
\]
If \(D\ge2^{1024}\), multiply its prime factors in any order until
crossing that threshold. This gives a divisor \(e\mid D\) in
\([2^{1024},2^{1050})\). For \(\alpha=3/10\), a union bound gives
\[
 \Pr(D\ge2^{1024})
 \le2^{1050}\delta+2^{-1024\alpha}
 \prod_{5\le l\le50331647,\ l\ {\rm prime}}
 (1-l^{\alpha-1})^{-1}<2^{-233}.
\]
The product bounds the sum of \(e^{\alpha-1}\) over all such divisors.
The replay uses [integer bins](grid_proth_smooth.py) with \(l\le2^{j/16}\)
and upward-rounded weights \(w_j\ge j\sum 1/(l-1)\). Each bin contributes
at most \(w_j/16\) to the mean. Set \(B=2^{j\alpha/16}\) and let \(a\)
be the first prime in the bin. Since \(-x\log(1-B/x)\) decreases for
\(x>B\) by its series, the contribution to the natural log of the
product is at most \(-(w_j/j)a\log(1-B/a)\). The resulting base-two
logarithm is below 73.292. Even \(2^{78}\) uniform draws per label over
all \(2^{28}\) labels give a chance below \(2^{-127}\) of one such saving
at a prime. The union bound allows reuse of the same draws across labels.

## Short inputs and preselected exponents

Fix a positive odd exponent \(r\le h/2^S\). Count primes \(q<2^B\)
for which \(b^{2^{M-1}r}=-1\). Let their count be \(Q\). These \(q\)
all belong to one coset of size \(2^M\gcd(h,r)<2^{332192904-S}\),
by the same argument with \(e=h/\gcd(h,r)\).
Set \(k=\lfloor332192815/B\rfloor\). All products of \(k\) such primes,
allowing repetitions, are below \(p\) and distinct for distinct
multisets. All lie in one coset, so
\[
 (Q/k)^k\le\binom{Q+k-1}k<2^{332192904-S}.
\]
There are more than \(2^B/(2B)\) primes below \(2^B=x\) at these
widths, since \(2^x/(x+1)\le\binom{x}{x/2}\le x^{\pi(x)}\).
The upper bound follows because every prime-power term in the
factorial valuation contributes at most one.

| Input limit \(B\) | Fraction saving \(S=72500000\) | Fraction with \(r=1\) |
|---:|---:|---:|
| 256 | \(<2^{-26}\) | \(<2^{-82}\) |
| 512 | \(<2^{-82}\) | \(<2^{-194}\) |
| 1,024 | \(<2^{-194}\) | \(<2^{-418}\) |
| 2,048 | \(<2^{-417}\) | \(<2^{-866}\) |

The final column takes \(S=145228614\). Each bound applies to each
fixed \(r\). For a menu chosen before the input, sum over its entries.

## Fixed base 3

The replay checked the exact smallest odd part of the order by removing
prime factors of \(h\) and testing every maximal proper divisor of the
result. FLINT and direct Proth powers agreed on every primality decision.
Five smaller copies of the 32-layer construction use cutoffs 11, 17, 23,
29 and 47, with the first odd \(M\) at least the bit length of \(L^2\).

| Sample | Primes | Needed full \(h\) | Largest \(h/d\) | Mean bits saved |
|---|---:|---:|---:|---:|
| Center diagonal | 558 | 494 | 535 | 0.440 |
| Extension | 525 | 477 | 319 | 0.294 |
| Smaller layers | 42 | 18 | 5,239 | 2.889 |

Every prime in these samples needed an odd part greater than one.
A separate exhaustive check over all nonzero \(q\) modulo 353, 929
and 1,601 gave exactly \((p-1)/e\) successes for every \(e\mid h\).
The odd order of 3 at an actual prize-size prime remains unknown.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_layers_odd.py
~~~
