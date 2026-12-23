# Testing the decoder at the factor sizes in the one-year model

The Mac recovered and verified an **18,000,001-bit divisor** of
\(2^{342000019}-1\) in **7.52 seconds** given a packed block of
36,000,001 signs. The exponent is composite by construction. The
timing covers 18 stages of decoding and divisor checks. The setup
used the known split to generate the signs. For unknown inputs the
open operation is producing the first correct signs of a useful
split from the exponent alone.
[Code](packed_prefix.py) · [Results and sign hashes](packed_prefix.json)

## Exact recovery by one rational interval per stage

Write \(M=2^p-1=qr\) with odd coprime \(q,r>1\), and let
\(h=1+ur\), where \(u=-2r^{-1}\bmod q\). Take \(1\le s\le2^B\)
coprime to \(q\), and suppose \(q<2^B\) and \(p>4B+2\). The
simplest choice is \(s=1\). Use the [same sign rule](prefix_factor.md)
on \(t=s2^j\) for \(0\le j\le 2B-2\). This selects one specific
root pair. An integer with more than two distinct prime divisors
can have many such pairs.

Let \(a=\min(su\bmod q,-su\bmod q)\). At stage \(b\le B\) the
first \(2b-1\) signs give the leading \(2b\) bits of
\(\|hs/M\|\), where the bars denote distance to the nearest
integer. The first bit is zero. A negative sign marks a change
between adjacent bits. Packed prefix XOR at shifts \(1,2,4,\ldots\)
recovers the word \(K\) in logarithmically many passes.

The distance between \(\|hs/M\|\) and \(a/q\) is at most \(s/M\).
The rational \(a/q\) lies at least \(1/(q 2^{2b})\) from every
endpoint of a dyadic interval of width \(2^{-2b}\), since \(q\)
is odd and \(\gcd(a,q)=1\). The size assumption makes the prefix
exact for \(a/q\). Once \(q<2^b\), the interval
\[
 [K/2^{2b},(K+1)/2^{2b}]
\]
contains precisely one reduced rational of denominator below \(2^b\).
Two distinct such rationals differ by more than the interval width.
The denominator of the simplest fraction in the interval is therefore
\(q\). This avoids enumerating possible denominators or imposing
any congruence condition on them. Each stage verifies the proposed
denominator \(d\) by computing \(\gcd(2^p\bmod d-1,d)\) and accepts
only a proper factor. Incorrect signs can cause a missed split.
Every survivor still needs a full primality test.

The implementation calls the continued-fraction routine in the
installed 64-bit macOS FLINT 3.6.0 wheel. The bindings use the two
signed words of the public rational type.
[FLINT type](https://github.com/flintlib/flint/blob/v3.6.0/src/flint.h.in)
· [Interval algorithm](https://github.com/flintlib/flint/blob/v3.6.0/src/fmpq/simplest_between.c)

## Controls and measured work

The small replay checks 2,212 fractions against Python's independent
nearest-denominator calculation. It regenerates 227 signs for each
of the 53 archived splits above 84 bits, checks the first 199 against
the earlier transcripts and recovers all 53 factors.

For large tests set \(q=2^B-1\) and \(p=mB\). Then \(r=M/q\equiv m\bmod q\).
Use a deterministic \(B\)-bit multiplier from SHAKE256, check coprimality,
solve \(37a\equiv-2s\bmod q\) or \(19a\equiv-2s\bmod q\) as appropriate,
then fold toward zero. The leading word is exactly \(a(2^B+1)\)
since \(2^{2B}=(2^B-1)(2^B+1)+1\). Its binary Gray code is the
sign stream. The decoder receives the packed stream, exponent and
widths. It uses the same continued-fraction routine on every input.

| Factor bits \(B\) | Constructed exponent | Supplied signs | Stages | Decode and verify |
| ---: | ---: | ---: | ---: | ---: |
| 65,536 | 2,424,832 | 131,071 | 1 | 0.0047 s |
| 9,617,859 | 355,860,783 | 19,235,717 | 1 | 1.5667 s |
| 18,000,001 | 342,000,019 | 36,000,001 | 18 | 7.5194 s |

For the last input, the final reconstruction took 3.1226 seconds
and the final gcd check 0.1834 seconds. The complete low-priority
replay including setup took 11.46 seconds wall time. These are
specific known-split controls. The timing on arbitrary denominators
and the cost of obtaining the input block remain unverified.

## A conditional cost target for the missing sign generator

Assume 1,800,000 available independent candidates each with
[reference probability](../../broad-screen/ranking.json)
\(u=1/2231746.1413538274\) and the same test cost as the
[T4 benchmark](../../broad-screen/cuda/summary.json). Assume an
exact, prime-preserving screen with survival probability
\(s_b=83/(b-1)\) at width \(b\). This extrapolates the historical
model well beyond the observed factor sizes. It assumes that a
single consistent stream for each composite exposes the required
small split at the appropriate stage. In particular, an arbitrary
choice of CRT split could miss a small divisor. The estimates are
conditional on this screening power and on supplying the modeled
population. The [December 15 candidate list](finite.md) has only
60,057 entries with different individual odds.

Start with 84 bits already screened, double the target at each
stage and stop at \(B=18000001\). Read only the additional signs
needed at each stage. Stop a candidate at its first verified factor.
With \(L_0=0\) and \(L_i=2b_i-1\) for later widths, the expected
number of signs per original input is
\[
 \sum_{i=1}^{18} s_{b_{i-1}}(L_i-L_{i-1})=3098.37.
\]
The expected number of decoder calls is 1.9921 or less. These
averages depend on the ability to generate short prefixes cheaply.
An implementation that computes the entire block for every input
would require more than 11,600 times the modeled mean sign count.

Let \(J\) have the binomial law with parameters \(1800000,s_B\).
Test the first \(\min(8,J)\) survivors. Averaging
\(1-(1-u/s_B)^{\min(8,J)}\) gives 0.50579809. This includes
the chance of obtaining too few survivors. The replay independently
recomputes it by summing the probability of first success at each
survivor rank.

Set a total cap of 6.3 billion replies, averaging 3,500 per input.
Using the same expectation formula with \(L_i^2\) gives the second
moment. Bernstein's inequality bounds the probability of exceeding
the cap by 0.001318. The replay also checks a tighter exponential
moment bound directly from all 18 stopping probabilities. Deducting
every overrun gives a conditional success lower bound of 0.504480.

Reserve eight full tests and another test-length slot for independent
Lucas–Lehmer verification at 26.1111 days apiece. About 130 days
remain for the complete screening workload, allowing **6.24 seconds
per original input on average**. Using the reply cap requires
**561 correct signs per second** after charging the associated
selection, decoding, checking and overhead to the same time budget.
The full verification slot is a planning allowance, with independent
proof timing, error recovery and publication still open. This model
specifies a break-even workload for research. The sign-generation
step has no measured rate on unknown inputs.

## Replay

From this directory, append the option --small for just the short controls.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B packed_prefix.py
