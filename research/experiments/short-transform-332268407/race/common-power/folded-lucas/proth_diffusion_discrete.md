# Exact bit-flip denoising on new candidates

The first held-out group gave **48 primes versus 39.02 expected** in
the top 1% per exponent. The same predictor on fresh exponents gave
**28 versus 29.60**. The apparent gain failed to repeat. Both planted
controls recovered every selected positive.
[Replay](proth_diffusion_discrete.py) ·
[Earlier neural experiment](proth_diffusion_model.md)

## Frozen predictor

Use \(n=1+(6t+5)2^m,\ 0\le t<8192\), odd exponents and the earlier
sieve through 65,536. The training groups at \(m=63,65,\ldots,125\)
contain 39,739 survivors, 10,749 prime. The labels are exact by
Proth's theorem with base three and \((3/n)=-1\) for prime
\(n=17\bmod24\). Each group's first and every 101st survivor also
receive a FLINT primality check.

At test exponent \(m\), give each training row \((u,s)\) weight
\(2^{b(m,u)}\), where \(b\) counts matching exponent residues
modulo \(3,4,5,7,11,13\). Independently flip each of the 13 bits
of \(s\) with probability \(1/4\). Given the resulting label \(t\),
the exact posterior probability of a prime training row is
\[
 \frac{\sum_{(u,s)\ {\rm prime}}2^{b(m,u)}3^{13-d(s,t)}}
      {\sum_{(u,s)}2^{b(m,u)}3^{13-d(s,t)}} ,
\]
with \(d\) the Hamming distance. This serves as the ranking score
for a clean candidate \(t\). A pass over each bit replaces every
paired mass \((a,b)\) by \((3a+b,a+3b)\), evaluating the kernel
at all labels with integer arithmetic. Sort by exact fraction,
breaking ties by smaller \(t\). The planted target uses the same
calculation with odd \(s\) in the numerator.

The first measurement used odd exponents 239 through 301. After
seeing that result, a replication used odd exponents 319 through
381 with the same training data, parameters and metrics. Before
evaluating the targets of each batch, the replay hashes both full
rankings for that batch. The primary metric takes
\(\lfloor n_m/100\rfloor\) of the \(n_m\) survivors per exponent.
Top one per exponent and mean within-exponent ROC AUC are secondary.

| Batch | Survivors | Primes | Top 1% hits | Uniform mean | Lift | Upper tail | AUC |
|---|---:|---:|---:|---:|---:|---:|---:|
| First | 39,802 | 4,057 | 48 / 383 | 39.0186 | 1.2302× | 0.07789 | 0.50318 |
| Replication | 39,781 | 3,065 | 28 / 384 | 29.5965 | 0.9461× | 0.64822 | 0.50278 |

For one pick per exponent, the first batch gave 5 of 32 versus
3.2597 expected, upper tail 0.22241. The replication gave 3 of 32
versus 2.4664, upper tail 0.45239. The upper tails use the
convolution of 32 hypergeometric laws under independent uniform
selection without replacement within each exponent, conditioning
on its actual prime count. For the planted low bit, both AUCs were
one and the top 1% hit counts were 383 and 384. These results
describe small candidates and give no measured prize-scale gain.

## A limit on a noisy final generation step

Consider the [actual archive](proth_diffusion_walk.md) of
\(A=4,798,646\) eligible 26-bit labels. A generator may choose
any distribution over centers \(x\), then flip each bit independently
with probability \(1/4\), retaining a proposal exactly when it is
in the archive. For **any** nonempty target subset of this archive,
the probability gain over uniform sampling is at most
**92,758.246×**. Even a perfect predictor of where to start this
particular noisy proposal falls short of 110,000× in selection alone.

For fixed \(x\) the conditional weight of an eligible label \(t\) is
\(3^{26-d(x,t)}/Z(x)\), where \(Z\) sums these weights over the
archive before normalization. Thus the gain is at most
\(A3^{26}/\min_x Z(x)\). Conditioning a mixture on acceptance
gives a mixture of these conditional distributions, preserving
the same bound.

Split each label into 19 low and seven high bits. For fixed low
center \(y\) use weights \(w(t)=3^{19-d(y,t_{\rm low})}\). Let
\(M=\sum w\), and let \(U_i\) sum these weights on labels whose
high bit \(i\) is one. The largest possible weighted high-bit
distance sum over all choices of high center is
\(D=\sum_i\max(U_i,M-U_i)\). At each integer distance \(0\le d\le7\)
the inequality \(3^{7-d}\ge243-54d\) holds, with equality at
3 and 4. Consequently
\[
           Z(x)\ge243M-54D .
\]
Eight 19-bit kernel transforms give these sums for all \(y\).
The minimum lower bound is 131,497,897,563,180 at \(y=219810\).
The replay checks that center again by direct Hamming distances.
The resulting ratio is \(92758.2456882\ldots\).

The proof also covers final independent flip rates between \(1/4\)
and \(1/2\) by absorbing an earlier independent flip into the
arbitrary prior. It concerns the final output channel with
archive-only rejection. The clean-label ranking experiment above,
further denoising, and scoring or selectively rejecting the noisy
outputs lie outside this bound.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_discrete.py
~~~

SHA-256 receives each exponent, group length and ordered labels
as little-endian unsigned 16-bit integers. The prime and planted
digests, first batch followed by replication, are

~~~text
21a288733f328c6e54508bbbc7b31f8ac7a59450e931b054397277f9f2de8a7e
7b80ce23db0ea47ccbf166697c0de90d28ceb8d5386d32e753b3505b0c86fb2b
1d71e58b8764bd91f0c2a8a54ace63b1c684d197a3cae6bcc8992a2d3bfd3fd9
9ee0e35698336d9b0e96527f535142b0f0806c181c5e117d4edb22e7a0f1b060
~~~

The two prediction batches used 3.8759 CPU seconds. The complete
replay with archive reconstruction and the bound used 6.995 CPU
seconds inside the script, 24.20 elapsed seconds and 137,576,448
bytes peak resident memory on one low-priority CPU thread.
GPU and Colab use was zero.
