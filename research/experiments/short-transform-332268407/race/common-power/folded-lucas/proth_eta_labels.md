# Recovering the full candidate mask from binomial residues

A separate process recovered all **463,838 excluded labels**, the exact product of detected factors at each label and the final mask of **4,798,678 eligible inputs** in **6.76 seconds**. It read the prior mask and 8,912,896 bytes describing 32,768 canonical residues. Each residue used the same index and 2,176 output bits. The input blocks were generated from the [31-to-34-bit factor archive](proth_eta_band34.md). The time measures the inverse operation once those blocks are available. [Replay](proth_eta_labels.py)

## Decoding the blocks

Divide the original \(2^{26}\) positions into consecutive blocks of 2,048. Within each block take \(P\) to be the product of the previously eligible numbers \(1+2^m(2+3t)\), with \(m=332192807\). For a nonempty block supply the low 2,176 bits of
\[
 C=\binom{P^2-1}{2^{34}}\bmod P^2,\qquad 0\le C<P^2.
\]
Use 1 for an empty block. As in the [full denominator calculation](proth_eta_decode.md), the residue satisfies \(C=1+u/v\bmod 2^{2176}\). Here \(v\) is the product of the distinct detected primes in that block. The largest observed denominator has 1,073 bits, within the 1,088-bit reconstruction bound. This bound was chosen after checking the archive. A new interval needs its own bound or [additional check](proth_eta_reconstruct.md#checking-a-tentative-height).

For a block starting at \(s\), compute
\[
 z=(-2-2^{-m})/3-s\bmod v.
\]
A prime \(p\mid v\) divides the input at offset \(i\) precisely when \(z=i\bmod p\). Each prime belongs to a unique label. Split the list of eligible offsets into halves. For the left half \(I\), take
\[
 v_1=\gcd\left(v,\prod_{i\in I}(z-i)\bmod v\right),\qquad
 v_2=v/v_1.
\]
Descend with the corresponding divisor on each side, reducing \(z\) at each split. At 18 or fewer offsets, compute the individual gcds, dividing out each hit immediately. No factorization of \(v\) is needed. Multiple primes on one label come out together.

The parent compared every returned offset and factor product with a separate pass over the prime records. The final eligible mask matched SHA-256 dfa4e02bf0221954c94d36237358c7b34b27aeb4dcaddd37e5abb5a9f98ad2f8. The fixed-width input stream has SHA-256 3f100ad00d86b034d6b09f8e43be38fa51ef110ca1a926fa57fd94ca2bdee3be. The child used 6.6406 CPU seconds and 6.7606 seconds elapsed on a low-priority M4 thread, including output packing. Input transfer, generating the coefficients, output transfer and the parent comparison are extra. The smaller 3,942,145-byte global stream recovers a single aggregate product in 2.95 seconds. The two layouts use different moduli.

## Why extending the same prime loop falls short

The measured loop visited 657,841,546 primes in 25.612 seconds, about 25.68 million per second. Suppose it generalizes to wider primes at that rate times a factor \(f\), with a full 365 days, free earlier work through \(2^{34}\) and free decoding. At depth \(b\) it must still visit more than \(2^b/(b\ln 2)-2^{34}\) primes by the [prime-count lower bound](https://arxiv.org/pdf/1002.0442#page=9). The following ceilings give the most favorable subsequent cost under the [direct Proth model](proth_eta_stages.md), ignoring the year's screening cost.

| Speed relative to the measured loop | Maximum complete depth in bits | Modeled T4-years for a 50% discovery chance at that depth |
|---:|---:|---:|
| 1 | 54 | 171,267 |
| 1,000 | 64 | 144,506 |
| 1,000,000 | 75 | 123,312 |

This calculation uses \(p=e^\gamma b/m\) and \(\lceil\ln(1/2)/\ln(1-p)\rceil\) independent trials at 2,256,001 seconds each. The first integer depth beating the existing 110,663 T4-year Mersenne comparison is 84. Reaching 84 bits by this loop in one year requires a rate above 410 million times the measured one. These limits apply to visiting every prime in the interval. A method that computes the decisions directly could avoid the enumeration.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_labels.py
~~~
