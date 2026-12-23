# First harmonic stage computed on the actual candidates

The shared prime loop from \(2^{31}\) to \(2^{34}\) found **463,838 new composites among the 5,262,516 eligible inputs**. This leaves **4,798,678 eligible**. Another 33 of the 473 previously unresolved special cases also have factors. Across the full interval of 67,108,864 labels, the totals are **62,309,746 proven composites**, 440 unresolved special cases and 4,798,678 eligible inputs.

I computed all first-stage decisions and the low **3,942,145 bytes** of the corresponding single canonical batch residue. The prime loop ran for **25.612 seconds** at low priority on one Apple M4 CPU thread. The 8.81% reduction in candidates is real. The cost still grows exponentially with the depth in bits. The operation scales with how many primes are in the interval, limiting this technique to early stages.

[Native loop](proth_eta_band34.cpp) · [Replay](proth_eta_band34.py) · [485,599 records](proth_eta_band34.u64le) · [Previous interval](proth_eta_band31.md)

## Sharing the calculation over every input

Use \(m=332192807,\ W=2^m,\ n_t=1+W(2+3t),\ 0\le t<2^{26}\). At the [first guaranteed harmonic step](proth_eta_harmonic.md), a pass is equivalent to having no prime divisor in \((2^{31},2^{34}]\). Each such prime can occur on at most one label. Solve for its unique multiplier \(h=-2^{-m}\bmod p\). A hit requires \(h<3\cdot2^{26}\), \(h=2\bmod3\), and the position \(t=\lfloor h/3\rfloor\) in the trial mask.

The new code replaces repeated remainder divisions with 22 subtractive Montgomery squarings, processing eight primes per group. For a prime \(p\) let \(r=p^{-1}\bmod2^{64}\) from four Newton lifts, starting at \((3p)\operatorname{xor}2\), an inverse modulo 32. If \(v=-2^s\bmod p\), put
\[
 u=v^2r\bmod2^{64},\qquad z=(up-v^2)/2^{64}.
\]
The low words cancel exactly, so two high products and one low product give \(z=-2^{2s-64}\bmod p\). A possible doubling of \(z\) adds one to the exponent. Start with \(v=\lfloor p(r\bmod 2^{16})/2^{16}\rfloor\), giving \(s=-16\), and feed the 22 bits of \(80\cdot2^{22}-64-m\) from most significant to least. This ends at \(s=-m\). If \(|v|<2p\) then \(-64<z<p\) for the current widths, so a signed word suffices and the last reduction takes at most one addition or subtraction. The sieve uses a rolling mask for the five smallest odd primes and 128 KiB segments for the remaining primes.

On the old interval the new loop reproduced all 178,659 records byte for byte after unpacking, in 1.834 seconds versus 15.424 seconds in the earlier log. These are separate wall-time measurements under potentially different system load. On the new interval the 25.612 seconds covered the prime loop and transfer of hit records. Compilation, the input mask, the independent checks and reconstruction are additional. Averaged across the eligible list this loop took about 4.87 microseconds per input.

## Independent arithmetic and bookkeeping

The loop visited **657,841,546 primes** with sum **6,290,822,442,825,661,184**. An independent calculation on distinct floor quotients gave both totals. Every recorded factor passed FLINT primality and positive modular powering at the original exponent modulo its square. Every valuation was one. The input mask here was all 5,263,001 raw trial survivors, including earlier algebraic and order-based exclusions and special cases.

| Number of factors in this interval | Eligible labels |
|---:|---:|
| 1 | 442,782 |
| 2 | 20,411 |
| 3 | 628 |
| 4 | 17 |

Among eligible labels, 167,194 factors were 32 bits, 161,818 were 33 bits and 156,544 were 34 bits. The remaining 43 records hit 41 other labels, including eight already proved composite. The [earlier parity argument](proth_eta_band31.md) also applies. All 61,180 records with \(p=17\bmod24\) had a nonsquare witness for \(pn_t\) at a prime at most 71. Hence every affected label has even full divisor-pair parity.

Each little-endian 64-bit word stores \(p\cdot2^{26}+t\), in increasing prime order. SHA-256 is 3685316170916c3da1a840f064317b53c8574e3e5dc2e54d02adbd21a8723f45. The eligible low-bit-first mask after all previous exclusions and the new witnesses has SHA-256 dfa4e02bf0221954c94d36237358c7b34b27aeb4dcaddd37e5abb5a9f98ad2f8.

## Actual canonical residue

For \(P\) the product of the 5,262,516 eligible inputs at entry, let \(C\) be the least nonnegative residue of \(\binom{P^2-1}{2^{34}}\bmod P^2\). By the [canonical projection](proth_eta_reconstruct.md),
\[
 \frac{C-1}{P^2}=\frac uv
  =\left\{\sum_{p\ \mathrm{recorded\ on\ eligible\ labels}}
     \frac{[-H_{\lfloor2^{34}/p\rfloor}]_p}{p}\right\}.
\]
Here \(H_j\) is the harmonic number, \(1\le j\le7\). None of the residues vanishes. Combining the 485,556 rational terms by a balanced product tree gives a denominator \(v\) of 15,768,580 bits and a numerator \(u\) of 15,768,579 bits. Since \(P=1\bmod 2^m\), the requested low 31,537,160 bits of \(C\) are \(1+u/v\) modulo that power of two.

The little-endian byte stream starts with d27ef79261082112 and has SHA-256 753fbfbeece8af3e6f5204a86232c76a3e82959219e41da43b605634de3081da. A first run from the eligible mask and saved records took 0.94 seconds. The replay reproduces these bytes and checks the inverse against the exact fraction. The source of the factor information is the shared prime loop.

## An independent large-index check

Take the same fixed index \(k=2^{166096418}\) for every label. For each of the 485,599 records there is a base-\(p\) digit where \(k\) exceeds \(n_t-1\). The first such digit, starting at digit zero, was between 1 and 18 in every case. The replay uses small modular powers modulo \(p^{i+1}\) to compare these digits. Lucas' theorem gives \(\binom{n_t-1}{k}=0\bmod p\), ruling out \(1\bmod n_t\). The fixed index is a control on identified factors. The [one-comparison guarantee](proth_eta_one.md) uses fresh randomness.

With the rough-number estimate \(e^\gamma 34/332192807\) and independent trials, 50% discovery by direct tests on this family would take about 3,802,377 attempts, or 272,012 T4 GPU-years before independent verification. The direct Mersenne benchmark is 110,663 T4 GPU-years. Further universal trial intervals alone are far too expensive to reach the one-year goal.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_band34.py
~~~

Add --rebuild for both native intervals and the independent prime counts and sums.
