# A 26-bit screen on the prime-multiplier supply

For the [23-Proth prime multipliers](grid_record_gfn_supply.md), trial division through \(2^{26}\) left **8,855,345 unresolved** out of 54,400,027 candidates. It removed 7,534,575 of the previous 16,389,920 survivors, or **45.97%**. The [native replay](grid_record_gfn_sieve.cpp) used 6.097 CPU seconds on one low-priority thread, including 1.960 seconds to prepare the trial-prime residues.

| Cutoff | Survivors | Sum of surviving w | First w | Last w | 64-bit checksum |
|---:|---:|---:|---:|---:|---:|
| 16,381 | 16,389,920 | 8,562,654,424,949,586 | 5 | 1,073,741,789 | 8afc095e821ffc43 |
| 16,777,216 | 9,591,918 | 5,010,799,085,628,668 | 7 | 1,073,741,651 | fc5a86326b022ebd |
| 67,108,864 | 8,855,345 | 4,626,134,485,254,121 | 7 | 1,073,741,651 | d9d55b64a5ffb298 |

Initialize the checksum to 14695981039346656037. For each surviving odd prime w in ascending order, XOR the current value with the whole integer w and multiply by 1099511628211 modulo \(2^{64}\). The [independent wheel sieve](grid_record_gfn_sieve_check.cpp) reproduced all counts, sums, endpoints and checksums at all three cutoffs.

The independent run sieved the progression \(8j+1\) for trial primes, evaluated the 23 powers of two separately and used Tonelli–Shanks to take a square root of \(-1\) and then square roots of both signs. It checked 1,856, 1,076,940 and 3,955,660 cumulative strike classes by substitution. It kept separate arrays for \(w=6i+1\) and \(w=6i+5\), handling 3 separately. All 23 input pairs matched the original record list. One run at nice 19 used a single thread for 10.841 CPU seconds and 15.44 elapsed seconds. macOS reported 65,978,368 bytes maximum resident memory and zero swaps.

## Sharing the divisibility checks

At \(N=1+(2Rw)^4\), a prime divisor q is odd and \(2Rw\) has order eight modulo q. Only \(q=1\bmod8\) need testing. For each of the 988,915 eligible primes up to \(2^{26}\), prepare \(c=2R\bmod q\) once. The 23 factors \(k_j2^{e_j}+1\) have increasing exponents. For each exponent gap \(d=e_j-e_{j-1}\), advance the current power of two by shifting by \(d\bmod32\) bits, reducing, and multiplying by the precomputed \(2^{32\cdot 2^i}\) residues for the set bits of \(\lfloor d/32\rfloor\). Seventeen residues suffice. Reduced products fit below \(2^{52}\) and shifts below \(2^{57}\).

Find an eighth root of unity z with \(z^4=-1\bmod q\) by trying small bases to the power \((q-1)/8\). The four classes \(w=z^j/c\bmod q\), for \(j=1,3,5,7\), exhaust all roots. Each class was checked by substituting into \(1+(cw)^4\). The code separately recomputes c by ordinary binary powers at every eligible q through 65,536 and every 1,024th eligible q thereafter. The 23 coefficient pairs were checked against the [original record list](grid_record_gfn.py).

Translate each class to an index \(i=(w-1)/2\bmod q\). The run covers all \(0\le i<2^{29}\) in 64 blocks of one MiB each. The first strikes remove composite \(w=2i+1\) starting at the square of each odd prime below 32,768. The subsequent four progressions per q remove multipliers with a known divisor of N. Each progression keeps its next index across block boundaries. Full primality testing of the surviving N remains open.

## Replay

Run from this directory with a C++17 compiler and assertions enabled.

~~~sh
gfn_sieve_dir=$(mktemp -d)
rtk proxy nice -n 19 clang++ -std=c++17 -O3 -Wall -Wextra -Wpedantic grid_record_gfn_sieve.cpp -o "$gfn_sieve_dir/check"
rtk proxy nice -n 19 "$gfn_sieve_dir/check"
rtk proxy nice -n 19 clang++ -std=c++17 -O3 -Wall -Wextra -Wpedantic grid_record_gfn_sieve_check.cpp -o "$gfn_sieve_dir/check_wheel"
rtk proxy /usr/bin/time -l nice -n 19 "$gfn_sieve_dir/check_wheel"
~~~
