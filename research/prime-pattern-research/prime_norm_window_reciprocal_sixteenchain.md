# Reduced end-to-end arithmetic check for the 16M plan

The [replay](prime_norm_window_reciprocal_sixteenchain.py) ran 42 squares
with the full three fields 4,194,304,001, 4,076,863,489 and 3,942,645,761.
All 11,970 raw coefficients, including 4,104 negative values, agreed
with direct signed convolution. Each modular result matched separate
integer powers. At each size one seeded [jitter table](prime_norm_window_reciprocal_sixteenjitter.py)
served both multipliers \(u=3,2^{360}-1\) and all consecutive steps.

| Half length \(m\) | Input digits including top | NTT length | Dense squares per multiplier | Terminal squares |
|---:|---:|---:|---:|---:|
| 23 | 47 | 128 | 5 | 2 |
| 32 | 65 | 256 | 5 | 2 |
| 65 | 131 | 512 | 5 | 2 |
| 257 | 515 | 2,048 | 2 | 2 |

The first size checks the minimum local fold geometry. The last
crosses the 256-digit jitter group in each half. For each field
the replay subsamples a verified root of order \(2^{24}\), runs
radix-two forward butterflies in decimation-in-frequency order,
squares the bit-reversed values, then inverts by decimation in
time. The unused suffix must be zero in every field. Centered CRT
uses integer idempotents \((Q/p)(Q/p)^{-1}_{\bmod p}\). Separate
endpoint controls include both signs of \(\lfloor Q/2\rfloor\) and
the first out-of-range aliases. These independent transform and
lift routines feed the [local fold](prime_norm_window_reciprocal_sixteenfold.py)
and the direct jittered diagonal carry. At every output the completed
signed digits also agree with the ordinary fold.

Write \(B=2^{40}, L=16B^m, N=L^2+uL+1, S=L/16^4\). The dense
seeds exercise exact first-digit threshold ties and either \(-129\)
or \(+128\) as the last recoded digit. If the initial unscaled
residue is \(x\), after \(j\) steps the stored integer is compared
modulo \(N\) with
\[
  S x^{2^j} b^{e_j},\qquad e_j=2e_{j-1}+\mathrm{bit}_j,\quad e_0=0 ,
\]
using direct integer powers for \(b=3,6\) respectively. All
34 dense squares had nonzero input tops. Across
all 42 steps seven output tops changed on recoding. Removing the
highest square coefficient changed the modular result on all eight
dense entrances. Forcing forward butterfly sums to wrap at 32 bits
before reduction changed each of the 24 field outputs.

For \(u=3\), \(N=(L+1)^2+L\) and \(\sqrt L\) is an invertible
integer. The seed \(x=(L+1)/\sqrt L\bmod N\) has \(x^2=-1\bmod N\).
Two full squares at each size therefore exercise the actual scaled
negative and positive terminal representations. Both terminal checks
agreed with the modular oracle on every step, with four hits per sign.

The reduced replay checks scalar arithmetic and table reuse. Production
length, device-specific permutations, tail probabilities and timing
are separate questions. One low-priority CPU thread used 0.49 s user,
0.02 s system and 0.57 s wall with 20,168,704 bytes peak RSS.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_window_reciprocal_sixteenchain.py
~~~
