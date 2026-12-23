# Timing a second rounded offset

## Protocol · December 20, 2026

Compare the [original update](prime_norm_window_wheel_offsetmask.md)
and the [two-coordinate update](prime_norm_window_wheel_twooffsets.md)
at 16 panels of 524,288 ranks. Use the first 2,048 primes in each
of two disjoint intervals of length \(2^{17}\), starting at
\(2^{35}+2^{20}\) and \(2^{36}-2^{20}\). Use separate fixed
pseudorandom draws for the windows. Within a window keep all
common inputs matched. One prime denominator per panel serves
both of its coordinates. Plant a hit in every eighth row, alternating
between the two methods and covering the first and last ranks.

Supply reduced \(A,Q,v,t,T\) in \(N(y)=A+Qy\) and precompute
the short panel draws and their rounding remainders. Charge the
kernel for forming \(R\bmod p\) from \(T\bmod p\), one denominator
inverse per prime and panel, offsets, line starts, slopes, strike
roots, a full bitmap clear, updates and population count. Share
the slope inverse across panels in the original method. Use
\(T=2^{173058716}, R=2^{88}T\). Verify all roots and bitmaps
against a separate quotient calculation. Include zero steps, full
scalar walks, endpoints and intentionally wrong offset and slope
terms. Reject on any disagreement with the reference.

Run seven paired process-CPU timings per window, alternating the
first method. Report all paired differences. The primary statistic
is the larger window median of the additional time per prime
and panel. Reject the projected 1 µs incremental price above
that threshold and separately compare with 3.42884 µs break-even.
Report the worst pass and both total prices. Use one low-priority
local thread, no GPU or cloud. These are arithmetic checks with
synthetic residues. They have no training, labels or ranking.

## Result

The larger median difference was **91.858 ns per prime and panel**.
The worst of the 14 paired differences was 99.243 ns. Both fit the
extra 1 µs allocation. The table gives process CPU nanoseconds per
prime-panel, with the two complete kernel prices followed by the
paired increment. The pairing matters because the difference of
the medians can differ from the median of the differences.

| Sieve primes | One median | Two median | Extra median | Extra range |
|---|---:|---:|---:|---:|
| 34,360,786,951–34,360,837,153 | 125.946 | 218.597 | 91.614 | 88.226–99.243 |
| 68,718,428,161–68,718,478,559 | 118.011 | 210.449 | 91.858 | 88.989–95.367 |

In run order the increments were 88.715, 91.217, 99.243, 93.201,
97.260, 91.614, 88.226 ns in the lower window and 91.858, 93.872,
95.367, 92.224, 88.989, 91.553, 90.881 ns in the upper window.
The maximum single and double prices were 130.646 and 223.206 ns.
These repeated passes on two warm, fixed inputs measure local timing
variation. They give little information on sustained production rates.

For \(52{,}709\cdot65{,}536\cdot16=55{,}269{,}392{,}384\)
padded updates the extra microsecond costs 55,269.39 s. Applying
the larger median to every update would give 5,076.94 s, or
5,485.10 s at the observed maximum. Keep the full microsecond in
the [matched calendar](prime_norm_window_wheel_twooffsets.py).
The measurements cover only the incremental arithmetic once the
residues are in memory. The separate costs for generating the
prime stream and draws, large reductions, transport, selection,
acquiring the norm replies, proof and independent replay still apply.

## Checks and reproduction

For an axis of width \(W\), draw \(h=1+x+y\), with independent
uniform integers \(x<(q-1)/2,\ y<(q+1)/2,\ u<q\) starting at zero.
Use a fresh prime \(2^{63}<q<2^{64}\) per panel and independent
draws for both axes conditional on that prime. Compute
\(e=(hW+u)\bmod q\) once. For the update use
\[
 a_W=1+(h(W\bmod p)+u-e)q^{-1}\pmod p,
 \qquad N_i=A+Q[v+a_R+i(1+2(t+a_T))].
\]
Set \(a_T=0\) in the control. The shift by 88 fits in 124 bits
because the supplied \(T\bmod p\) has at most 36 bits. Every
panel has \(p<q\) and \(p>524{,}288\), so a nonzero step gives
at most one hit. For the reference, compute \(hW+u\) modulo
\(p\) and \(q\) separately by powering four. Lift the former
residue with \(p^{-1}\bmod q\) to the interval \([0,pq)\).
Dividing that integer by \(q\) and adding one gives the offset
modulo \(p\), since an omitted multiple of \(pq\) changes the
quotient by a multiple of \(p\). The reference uses Fermat
inversion for the roots and the timed code uses Euclid.

The [C pilot](prime_norm_window_wheel_offsetpilot.c) matched all
131,072 regular root values across the two variants, 384 extra
root values in zero-step controls, 32 full scalar walks and
all bitmaps. It recovered 512 planted hits, 128 for each method
and window. Each window had 128 occupied bits per method.
Controls set the common slope, one shifted slope or \(Q\) to
zero, separately forcing zero and nonzero starts. Dropping the
one, using \(T\) for \(R\) or dropping \(e\) each changed all
512 planted start offsets. Replacing \(2a_T\) by \(a_T\) in
the slope missed all 254 planted shifted hits of nonzero rank.
The inputs exercise modular arithmetic and include synthetic
planted coincidences. They do not represent one physical draw
of the full-width \(A,Q,v,t\).

Run on Apple M4 with Apple clang 21.0.0 and assertions enabled.
Compilation took .27 CPU and .38 wall seconds with peak RSS
57,704,448 bytes. Execution took .41 CPU and .41 wall seconds
with peak RSS 7,274,496 bytes. The seeds were 2026122001 and
2026122002. The next relevant timing is a complete production
batch that obtains its own residues and streams the updates.

~~~sh
/usr/bin/time -l nice -n 19 cc -std=c11 -O3 -Wall -Wextra -Werror prime_norm_window_wheel_offsetpilot.c -o /tmp/prime_offsetpilot_orbit
/usr/bin/time -l nice -n 19 /tmp/prime_offsetpilot_orbit
~~~
