# A single formula with three zero windows

For \(m=332192807\), let \(J_a(h)\) be the parity of the positive
odd/even two-square representations of \(a^2+h2^m\). A prime at
the first eligible label \(1+29\cdot2^m\) requires \(J_1(29)=1\).
The new formula gives three overlapping partial sums equal to zero.
Their complement still determines the answer.
[Reconstruct the selection](proth_diffusion_fifth.py)

## Remainder

Write \(L=166096401,\ R=2^L,\ M=2R^2\). Use the remaining
binary and radix-four weights \(x,A\) after summing the first
two digits. For split \(j\) put \(F_j=R/2^j\). The lower
radix-four cost \(b_j\) is the contribution of digits below
place \(F_j\), without carrying into the upper digits. Set
\(T=R/1024\). The [independent machine bounds](proth_diffusion_fifthcheck.md)
and the cancellation at \(j=5\) give
\[
 \boxed{J_1(29)=
 \bigoplus_{\substack{\text{legal paths}\\
        19R/32+16\le x<M/2,\ A<41M/64\\
        b_5\ge T^2}} f_{164}(x,A).}
\]
Here \(f_{164}\) is the two-digit response of the selected
bands. After combining identical upper weights, terms with
\(x<5R/8\) additionally satisfy
\(0\le A-129M/1024\le(60x+13)/64\).
The fifth cutoff uses \(T^2=M/2^{21}=F_5^2/1024\).
Only the fifth cancellation is needed for the displayed formula.

The previous [147-band formula](proth_diffusion_wide.md) eliminates
all \(x\le R\) and a different lower-cost region at split four.
The new formula allows more low binary weights and cancels the
fifth region. Each restriction is specific to its own band response.
The relative cost of the complete sums remains unknown.

## How the choice was made

Keep the four raw branches through height 64 with their original
77 witnesses, the target, and the 1,429 band variables. Use the
same [linear profile equations](proth_diffusion_recode.md).
Allow the nine leading bytes for \(x<R/2\) to constrain the
band response, replacing the 31 bytes used for \(x<R\).
The nine bytes are \(0,1,2,3,4,6,8,9,10\). Each corresponding
response must vanish. A separate [optimization](proth_diffusion_heat.md)
shows that keeping all 31 bytes leaves at least 12 open
fifth-window coefficients under its larger list of 383 primes,
even when the preceding cancellations are optional.

At each split \(j=3,4,5\), build the eight projected linear
forms for every \(0\le v\le64\cdot2^{2j-5}\) by putting \(v\)
into the carry before the last \(2j-5\) steps. Force the response
at \(v=0\) to zero. As in the [window reduction](proth_diffusion_windows.md),
a path in \(b_j<F_j^2/1024\) with positive upper binary weight
\(u\) yields the labels
\[
 a^2+ac\,2^{L+6-j},\qquad
 c=u-2s>0,\quad s\subseteq u,\quad a=1,3,\ldots,15.
\]
Here the order estimate applies with \(u\le v\le2048\) from the
terminal cutoff and the [machine cost bound](proth_diffusion_fifthcheck.md).
In particular \(F_j^2/1024>15uF_j+4\) at all three splits.

Combine labels by XOR, [remove square factors](proth_diffusion_squares.md)
and apply the original 101 prime witnesses plus the 71 listed
in the replay. The latter are a subset of the 282 extra divisors
found by the [fifth-window scan](proth_diffusion_heat.md). The
same primes are tested separately at each exponent. Require a
zero coefficient on every normalized label lacking a certificate.
Before selection these give 10, 52 and 358 constraints respectively.
The full system has rank 815. The target survives elimination
and the additive constant is forced to zero.

| Split | Odd formal labels selected | Normalized after XOR | Open |
|---:|---:|---:|---:|
| 3 | 99 | 18 | 0 |
| 4 | 495 | 90 | 0 |
| 5 | 1,955 | 393 | 0 |

Every selected normalized term has a certificate, so all three
partial sums vanish. Counts from the three overlapping windows
cannot be added to estimate progress through the full sum.

## Checks

There are 164 selected bands and 52 raw terms. All 51 auxiliary
raw terms have arithmetic certificates. [Independent expansion
of the first-digit profiles](proth_diffusion_jointmask.md)
leaves 160 entries in the difference. All unresolved profiles
cancel. The five known ones are
\[
 (2,1,0), (3,0,1), (4,1,1), (15,1,4), (29,1,8).
\]
Their combined parity cancels the three empty terms at odd
exponent. The first and third entries, when evaluated at smaller
exponents, have a combined correction \(J_1(1)+J_5(1)\) because
\(J_3(1)\) occurs twice.

At \(m=11,12\) direct counting gave respectively 3,320 and
10,002 band hits, 14 and 13 odd raw terms, three and ten empty
terms, and total profile correction one each time. Both identities
held. The independent two-digit machine matched all 8,073 direct
square probes and 21,528 Laurent probes at the three splits.

The low-priority M4 replay took 3.502 internal CPU seconds,
10.26 elapsed seconds and 53,608,448 bytes peak resident memory.
Exploration and repetitions were additional. GPU and Colab usage
was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fifth.py
~~~
