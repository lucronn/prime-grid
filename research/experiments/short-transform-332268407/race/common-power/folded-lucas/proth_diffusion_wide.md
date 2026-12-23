# Cancelling both the first and second lower-cost windows

For \(J_1(29)\) at \(m=332192807\), there is a 147-band formula
with no additive constant. Put \(L=166096401,\ R=2^L,\ M=2R^2\).
After the first two digits let \(x,A\) be the remaining binary
and radix-four weights. At split \(j\), set \(F_j=R/2^j\) and
write \(x=u_jF_j+y_j,\ A=v_jF_j^2+b_j\) by splitting the digits
at that place. Then the two partial sums over
\(b_j<F_j^2/1024\), for \(j=3,4\), both vanish.
[Replay including the full list of bands](proth_diffusion_wide.py)

With the [independent machine bounds](proth_diffusion_widecheck.md)
the identity becomes
\[
 \boxed{\displaystyle
 J_1(29)=
 \bigoplus_{\substack{\text{legal paths}\\ R<x<M/2,\ A<41M/64\\
                  b_4\ge M/524288}}
                         f_{147}(x,A).}
\]
The first two windows overlap. Any contributing path in the
first window lies in the second by the order estimate in the
[extension proof](proth_diffusion_windows.md). The low-\(x\)
cancellation is compatible with each window. For \(x<R\)
the 31 permitted prefix columns vanish after combining identical
upper weights, and \(x=R\) has just one path of response zero.
The displayed remainder still needs evaluation.

## Additional arithmetic certificates

The original [77-witness system](proth_diffusion_limit4.md)
cannot annihilate all unresolved coefficients at both splits
through band cap 64. It requires at least one of six specific
fourth-window labels. A single-thread trial scan extended the
available factors for \(a^2+ac\,2^{166096403}\). For each odd
prime \(p\) through 128 million, compute
\(t=2^{p-1-(166096403\bmod(p-1))}\bmod p\). For odd \(a<16\)
test \(c\equiv-at\bmod p\) through 512. The scan took 1.18
user CPU seconds and peaked at 48,644,096 bytes including
the temporary compiler run. Only the following extra divisors
are needed to reproduce this solution.

~~~text
109 113 127 151 307 491 619 641 2909 6299 10601 13523
45833 65033 65357 92921 124097 224177 915053 2390803 2893867
3224267 5586131 13921559
~~~

For instance \(1+3\cdot2^{166096403}\) has factor 2909 of
valuation one and a nonsquare cofactor. This coefficient can
now be selected. The replay proves primality of the witnesses,
checks the valuation of each divisor used and verifies the
nonsquare cofactor or a prime of odd valuation congruent to
three modulo four. The independent cube identity used at
\(1+2^{L+6}\) is checked as well.

## Linear system and verification

Keep the original profile identities, 31 prefix constraints,
77 witnesses for full-height and third-window labels, and
the original target at \(a=1,h=29\). With cap 64 the 1,429
band variables and 226 raw variables have 784 independent
constraints at this stage. Of the 155 uncertified fourth-window
labels, the extra list settles 58. Force the other 97 coefficients
to zero, impose zero additive constant, and select a solution
with target coefficient one.

The raw side has 53 labels, 52 with certificates of even parity.
The [independent profile expansion](proth_diffusion_jointmask.md)
of the difference has 182 entries. All open profiles cancel.
The sole known one at \((57,1,16)\) cancels the odd number of
empty terms. At \(m=11,12\) direct enumeration found respectively
3,135 and 9,233 contributing band inputs and seven and five empty
terms. Both raw sums had parity one, matching the formula.

| Split | Upper pairs | Active pairs | Positive \(c\) | Odd labels | Unresolved |
|---:|---:|---:|---:|---:|---:|
| 3 | 440 | 163 | 37 | 147 | 0 |
| 4 | 6,735 | 2,072 | 148 | 583 | 0 |
| 5 | 117,721 | 35,554 | 588 | 2,429 | 166 |

For the fourth split 33 of the odd labels use the extra list.
All 513 codes computed directly from the symbolic linear forms
also agree with the binary word matrices. For the fifth split
the original list leaves 196 labels open. Reusing the 24 extra
witnesses at this new exponent gives the 166 in the table.

The [rank and counting calculation](proth_diffusion_windows.md)
also applies to this selection. At \(k=L-2\) the eight projected
outputs are nonzero at about \(9.69\cdot10^{54}\) arguments, and
the full 342-state table is nonzero at about \(3.20\cdot10^{56}\)
arguments. These count formal inputs to the responses.
Direct expansion remains impractical even with the improved
cancellations.

The final low-priority single-thread M4 replay took 1.8902
internal CPU seconds, 2.15 seconds elapsed and 59,031,552 bytes
peak resident memory. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_wide.py
~~~
