# Cancelling whole Lambert progressions in the selected coefficient

## Protocol · 2026-12-19

Use \(L=\sum t^{j(j+1)/2}\) for \(j\ge0\), and the
[ordinary decomposition](quadratic_line_radius_strip_singular_grid_cmordinary.md)
\(A=V+D\), where \(V\) has support on squares and twice
squares, and
\[
                  D=\sum_{k\ge1}\frac{t^{2k^2+k}}{1+t^{2k}}.
\]
Test cancellation of the *entire* \(V\) contribution at
even indices on every \(1\bmod8\) trace mask, using the
Euler logarithmic derivative. Compare the unrestricted
Lambert progressions, the mask with the allowed positions
at five, and the [collapsed numerator](quadratic_line_radius_strip_singular_grid_cmappell.md)
on the full mask. Predict equality of these last two
answers in the matching even residue class modulo ten,
including exponents other than powers of two. Require
the further one-square simplification at the actual
powers \(4^K\). Test failures on a trace \(5\bmod8\),
on omitting the mod-five restriction in the Lambert sum,
and on retaining just the first progression.

First test full series through 1024, then 4096 and 16384.
Use all residues \(1\bmod4\) at depths one through six
that are represented at that precision. Count cancellations
in the progression numerator before division, including
any boundary and missing centers. Bound the number of
remaining explicit reciprocal reads for the single
production query even after merging all coincident
Lambert shifts. Use the true offset \(w=0\bmod5\)
of the [terminal schedule](quadratic_line_radius_strip_singular_grid_cmfour.md).
Separate the cost of listing coefficient addresses from
the price of a new identity on their values. Tiny local
binary arithmetic only.

## The stable term is a derivative

All series here are binary. Write \(\partial=t\,d/dt\).
Jacobi's product gives \(L=\prod_{j>0}(1+t^j)^3\).
Taking its logarithmic derivative yields
\[
 \partial L/L=\sum_{j>0\ {\rm odd}} t^j/(1+t^j)=V,
\]
since the parity of the number of odd divisors is the
indicator of a square odd part. In particular
\(V/L=\partial(1/L)\) has **only odd exponents**.

Let \(K_y=(y^2-1)/8,\ P=\sum_y t^{K_y}\), where all
\(y\) are in one signed class \(w\bmod 2^{h+2}\)
with \(h\ge1\). Any further subset is allowed.
Every exponent has the same parity \(\delta=K_w\bmod2\).
Consequently
\[
     [t^m] P V/L=(m+\delta)[t^m]P/L\bmod2.
\]
At the actual \(w=1\bmod8\), even \(m\), this deletes
the whole term at no cost. With unrestricted traces at
this address the remaining task is the exact coefficient
of \(P D/L\).

### Replacing all corrections on a restricted family

Let \(z\in\{4,6\}\) and use the full mask \(P\).
Form \(P_z\) by keeping precisely those \(y\) for
which \(8z-y^2\) is nonsquare modulo five. Write
\(X=\Delta(t),\ Y=\Delta(t^5)\). Then for \(w=1\bmod8\)
\[
 \boxed{\quad [t^m]P_z D/L=[t^m]P(X+Y)/L
                    \qquad(m=z\bmod10).\quad}
\]
Indeed \(8m\) is a nonsquare at five, so no label
\(8m-y^2\) is divisible by five. Replace \(D\) by \(A\)
using the derivative above and apply the [binary norm
identity](quadratic_line_radius_strip_singular_grid_cmappell.md) to each label.
At \(m=4^K,\ K\ge1\), the possible residues are exactly
four and six modulo ten. The trace formula at this
height also kills \(P X/L\), leaving only \(P Y/L\).
Both the mask change and the condition on the center
are essential. The equality is for the combined output,
without listing the terms in any individual progression.

### Cost of first merging the literal progressions

At lag 22 put \(h=166096397,\ M=2^h\) and \(Z=M^2\).
The [scheduled starts](quadratic_line_radius_strip_singular_grid_cmfour.md)
give \(0<w<M,\ 5\mid w\). The smallest shift
\(\kappa=K_w\) belongs to the selected mask at \(z=6\)
and the next shift of the full mask exceeds it by
\(2M^2-Mw>Z\). Thus in \(P_6 D\) the first \(Z\)
coefficients from this offset are the coefficients of
\(D\) itself. For each prime \(3<p<Z\) the exponent
\(p=k(2k+1+2j)\) has exactly one solution with
\(k>0,\ j\ge0\), namely \(k=1,\ j=(p-3)/2\).
Each produces a surviving address \(m-\kappa-p>0\)
of \(1/L\), even after summing every progression and
every position.

For the count, the central binomial coefficient is
at least \(2^Z/(Z+1)\). Each prime contributes a
power at most \(Z\) to it by the factorial valuation
formula, since each floor difference is zero or one.
Thus \(\pi(Z)\ge(Z-\log_2(Z+1))/\log_2 Z>Z/(4h)\).
After the two excluded primes this still forces more
than **\(2^{332192763}\)** distinct reciprocal addresses.
The single-square expression replaces this long list
by at most \(2^{166096422}\) positive odd square indices
per trace, before cancellations. The independent
[overlap calculation](quadratic_line_radius_strip_singular_grid_cmappell.md)
still leaves more than \(2^{166096422}\) distinct
addresses across a lag-21 group. These are costs of
two literal expansions of the same output. A method
using the values of the reciprocal series jointly
could avoid either list.

## Finite check

The [replay](quadratic_line_radius_strip_singular_grid_cmcancel.py)
uses the full geometric progressions for \(D\), the
opposite divisor cutoff for \(A\), and successive
Frobenius factors of \(L\) to divide. On the largest
window through 16,384, the 37,540 progression terms
left 8,424 odd exponents. After multiplying by each
selected mask, 3,716,022 cumulative address visits
left 932,330 odd addresses. The restricted and
two-square answers matched all 206,451 section bits
and all 441 power-of-four checks passed with just
\(Y\). Replacing the selected mask by the unrestricted
mask on the Lambert side changed 63,248 answers.
Keeping just \(k=1\) failed 91,176 times. The lone
\(Y\) failed on 88,064 other centers, and at \(w=5\bmod8\)
there were 245,254 nonzero stable bits across the
corresponding even-index tests.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmcancel.py
~~~

The three complete windows used .04 M4 CPU seconds,
.05 wall seconds, peak RSS 17,121,280 bytes. No sieve
or target powers. The remaining query is one coefficient
of \(Y P/L\) on the full signed dyadic progression.
