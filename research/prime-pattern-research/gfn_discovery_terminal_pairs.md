# Adjacent-pair squares with a shifted wrap

## Result

For a 16-word terminal, the paired construction reduces 136 wide
products to **112**, at the cost of 41 extra narrow operations.
Across its 127 nonempty row selections, none beats both the
[direct terminal](gfn_direct_sixteen.md) with the revised normalization
below and the [two octets with odd outputs at half scale](gfn_skip_middle_cut.md).
This comparison covers a particular implementation of Karatsuba
on strict pairs with one running sum. Other linear maps, register
assignments and instruction fusions can change the price.

The [checker](gfn_discovery_terminal_pairs.py) also recovers a
direct-16 range certificate at all 64 eligible parity fields. The
plain quotient-four input normalization misses 29 of those fields
under the same magnitude bound. A field-dependent quotient of
four or five suffices.

## Strict pairs

Let \(n=2m\) be 8 or 16 and square modulo \(X^n-T\). Set
\(E_i=x_{2i}\) and \(O_i=x_{2i+1}\). Keep the usual upper-half
preweights \(z_k=T x_k\bmod q\) for \(k\ge m\). Compute even
coefficients at full scale and odd coefficients at half scale.
The final field reduction divides both by \(R=2^{32}\).

For each \(0\le j<m-1\), use the strict pairs \(i<k\) with
\(i+k\equiv j\bmod m\). Let \(a,b\) be \(E_k,O_k\) for
\(i+k<m\) and \(z_{2k},z_{2k+1}\) otherwise. Form

\[
 P_j=\sum E_i a,\quad Q_j=\sum O_i b,\quad
 S_j=\sum(E_i+O_i)(a+b).
\]

Then \(S_j-P_j-Q_j\) supplies the strict contributions to the
half-scaled odd output \(2j+1\). The strict contribution to even
output \(2j\) is \(2(P_j+Q_{j-1})\). In the exceptional row \(m-1\)
all pairs have \(i+k=m-1\). The mixed products and E products have
no wrap, while the O products wrap to output zero. Compute this
row directly. Add the diagonal terms separately using one E square,
one O square and one mixed product per i, wrapping on \(2i\ge m\).

Use unsigned 64-bit sums throughout. Keep prefixes immediately
after each P and Q in the sequence \(P_0,Q_0,P_1,Q_1,\ldots\).
Subtract the previous P prefix from the new P prefix to obtain
\(Q_{j-1}+P_j\). Start the mixed sum from the preceding Q prefix
and subtract the new Q prefix to obtain \(S_j-P_j-Q_j\).
Only the complete dots require signed bounds. The subtractions
cancel every earlier term modulo \(2^{64}\), so the resulting
signed dot is exact whenever its magnitude is below \(2^{63}\).

## Masks and prices

Count a 32-bit add, shift, ordinary multiply, high multiply or
multiply-add as one, and a wide add or wide doubling as two.
Charge w for each signed wide product or multiply-accumulate and
for a rounded high product with half-unit bias. Signs, aliases
and register placement are free. At \(n=16\), the full active
mask consumes eight ordinary and three wrapped input sums.
The 14 prefix differences cost 28 and eight wide doubles cost
16. The direct half-scaled control uses 14 narrow doubled words.
Thus \(11+28+16-14=41\) extra narrow operations buy 24 wide
product savings.

For a subset J of rows, split J into contiguous runs. Each run of
length r has r odd differences and r even differences, since the
first P has no earlier prefix and the final Q contributes to the
next even output. Direct terms at either boundary can be accumulated
into the same dots. Charge wide doubling on every affected even
row. On each remaining even row the checker tests both wide doubling
and reusing narrow doubles of the smaller-index input. Count only
those ordinary and wrapped sums actually used. The first tie with
direct is \(w=19/4\) over seven nonempty masks at \(n=8\) and
\(w=41/24\) over 127 at \(n=16\), both attained by the full mask.

| Per 16 words | Ordinary | Wide or rounded | w = 1 | w = 2 |
| --- | ---: | ---: | ---: | ---: |
| Original full-scale octets | 270 | 83 | 353 | 436 |
| Half-scaled odd octets | 256 | 83 | 339 | 422 |
| Direct 16, half-scaled odd | 126 | 161 | 287 | 448 |
| Paired 16, half-scaled odd | 167 | 137 | 304 | 441 |

Both octets together use 64 ordinary operations in the last
split and 56 in the first join, including the eight shifted sums.
Their 16 input and four negative output half folds cost 60. The
full-scale version uses four more output folds and two additional
doubles. The direct and paired formulas use 16 input normalizations
at \(1+w\) and 16 output folds at two. All paths charge eight wraps
at \(2+w\) and 16 signed finishes at three. Octets need three root
decodes and 72 wide terms, direct terminals one decode and 136 or
112 terms. Loading constants, changing the parent orientation,
selecting the final parity scale and moving data lie outside this
local count. The parity scale is common to all half-scaled paths.

The direct and half-scaled octet controls cross at \(w=130/78=5/3\),
before the first paired tie with direct. Every paired-16 line has
slope at least 137, above the octet slope of 83. Hence one of
the controls beats each paired mask at every positive w. An
octet-sized paired replacement would first tie at \(w=19/4\).
At still higher tariffs a separate comparison would be needed
for that size.

## Signed range and replay

Propagate the [alternating parity bound](gfn_discovery_parity_check.py)
through 17 layers for direct 16. For input v set \(t=[R/q]\)
and use \(x=v-q\lfloor(tv+R/2)/R\rfloor\). The checker takes
both endpoints of every occupied quotient bin. The octet path
includes the eighteenth split and its ordinary half fold.
For input bound x the wrapped bound is
\(z=\lfloor(qR/2+x\lfloor q/2\rfloor)/R\rfloor\). Both doubles
fit signed words. The complete dot bound on row k is

\[
 B_k=((k+1)x^2+(n-1-k)xz)/(1+(k\bmod2)).
\]

The signed finish has magnitude at most
\(\lfloor(B_k+qR/2)/R\rfloor\). On the direct path fold every
finished word by subtracting \(q\lfloor v/2^{30}\rfloor\).
With \(p=\max(q-2^{30},2(2^{30}-q))\) each output is in
\([-p,q+p]\), so the next shifted sum and difference are both
bounded by \(q+2p<2^{31}\). For octets check both sibling sums
and differences with a half fold on the negative even outputs.

| n | Input after normalization | Wrapped | Signed dot | Raw finish |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 723,916,074 | 624,629,280 | 4,010,994,399,304,768,386 | 1,338,894,888 |
| 16 | 653,262,847 | 628,468,800 | 6,761,547,398,289,363,087 | 2,052,970,377 |

All 16,896 octet and 36,864 direct words agreed with both the
literal signed triangular dot and the ordered field square on
the original inputs. The tests used three root powers per field,
normalization edges, signed extrema and random rows. The direct
path requires the missing inverse factor of two in recovery and
the parent change described in the direct-terminal study. The
checks cover local arithmetic. No full-grid or timing credit.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_discovery_terminal_pairs.py
~~~

The final single-thread host run used 0.24 CPU / 0.26 elapsed
seconds and 20,660,224 bytes maximum RSS.
