# One fewer field in a full-length ternary power

## Result · December 23, 2026

The [17-field cube](gfn_discovery_full_trits.md) uses
\(17/(11\log_2 3)=0.975073\) times the binary field words per
exponent bit. Sixteen would bring that ratio to **0.917716**.
Test whether independent midpoint rounding plus the
[extra ternary digit](gfn_discovery_trits.md#signed-range-and-the-extra-trit)
can support that reduction on the same 100-million-digit bases.
The required uniform guard fails before the first cube has been
carried, even at a single specified coordinate.

| Product allowance for 16 fields | Single-coordinate probability of exceeding the tagged range |
| --- | ---: |
| Any \(Q\le 2^{496}\), including sixteen ideal 31-bit fields | \(>2.25\cdot10^{-9}\) |
| Largest sixteen distinct 31-bit primes supporting the octet transform | \(>1.04\cdot10^{-5}\) |

The attempted segment budget for a range loss is \(2\cdot10^{-11}\).
The first row exceeds it by over 112 times. This is a counterexample
to a uniform guarantee over clean incoming residues. Its input is a
deliberately chosen all-half residue, with the draws made afterwards.
The result leaves open a different encoding, dependent draws, a
fallback, more side information, wider fields and a bound confined
to actual witness trajectories. There is no time credit.

## A cubic coefficient on the all-half residue

Use even B, \(n=2^{21}\), signed shift \(J^n=-1\), \(H=B-J\),
and \(B^n+1\) having at least 100 million decimal digits. Fix the
digit vector \(y=(B/2)\mathbf 1\). A unit scale in the candidate
ring merely changes which residue this represents. Let u be the
componentwise floor of \(H^{-1}y+U+e\), with independent uniform
13-bit midpoint draws \(U_i=(j+1/2)/8192\). Permit arbitrary errors
\(|e_i|\le 2^{-15}\), including dependence on all draws.
The [17-field inverse-coordinate bound](gfn_discovery_full_trits.md)
was below 0.000005938. Here the smaller field count is granted
accurate rounding. No particular 16-field implementation is needed.

By the geometric series for \(H^{-1}\) every exact coordinate is
within \(1/(2(B-1))\) of one half. Even combined with the allowed
error this is below the half-bin distance \(2^{-14}\). Thus
\(u_i=\mathbf1_{U_i>1/2}\), so the \(s_i=1-2u_i\) are independent
fair signs. The actual digits are \(x=y-Hu=(B/2)s+Ju\).
Write c for the raw negacyclic cube of x. Since each coefficient
has exactly \(n^2\) ordered summands, for any specified index t,

\[
 \left|c_t/B^3-(s^3)_t/8\right|
 \le n^2\left((1/2+1/B)^3-1/8\right)<2^{-100}.
\]

For an ordered triple with \(i+j+k=t\bmod n\), its sign from the
wrap is \((-1)^{\lfloor(i+j+k)/n\rfloor}\). Let \(\mathcal E\)
contain unordered triples of **distinct** indices with that sum
modulo n. The cardinality is
\(M=(n-1)(n-2)/6=733{,}006{,}703{,}275\), by inclusion-exclusion
on the three equalities of indices. There is one all-equal index
\(j_0=3^{-1}t\bmod n\). Define

\[
 X=M^{-1/2}\sum_{E\in\mathcal E}\sigma_E\prod_{i\in E}s_i
\]

with the wrap signs just described. The distinct sign monomials
are orthogonal, so \(E[X^2]=1\). For a fixed singleton j the
two-equal terms satisfy \(2i=t-j\bmod n\). When solvable the two
choices of i differ by \(n/2\). Their wrap signs are opposite.
They cancel except when \(j=j_0\), where the all-equal summand
has multiplicity one and the other has multiplicity three.
Consequently

\[
 (s^3)_t=6\sqrt M X-2(-1)^{\lfloor3j_0/n\rfloor}s_{j_0}.
\]

## Finite moment bounds

Use \(G_m=(2m-1)!!\) with \(G_0=1\). Set \(A_0=b_1=1\) and

\[
 b_r=\frac{(6r-1)!!\,n^{r+1}}{6^{2r}M^r}\quad(r\ge2),
 \qquad A_m=\sum_{r=1}^m\binom{2m-1}{2r-1}b_r A_{m-r}.
\]

Then, with \((M)_m\) the falling factorial,

\[
 L_m=G_m (M)_m/M^m-(A_m-G_m)
       \le E[X^{2m}]\le A_m .
\]

To prove the bounds, label the \(2m\) occurrences of a triple in
the expansion. A nonzero expectation requires every index to occur
an even number of times. Pair equal indices, viewing each triple
as a vertex with three labeled slots. This produces a 3-regular
multigraph without loops. Parallel edges are allowed. Each
connected component has an even vertex count by the degree sum.

A two-vertex component must consist of two copies of one triple.
Those pairs can be counted directly as unordered triples, giving
M choices per pair, canceled by the normalization. For a larger
component of \(2r\) vertices, grant all \((6r-1)!!\) slot pairings
as an upper bound on the number of connected pairings. For each
connected pairing there are \(3r\) edge indices. Assign the
\(r+1\) outside a spanning tree arbitrarily. Removing one tree
leaf at a time determines each remaining tree index uniquely by
the sum at that vertex. Ignore the final equation and any
collisions for an upper bound of \(n^{r+1}\) assignments.
Every valid unordered arrangement admits all \(6^{2r}\) orderings
of the slots, with pairings transported along the permutations.
Dividing by that factor and \(M^r\) gives \(b_r\).

Summing over partitions by the component containing the first
remaining vertex gives \(A_m\). Multiple compatible pairings can
only enlarge this upper bound. The component partitions using
only pairs contribute \(G_m\) to it. Every negative term requires
at least one larger component, since identical pairs have positive
sign. Their total absolute contribution is bounded by \(A_m-G_m\).
For the lower bound retain just the positive terms formed by m
distinct doubled triples. Each of those has a unique pairing of
triple occurrences, giving \(G_m(M)_m/M^m\). This proves both
inequalities without assuming that triple monomials are independent.

## Effect on the lift

Grant the full interval of radius \(3Q/2\) allowed by one
modulo-three tag. Also cover the usual split \(Q=ST\) with at
most ten fields in S, centered reduction coefficients
\(|k_i|\le5S\) and \(d=(c-Hk)/S\). Here
\(5(B+1)S\le 5(B+1)2^{310}<B^3\).
If the raw cube exceeds \((3/2+1/1024)Q+B^3\) in magnitude, the
corrected \(|d_t/T|\) exceeds \(3/2+1/1024\).
Even an estimate with additive error up to \(1/1024\) in choosing
the nearest lift of the required ternary class cannot return that
representative by the centered rule. This argument covers an
uncorrected lift too, by taking \(k=0\). It gives a bound on
range failures, which an implementation might detect and retry.

The [replay](gfn_discovery_trit_guard.py) uses a downward bound on
\(10^{99{,}999{,}999}\) and 21 downward-rounded square roots to give

~~~text
B ≥ 482742260268369167531433449238149766900520433211
~~~

The two product ceilings are \(2^{496}\) and the product of the
sixteen largest primes \(1+2^{19}j<2^{31}\). A progression sieve
and independent primality check agree on the multipliers

~~~text
3921 3950 3962 3977 3984 3987 3995 3996
4004 4019 4032 4034 4047 4064 4067 4095
~~~

For each ceiling compute the following ratio using the lower
radix bound and square both sides to compare exactly.

\[
 \frac{(3/2+1/1024)Q/B^3+1+1/4+
       n^2((1/2+1/B)^3-1/8)}{(3/4)\sqrt M}<h .
\]

Thus \(|X|>h\) suffices for the range failure. For
\(D=L_{m+1}-h^2 A_m>0\), the polynomial
\(X^{2m}(X^2-h^2)\) has expectation at least D. Its positive
part is supported on \(|X|>h\) and bounded by \(X^{2m+2}\)
there. Cauchy–Schwarz gives
\(\Pr(|X|>h)\ge D^2/A_{2m+2}\).

| Product | h | m | D greater than | \(A_{2m+2}\) less than | Probability greater than |
| --- | ---: | ---: | ---: | ---: | ---: |
| Ideal | 4.26 | 9 | 26,986,071 | \(3.227\cdot10^{23}\) | \(2.25\cdot10^{-9}\) |
| Octets | 3.01 | 5 | 1,822 | \(3.172\cdot10^{11}\) | \(1.04\cdot10^{-5}\) |

For example \(L_{10}>653{,}375{,}799\) and \(A_9<34{,}516{,}395\).
The script evaluates the final margins before rounding any of
the displayed numbers. Neither bound uses a Gaussian tail model.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_discovery_trit_guard.py
~~~

The ordered small-ring calculation tested all signs at lengths 4
and 8. It verified 2,112 cube coefficients, the repeated-index
correction and the first six even moments of X at each row.
Changing to cyclic wrap altered 1,912 coefficients. The physical
bounds use exact rational arithmetic. The final M4 run used
0.07 CPU seconds, 0.09 elapsed and 20,561,920 peak resident bytes
on one low-priority thread. No device, campaign labels or Colab
resources were used.
