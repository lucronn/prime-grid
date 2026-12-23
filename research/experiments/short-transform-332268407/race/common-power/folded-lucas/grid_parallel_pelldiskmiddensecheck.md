# Trial mask and parity exclusions for the dense Proth row

The trial sieve leaves **15,624,622** of the \(2^{27}\) labels. The
first is \(j=10,\ N=1+301\cdot2^{332192812}\). Of the eliminated
labels, **823,897** could still mark the ordinary parity test.
Their compositeness is established. Their exact parity remains
unknown. A fixed set of 1,906 dilations cancels all these possible
contributions for any subset of the row.

[Native trial and character checks](grid_parallel_pelldiskmiddensecheck.cpp) ·
[Prime powers, corrections and model](grid_parallel_pelldiskmiddensecheck.py) ·
[Dense decoder](grid_parallel_pelldiskmiddense.md)

## The obstruction at odd valuations

Set
\[
 q=332192812,\quad Q=2^q,\qquad N_j=1+Q(1+30j),\quad
 0\le j<2^{27},\qquad T=71582789.
\]
Since \(Q\equiv16\bmod120\), all labels are 17 modulo 120.
They are nonsquares modulo three and coprime to 30. For any n
congruent to 17 or 113 modulo 120 let \(A(n)\) count positive
odd pairs \(5x^2+12y^2=n\) modulo two. By the
[two-class representation count](grid_parallel_pelldiskmidtheta.md#choosing-the-form-with-residues-at-3-and-5),
\(A(n)=1\) precisely when \(n=P u^2\) with P prime and \(v_P(u)\)
even. Every solution in these residue classes has both coordinates
odd by reduction modulo eight.

If a prime \(p\le T\) has odd valuation at a marked label,
then \(p=P\), so \(pN_j\) must be a square. Since
\(u^2\equiv1,49\bmod120\), only primes \(p\equiv17,113\bmod120\)
need further checks. On every one of the **20,417,765** incidences
with such a prime dividing a label, the native pass found a prime
\(7\le r\le127\) with
\[
                      (p/r)(N_j/r)=-1 .
\]
Here the symbols are Legendre symbols including zero. The replay
tabulates them on all residue classes of p and j at each r.
This excludes a square in every case and rules out all odd
valuations at the tested primes.

## Counting the masks

There are 4,205,683 primes through T. At 2, 3 and 5 there are no
hits. Each remaining p has exactly one root modulo each power.
The native pass computes
\[
 j_2=-(1+Q)(30Q)^{-1}\bmod p^2,\qquad j_1=j_2\bmod p
\]
and verifies both by substitution. It strikes the positions in
the first progression outside the second. For the 2,577 nonempty
square progressions, Python checks the square root by substitution
and computes each further root independently by
\[
               j_e=-(1+2^{-q})30^{-1}\bmod p^e .
\]
The least nonnegative roots never decrease, so a root outside
the interval ends the computation at that p. The largest prime
with a square progression is 14,425,049.

| Test | Positions |
|---|---:|
| Entire interval | 134,217,728 |
| At least one tested valuation exactly one | 117,691,469 |
| No tested valuation exactly one | 16,526,259 |
| Additional eliminations by odd valuations above one | 77,740 |
| Every tested valuation even | 16,448,519 |
| Trial survivors, every tested valuation zero | 15,624,622 |
| Even valuations with a positive one | 823,897 |

Some 6,726,142 labels have at least one square divisor from the
trial primes. The 6,863,460 square incidences and the exact first
powers break down by valuation as follows.

| Exponent | Prime and label incidences |
|---:|---:|
| 1 | 278,125,784 |
| 2 | 6,229,199 |
| 3 | 560,787 |
| 4 | 64,108 |
| 5 | 8,111 |
| 6 | 1,083 |
| 7 | 149 |
| 8 | 20 |
| 9 | 3 |
| 10 and above | 0 |

Each mask has \(2^{24}\) bytes in increasing j, low bit first.
The replay checks these SHA-256 digests.

| Mask | Digest |
|---|---|
| Trial survivors | d4ee64fb6dbcdbb485cffbb11f9af1488fe3f835c14ae026c6ed8f4de6f5541b |
| All tested valuations even | 41eb01c0338059e94f967befe2aa87baafac6853e306a7254c8ca0ab6129e4f3 |
| Possible extra marks | 493857589d82c905317dcaab33d50d8d211227a303d8a1d4fa24956a4402dabb |

## A fixed correction

At each position with all tested valuations even write
\[
 s_j=\prod_{p\le T}p^{v_p(N_j)/2},\qquad R_j=N_j/s_j^2.
\]
The 823,897 extra labels have 1,943 distinct values \(s_j>1\).
The first is \(j=99,\ s_j=7\), and the largest s is 14,425,049.
For each extra label the replay checks \(s_j^2\mid N_j\) and
\(\gcd(R_j,s_j)=1\) by computing \(N_j\bmod s_j^3\).

Let D be the union of all squarefree divisors of the observed s,
including 1. It has **1,906** elements. For the binary series
\[
 F(z)=\sum_{x,y>0\ {\rm odd}} z^{5x^2+12y^2},\qquad
 H(z)=\sum_{d\in D} F(z^{d^2}),
\]
one has
\[
           [z^{N_j}]H(z)=[j\text{ survives trial division}]A(N_j).
\]
Indeed \(N_j/d^2\) is still 17 or 113 modulo 120 whenever integral.
An odd trial valuation remains odd after division, and a square
\(pN_j/d^2\) would make \(pN_j\) square. At a survivor only \(d=1\)
contributes. At every extra label, the contributing indices are
exactly the squarefree divisors of s. All their coefficients equal
\(A(R_j)\), since the only possible odd-exponent prime exceeds T
and its valuation is unchanged. There are \(2^{\omega(s)}\) such
terms, an even number. The sorted D list, stored as little-endian
unsigned 64-bit integers, has SHA-256
6c5ca580af75a5a2277724d4635676e1e4b88b036ced9bf61aa4fb11e821578c.

## Conditional allowances

Use the [large-square model](grid_parallel_pelldiskodds.md#large-squares-and-the-resulting-estimate)
on this fixed row. Conditional on the observed trial data, assume
that each retained label has probability at most \(1/(p(p-1))\)
of divisibility by \(p^2\) for each prime \(p>T\). The sum of
these caps is below \(b=9.830185\cdot10^{-10}\) per label.
Assume also that the expected number of prime cofactors \(R_j\)
on the extras is at most \(180/10^9\) per extra on average.
These assumptions concern unobserved arithmetic. The unique root
per prime power establishes the masks alone.

A marked composite at a survivor requires a large square. A mark
on an extra label requires either a prime cofactor or a large
square. With \(C=15624622,\ E=823897\), the resulting expected
composite mark caps are \(Cb<0.015359293\) on survivors,
\(E(b+180/10^9)<0.149111366\) on extras and **0.164470659**
rounded up across the whole interval.

Suppose all survivor marks become available. Let X count primes
and further assume \(\mu=E[X]\ge a=110C/10^9=1.71870842\) and
\(E[X(X-1)]\le1.30\mu^2\). The
[integer-count bound](grid_parallel_pelldiskmid.md#chance-of-selecting-a-prime-with-one-proof)
at \(\lceil1.30a\rceil=3\) gives a conditional lower estimate of
\[
          \frac{a(6-1.30a)}{12}-\frac{Cb}{4}>53.5502\%
\]
for choosing a prime uniformly among survivor marks, counting an
empty set as failure. Computing the marks and proving the chosen
candidate are separate costs.

## Replay

With \(q=12\), 256 positions and trial bound 43, direct valuations
matched both masks and the small square factors. Literal pair counts
gave 70 marks including three on the four possible extra labels.
The corrected series agreed with trial restriction at every label.
At the target exponent the native pass took 2.98 CPU seconds and
the Python checks took 0.52 CPU seconds, or 1.77 including the model.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddensecheck.py
~~~
