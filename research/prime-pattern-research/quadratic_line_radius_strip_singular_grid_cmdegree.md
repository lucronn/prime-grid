# How large is the binary class polynomial on actual inputs?

## Protocol · 2026-12-19

Consider a normalized complete class polynomial over the
binary field at \(N=2^{332192847}-x^2\) from the
[all-trace search](quadratic_line_radius_strip_singular_grid_allproof.md).
Its degree is the number of field parameters. Large
integer coefficients alone cannot price a purely modular
computation. Estimate the degree directly by constructing
many primitive reduced forms, even on individual positions
in the actual search.

Use the first 216 primes from five on. Predict at least
one position with 100 splitting primes in every consecutive
block of at least 65,536 positions, including blocks of
any dyadic stride. For an independent uniform 2040-bit
start predict fewer than \(2^{-68}\) of all 30-group
searches contain any position with fewer than 28 such
primes. Use exact integer arithmetic, full CRT for local
counts and the incomplete-period bound. No model of
prime occurrence. Use powers of the splitting primes to
seek degree floors of \(2^{1800}\) and \(2^{560}\)
respectively. Include the reduced region, boundary,
primitivity, discriminant and duplicate checks.

On small examples check every local class, including
the two-root case, and every constructed form against
the complete set of primitive reduced forms. Require
failures from admitting zero as a nonzero square and
from counting an unconstrained second sign on the
unit leading coefficient. Use initial odd heights
9 and 11 and fresh 13. Price a dense binary polynomial
and distinguish it from evaluation of a few selected
coefficients or an implicit representation.

## Many primitive forms with small leading coefficient

Write \(H=332192847,\ N=2^H-x^2\) with \(x\) from
one of the [complete groups](quadratic_line_radius_strip_singular_grid_allproof.md).
Take only primes \(p\) from the specified list with
\(x^2-2^H\) a nonzero square modulo \(p\).
Given \(r\) of these primes, choose exponents
\(0\le e_p\le E\) and put \(A=\prod p^{e_p}\).
If \(4A^2<N\), every root of \(B^2=-N\bmod A\)
gives exactly one primitive reduced form
\[
                 (A,B,(B^2+N)/(4A)),\quad -A<B\le A.
\]
Indeed choose the unique odd lift in that interval.
The numerator is divisible by four as \(N=7\bmod8\).
The last coefficient is strictly larger than the first,
and \((A,N)=1\) ensures primitivity. The boundary
\(B=A\) occurs only at \(A=1\), giving \(B=1\).
Each nonzero exponent gives two roots by simple lifting,
independently by CRT. Distinct forms are reduced and
distinct as classes, so their number is \((1+2E)^r\).

For \(r=100,\ E=2^{17}\) the leading coefficient takes
at most 144,179,200 bits. At \(r=28,\ E=2^{19}\)
the corresponding bound is 161,480,704 bits. Both
satisfy \(4A^2<N\) by \(10^{1000}>2^{3321}\) and
the whole-group digit threshold. Thus the respective
degree floors are greater than \(2^{1800}\) and
\(2^{560}\), already for the primitive factor of the
[class polynomial](quadratic_line_radius_strip_singular_grid_cmcheck.md).

### A certificate for every large group

There are 216 primes from 5 to 1,361 inclusive. For
each, the count of good residues of \(x\) is
\(h_p=(p-1-z_p)/2\), where \(z_p=2\) at \(\pm1\bmod8\)
and zero otherwise. This follows by counting solutions
of \((x-y)(x+y)=2^H\) and subtracting the zero roots.
For any \(T\) consecutive positions at dyadic stride
at least \(h_p\lfloor T/p\rfloor\) positions work for
this prime. Thus when \(T\ge65536\) the average number
of good primes per position is at least
\[
           \sum_p(h_p/p-h_p/65536)>105.6798.
\]
Some position in every such group has at least 100.
This includes the first parent and all the early
refinements with that many positions. It needs no
sampling and no prime-count assumption.

### Even the small groups and endpoints

For each fixed position the affine slope in the start
\(u\) is invertible at all 216 primes. Let \(L=\prod p\),
of bit length 1,887. On a complete CRT period the counts
by number of successful primes are the coefficients of
\(D(T)=\prod_p(p-h_p+h_pT)\). On the actual uniform
2040-bit interval the probability of fewer than 28 is
at most
\[
       \frac{\sum_{j<28}[T^j]D(T)}{L}+\frac L{2^{2040}}
                          <1.284\cdot10^{-30}.
\]
Even taking 30 starts and all \(2^{26}\) potential
positions per start gives at most \(2.585\cdot10^{-21}\),
less than \(2^{-68}\), for any shortfall. Lags 19–21
and their parents lie in the lag-22 list for that
start. Thus the bound covers every selected child of
those plans, with no model for which positions the
decoder will visit. It is a bound over starts, not a
statement about an arbitrary prespecified terminal label.

A dense array of binary coefficients has one bit per
degree even if most bits are zero. Either bound exceeds
the roughly \(2^{61}\)-bit traffic ceiling at 320 GB/s
for one answer in the 28-call schedule, including the
allowance for decoding. The counts do not preclude a
compact formula or a computation using selected bits
without forming an array.

## Checks and cost

The [replay](quadratic_line_radius_strip_singular_grid_cmdegree.py) checked every
residue at all 216 primes using square tables. Accepting
zero as a good square changed 106 local counts.
It separately constructed 117, 465 and 1,831 primitive
forms at heights 9, 11 and 13, all contained in the
10,681 independently enumerated primitive reduced forms
on 159 labels. There were 72 leading coefficients
containing a repeated prime. Both signs on the unit
boundary would overcount all 159 labels.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmdegree.py
~~~

The test used .13 M4 CPU seconds, .14 wall seconds
and peak RSS 29,016,064 bytes. The 216-prime choice
followed a small V8 tail comparison. No large powers,
production sieve, accelerator, training or cloud.
