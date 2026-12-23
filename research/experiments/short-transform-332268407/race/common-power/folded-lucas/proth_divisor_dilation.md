# A 52-bit parity calculation for the unfiltered family

The new parity is **provably zero on all 43,437,630 known
composites** in the 67,108,864-member family. Across the remaining
23,671,234 inputs the chance of even one extra hit is below
\(1.353\cdot10^{-17}\) under the uniform residue assumption below.

This makes it possible to pose the selection step as **one XOR over
four positive integer variables**, with no table of sieve survivors
in the conditions. The answer fits in 52 bits, optimal for fixed
XOR tags on the nonzero label space when up to two hits are allowed.
There is also a deterministic variant with 26 variables. The
[dense calculation](proth_divisor_dilation.py) verified the signals
through \(2^{20}\) and located the right candidates in 23 small
groups. Fast evaluation of the XOR at prize size remains open.

## The calculation

Use \(B=2^{332192816},\ q=134217773\) and let \(w\) be the product
of the 26 [multiplier primes](proth_divisor_order.md). For each
tuple of positive integers \(a,u,v,r\) satisfying
\[
 a\equiv2\bmod3,\qquad a u v^2 r^4=1+Bh,\qquad h\mid w,\ h>0,
\]
set \(j=((h-1)/q)\bmod q\). This is exactly the subset label,
since \(h\equiv(1+q)^j\bmod q^3\) and \(0\le j<2^{26}<q\).
Read its binary digits as a polynomial basis element \(x\) of
\(\mathbb F_{2^{26}}\). XOR the 52-bit tags \((x,x^3)\) of
**all tuples**. Equivalently use every positive representation
\[
                    z^2+y^2=1+Bh
\]
with \(z\) odd, \(y\) even and \(\gcd(z,y)\) a fourth power,
with the same tag. Label zero contributes zero. Its candidate
\(2^{332192816}+1\) has factor \(2^{16}+1\) since the exponent
divided by 16 is odd.

Each prime contributes its tag once after cancellation. Each
composite contributing its tag must have an eighth-power divisor
greater than one. The alternative with 26 variables replaces
\(u v^2 r^4\) by \(\prod_{i=0}^{24}u_i^{2^i}\) and uses the same
tag. That version gives the exact prime bit on the entire family.

If the result is \((s,z)\) and there are up to two contributing
nonzero labels, zero means no hits. Otherwise the nonzero roots of
\[
                  X^2+sX+(s^2+z/s)=0
\]
are precisely the labels. This follows from \(s=x+y\) and
\(x^3+y^3=s^3+sxy\), with an absent second label represented
by zero. Larger sets can give ambiguous outputs. For a candidate
\(n\) returned by the decoder, require the base-three Proth proof
\(3^{(n-1)/2}=-1\bmod n\) and independent verification.

The [population model](proth_divisor_order.md) puts the chance of
one or two primes at 58.66%. This is conditional on that model,
including its independence assumption. It gives no search time.
With the earlier allowance for setup, one proof and one independent
check, selection has 27,022,998 seconds in a 365-day year. That
allows 0.403 seconds per starting label, or 1.142 seconds per
[unresolved label](proth_divisor_recurrence.md) if using the sieve.
A method that fills a byte for every integer up to the first
candidate would need more than \(2^{332192816}\) bytes.

## Why these parities work

Take \(D=2^k\), \(k\ge1\), and let \(\tau_D(n)\) count ordered
factorizations into \(D\) positive integers, including ones. For
a nonsquare \(n\), define
\[
               W_D(n)=\frac{\tau_D(n)}{D}\bmod2.
\]
Rotation has orbits of size \(D\) because a shorter period would
make the product a square. When \(n\equiv2\bmod3\), each tuple
has an odd number of entries equal to 2 modulo 3. Selecting those
tuples whose first entry \(a\) has that residue therefore counts
each orbit modulo two. The remaining \(D-1\) entries split into
blocks of sizes \(1,2,4,\ldots,D/2\). In each block, cyclic rotation
cancels all nonconstant blocks by even orbits. This proves the
marked product formula, with \(k+1\) variables.

For a prime power \(p^e\parallel n\), its local factor in \(\tau_D\)
is \(\binom{D+e-1}{e}\). By the binary binomial criterion this is
odd exactly when \(D\mid e\). For odd \(e\), dividing the local
factor by \(D\) gives \(\binom{D+e-1}{D}/e\), odd exactly when bit
\(k\) of \(e-1\) is zero. Consequently \(W_D=1\) precisely when

* one prime exponent \(e\) is odd with \(e\bmod 2D<D\), and
* all other prime exponents are divisible by \(D\).

For example \(D=4\) allows \(e=3\) and excludes \(e=5\).
Every input is nonsquare since it is 2 modulo 3. An odd power of a
prime with exponent larger than one would force that prime to be
1 modulo \(B\) by factoring \(n-1\), contradicting \(n<B^2\).
Thus a composite hit must contain a nontrivial \(D\)-th power.
After sieving, every prime factor exceeds \(2^{10}\), and
\(10\cdot2^{25}>332196041\), an upper bound on the bit length.
The arithmetic check below extends the result for \(D=2^{25}\)
to every initial label.

One way to reach the same bit is through the coefficient of
\(n^{-s}\) in the Dedekind zeta function of
\(\mathbb Q(\zeta_{2D})\) for \(n\equiv1\bmod2D\). Its odd-prime
factor at \(p^e\) vanishes unless \(f=\operatorname{ord}_{2D}(p)\)
divides \(e\), in which case it is
\(\binom{D/f+e/f-1}{e/f}\). Its parity is again \([D\mid e]\)
because \(f\) is a power of two. At an odd exponent we need \(f=1\).
If the ordinary criterion passes, all other prime powers are
1 modulo \(2D\) by Euler's theorem. The odd power must also be 1,
forcing \(f=1\). Thus both coefficients agree modulo \(2D\) on
these nonsquares. Ordinary factor tuples suffice.

## Computing a small table without factoring the inputs

Dirichlet convolution gives the update
\[
            W_{2D}(n)=\bigoplus_{b^D\mid n} W_D(n/b^D).             \tag{1}
\]
Indeed, pair the terms of \(\tau_{2D}(n)\) at complementary
divisors. At least one partner is nonsquare and contributes a
multiple of \(D\). After dividing by \(2D\), only pairs whose
other partner has an odd coefficient survive. These partners are
exactly the \(D\)-th powers.

For odd nonsquares \(n\equiv1\bmod4\), \(W_2\) counts the positive
representations \(z^2+y^2=n\) with \(z\) odd and \(y\) even, modulo
two, by the [two-square formula](../tower.md). Iterating (1)
retains exactly those representations whose common divisor is a
\(D/2\)-th power. For the induction step, let \(f\) be a prime
exponent of the common divisor. Rescaling both coordinates by
\(b^{D/2}\) in (1) permits a choice \(i\ge0\) with \(f-iD/2\)
a nonnegative multiple of \(D/2\). The count is zero unless
\(D/2\mid f\), and otherwise \(1+2f/D\). It is odd precisely
when \(D\mid f\).

The dense implementation formed the initial parity table by
visiting positive coordinate pairs. Each new table starts with
a copy for \(b=1\). The remaining accesses are at the smaller
indices in (1).

| \(D\) | Hits through \(2^{20}\) on odd nonsquares 1 mod 4 | Extra source lookups |
|---:|---:|---:|
| 2 | 54,463 | Initial two-square calculation |
| 4 | 41,932 | 61,324 |
| 8 | 40,985 | 3,850 |
| 16 | 40,967 | 41 |

An independent enumeration by \(p^e y^D\) with \(p\nmid y\)
agreed on all four counts. The last row contains 40,952 primes
and 15 proper prime powers. The replay compared each table entry
in scope to the local binomial formula. There were 510 Proth-range
inputs 17 modulo 24, with 123 primes. Additional comparisons covered
23,692 common-divisor conditions, 4,000 marked products and 2,750
cyclotomic coefficients. Independent smaller checks included 9,860
single-step updates. The decoder recovered 1,025 planted sets
using the actual 26 factors. On small inputs it recovered the 14
empty groups, six singletons and three pairs from the computed
\(W_8\) table. These counts omit label zero by design.

## Computing the parity on all known composites

Take the 256 primes through 1,619 and the 145 further
[short-order primes](proth_divisor_recurrence.md). For each
of these 401 primes \(p\), divide the multiplier indices into
two groups. Form the two lists \(B h_L\) and \(-1/h_R\bmod p^8\)
over subset products in each group. Every denominator is invertible.
The 13+13 split found disjoint lists in all 401 cases. A separate
12+14 split confirmed the result through 1,619, and an alternating
split confirmed it on the other 145 primes. Thus \(p^8\) never
divides any input.

For \(D\ge8\), if \(p\mid n\) and \(W_D(n)=1\), this prime must
have the unique odd exponent. In particular \(n=p y^2\).
The latter possibility can also be excluded for every label.
First \(p\equiv1\bmod8\), leaving 111 primes. For
\(\ell=3,5,7,11,q\), all multipliers are 1 modulo \(\ell\).
Consequently \(p(1+B)\) must be a square or zero modulo \(\ell\).
The successive counts are 39, 19, 11, 6 and 3.

For every selected multiplier prime \(p_i\) the candidate is 1
modulo \(p_i\), so \(p\) must be a quadratic residue there.
Enumerate just the subproducts of permitted factors, require
\(h=-1/B\bmod p\), then check that \(p(1+Bh)\) is a square or
zero modulo each of \(13,17,19,23,29\).

| \(p\) | Permitted factors | Subproducts giving \(p\mid n\) | Passing the last tests |
|---:|---:|---:|---:|
| 857 | 10 | 1 | 0 |
| 1,097 | 14 | 32 | 0 |
| 1,553 | 14 | 30 | 0 |

A separate check rebuilt the factors using CRT in the opposite
order, computed quadratic symbols by reciprocity and confirmed
the 63 exclusions. This proves \(W_D=0\) for \(D\ge8\) whenever
any of the 401 primes divides the candidate. The full XOR therefore
discards all the known composites automatically.

## Checking the risk of extra hits

For the remaining primes, assume that for each label the probability
of \(p^D\mid n\) is at most \(1/\varphi(p^D)\), as for a uniformly
random unit in place of the common scale. This models fixed residues.
For the sieved set the assumption is conditional on prior exclusions.
No independence across labels or trial primes is needed for the
union bound. The replay sums the reciprocals through \(Z=2^{20}\),
rounding up at \(2^{-150}\). It bounds the omitted tail per label by
\[
                  \frac{1+1/Z}{(D-1)Z^{D-1}}
\]
by including all larger integers. For the full family and \(D=8\),
81,769 trial primes give a total including the tail below
\(4.034\cdot10^{-17}\). For the 23,671,234 survivors, omitting
the [short-order primes](proth_divisor_recurrence.md) leaves
81,705 trial primes. The bound there is \(0.00022225\) at \(D=4\)
and \(1.353\cdot10^{-17}\) at \(D=8\). The latter also bounds
the probability of an extra hit in the full XOR by the exact
calculation above.

For comparison, the original \(W_2\) admits a different estimate
under two **additional** assumptions. For every remaining rough
\(y>1\), take \(\Pr(y^2\mid n)\le1/\varphi(y^2)\). For
\(y\le2^{64}\), also assume a conditional prime probability at most
\(10^{-7}\) for \(n/y^2\) given divisibility. Each extra hit is
\(p y^2\). Let \(z\) be the per-label upper sum for \(D=2\)
including the tail, divided by \(1-1619^{-2}\). By summing all
powers of each allowed prime then bounding the resulting product
by \(\exp(z)\), the total weight of \(y>1\) is at most \(z/(1-z)\).
For \(y>2^{64}\) we can omit the prime assumption. Ordering the
distinct prime factors gives \(y/\varphi(y)\le1+\log_2 y\),
so this tail is at most \(67/2^{64}\) by integration. The bound
on any extra hit is then below \(0.00017028\) on the survivors.
The \(D=4,8\) estimates avoid that conditional prime assumption.

## Why the two tags use the minimum number of bits

The claim is for fixed XOR tags that distinguish **every** subset
of size zero, one or two out of \(N-1\) possible labels, with
\(N=2^{26}\). It allows arbitrary decoding. Restricting the label
space using extra information changes the problem.

Suppose 51 bits sufficed. Add the zero tag to form \(A\) of size
\(N\) in \(G=\mathbb F_2^{51}\). All unordered sums of distinct
pairs in \(A\) must be different. The unused sums form a set
\(H\) of size \(N/2\) containing zero. No sum of three distinct
members of \(A\) lies in \(A\). For each \(y\) outside \(A\), its
representing triples are pairwise disjoint, since an intersection
would give a repeated pair sum. Their average number is
\[
 \frac{\binom N3}{N^2/2-N}=\frac{N-1}{3}=\lfloor N/3\rfloor .
\]
Every such \(y\) therefore has just one \(a\in A\) outside its
triples. Equivalently \(y+a\) is in \(H\) for exactly one \(a\).
For \(y\in A\) only \(a=y\) works. Thus with counting convolution
\[
 1_A*1_H=1_G,\qquad 1_A*1_A=N\delta_0+2(1_G-1_H).
\]
At any nontrivial binary character with unnormalized integer
transforms, either \(\widehat H=N/2,\ \widehat A=0\) or
\(\widehat H=0,\ \widehat A=\pm\sqrt N\). Therefore
\(1_H*1_H=|H|1_H\), making \(H\) a subgroup. Project onto \(H\)
along a vector-space complement. The number of members of \(A\)
projecting to zero equals
\[
                  (N+\text{odd integer}\cdot\sqrt N)/|H|
\]
by summing the characters of \(H\) after projection. This cannot
be integral since the numerator has 2-adic valuation 13 and the
denominator is \(2^{25}\). The 52-bit construction attains the
bound. This limits the output size in this model, with no
implication for the runtime of computing the bits.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_divisor_dilation.py
