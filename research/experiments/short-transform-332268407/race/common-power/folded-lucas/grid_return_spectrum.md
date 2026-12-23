# Prime positions from the odd Fourier frequencies

A periodic signal made from one bit per candidate gives the exact
prime count. The full spectral calculation on four small inputs took
62 to 93 times as long as direct Proth tests in three runs. A shortcut
using only the initial block falsely marked two composites in one
sample. The [digit calculation](grid_return_middle.md) replaces the
frequency table with a short running residue.

I also checked **30 new composites** among the 10,188,143 positions
in the [saved screen](grid_return_control.bits). They reproduce the
early overlaps described below. That leaves **10,188,113 unresolved**
after these extra exclusions. The [replay](grid_return_spectrum.py)
returns the 30 sorted zero-based row, column and divisor triples from
search(). Use them as exclusions on the original bit mask to retain
its ordinal numbering.

## An exact frequency filter

Use \(D=2^m,\ m=332192810,\ H=2^{360}-1,\ n=1+Dd\) from the
[Proth construction](grid_return_supply.md). Write \(g=3^H\) and use
least residues. For integer weights \(w_n\) keep the periodic signal
\[
 b_n(j)=2([g^j]_n\bmod2)-1,\qquad S(j)=\sum_n w_n b_n(j).
\]
For each odd \(k\) between 1 and \(D-1\), let \(c_k\) be the mean of
\(S(j)\exp(-2\pi i kj/D)\) over a common period including D. Then
\[
                         \sum_{k\ {\rm odd}}c_k=\sum_{n\ {\rm prime}}w_n.
\]
Unit weights give the count. [Position weights](grid_return_blocks.md#encoding-the-positions)
give the ordinals of up to four primes.

At a prime the order of g is D and \(g^{D/2}=-1\bmod n\). The sign
sequence therefore negates after half a period. All its even modes are
zero and its odd modes sum to its first value, one. At a composite the
order of g has two-part strictly below D by the [cycle argument](grid_return_cycle.md).
It contributes zero at each frequency of exact denominator D.

Even one exact odd mode contains the answer over the rationals. With
\(\zeta=\exp(-2\pi i k/D)\), the field element \((D/2)c_k\) has
coefficients \(\sum_{n\ {\rm prime}} w_n b_n(j)\) in the basis
\(1,\zeta,\ldots,\zeta^{D/2-1}\), by half-period negation. Its constant
coordinate gives the answer. The basis has dimension \(D/2\) by
irreducibility of \(X^{D/2}+1\).

### How many numerical modes are needed?

For a prime p put \(J=\langle g\rangle\) in the nonzero residues.
An individual odd coefficient is a character-weighted average of
the parity function on J, with nonprincipal character. Each nonconstant
additive Fourier wave has weighted average of size at most
\(\sqrt p/D\). Indeed extend the character to the full multiplicative
group, average over all extensions to restrict to J and apply the
ordinary Gauss sum bound. The constant wave contributes zero.

The magnitude of the normalized additive coefficient of parity at r
is \(1/(p|\cos(\pi r/p)|)\) by a geometric sum. This is at most
\(1/|p-2r|\), giving total absolute sum at most \(3+\ln p\). Since
\(p<2^{m+353}\), the single-prime bound is
\[
             |c_k|\le (3+\ln p)\sqrt p/D < 2^{-166096200}.
\]
For a single prime, summing a subset of ordinary coefficients to within
one half of 1 needs more than \(2^{166096199}\) terms. Keeping half
the signal energy needs more than \(2^{332192399}\) terms by Parseval.
These bounds concern direct truncation. They leave open evaluations
combining many modes implicitly.

### Finite field size

A finite field of size \(\ell^f\) with a primitive D-th root has odd
prime characteristic \(\ell\). Write
\(a=\max(v_2(\ell-1),v_2(\ell+1))\). When \(a<m\), f must be even
and \(v_2(\ell^f-1)=a+v_2(f)\) by lifting the exponent. Thus
\(2^{m-a}\mid f\). Among all word-size primes below \(2^{64}\) the
maximum a is 61, attained by \(2^{61}-1\). The replay checks all
possibilities \(k2^{61}\pm1\) in range. A word-size characteristic
therefore requires extension degree at least \(2^{332192749}\).

If \(\ell\) has fewer than 100 million decimal digits then
\(a\le m-4\), since \(2^{m-3}-1>10^{99999999}\). At \(a=m-4\)
the value \(2^a-1\) is composite by even a, so \(\log_2\ell>a\).
For \(2\le a<m-4\), use \(\log_2\ell>a-1\) and minimize
\(2^{m-a}(a-1)\) at \(a=m-5\). In either case
\(\log_2(\ell^f)>16(m-4)=5315084896\). This measures the field size
for an explicit primitive root. A compressed symbolic expression for
a particular field element can use fewer bits.

## Early overlaps that cannot decide the sign

For each label n and \(u=\pm 2^j,\ 0\le j\le m-2\), take the wave
\(\exp(2\pi i g^u x/n)\) over x modulo n. Use modular inverses for
negative exponents. An ordinary inner product of two waves is one
precisely when their frequency residues agree. Reflecting one wave
gives one precisely when the residues are negatives. All other
overlaps are zero.

At a prime the ordinary Gram matrix is the identity since g has
order D. Reflected overlaps vanish until the final opposite pair
\(u=\pm2^{m-2}\), where the exponent difference reaches \(D/2\).
That last overlap is exactly the [Proth sign test](grid_return_blocks.md#the-sign-test).

For a counterexample choose primes \(s,\ r=2s+1,\ q=2r+1\),
with \(s>m+360,\ s=11\bmod12,\ r\nmid H\). In the selected triples
\(3^r=1\bmod q,\ 2^s=1\bmod r\), so the orders of g modulo q and
2 modulo r are r and s respectively. They are both odd. Thus the
signed powers \(\pm2^j\) are distinct modulo r throughout the range,
and no two powers of g can be negatives modulo q. If \(q\mid n\),
the ordinary Gram matrix again equals the identity and every
reflected overlap vanishes, including the last one.

The search used 2,000,000 values of s starting at 332,193,179 in
steps of twelve. It found 4,110 triples and 151 divisible positions.
Thirty passed the earlier grid screen. Each retained divisor and both
smaller primes were checked by trial division. For example q at
position (77, 3084) is 1,342,727,999. A numerical test checked 1,992
individual inner products on nine reduced labels. This comparison
uses wave overlaps. The parity of a residue is a different observation.

## Small replay

For \(H=4095\), take \(d=1,7,13,91\) when \(d<2^m\), with weights
1, 2, 4, 8 in order. The full calculation averages each cycle over
time modulo D before transforming. For a cycle of length r, the
average at j uses its entries at j modulo \(\gcd(r,D)\). This avoids
enumerating the full joint period. Direct transforms on the first
three rows and independent integer checks agreed.

| m | Joint period including D | Exact tag | First D samples only |
|---:|---:|---:|---:|
| 4 | 16 | 3 | 3 |
| 6 | 64 | 2 | 2 |
| 8 | 2,304 | 13 | 13 |
| 10 | 927,128,576 | 4 | 4 |
| 12 | 794,431,488 | 0 | 10 |

For the prefix the odd-bin sum reduces to
\((S(0)-S(D/2))/2\). This detects a parity change even if the two
residues do not sum to n. The last row gives two false positives.
The timings at \(m=8\) include generating the individual cycles and
the folded transform, with order alternating against direct checks.
Finding the full-scale spectrum remains open.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_return_spectrum.py
~~~
