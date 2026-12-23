# Two base-five words detect the visit

The whole [smooth rectangle](grid_parallel_pelldiskmiddenserectangle.md)
uses just two patterns. Generate simultaneous base-five digits of two
fractions. Look for **(3, 1)** or **(3, 4)** as specified below,
followed by h copies of **(0, 0)**. A match anywhere proves the
label prime. A prime gives exactly one match per period at a known
index. The run length h ranges from 71,533,828 to 71,552,066.

The pattern description is small. Retrieving the digits at the
required index remains expensive. Even for the first ten million
zero pairs, a linear digit-index procedure giving the partial-match
bit throughout the search prefix would need width greater than
\(10^{5374442}\) if the label is prime. A method specialized to
the final index could bypass this bound.

[One-thread replay](grid_parallel_pelldiskmiddenserectvisit.py) ·
[Orbit criterion](grid_parallel_pelldiskmiddenserecttwist.md)

## Exact run test

Write \(a=166096406+4i,\ b=104795165+4j\) with \(0\le i,j<8192\),
\(t=2^{a/2}3^{(b-1)/2},\ n=1+3t^2,\ M=(n-1)/6\).
Put
\[
 \epsilon=\begin{cases} -1&t=2\bmod5,\\ 1&t=3\bmod5,\end{cases}
 \quad w=(n+1+\epsilon\,3t)/2,\quad q=(n+1-\epsilon\,3t)/2.
\]
Then \(qw=1\bmod n\). Read synchronized fractional digits of
\[
        \frac qn,\qquad \frac{tq\bmod n}{n}
                   =\frac{n+t+\epsilon}{2n}.
\]
Set \(h=\lfloor\log_5(3t)\rfloor,\ B=5^h\). The initial pair is
\((3,1)\) for \(t=2\bmod5\) and \((3,4)\) for \(t=3\bmod5\).
Position zero is the first fractional digit. For a prime the pattern
starts at **position \(M-1\)**.

In long division, the remainders at position k are
\(x=q5^k\bmod n,\ y=tx\bmod n\).
If \(x=1\), then \(y=t\), and both fractions begin with h zeros
since \(Bt<n\). The immediately preceding digits d satisfy
\(dn+x=0\bmod5\) and the analogous condition for y. Since
\(n=3\bmod5\), these give \(3,-2t\bmod5\), the specified pair.

The two tracks at any \(h+1\) consecutive positions identify the
starting remainder uniquely. Indeed their resolution in remainder
units is \(n/(5B)<t\). Two first-track remainders with the same
block would differ by an integer of magnitude below t. For any
nonzero such difference, multiplying by t gives circular distance
at least t and below \(t^2<n/2\) on the second track. Thus the
two tracks cannot agree. The specified pattern forces remainder
one immediately after its header. Equivalently \(5^k=w\bmod n\),
which by the [two-cut proof](grid_parallel_pelldiskmiddenserecttwist.md#choosing-the-two-marked-residues)
occurs exactly at primes and then at \(k=M\bmod(n-1)\).

A single track identifying every remainder needs at least
\(\lceil\log_5 n\rceil\) digits. The paired depth \(h+1\) is within
one digit of the counting bound \(\lceil(\log_5 n)/2\rceil\).
The two tracks approximately halve the window depth while using
roughly the same total number of digits. The tested offset M still
has over 332 million bits.

## What happens if we keep only the zero run?

Put \(f=\lfloor3t/B\rfloor\), one of 1, 2, 3, 4. A simultaneous run
of h zeros can start only at a nonzero first remainder in
\[
     \{1,\ldots,f\}\ \cup\
     \begin{cases}
       \varnothing & f<3,\\
       \{3t+1,\ldots,3t+f\} & f\ge3.
     \end{cases}
\]
Every listed remainder gives the run. A prime visits them all.

Indeed \(x,tx\bmod n<n/B<5t\). For \(1\le x<3t\) the second test
becomes \(Bx\le3t\). At \(x=3t\) the second remainder is \(n-1\).
For \(x=3t+d,\ d>0\), the first test requires \(B<t\), equivalent
to \(f\ge3\). The second remainder is \(td-1\), so the second
inequality gives \(t(Bd-3t)<B+1\le t\), equivalent to \(Bd\le3t\).
That condition also implies \(B(3t+d)\le3t^2\).

| t mod 5 | One possible state | Two | Six | Eight |
|---:|---:|---:|---:|---:|
| 2 | 14,451,088 | 8,453,371 | 5,997,752 | 4,652,221 |
| 3 | 14,451,112 | 8,453,345 | 5,997,759 | 4,652,216 |
| Total | 28,902,200 | 16,906,716 | 11,995,511 | 9,304,437 |

These are counts of labels by number of possible states. They do
not count observed visits. The first column allows dropping the
header altogether. Every case still requires finding a run.

The calculation took 0.0324 CPU seconds for all 67,108,864 positions.
Write \(\log_5(3t)=c+i\log_5 4+j\log_5 9\). The fractional part
lies between thresholds \(\log_5 f\) and \(\log_5(f+1)\).
Sort the fractional column terms for even and odd i separately.
For each j rotate the four boundaries and use binary search. The
residue of t depends only on the parity of \(i+j\). Arb interval
arithmetic certified all starting floors at 96 fractional bits.
The minimum circular boundary distance in these units was
211,159,972,761,263,706,725, far exceeding the accumulated rounding
allowance of 16,386 units.

## Direct checks

Nine complete simultaneous periods agreed with independent FLINT
primality. The one-track column uses 3 followed by h zeros. Starts
that cross the end of the period are included.

| n | Period | h | First track | Zero pairs only | Full match |
|---:|---:|---:|---:|---:|---:|
| 433 | 432 | 2 | 4 | 1 | 1 |
| 34,993 | 714 | 3 | 1 | 0 | 0 |
| 15,553 | 2,550 | 3 | 3 | 0 | 0 |
| 1,259,713 | 756 | 4 | 0 | 0 | 0 |
| 6,913 | 222 | 3 | 1 | 0 | 0 |
| 559,873 | 14,508 | 4 | 2 | 0 | 0 |
| 248,833 | 3,828 | 4 | 1 | 0 | 0 |
| 110,593 | 1,260 | 3 | 0 | 1 | 0 |
| 1,769,473 | 1,769,472 | 4 | 567 | 6 | 1 |

The replay also checked 144 smaller positions covering all eight
combinations of orientation and f. In particular the composite
110,593 shows why dropping the header everywhere gives a false hit.

## Can a low-width index reader find the run?

At a prime \(p=n\), consider the binary sequence asking whether the
header and the next r zero pairs occur starting at index k, for
\(0\le k<M\). Split the index as \(k=Li+j\), using
\(p^{1/3}/6\le L\le p^{1/3}\) and \(T=\lfloor M/L\rfloor\) full rows.
This includes a split between digits in binary, ternary, base five,
or mixed radix with factors through six. In either reading direction,
a procedure that passes a linear state of width w across the split
factors the \(T\times L\) answer matrix through w coordinates.

Put \(D=5^{r+1},\ J=2+\ln p\). For \(0\le r\le10^7\), the answer
matrix has real or complex rank at least
\[
                 \frac{L}{1600D^4J^{10}}-1.
\]
At prize size \(J<231000000\). The following exponents are rounded
down conservatively.

| Zero pairs r after the header | Rank greater than |
|---:|---:|
| 0 | \(10^{33333242}\) |
| 1,000,000 | \(10^{30537362}\) |
| 10,000,000 | \(10^{5374442}\) |

For \(p=1769473\), the actual 4,608 by 64 matrices for r from 0
through 4 had ranks 64, 64, 22, 1 and 1 over the field of 1,009
elements. For \(p=433\) the 18 by 4 ranks were 4, 1 and 1. These
are certified lower bounds on the real ranks. The collapse to rank
one for the complete pattern is expected since a prime gives only
one arrival in this interval. The bound addresses constructing
partial-match sequences. A direct computation of the final bit
would avoid that task.

### Proof of the rank bound

As a function of the first remainder x, a match is the product of
two interval indicators, one for x and one for \(tx\bmod p\).
Each interval has real length \(p/D\) and starts at the appropriate
header digit times \(p/5\). Let \(\mu\) be the mean over all residues.
The first interval contains at least \(t/D-2\) and meets at most
\(t/D+2\) complete or partial intervals of length \(p/t\) between
successive wraps of tx. Each complete one supplies between
\(p/(tD)-1\) and \(p/(tD)+1\) integer points satisfying the second
test. A partial one supplies at most the upper bound. Since \(t>8D\),
\[
          1/(2D^2)\le\mu\le2/D^2.
\]

Subtract \(\mu\) from the indicator to get g. Use additive Fourier
coefficients normalized by \(1/p\). An interval has Fourier
\(\ell^1\) norm at most J, from bounding the nonconstant coefficient
at s by \(1/(2\min(s,p-s))\) using the geometric sum. Multiplication
by t permutes frequencies, products convolve coefficients, and
centering removes the constant. Hence \(\|\widehat g\|_1\le J^2\).
For \(R(c)=p^{-1}\sum_x g(x)g(cx)\), this implies
\[
 \sum_{c\ne0}|R(c)|\le J^4,\qquad
 R(1)=\mu(1-\mu)>1/(3D^2).
\]
Indeed each pair of nonzero frequencies cancels at exactly one c.

Set \(x_i=q5^{Li}\bmod p\). For each nonzero additive frequency s,
\[
 \left|\sum_{i<T}\exp(2\pi\mathrm i s x_i/p)\right|\le J\sqrt p .
\]
To see this expand the indicator of exponents \(Li\bmod(p-1)\)
in multiplicative characters using the primitive root five. With
\(d=(p-1)/\gcd(L,p-1)\), its Fourier norm is exactly that of an
interval of length T modulo d, at most J by the same geometric
bound. Each complete Gauss sum has magnitude \(\sqrt p\) for a
nontrivial character and one for the trivial character.

The centered answer matrix has entries \(g(5^j x_i)\). Its Gram
matrix G divided by T therefore differs entrywise from
\(R(5^{k-j})\) by at most
\[
 E=J^5\sqrt p/T\le 7J^5 L/\sqrt p.
\]
This follows by applying the previous sum to each nonzero frequency
of the product of two column functions, whose Fourier norm is at
most \(J^4\). Throughout the stated range \(ED^2<1/12\), hence
\(\operatorname{tr}G\ge L/(4D^2)\). Within each row the ratios
\(5^{k-j}\) are distinct. Using \(|R(c)|\le1\) gives
\[
 \|G\|_F^2\le 2LJ^4+2L^2 E^2\le100LJ^{10}
\]
since \(L^3\le p\). The squared trace divided by the squared
Frobenius norm bounds rank from below. Restoring the constant
matrix costs at most one rank.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectvisit.py
~~~
