# One conic sweep for the full certifiable progression

The common power of three lets a single walk compute every count
\(C(m_i)\) of positive odd \(x,y\) solving \(x^2+4y^2=m_i\).
At \(P=3^{11}\) it took **3.24 ms** for 256 addresses, against
422 ms for separate circle counts. Individual primality tests took
0.035 ms. At prize size the shared walk averages about **78.15
additive steps per address** across the entire progression.
It still takes more than \(2^{167772095}\) steps to traverse it.
[Progression](grid_parallel_sqjointgoldhold.md) · [Replay](grid_parallel_sqjointgoldtheta.py)

Two limitations apply to alternatives to the full scan.

* Sampling a uniform valid circle point reduces the prime hit rate
  by **4.51%** relative to sampling a uniform address whenever any
  primes are present. This holds within every nonempty mask on the
  low 29 index bits. Each prime occurs exactly once, while the mean
  count per address is \(\pi/3\) to over 41 million binary places.
* A linear digit calculation recognizing the contributing pairs
  before summation needs more than \(2^{83885933}\) states at the
  middle ternary split, even for a single prescribed 29-bit class.
  A calculation of the final parity directly could bypass that rank.

These statements use the full progression in each selected class.
The [screened prefix](grid_parallel_sqjointgoldhold.md) is much shorter.

## An exact one-pass calculation

Use
\[
 a=105852409,\quad P=3^a,\quad L=2^{167772089},\quad
 K_0=4(24L+1),\qquad m_i=1+P(K_0+8i),\quad 0\le i<L .
\]
Here \(P/L=939.66234005\ldots\) and \(\sqrt{m_{L-1}}<P/2\).
Set \(z=2y\). The equation \(x^2+z^2=1\bmod P\) forces exactly
one coordinate U to be divisible by three. The other is the
absolute centered lift of the unique root
\[
 R^2=1-U^2\bmod P,\qquad R=1\bmod3.
\]
Indeed the right side is one modulo three and has two simple roots
there, which lift uniquely. Both physical coordinates are below
\(P/2\). Scan positive \(U\le\sqrt{m_{L-1}}\) divisible by three
and not by four. For each U at most one pair can occur. When its
norm is a requested label, reduction modulo eight forces an odd x
and z twice an odd integer. Thus every physical pair is visited once.

Put \(B=3^{(a+1)/2}\), \(D=4B\). Inside a block \(U=U_0+Dt\),
take the initial root \(R_0\) by Newton lifting and set
\[
 s=-DU_0/R_0\bmod P,\qquad R=R_0+st\bmod P .
\]
The root formula follows by squaring since \(D^2,Ds,s^2\)
are multiples of P. Keep \(0<R<P\) and the integers
\[
 K=(U^2+R^2-1)/P,\quad H=(D^2+s^2)/P,\quad
 F=2(UD+Rs)/P+H .
\]
The desired address is
\[
             i=(K+\min(0,P-2R)-K_0)/8
\]
when integral and in range. Update \(K\gets K+F,\ F\gets F+2H,\ R\gets R+s\).
If the updated R reaches P, first add \(P-2R\) to K and subtract
\(2s\) from F, then subtract P from R. These are the exact corrections
for the wrap. All multiplications of large variable operands are in
block setup, apart from any subsequent processing of emitted points.

There are at most B blocks. With \(T=\lfloor\sqrt{m_{L-1}}\rfloor\)
the number of loop visits is \(\lfloor T/3\rfloor-\lfloor T/12\rfloor\).
Its ratio to L differs from \(\sqrt{104P/L}/4=78.15244852\ldots\)
by less than \(3/L\). A Boolean mask can be applied as each address
is emitted to obtain an XOR with no table of length L. The scan
length depends on the highest requested radius.

## How many points does a uniform draw see?

For any \(0\le k\le29\) and residue h modulo \(2^k\),
\[
 \left|\frac{2^k}{L}\sum_{i=h\bmod 2^k} C(m_i)-\frac{\pi}{3}\right|
                    <2^{-41942890}.
\]
This follows from the distribution of the conic modulo P, without
a hypothesis on the frequency of primes.

Write \(e_P(t)=\exp(2\pi i t/P)\). The conic has \(4P/3\)
points modulo P by lifting the four solutions modulo three. Every
nonconstant complete Fourier sum satisfies
\[
 \left|\sum_{x^2+z^2=1\bmod P} e_P(rx+sz)\right|
                  \le4\sqrt{P\gcd(r,s,P)} .
\]
First remove \(g=\gcd(r,s,P)\). Each point modulo \(Q=P/g\) has g
lifts. At this reduced modulus write \(Q=JT\) with
\(J=3^{\lceil(\log_3 Q)/2\rceil}\). Lift a solution modulo J
by adding J times a pair modulo T. The possible pairs form a
line of length T. Summing along it gives zero unless
\(rz-sx=0\bmod T\) with the reduced frequencies. For \(T>1\),
the resulting point modulo T must be proportional to the frequency
pair with at least one unit coordinate. There are at most two choices
by the norm condition and simple root lifting, with \(J/T\)
lifts each modulo J. This bounds the sum by \(2J<4\sqrt Q\).
At \(Q=3\) use the four points directly.

For a rectangular box in \([0,P)^2\), restrict both coordinates
to prescribed residues modulo \(d=2^{k+2}\). The main term is
\(4/(3Pd^2)\) times the box area. Its counting discrepancy is
less than \(2^{60}\sqrt P\). To see this, scale the two progressions
by the same invertible stride d so the Fourier weights become
interval weights. Their normalized absolute values are at most
one at zero and \(1/(2|r|)\) for signed nonzero frequency r.
Write \(H_1=1+\log P<2^{27}\). The total of the latter weights
at multiples of \(3^j\) is at most \(H_1/3^j\). Majorizing
\(\sqrt{\gcd(r,s,P)}\) by the sum of \(3^{j/2}\) over common
powers of three, the nonconstant error is at most
\[
 4\sqrt P\left(\frac{H_1^2}{1-3^{-3/2}}
             +\frac{2H_1}{1-3^{-1/2}}\right).
\]
Replacing each progression length by its real interval length
divided by d costs less than four in the constant term.

Use \(\lfloor P^{1/4}\rfloor\) equal-width vertical strips to bound
a quarter disk from both sides by rectangles. The area difference
is at most \(P^2/\lfloor P^{1/4}\rfloor\) by monotonicity. Thus
the discrepancy per disk and residue pair is below \(2^{61}P^{3/4}\).
Take the difference of the disks at squared radii \(m_0\) and
\(m_0+8PL\), using the lower boundary inclusively and the upper
one exclusively. The quarter-annulus area is \(2\pi PL\).

The congruence \(x^2+z^2=m_h\bmod 2^{k+3}\) uses \(2^{k+1}\)
pairs of residues modulo d. There are \(2^k\) choices for z twice
an odd integer. For each, \(m_h-z^2=1\bmod8\) gives exactly
two choices of x modulo d. These conditions together with the
conic and annulus select exactly the requested addresses. The
main term is \(\pi L/(3\cdot2^k)\). Dividing the combined error
by \(L/2^k\) gives at most \(2^{2k+73}P^{-1/4}\), proving the
claim. Taking unions of equally sized classes preserves the bound.

## What a ternary digit split must retain

Form a binary matrix for any nonempty union of index residues modulo
\(2^k\), \(k\le29\). Its inputs are the nonnegative integers
\(X=(x-1)/2,\ Y=(z-2)/4\). A row specifies \(X,Y\bmod B\).
A column specifies \(\lfloor X/B\rfloor,\lfloor Y/B\rfloor\).
An entry is one exactly at a physical pair of the selected addresses.
Its rank is strictly greater than
\[
                          2^{83885991-2k}.
\]
A calculation passing w linear coordinates from low digits to high
digits factors this matrix through dimension w. The bound concerns
the pair predicate in this order.

Set \(b=(a-1)/2,\ S=3^b=P/B\), and use columns \((2u,v)\) so
\(x=x_0+4Bu,\ z=z_0+4Bv\), with \(1\le x_0<2B\) odd and
\(2\le z_0<4B,\ z_0=2\bmod4\). Take integer intervals of length
\(H=\lfloor S/2048\rfloor\) starting at \(\lceil S/16\rceil\)
and \(\lceil53S/1024\rceil\) for u and v respectively. All pairs
are strictly inside the physical annulus since
\[
 64/256\le x/P<65/256,\quad 53/256\le z/P<54/256,
\]
and their squared norm ratios lie strictly between the endpoint
ratios \(0.10216435\ldots\) and \(0.11067805\ldots\).

Put \(T=\lfloor S/2^{54+2k}\rfloor\). Use one row for each multiple
r of three in \([T,2T)\), choosing \(x_0^2=(1+r^2)^{-1}\bmod B\)
and \(z_0=r x_0\bmod B\). Both lifts into the required parity
classes exist. These rows are distinct and their conic conditions
are the lines
\[
 u+r v=-\frac{(x_0^2+z_0^2-1)/B}{8x_0}\bmod S .
\]

Choose any selected index residue h. Restrict v to zero modulo
\(2^k\). In each row exactly one residue of u modulo \(2^k\)
gives the required binary norm condition. Indeed after dividing
the norm difference by eight, changing u by t changes the quotient
by \(Bt(x+2Bt)\), which has the same binary valuation as t.
Rescale these two subprogressions to consecutive intervals of
length \(H'=\lfloor H/2^k\rfloor\ge S/2^{12+k}\). The line
keeps its slope r, with a changed intercept.

Each row then has at least \(H'^2/(4S)\) selected entries.
As the rescaled v runs over its interval, the values of the
intercept minus r times v cross at least \(rH'/(2S)\) full
translates of the rescaled u interval modulo S. This follows
since \(rH'>8S\) and \(r<H'/2\). Each full translate contributes
at least \(H'/(2r)\) entries. In the original rectangle, two
different lines share at most \(\gcd(r-r',S)\) entries by
subtraction. All other lines together can therefore cover at most
\[
 2\sum_{j=1}^{T}\gcd(j,S)\le 2T(b+1)
        < S/2^{27+2k}<H'^2/(4S)
\]
entries of a given row. The first bound sums the contributions of
powers of three dividing j. Thus each row has a private column.
There are more than \(T/4>S/2^{57+2k}\) rows, giving the rank
bound since \(\log_2 S>83886048\).

## Reduced checks

The small instances used \(P=3^a\) and
\(L=2^{\lfloor\log_2 P\rfloor-9}\). The times are single-thread
CPU milliseconds. The rank columns use the entire set, the even
indices and the indices divisible by eight.

| a | Addresses | Points | Odd counts | Primes | Ranks | Shared | Separate circle | FLINT prime |
|---:|---:|---:|---:|---:|---|---:|---:|---:|
| 7 | 4 | 3 | 3 | 3 | 3, 2, 1 | 0.191 | 0.063 | 0.002 |
| 9 | 32 | 31 | 5 | 5 | 20, 18, 4 | 0.641 | 4.302 | 0.006 |
| 11 | 256 | 299 | 41 | 36 | 98, 80, 26 | 3.242 | 421.979 | 0.035 |
| 13 | 2,048 | 2,175 | 253 | 225 | 620, 499, 222 | 23.030 | sampled | 0.302 |

Every parity was checked by independent integer factorization.
Separate circle enumeration checked all addresses through \(a=11\)
and eight addresses at 13. A direct numerical Fourier transform
checked every frequency through \(a=5\). At \(a=275\) the replay
built three explicit 16-row identity minors for index classes
zero modulo one, five modulo 128 and 123,456,789 modulo \(2^{29}\).
All cross entries were checked by direct integer substitution.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqjointgoldtheta.py
~~~

