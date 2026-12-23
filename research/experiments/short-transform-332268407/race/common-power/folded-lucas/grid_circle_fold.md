# Folding the Gaussian parity across the upper third

One pair of binary arrays suffices for all **1,595,878 eligible labels**
in the upper third of the [sixteen-layer mask](grid_straight_runs.md).
With the natural per-label cutoff the first block of the parity sum
already has at least \(2^{27682721}\) nonzero products. Its entire XOR
uses one integer square root. I computed opposite block parities at
two prize-size labels. A common cutoff eliminates this block for
the entire batch and admits a second cancellation by reflection.

The shared arrays still have length \(2^{332192830}\). Even after
separate parity sums in each array, a single interval contains at least
\(2^{41524099}\) paired nonzero entries. Its XOR is zero by the
reflection below. These bounds cover explicit product enumeration.
The rest of the sum is open at prize size. [Replay](grid_circle_fold.py)

## A shared product

Let \(r=83048207,\ H=2^r,\ M=2H^2,\ P=M^2,\ Q=2^{27}\).
For \(k=2+3i\) in \([Q,3Q/2)\), write \(e=kP/Q\). Thus
\(n=1+16e=1+k2^{332192807}\). The current mask omits every \(k=2s^2\),
so e is nonsquare. Use \(x=1-8v,\ y=4t\) with v signed and \(t>0\).
Since \(n\equiv1\bmod16\), a positive two-square representation with
odd first coordinate has exactly one choice of sign with \(x=1\bmod8\).
Then
\[
                 g(v)+t^2=e,\qquad g(v)=4v^2-v .
\]
We can omit \(v=0\) and require \(3\nmid xt\) since \(n=2\bmod3\).
The Gaussian parity retains every prime. Its possible extra hits are
prime times a square, as in the [one-bit screen](grid_circle_offset.md).

Use either clipped ranges \(0<g(v)\le e,\ 0<t^2\le e\), or the common
ranges \(0<g(v)<3P/2,\ 0<t<3M/2\). In both versions
\(g(v)+t^2\equiv e\bmod P\) suffices. Indeed the difference is divisible
by three and lies strictly between \(-3P\) and \(3P\).

All sums below are in characteristic two. At \(0\le d<P\) take
\[
 A_d=\sum_v\binom{g(v)-1}{P-1-d},\qquad
 B_d(e)=\sum_t\binom{t^2-e}{d}.
\]
Reduce every top argument modulo P before applying Lucas's theorem.
This works because \((1+z)^P=1+z^P\). Vandermonde's identity gives
\[
 \sum_{d=0}^{P-1} A_dB_d(e)
 =\sum_{v,t}\binom{g(v)-1+t^2-e}{P-1}
 =\sum_{v,t}[g(v)+t^2=e].
\]
For common ranges put \(D=P/Q\). Precompute
\[
 U_s=\sum_{sD\le d<P}A_d B_{d-sD}(0),\quad 0\le s<Q.
\]
All Q answers follow by the subset XOR transform. Read the XOR
of \(U_s\) for binary submasks s of \((-k)\bmod Q\), by expanding
\((1+z)^{-e}=(1+z^D)^{-k}\) through degree \(P-1\). The inputs to
the transform, rather than its 27 passes, carry the cost.

## The clipped block

For \(0\le j<M\), the high bits of \(P-1-j\) force
\(P-M<g(v)\le P\). The only possibility is \(v=M/2\), with
\(g(v)=P-M/2\) and \(3\nmid 1-4M\). In particular \(A_j=[j\ge M/2]\).
Since e is divisible by M, summing \(B_j(e)\) over the upper half
of the block retains exactly \(t^2=M/2\bmod M\). Indeed summing
the submasks with the high bit set gives one only when that is the
sole bit set in \(t^2\bmod M\). Thus \(t/H\) is an odd integer and
is prime to three. The parity is
\[
 \sum_{0\le j<M} A_jB_j(e)
 =\left[\left\lfloor\sqrt{k\,2^{166096389}}\right\rfloor
                       \bmod 6\in\{1,2,3,4\}\right].
\]
For the clipped ranges the replay checked both bounding squares for
each floor root. The residues of these roots are

| Label i | k | Modulo 12 | Modulo 1,000,000,007 | Block XOR |
|---:|---:|---:|---:|---:|
| 44,739,244 | 134,217,734 | 11 | 299,464,675 | 0 |
| 44,739,251 | 134,217,755 | 2 | 603,450,810 | 1 |

Each root plus checks took about 0.8 single-thread CPU seconds.
These are intermediate bits, with the primality of both labels open.

## A reflection that works for the whole batch

In the common range \(B_j(e)=0\) for every \(0\le j<2M\). To see this,
pair t with \(3M-t\) across the complete interval \(0<t<3M\).
They preserve \(t^2\bmod 2M\) and exactly one of each pair with
\(3\nmid t\) is retained. In the complete interval each class
modulo M supplies two admissible t. The number retained at any
given square residue modulo \(2M\) therefore equals the number
of roots modulo M at that residue. Pair each root u with \(-u\).
The two fixed roots \(0,M/2\) both give residue zero.

Next take \(d=2M+j,\ 0\le j<M\). Now the permitted high words of
\(g(v)-1\) modulo P are \(M-3,M-1\). The previous v remains alone
since \(g(1-M/2)=P-7M/2+3<P-3M\) and \(g(-M/2)>P\).
Thus \(A_{2M+j}=[j\ge M/2]\).
Since \(4M\mid e\), Lucas's theorem selects the bit of \(t^2\) of
weight \(2M\). Group the t values in triples
\[
                    u,\quad M-u,\quad M+u,\qquad 0<u<M/2 .
\]
The endpoints \(M/2,M\) have zero selected bit. In each triple exactly
two entries are prime to three. For even u all three squares agree
modulo \(4M\). For odd u the second and third squares toggle that bit
and agree with the first modulo M. The net parity of the selected
bit is therefore \([3\nmid u]\) for odd u. This gives
\[
       B_{2M+j}(e)=\sum_{\substack{0<u<M/2\\u\text{ odd},\ 3\nmid u}}
                        \binom{u^2}{j}.
\]
The entire block XOR is zero since odd squares cannot be \(M/2\bmod M\).

## How many products cancel

In either block the nonzero paired products are the upper half of a
Pascal transform of a square histogram modulo M. Put \(J=H/2\) and
write the histogram as a matrix with row the low residue modulo \(4H\)
and column the high digit \(z\in[0,J)\). The Pascal transform on
indices \(j\ge M/2\) uses precisely columns \(z\ge J/2\), with
invertible binary triangular transforms on the row and remaining
column bits. Thus a rank lower bound on this upper submatrix bounds
the number of nonzero paired products after the separate sums.

Use odd \(w=1\bmod4\) with \(w^2<4H\). Row \(w^2\) receives exactly
the coordinates \(t=\pm(w+2Hd)\), because the square congruence
modulo \(4H\) determines an odd root up to sign modulo \(2H\).
The high digit is \(z=wd\bmod J\). Encode a raw row as \(R_w(Z)\)
modulo \(Z^J-1\).

**Common range.** In the triple formula each \(0\le d<J\) supplies
the pair \(u=w+2Hd,\ H^2-u\). Its parity is
\(b_d=[w+2Hd\ne2\bmod3]\), since \(H^2=1\bmod3\). The sequence
has period three and two ones per period. Multiplication by
\(D_w=1+Z^w+Z^{2w}\) leaves only positions 0 and w. The result
\(N_w\) is nonzero since the cyclic sequence of length J cannot
satisfy that three-term recurrence everywhere unless it is zero.

Choose \(K=2^{\lfloor(r-1)/2\rfloor-2}\) and \(K<w<2K\). There are
\(K/4\) allowed rows. The product D of all their denominators has
degree at most \(K^2<J/2\). If a nonempty row combination vanishes
on the upper half, its polynomial R has degree below \(J/2\).
Then \(DR=\sum_w N_w D/D_w\) holds in the ordinary polynomial
ring, with the sum on the selected rows, since both degrees are
below J. The right side has degree below \(\deg D\), forcing it to
vanish. But a primitive \(3w\)-th root in the algebraic closure
annuls exactly \(D_w\) among these denominators, since no distinct
chosen w divides another. Its w-th power is a primitive cube root,
so \(N_w\) is nonzero there. This contradiction proves rank at least
\(K/4=2^{41524099}\).

The same common-cap argument works for the [random translation](grid_circle_offset.md)
when \(P\le e<3P/2\) with \(r=83048201,\ P=2^{332192806}\).
The rank bound there is \(2^{41524096}\). A square e requires adding
back the known \(v=0\) contribution. This is a statement about the
positions in that range, with no change to the sampling law.

**Clipped range.** Now \(R_w\) is the sum of \(Z^{wd}\) for
\(0<|w+2Hd|<\sqrt e,\ 3\nmid w+2Hd\). The d interval is contiguous
before the exclusion by three. Put \(\alpha=2\sqrt{k/Q}\). Multiplying
by \(D_w\) leaves a nonzero pair of boundary polynomials within
\(3w\) positions of the two centers \(\pm wJ\alpha\bmod J\).
Indeed each edge of the period-three sequence leaves at least one
of its two boundary coefficients.

Use \(K=2^{\lfloor(r-1-36)/3\rfloor}\) and \(1\le w\le K\) with
\(w=1\bmod4\). Distinct centers are well separated and each is far
from 0 and \(J/2\). To prove this take \(0<|a|\le2K\) and the nearest
half-integer c to \(a\alpha\). Since \(\alpha^2=k/2^{25}\) and
\(k\ne2s^2\), the nonzero difference of squares has magnitude at
least \(2^{-25}\), and \(|a\alpha+c|< 11K\). Hence
\[
                  J|a\alpha-c|>J/(2^{29}K)\ge128K^2 .
\]
If a nonempty combination of rows vanishes on the upper half, multiply
it by the product of all denominators, of degree at most \(2K^2\).
The resulting polynomial has no coefficient beyond \(J/2+2K^2\).
Yet each selected w has a boundary in the upper half separated from
the ends and every other boundary by the displayed margin. Its
nonzero boundary polynomial stays nonzero after multiplication by
the other denominators, with no wraparound or interference. This
proves rank at least \(K/4=2^{27682721}\).

## Controls

The replay compares the whole answer with direct Gaussian enumeration
and checks that FLINT primes pass. On 15 labels the two cutoffs gave
four prime hits and two extra odd counts. Eleven clipped blocks were
odd. At \(M=32,128,512\), the common block had 2, 10 and 26 paired
nonzero products, always with zero XOR. A single 512-bin table at
\(M=512\) recovered all 83 nonsquare-e controls at once, including
15 primes and one extra hit. Building the table took 0.022 CPU seconds.
Binary elimination checked the common upper rows for \(r=9,11,13,15\).

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_circle_fold.py
~~~
