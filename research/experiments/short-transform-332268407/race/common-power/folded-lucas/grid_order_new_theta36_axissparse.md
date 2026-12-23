# Sparse prefix sweep for a long stride

One sweep recovers every parity on a [binary prefix line](grid_order_new_theta36_axisprefix.md).
For a line of width \(1\le w\le d\) the storage is
\(O(w\log(w+1)+\log d)\) bits, assuming linear-space integer arithmetic.
The reduced implementation visited 323,379 x coordinates with just seven
live y descriptors on an eight-slot line of stride 5,228,714,251.
Both the order proof and FLINT confirmed **564,701,139,109**.
Sequential testing reached that same prime about 94 times faster.

At the prize scale the first full line still requires more than
\(2^{166096415}\) x visits. The improvement concerns memory and reuse
of prefix answers. The time requirement rules out this search.

[Native sweep](grid_order_new_theta36_axissparse.cpp) ·
[Checks and timings](grid_order_new_theta36_axissparse.py)

## Exact matching on short residue intervals

Use \(0\le c<d\) and labels \(n_k=24(c+kd)+13\) for \(0\le k<w\).
By the [coefficient identity](grid_order_new_theta36_line.md#which-coefficient-to-read)
the mark at k is the parity of the number of solutions
\[
 a=(x^2-1)/24,\qquad b=(y^2-1)/2,\qquad a+b=c+kd
\]
for positive x coprime to six and positive odd y. Write
\(a=id+r,\ b=jd+s\), both residues in \([0,d)\). If \(r\le c\) use
\(e=0\), otherwise \(e=1\). Then \(s=c+ed-r\) and \(k=i+j+e\).

Split each of the two r ranges into intervals \([L,U]\) of at most
\(H=\lfloor\sqrt{dw}\rfloor\) residues. Omit the carry-one range when
\(w=1\). The complementary interval is
\([P,Q]=[c+ed-U,c+ed-L]\).

* For each \(1\le j<w-e\), enumerate y with
  \(jd+P\le b\le jd+Q\). Each event stores j, its zero-based ordinal
  within that band and a bin number
  \(\lfloor(s-P)/(\lfloor(Q-P)/w\rfloor+1)\rfloor<w\).
  The first y is the smallest odd integer strictly greater than
  \(\lfloor\sqrt{2(jd+P)}\rfloor\). Add twice the ordinal to recover y
  and compute the exact s. Sort by bin then by this exact s.
* For each \(0\le i<w-e\), stream x with \(id+L\le a\le id+U\).
  For its partner residue s, handle \(j=0\) separately. Toggle the mark
  at \(i+e\) if \(2s+1\) is a square. This handles the potentially very
  dense initial y band in constant auxiliary space.
* Binary search the sorted events for s. Verify all ties using the exact
  key. For each match toggle the mark at \(i+j+e\) if it lies below w.
  Discard the events before advancing to the next interval.

Each valid pair enters exactly once since its r fixes the interval
and carry. The cumulative XOR of these marks, beginning with zero,
answers all prefix queries including empty prefixes. A mark can come
from \(p m^2\) with prime p and even \(v_p(m)\), so the selected label
must still pass the proof.

## Bounds

For \(j>0\), advancing y by two increases b by \(2y+2>2\sqrt{2jd}\).
A band contributes at most \(1+\sqrt{w/(8j)}\) events. Summing over
j gives fewer than \(2w\) live events. Each field of a descriptor fits
in \(O(\log(w+1))\) bits. The sort can operate in place, with only a
constant number of full-size keys live during comparisons. At
\(w=19{,}350{,}000\), budgeting two 12-byte descriptors per slot and
one byte per prefix would use 483,750,001 bytes, plus the arithmetic
workspace and bookkeeping. This extrapolates the storage layout. The
native code itself accepts \(w<2^{25}\) and \(dw\le2^{54}\).

There are at most \(d/H+2\) intervals, each with \(O(w)\) band starts.
The total number of x and y coordinates enumerated is \(O(\sqrt{dw})\).
Counting integer roots, arithmetic and comparisons as individual
operations gives \(O(\sqrt{dw}\log(w+1)+C)\), where C counts equal-key
pairs including those past the last slot.

For \(\gcd(n_0,24d)=1\), the same time bound holds without the C term.
Every match represents some \(n_k\) with \(0\le k<2w\), hence
\(n_k<48dw\). The number of positive representations is at most
\(\tau(n_k)\) by the same coefficient identity. In counting divisor
pairs, each smaller divisor \(m\le\sqrt{48dw}\) is coprime to \(24d\)
and selects at most \(1+2w/m\) positions. Thus
\[
 C\le 2\sum_{m\le\sqrt{48dw}} (1+2w/m)
   =O(\sqrt{dw}+w\log(2dw))
   =O(\sqrt{dw}\log(w+1)).
\]
The last estimate uses \(\log(d/w)=O(\sqrt{d/w})\). The finite sweep
also works on lines with common divisors.

At \(d\ge2^{332192810}/12\) and full width 19,350,000 the x loop
alone sees every allowed x through
\(\lfloor\sqrt{24(w-1)d}\rfloor\), since all bands \(i<w-1\)
are covered. Every six consecutive integers supply two such x. Even
the count of loop iterations exceeds the prize budget by an
exponential factor before charging for large-integer arithmetic.

## Independent replay

The small check compared 143,183 nonempty prefix bits across 6,431
groups with both formal coefficients and prime-times-square marks.
Three more groups at \(d=2^{54}, w=1\) checked a prime, an excluded
prime cube and an included prime times a square. The four larger
groups added 5,640 prefix bits, each reconstructed independently by
enumerating prime and square multiples. All 148,826 comparisons passed.

For these groups \(c=(q-1)/2+qA,\ d=qB\). Each q is prime,
\(n_k\equiv1\bmod q\) and \(n_k<q^3\). The proof used base two. The
dense reader checked all queried cuts within its stride range.

| q | B | A | w | Intervals | Peak events | Primes | Marks | Reads | Certified label |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 131071 | 7 | 3 | 4096 | 16 | 2904 | 579 | 631 | 13 | 21,304,280,341 |
| 131071 | 251 | 137 | 1024 | 181 | 738 | 121 | 134 | 1 | Even parity |
| 524287 | 127 | 91 | 512 | 361 | 380 | 54 | 61 | 10 | 458,186,992,189 |
| 524287 | 9973 | 4986 | 8 | 25566 | 7 | 1 | 1 | 4 | 564,701,139,109 |

Single-thread median CPU milliseconds include the search and any
final proof. Repetitions were five for the sparse reader, three for
the dense reader and 21 for the sequential walk. On the second row
the parity searches ended after the group read, even though the
group contained 121 primes.

| w | Sparse | Dense | Direct | Direct attempts |
|---:|---:|---:|---:|---:|
| 4096 | 7.393 | 1.105 | 0.350 | 34 |
| 1024 | 20.511 | 0.539 | 0.014 | 1 |
| 512 | 18.447 | 4.381 | 0.026 | 2 |
| 8 | 8.811 | Outside dense range | 0.094 | 5 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_axissparse.py
~~~
