# A continuation screen on the fixed smooth multipliers

Extending the [150-million wheel](grid_order_new_theta36_chunks.md)
through **158,000,000** proved **30,313 additional labels composite**
out of 10,914,022. This removes 0.27774% of the original full-size list.
**10,883,709 labels remain unresolved.** Two single-thread runs took
4.139 and 4.131 CPU seconds including wheel construction and checks.
[Replay](grid_order_new_theta36_chunkextend.py)

The [extension through 166 million](grid_order_new_theta36_annulus.md#effect-on-the-search)
ruled out 28,187 more candidates and left 10,855,522 unresolved.

| Cumulative cutoff | Strikes | Distinct removals | Unresolved | Two-residue mean |
|---:|---:|---:|---:|---:|
| 152,000,000 | 7,825 | 7,824 | 10,906,198 | 7,683.88 |
| 154,000,000 | 15,429 | 15,423 | 10,898,599 | 15,250.43 |
| 156,000,000 | 22,858 | 22,844 | 10,891,178 | 22,689.92 |
| 158,000,000 | 30,342 | 30,313 | 10,883,709 | 30,040.39 |

Use the original \(Q=3^{36539381}R\), with R the product of primes
congruent to one modulo three through \(Y=150000000\). The labels are
\(n_b=1+12Q^2b^2\) with \(1\le b\le Y\), b coprime to 30 and all its
prime factors at most 16,384. Of the 424,248 primes in the extension,
212,179 are one modulo three. Only those can divide a label.

For each such p, find a nontrivial cube root of unity \(\omega\bmod p\)
by raising successive bases to \((p-1)/3\). As \((2\omega+1)^2=-3\),
the two residue classes for a strike are
\[
 b\equiv\pm(2\omega+1)/(6Q)\pmod p.
\]
Exactly one representative in \([1,p)\) is odd. Since \(p>Y\), it is
the only possible multiplier. Test it against Y and the original
41,809-bit common multiple C. The first strike is \(b=63476353\)
at \(p=150000157\). Exactly 29 multipliers were hit twice.

An independent prime count and FLINT primality checks verified the
trial list. A second remainder tree reduced R and checked
\(1+4R^2\,3^{73078763}b^2=0\bmod p\) at **every** split prime's
odd root. For an independent membership check, take D to be the
squarefree product of primes from 7 through 16,384. A positive
\(b\le Y\) divides C precisely when it divides \(D^9\), since
\(7^9\le Y<7^{10}\). The two checks gave identical strike lists.

For count k, the reference mean is \(k(1-\prod_p(1-2/p))\) over
additional split primes. A closer model chooses an independent uniform
nonzero pair of opposite residues per p. Distinct allowed b have
distinct opposite pairs because they are odd and less than p. Then
single and joint survival are \(s=\prod_p(1-2/(p-1))\) and
\(t=\prod_p(1-4/(p-1))\). The mean removed is \(k(1-s)=30040.38945\)
and the standard deviation is \(\sqrt{ks+k(k-1)t-k^2s^2}=160.36\).
The observed count was 1.70 reference standard deviations above
the mean. This comparison concerns local divisibility only.

Both runs produced the following SHA-256 over ascending \((p,b)\)
records, each entry an unsigned little-endian 32-bit integer.

~~~text
caa1db86764b2d33d041fdc12108ac3d3825ae0f242485e881e6912609de8548
~~~

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_chunkextend.py
~~~
