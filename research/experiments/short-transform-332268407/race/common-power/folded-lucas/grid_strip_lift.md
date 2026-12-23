# Two periodic strips through 16,777,215

The [original family](grid_translate_family.md) has 126,541,688
labels. Extending trial division from 65,535 to \(2^{24}-1\) and
including the [paired factors](grid_sphere_mirror.tsv) leaves
**15,797,851** possible primes. The two unknown parity sums still
involve **16,902,373** labels. Compared with the prior counts including
paired factors, this removes 7,886,665 candidates (33.2988%) and
8,438,792 parity terms (33.3007%).

[Viewer test and plot](grid_strip_alignment.md) · [Full replay](grid_strip_lift.py) · [Native progressions](grid_strip_lift.cpp)

[Projected cost of deeper screening](grid_strip_limit.md) ·
[Subsequent grid factors and updated counts](grid_cube_cross.md)

## Two strips for each split prime

Write \(R=166096393,\ B=27,\ E=2R+2B+1,\ J=189812531\).
For \(n_j=2^E-(1+2^Rj)^2,\ |j|\le J,\ j=3,5,9,11\bmod12\),
an odd prime factor \(p\) must have \(p=\pm1\bmod8\). The two
roots in the label coordinate are
\[
                j=-2^{-R}\pm2^B\sqrt2\pmod p .
\]
Inside a progression \(j=f+12i\) each root selects one strip
of indices \(i=(j-f)/12\bmod p\). A single pair of roots for \(p\)
covers all four progressions.

There are 535,502 split primes in the added range. For each, lift a
root \(a\) of two to \(a+pc\) by
\(c=-(a^2-2)/p\cdot(2a)^{-1}\bmod p\).
Compute both signed label roots modulo \(p^2\), centering them in
\((-p^2/2,p^2/2)\). Since \(p^2>2J\), each root can give at most one
label of valuation at least two. Exactly 159 such strikes occurred.
Direct modular evaluation of the original expression showed all had
valuation two.

A label with a prime of odd valuation up to this cutoff has zero
representation parity by the [class-order bound](grid_sphere_order.md).
An even valuation makes a label composite but leaves its parity
open unless some other factor forces zero. The columns below record
trial survivors, unresolved known composites, and forced zeroes,
respectively. Before applying the paired factors the transitions are

| Status through 65,535 | Trial | Square part | Zero |
|---|---:|---:|---:|
| Trial | 15,797,974 | 21 | 7,886,710 |
| Square part | 0 | 1,104,512 | 552,152 |
| Zero | 0 | 0 | 101,200,319 |

Of 204 [paired-factor exclusions](grid_sphere_mirror.md), 66 previous
trial survivors and 4 previous square cases now have another odd
factor. The remaining 123 trial and 11 square labels still require
their paired-factor exclusion. Applying all the exclusions gives

| \(j\bmod12\) | Trial | Square part | Zero |
|---|---:|---:|---:|
| 3 | 3,947,767 | 276,676 | 27,410,979 |
| 5 | 3,951,543 | 275,674 | 27,408,205 |
| 9 | 3,948,109 | 276,116 | 27,411,197 |
| 11 | 3,950,432 | 276,056 | 27,408,934 |
| **Total** | **15,797,851** | **1,104,522** | **109,639,315** |

The first probe \(j=1\bmod4\) has 7,899,652 trial survivors and
551,790 unresolved square cases. The second \(j=3\bmod4\) has
7,898,199 and 552,732. A complete pass of individual primality
tests would shrink by a factor of 1.4992 at this
cutoff. Neither probe's parity follows from these counts.

## Verification

The replay recovers both previous unresolved-mask digests, before
and after paired factors. It tests each recorded paired factor for
primality and valuation one. Python and C++ prime sieves agree on
the full list of additional split primes. Each lifted root satisfies
the original equation modulo \(p^2\). A second calculation takes a
square root of \(2^E\) directly modulo \(p\), multiplies the shifted
root by \(2^{-R}\) using Fermat's theorem, then steps by \(p\)
until reaching the required class modulo twelve. It counts distinct
prime divisors and subtracts those with even valuations. The first
method marks the signed square roots separately and flags all other
strikes as odd. Both classifications agree at every label.

The SHA-256 digests below cover the trial mask and unresolved mask
respectively. Pack increasing labels separately in classes 3, 5,
9, 11, little-endian within bytes and padded with zeroes per class.
The first run took 3.635 CPU seconds excluding compilation, using one
low-priority thread. The program streams the masks through the hashes.

~~~text
353a2dca6aeff02af3241bda73a210949d94f93a073ef32510b4c42f1cf18d70
233e916708d725a0181329204a8a755b790939401efaa1a9d1c6deda3b244c75
~~~

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --no-project --offline --python 3.12 --with python-flint==0.9.0 --with numpy==2.5.5 python -B -u grid_strip_lift.py
~~~
