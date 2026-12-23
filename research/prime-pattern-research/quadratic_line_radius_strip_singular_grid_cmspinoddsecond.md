# Independent check of joint row three

## Protocol · 2026-12-19

Compute row three of [the simultaneous action](quadratic_line_radius_strip_singular_grid_cmspinoddprobe.md)
by pairing \(2A^2+b^2\) with \(5(2C^2+d^2)\) at twice the
norm. Use exact integer signs and quaternion products, orienting
from the image of the first root. Compute the two projections
separately, preserving the common quaternion. Check that the
count of sign pairs equals \(p+1\) and every image lies on its
prescribed local shell. Compare all 3,808 bits at each of
\(p=3,11,13,19,23,29,31\) with ternary lattice neighbors, then
at \(p=1048589\) with the [sector implementation](quadratic_line_radius_strip_singular_grid_cmspinoddactual.md).
Reject on any discrepancy. Use a temporary C binary on one
low-priority M4 core, without storing a prime-neighbor list.

## Independent arithmetic

The [streaming replay](quadratic_line_radius_strip_singular_grid_cmspinoddsecond.c)
bins nonnegative \(C,d\) by \(2C^2+d^2\) and matches each
nonnegative \(A,b\) with bin \((2p-2A^2-b^2)/5\) when integral.
The norm forces \(b=d\bmod2\). Fix the first nonzero entry in
the order \(A,b,C,d\) positive and vary every other nonzero
sign independently. This selects one representative per global
sign pair. The procedure visits the individual norm solutions,
using linear work in the prime and under 5.1 MB of pair tables.

For \(r=2A+bi+2Cj+dij\) multiply out \(r v\bar r\) in the
quaternion algebra, with \(v=5wi+2zj+xij\). Denote the three
imaginary coefficients by \(I,J,K\). On the first lattice root
the two physical coordinates \(K/4,J/8\) must agree modulo
four for the normalized action. If they differ, negate the
\(i,ij\) components of the actual input before multiplication.
This chooses the root stabilizer element directly from its
action. Recover local \(x,z,w\) by dividing \(K,J,I\) by
\(4p,8p,20p\) respectively. Invert the lattice basis, quotient
by sign at each prime, and toggle one output bit for this pair
of images. The row uses zero-based local slots zero and three.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -c 'from pathlib import Path
from subprocess import check_call, check_output
from tempfile import TemporaryDirectory
from quadratic_line_radius_strip_singular_grid_cmspinoddactual import direct_positions, joint_row
with TemporaryDirectory() as work:
    binary = Path(work)/"second"
    check_call(["clang", "-std=c11", "-O3", "-Wall", "-Wextra", "-o", binary, "quadratic_line_radius_strip_singular_grid_cmspinoddsecond.c"])
    for p in (3,11,13,19,23,29,31,1048589):
        value = int(check_output([binary, str(p)]),16)
        if p == 1048589:
            expected = joint_row(ordinal=3)
        else:
            expected = 0
            for u,v in zip(direct_positions(7,0,p),direct_positions(17,3,p),strict=True):
                expected ^= 1 << (136*u+v)
        assert expected == value
        print(p, value.bit_count())
    print(hex(value))'
~~~

The direct product and ternary constructions agreed in all
26,656 small comparisons. The small row weights in increasing
prime order were 4, 12, 14, 20, 24, 26, 30. At \(p=1048589\)
the direct replay counted 1,048,590 sign pairs. All 3,808
bits matched the grouped sector calculation, with 1,874 ones.
The two large calculations share the quaternion parametrization
and use different norm pairings, orientation calculations and
local coordinate arithmetic. The complete check including
both temporary clang builds took **.42 M4 CPU seconds**,
.63 wall, peak RSS 54,034,432 bytes.
