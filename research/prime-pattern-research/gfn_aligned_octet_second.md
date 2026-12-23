# A dense second square from the emitted digits

## Protocol before running · December 21, 2026

Use the [same boundary radix](gfn_aligned_octet_connected.md#physical-result)
at (2660,1809), its physical eleven transforms and initial
digits \(25S+1\). Carry with multiplier three. Pass its
actual signed output words directly into a second set of
eleven transforms, then carry with multiplier one. Use
the first experiment's mt19937(2026122195) stream for
input signs and initial midpoint draws, then take the
next \(2^{21}\) draws for the second carry. This deliberately
changes the draws to test the interface. A production
schedule may reuse a draw table for more than one square.

Reject on a single disagreement in the physical inverse
words, guard, floor interval, quotient residues, emitted
residues or digit bounds. Obtain an exact independent
oracle on every coordinate by reducing the dense square
to one much smaller coefficient convolution plus two
linear recurrences. Require direct, signed integer dot
products of the actual first digits to agree at 0, 1,
253, \(n/2-1\), \(3n/4+17\) and \(n-1\). The adjacent
sites check both wrap and the former block edge. Require
the wrong inverse scale and a reversed incoming wrap
to be observable in every field, and detect stale draws.
Use Clang UBSan and one host thread. No device timing
or change in the estimated probability is inferred.

## One auxiliary convolution suffices

Let \(J\) denote multiplication by X in
\(\mathbb Z[X]/(X^n+1)\), so shifts across zero change
sign. Products of vectors below are negacyclic. Use the
[split-digit formula](gfn_aligned_octet_connected.md#a-two-term-integer-oracle)
for the first carry with \(u_i=3(2i+2-n)\),
\(D=(S-1)/512\), \(B=512S\) and \(m=2^{18}\).
The integer quotient is \(625u_iD+w_i\). Write
\[
 v=675u-512w,\quad H=512v+625Ju,\quad L=v+u+Jw,
 \qquad d=DH+L .
\]
The physical inputs for the next square are the first
carry's emitted words, checked directly against d in
all eleven fields. They need no reconstruction between
transforms. In the independent calculation eliminate w
from L to get
\[
 mL=512H-JH+W,\qquad W=(512+25J)^2u,\qquad
 md=(B-J)H+W .
\]
The driver checks that identity, \(|H_i|\le 2^{18}\),
\(|L_i|<2^{24}\) and \(|d_i|\le B\) at every site.
Consequently, with \(P=H^2\), \(Y=HW\) and \(V=W^2\),
\[
 m^2 d^2 = B^2P+2B(Y-JP)+V-2JY+J^2P .
\]
Check exact divisibility by \(2^{36}\) before recovering
each coefficient.

For P use the single auxiliary prime
\(p=29\cdot2^{57}+1=4179340454199820289\).
The driver checks primality and
\(\psi^n=-1\bmod p\) for \(\psi=3^{(p-1)/(2n)}\).
The latter is also a Proth certificate for p.
Twist H by \(\psi^i\), apply a radix-two transform
with root \(\psi^2\), square the bit-reversed output,
invert, divide by n and remove the twist. Use separate
64-bit Montgomery products and one table of n powers.
The negative inverse of p modulo \(2^{64}\) is
\(p-2\), as \((p-1)^2\) is divisible by \(2^{64}\).
The unshifted multiply and correction sum is below
\(p^2+p2^{64}<2^{127}\). Every signed coefficient of P
is determined uniquely, since
\(n\max|H_i|^2\le 2^{57}<p/2\).

The other products cost two second-order recurrences.
In this ring \((1-J)u\) is the constant vector six,
hence \((1-J)^2u=12e_0\). Put \(F=512+25J\). Then
\[
 (1-J)^2Y=12F^2H,\qquad (1-J)^2V=12F^2W .
\]
Seed both by signed dot products at \(n-3,n-2\),
advance to \(n-1\), negate both lagged samples at
zero and continue forward through \(n-1\). The seed
dots also check P. Since \(|W_i|\le 537^2\cdot3n<2^{41}\),
we have \(|Y_i|<2^{80}\), \(|V_i|<2^{103}\).
Signed 128-bit integers suffice for the recurrences
and six further direct samples of
\(D^2 H^2+2DHL+L^2\) computed without W or the
auxiliary transform. GMP handles the final large
integers and floor comparisons. This reduction uses
the constant initial digits. An arbitrary checkpoint
can lack the recurrence for W.

## Physical result

The [driver](gfn_aligned_octet_second.py) rebuilt the
same radix and first square. It retained the incoming
slope and previous quotient before updating a digit in
place, including the two initial tail reads. The new
inverse check covered all 23,068,672 signed words at
scale \((n/8)R^{-5}\), \(R=2^{32}\). All 2,097,152
coefficients passed the guard, with peak
\(|c_i|/Q=0.17138113707192434\). All six independent
dot samples matched.

For the second multiplier one, take the floor of
\((Bc_i+(Jc)_i)/B^2+b_i/65536\) exactly, with
midpoint word \(b_i\). Read the first field to select
an adjustment of at most one in either direction.
Require the argument minus the adjusted integer to
lie strictly between \(-4/65536\) and \(1+4/65536\),
as in the [rounding bound](gfn_aligned_octet_carry.md#lift-and-rounding-certificate).
Restore each suppressed diagonal and check all eleven
quotient residues against that integer. Compare
\(c_i-BZ_i+(JZ)_i\) directly with the signed emissions
after undoing their \(R^{-2}\) scale. Check the
absolute bound B and repeat the tail quotient at
the end of the scan. All positions passed, including
23,068,672 quotient and 23,068,672 output residues.

A fourfold inverse scaling error changed every second
inverse residue. Reusing the first draws instead of
the new draws changed the quotient in 699,906 positions.
Reversing the incoming quotient sign at zero changed
all eleven output residues. These are host arithmetic
checks. The test bypasses cooperative launch scheduling
and uses explicit consecutive midpoint tables.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_aligned_octet_second.py
~~~

The single-thread M4 run with Clang UBSan used 9.60
CPU / 11.39 wall seconds, peak RSS 200,572,928 bytes.
A setup probe added 1.12 CPU / 1.29 wall seconds.
No GPU or cloud resources. There is no prime label or
measured search acceleration. The next check should
replay the same chain across a checkpoint conversion
and the cooperative exchange, comparing exact digits
or a verified equivalent representation at each boundary.
