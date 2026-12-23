# A physical eleven-field square and carry

## Protocol before compiling · December 21, 2026

The [smaller screen](gfn_aligned_octet_screen.md#fresh-panel-results)
passed four timing panels on the M4 and its fields admit
the [fixed shift](gfn_aligned_octet_shift.md). Check a
connected physical transition at the largest surviving
radix of that grid, with the tightest available guard.
Use the actual 18-level vector and named-column host replay
under Clang UBSan, then the generated forward carry for
both multipliers on the same single computed square.

Set every initial digit to \(25S+1\), \(B=512S\).
The extra one prevents five zero field planes.
Predict a maximum input coefficient above .45Q but
inside .495Q. Compare every inverse word against a
closed-form signed integer progression, every floor
against its allowed interval and every output residue
and digit bound against an independent two-term formula.
Use uniform midpoint draws and input signs from
std::mt19937(2026122195). Check the two-halo blocks,
negative wrap, previous source and normalization. Require
both multipliers to reject omissions and all 11 fields
to detect the incorrect scale. Check the formulas
independently in smaller rings before the physical pass.
Use a single CPU thread and one reused transform buffer.

## A two-term integer oracle

Write \(D=(S-1)/512\), integral since every field is
one modulo 512. With negacyclic shift J, the convolution
of two constant digits z at index i has \(i+1\) positive
and \(n-1-i\) negative terms. Thus
\(c_i=(2i+2-n)z^2\). For multiplier a put
\[
 u_i=a(2i+2-n),\qquad (Ju)_i=u_i-2a,\qquad
 g_i=625(Ju)_i,\qquad z=25S+1.
\]
The second equality includes position zero.
The unrounded quotient through the predecessor is
\[
 \frac{ac_i}{B}+\frac{a(Jc)_i}{B^2}
 =625u_iD+\frac{675u_i}{512}+\frac{g_i}{2^{18}}
 +\frac{u_i}{512S}+\frac{(Ju)_i(50S+1)}{2^{18}S^2}.
\]
After multiplying by \(2^{18}\) the last two terms
combined have magnitude below one, since
\(|u_i|\le3n\) and \(S>2^{149}\). The [carry bound](gfn_aligned_octet_carry.md#lift-and-rounding-certificate)
contributes strictly below 16 in these units.

Represent the actual integer quotient by
\(Z_i=625u_iD+w_i\). Recover w by subtracting the main
term from the unscaled first field and centering. The
expected \(|w_i|<2^{24}\) is smaller than half any of
these fields. With midpoint word b, require
\[
 -17<675\cdot512u_i+g_i+4b_i-2^{18}w_i<2^{18}+17.
\]
Check all eleven residues of this Z, restoring each
suppressed diagonal independently. For
\(v_i=675u_i-512w_i\), the emitted digit is exactly
\[
 d_i=ac_i-BZ_i+(JZ)_i
     =(512v_i+g_i)D+v_i+u_i+(Jw)_i .
\]
The second coefficient has magnitude below \(2^{40}\)
on every checked word. Compare the first with
\(\pm2^{18}\) and the second at equality with
\(\pm512\) to check \(|d_i|\le B=2^{18}D+512\).
The signed wrap makes \(d\) represent the required
modular square under evaluation at B. Short rings of
length 4, 16 and 32, both multipliers and three draws
matched exact convolution, rational division, digit
evaluation and big-integer modular squaring.

## Physical result

The [replay](gfn_aligned_octet_connected.py) rebuilt the
[32-bit survivors](gfn_aligned_octet_quota.md#proof-and-survivor-checks)
and used position (2660,1809) at
\(S=1136119556520794264209259743558914178603810817\).
The peak \(|c_i|/Q\) was .4564959253385. Initialize
the planes at \(zR^{-2}\bmod q\) with \(R=2^{32}\).
Every one of 23,068,672 signed inverse words agreed
with \(c_i(n/8)R^{-5}\) in its field. A fourfold
normalization error changed 23,068,661 residues. The
other eleven are the zero coefficient at \(i=n/2-1\).

The two multipliers each passed 2,097,152 digit checks
and 23,068,672 emitted residues at scale \(R^{-2}\).
The observed quotient differed from the floor omitting
the last two tiny terms and fixed-point errors in 10
and 23 positions respectively. Every difference was
within the accepted interval. Each multiplier detected
12,633,204 nonzero omitted diagonal contributions,
including halo repetitions. Reversing the incoming
sign at position zero changed all eleven residues.

The host used the actual generated field transforms,
lifts, quotients and emissions. Scratch planes of stride
two distinguish position zero from ordinary positions.
The host executes the two-halo dependencies sequentially.
The [vector exchange tags](gfn_aligned_octet_carry.md#independent-arithmetic-and-generated-code)
were checked separately. This is one physical square
with two carry choices. Sustained device execution,
rotating draw tables, checkpoint recovery and a full
candidate proof remain unmeasured on these fields.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_aligned_octet_connected.py
~~~

The single-thread M4 run used 3.93 CPU / 4.42 wall
seconds, peak RSS 169,672,704 bytes, with no accelerator
or cloud spend. No new timing credit or prime label.
