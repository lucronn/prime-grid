# Fixing the high digits across an entire row

## Protocol · 2026-12-19

For the [single coefficient](quadratic_line_radius_strip_singular_port.md)
and [neighboring inputs](quadratic_line_radius_strip_singular_descent.md)
test whether the small gap fixes the high digits of
every transition in the [signed carry tensor](quadratic_line_radius_strip_singular_tensor.md).
Predict a common high word at one binary cut across
the row, and one fixed set of offsets even after
cutting each edge at a different bit. Count both
initialization and the remaining bit positions.

* Prove the common offsets for the true endpoints.
  At small odd heights 1 and 3, then fresh 5 and 7,
  compare the shortened paths including uncancelled
  multiplicities with full endpoint Lucas paths.
  Test every neighboring terminal order through
  the last admissible index. Compare the resulting
  parities with a separate series expansion on
  small degrees. Reject on any disagreement.
* Derive a bounded-error integer construction for
  the offsets. Check the error at every edge on a
  separate 4,095-step model using exact products.
  Count truncation guards, coefficient storage and
  the full-size binary columns by integer arithmetic.
  Use a low-priority local thread and no target powers.

After the small controls, test whether the imposed
power of three in the center lets different rows
share the final third of the diagonal links.
At fresh height 4,093 with a 1,365-step common
residue, use the first center as a reference for
three other centers spread across the prescribed
interval. Verify every shifted link and endpoint
against its own exact products. Require the two
predicted terminal constants.

## One high word for all neighboring queries

Let \(H=209590315,\ B=3^H,\ P=2^K>A\),
\(L=Pc\equiv A\bmod B,\ 0<c<B,\ M=(L-A)/B\).
For \(a=L-5,\ b_0=M+1,\ b=b_0+8j\) the target is
\[
     C_j=[X^a]\phi_B(X)^b,\qquad
     G=(A-B-5)/8,\qquad 0\le j\le J=\lfloor G/B\rfloor.
\]
In particular \(a-Bb=8(G-Bj)\). Use the
[signed digit transfer](quadratic_line_radius_strip_singular_reverse.md)
from bottom to top. Write its full edge orders as
\[
   q_i=v_i-3u_i,\qquad p_i=3v_i-u_i=3q_i+8u_i,
   \qquad u_i,v_i\ge0,\quad u_i\mathbin{\&}v_i=0.
\]
Here \(q_1=b,\ q_{i+1}=p_i,\ p_H=a\). Full paths
contribute one each modulo two. Their common gap
equation is
\[
           Bj+\sum_{r=1}^H3^{H-r}u_r=G .
\]

At the horizontal cut \(P\), all \(u_i<P/8\).
Moreover
\[
  3^{H-i+1}v_i =
  L-5 - 8\sum_{r>i}3^{H-r}u_r + 3^{H-i}u_i
                      \ \in\ (L-P,L+P).
\]
The lower bound follows from \(8G+5=A-B<P\).
Since \(3\nmid c\), no multiple of \(P3^{H-i+1}\)
is strictly inside this interval. Thus on every
complete path, including every \(j\),
\[
            \lfloor v_i/P\rfloor=t_i
                         =\lfloor c/3^{H-i+1}\rfloor .
\]
The only [carry word](quadratic_line_radius_strip_singular_tensor.md)
that needs a high completion has bottom label zero
since \(b<P,\ t_1=0\), internal labels
\(t_{i+1}-3t_i\) and final label \(1-(c\bmod3)\).
These are determined by the ternary digits of \(c\).
Conversely the high words just given complete every
low assignment with those carries. The disjoint
mask is automatic in the discarded bits.

## A diagonal cut with no unknown high word

The cutoff can be much shorter near the bottom.
Put \(w=36,\ \rho=1584962501/10^9>\log_2 3\),
\[
   k_i=w+4+\lfloor\rho i\rfloor,\quad Q_i=2^{k_i},
   \qquad r_i=Q_{i+1}/Q_i\in\{2,4\}.
\]
The [integer check](quadratic_line_radius_strip_singular_bridge.py)
certifies the slope using rational logarithm bounds.
Choose \(P=8Q_H\) from now on, so \(K=332192832\).
For the proof it suffices that \(G<2^w B\). Define
\[
   s_i=3^i j+\sum_{r\le i}3^{i-r}u_r,\quad s_0=j,
   \qquad G_i=\lfloor G/3^{H-i}\rfloor .
\]
Then \(s_i=3s_{i-1}+u_i\), \(s_H=G\), and
\[
 \begin{split}
  0\le u_i\le s_i\le G_i<2^w3^i<Q_i/8,\\
  v_i=3^{i-1}b_0+3s_i-s_{i-1},\qquad
  0\le v_i-3^{i-1}b_0\le3G_i .
 \end{split}
\]

For \(x_i=3^{i-1}b_0/Q_i\) take **any** integers
\(z_i\) with \(|z_i-x_i|\le .52\), and set
\(h_i=z_i-1\). The high quotient of \(v_i\) has
only two possibilities, \(h_i,h_i+1\), since
\[
    .48\le v_i/Q_i-h_i<1.52+3/8<2 .
\]
Absorb this choice into one extra local bit. With
\(\nu_i=v_i-h_i Q_i\) and \(\gamma_i=r_i h_{i+1}-3h_i\),
the exact shortened problem is
\[
 \begin{gathered}
 0\le u_i<Q_i,\qquad 0\le\nu_i<2Q_i,\qquad
                  u_i\mathbin{\&}\nu_i=0,\\
 q'_i=\nu_i-3u_i,\qquad p'_i=3\nu_i-u_i,\\
 q'_1=b_0-h_1Q_1+8j,\qquad
 p'_i-q'_{i+1}=\gamma_i Q_i,\qquad
 p'_H=a-3h_H Q_H .
 \end{gathered}
\]
All links are independent of \(j\). The forward map
above has an exact inverse. Add \(h_iQ_i\) to each
\(\nu_i\), recovering the prescribed bottom, all
interior equalities and the prescribed top. Positivity
follows inductively from \(q_1=b>0\), even if some
\(h_i\) are negative on small controls. Since
\(u_i<Q_i\), the disjoint mask uses only the common
low digits. This proves equality of integer path
counts before cancellations as well as parity.

As \(r_i x_{i+1}=3x_i\), the link differs from
\(3-r_i\) by at most \(.52(r_i+3)\).
Thus \(\gamma_i\in[-1,3]\) when \(r_i=2\), and
\(\gamma_i\in[-4,2]\) when \(r_i=4\). Three bits
per link suffice. Only the low few bits of the rounded
quotients are needed for the links.

### Constructing the offsets

One can form \(B\) by powering and precompute its
inverse modulo \(P\) by precision doubling. Per center
take \(M=(-AB^{-1}\bmod P)\) in the standard
nonnegative range. Because \(0<A<P\) and \(A\)
is a unit at three, this chooses exactly the
\(0<c<B\) above. There is no need to form \(L\).

The implementation retains four integer bits of
each \(z_i\), plus 12 fractional guard bits during
the calculation. On an interval \([l,r]\) carry an
approximation to \(2^{12}x_l\) modulo
\(2^{16+k_r-k_l}\). Start with a floor at the root.
Bisect the interval. For the left child just reduce
the modulus. For a right child starting at \(m\)
multiply the current word by \(3^{m-l}\), shift
right by \(k_m-k_l\), and reduce to the child width.
Changing a representative by a multiple of the
parent modulus only changes the shifted word by a
multiple of the child modulus. Round to the nearest
integer at leaves, taking the residue modulo 16.

There are at most 28 levels. Every truncation
contributes error below \(2^{-12}\) in unscaled
units. The product of subsequent scale factors
from edge \(i\) to \(j\) is
\(3^{j-i}Q_i/Q_j<2\), by the slope choice.
Including the root floor gives a pre-rounding error
less than \(58/4096\). Thus integers in the reported
residues exist within \(.5+58/4096<.515\) of
their exact values. Recover each link by the centered
residue of \(r_i h_{i+1}-3h_i\bmod16\).

## Both shortened endpoints are fixed

At the bottom \(2^{48}\mid M\) and \(k_i\le48\)
for the first five edges. The tiny added part
\(3^{i-1}/Q_i\) of \(x_i\) and the rounding bound
give \(z_i=3^{i-1}M/Q_i\). Consequently
\[
         q'_1=Q_1+1+8j,\qquad
         \gamma_i=3-r_i\quad(1\le i\le4).
\]
At the top \(k_H=332192829\) is odd, hence
\(P=1\bmod3\) and \(c=1\bmod3\).
The center interval implies
\[
 \theta=(A-B)/Q_H
   <(2^{38}+3^{13})2^{-39-3/20}<.451 .
\]
Here \(\rho H<k_H-39-3/20\), and raising the
second inequality to the twentieth power verifies
it over integers. Since \(x_H=(8c-\theta)/3\),
its fractional part is \((2-\theta)/3>.516\).
Even with the approximation error this rounds
up, giving \(h_H=(8c-2)/3\) and
\[
                        p'_H=2Q_H-5 .
\]
For the general small controls compute \(q'_1\)
modulo \(16Q_1\) and \(p'_H\) modulo \(8Q_H\),
using \(L=0\bmod8Q_H\). Their respective bounds
\((0,2Q_1)\) and \((0,6Q_H)\) give the exact values.

### Reuse across centers

Let \(d=69863447,\ i_0=H-d+1=139726869\).
Use the first center as a reference, denoted by
stars. Since \(A=A_*=1\bmod3^d\), one has
\(3^d\mid c-c_*\). For all \(i\ge i_0\),
\[
  x_i-x_i^* = m_i-\frac{A-A_*}{3^{H-i+1}Q_i},
 \qquad
  m_i=\frac{P}{Q_i}\frac{c-c_*}{3^{H-i+1}}\in\mathbb Z .
\]
The fractional change has magnitude below
\(3^{12}/2^{39}<10^{-6}\) since
\(|A-A_*|<3^{H+13}\) and \(Q_i>2^{39}3^i\).
Choose \(z_i=z_i^*+m_i\) on this suffix. This
preserves the required .52 accuracy. The changes
cancel in the links because \(r_i m_{i+1}=3m_i\),
and at the top because \(3m_H Q_H=L-L_*\).
At the join \(m_{i_0}=0\bmod16\), so the stored
reference residue suffices.

Thus the **last 69,863,446 links** and the upper
endpoint are common to every center in the draw.
Only the first \(H-d\) rounded quotients need
recalculation after the reference. Their root
window uses \(b_0\bmod2^{221461890}\), so the
modular product for later centers may also use
that reduced precision. Including the first four
fixed links leaves 139,726,864 center-specific
three-bit links. One row needs 78,596,368 packed
bytes for all links. Sharing the common links,
50 rows take 2,646,077,494 bytes when packed together.

There is a limit to reuse of the entire word. A
telescoping sum gives
\[
 A-B-5=(2Q_H-5)-B(Q_1+1)
              +\sum_{i=1}^{H-1}3^{H-i}\gamma_i Q_i .
\]
Distinct centers necessarily have different link words.
The common suffix defines one fixed linear functional
of its lower input. At the join \(k_{i_0}=221461887\).
Even restricting \(0\le q'_{i_0}<2Q_{i_0}\) to the
correct class modulo eight gives \(2^{221461885}\)
slots in a dense interface table. This is a cost of
that particular representation. The usable subset
and possible implicit evaluation require further work.

## Cost and reproduction

The full reference preparation uses \(H-1\) window
products, with at most **12,654,843,088** summed bits
in the moving input windows. Indeed the sum of all
width differences on each level is at most \(k_H-k_1\).
Add 16 bits per internal node. The corresponding
cap for each subsequent center is 8,436,561,532 bits.
These are operand counts. Charge the modular products,
power preparation, multiplication workspace, output
and iteration overhead separately. Caching the powers
of three needs at most two lengths per subdivision
level. With a quasilinear integer multiplier the
window recursion is quasilinear in height up to
logarithmic factors, with no production benchmark.

The shortened network still contains
\(\sum_i(k_i+1)=34{,}812{,}204{,}386{,}966{,}430\)
local word-bit positions, computed by integer floor
summation. The link preparation leaves their parity
contraction unresolved. The
[annual calculation](quadratic_line_radius_strip_singular_descent.md)
requires 50 scalars and one additional vector for
localization within 16,144,112–17,158,332 seconds
after the decoder and other allowances including
90.23–101.97 T4-days for deterministic proof and
replay. There is no measured end-to-end saving.

Run `/usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_bridge.py`.
The direct controls propagated unshifted Lucas
paths upward for each \(j\). The diagonal version
worked downward from the fixed top, using
\(s_{i-1}=(s_i-u_i)/3\) and all links in one
calculation for all \(j\). Controls used
\(A=64\bmod72\) with small gaps. All neighboring
queries on each center were included. These check
the coefficient identities without modeling
primality or the production wheel.

| Heights | Centers | Queries | Integer paths | Odd answers | Separate series checks |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1, 3 | 8 | 40 | 16 | 12 | 40 |
| 5, 7 | 8 | 20 | 41,696 | 18 | 11 |

Every integer multiplicity matched. Independent
normalized series powers agreed at all degrees
tested through 1024. A 4,095-edge model checked
every rounded quotient, link and endpoint against
full products. The maximum error was below .500132.
At fresh height 4,093, four centers with a common
\(3^{1365}\) residue reused the last 1,364 links.
All exact product checks and both endpoint formulas
passed, with maximum error below .501460.

The final M4 run used 1.46 CPU seconds, 1.64 wall
seconds and 26,509,312 bytes peak RSS. All three
runs used 3.34 CPU seconds and 3.62 summed wall
seconds, with the same peak. No target powers,
GPU, cloud, training or primality tests. The next
test is to compute the shared upper functional
on a succinct description of the lower input,
charging the cost of building both descriptions.

