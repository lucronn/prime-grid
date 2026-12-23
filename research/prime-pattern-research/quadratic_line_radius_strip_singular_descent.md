# Locating the marked parameter from one polar vector

## Protocol · 2026-12-19

On the new [one-coefficient family](quadratic_line_radius_strip_singular_port.md),
assume the full vector \(C_0,\ldots,C_J\) is available on
the first odd row only. Test whether one adaptive path
of normalized sibling ratios can decode a mark, including
on multiple-mark rows. Avoid recomputing any interior
ternary section during decoding. Predict one shrinking
truncated product for the ratio and one shrinking
correlation per level, with no general series inversion,
and a sparse first split.

* Compare the sibling ratio, both choices of branch
  and every dual functional with direct Euler weights
  through dyadic width 16. Test every odd input of
  widths 2, 4 and 8 including variable terminal slack.
  Require the same marked position as direct signed
  bisection. Challenge precision using arbitrary
  vector tails. Test fresh widths 32 and 64 on
  independently generated arbitrary vectors with
  seed 20261219. Include direct small ternary rows
  and charge all initialization, readout and the
  cost threshold for producing the input vector.
  Reject on any mismatch. No large powers or searches.

## One odd row is enough for decoding

Let \(n=2^{18}, B=3^{209590315}\) and \(2^{48}\mid A\)
as in the [complete construction](quadratic_line_radius_strip_singular_port.md).
With \(L,M\) as there and \(Z=\phi_B(X)\), put
\[
 J=\left\lfloor (A-B-5)/(8B)\right\rfloor,\qquad
 C_j=[X^{L-5}]Z^{M+1+8j},\qquad 0\le j\le J .
\]
Thus \(T_{n-1}\le J<T_n\), \(T_i=i(i+1)/2\).
The scalar answer is \(C_0\). On the **first** odd
answer obtain \(C\) on just that center. This is
a separate cost even if the scalar was computed
previously. No further interior transfers are
required for localization.

For a series \(f\), let \(\langle C,f\rangle\) denote
the binary dot product through \(J\). For each signed
class \(r\bmod m\) of odd parameters up to negation,
its marked parity is exactly \(\langle C,R_{r,m}\rangle\)
by the [weight formula](quadratic_line_radius_strip_singular_section.md).
The common conversion factor is one through \(J\)
by the imposed 48 bits. The root \(R_{1,4}=1\)
has odd parity. Split only the current odd class,
retaining its odd child. With any number of marks
exactly one child has odd parity. After 18 splits
each signed class has one position among
\(1,3,\ldots,2n-1\). A composite mark can still
give a false candidate and is charged below.

## Ratios without series divisions

At split \(l=1,\ldots,18\) put
\(D=2^{l-1},\ m=8D,\ 0<r<2D\) odd.
Here \(D\) is a local stride in the calculation.
Write
\[
 \begin{aligned}
 c&=R_{r,4D},&d&=R_{2D-r,4D},\\
 a&=R_{r,8D},&b&=R_{4D-r,8D}.
 \end{aligned}
\]
The two signed-class identities are \(a+b=c\)
and \(ab=X^{D^2}d^2\). For a normalized unit \(R\)
use the invariant
\[
             d/c=X^{e}R(X^D),\qquad e=D(D-r)/2.
\]
At the first step \(D=r=1,\ R=1\). The order \(e\)
is the difference of the leading triangular powers.
It can be negative.

Set \(Y=X^D,\ t=2D-r\). Then \(D^2+2e=Dt\),
so \(b/c\) is the positive-order solution of
\(Z_0+Z_0^2=Y^t R^2\). Write \(Z_0=Y^t U\), giving
\[
      U=R^2+Y^t U^2
        =\sum_{j\ge0}Y^{(2^j-1)t}R^{2^{j+1}} .
\]
All the powers on the right are binary dilations.
The total number of input positions read across
the dilations is linear in the precision, by the
geometric series.

Maintain \(R\) and \(I=R^{-1}\), starting with 1,1.
Form **one** product \(B_0=UI\). Then
\[
 \frac ba= X^{Dt} B_0(X^{2D}),\qquad
                     B_0^{-1}=I+Y^t B_0.
\]
Indeed \(U(1+Y^t U)=R^2\). If \(a\) is retained,
the next representative is \(r\) and the normalized
pair is \(B_0,B_0^{-1}\). If \(b\) is retained, use
\(4D-r\) and the reversed pair. In both cases the
next companion is exactly the sibling just discarded,
and the stride doubles. This proves the invariant.

## Shrinking the functional

Store \(p_j=\langle C,c X^{Dj}\rangle\) for
\(0\le j\le H=\lfloor J/D\rfloor\). Initially \(p=C\).
The high child's parity is the dot product of \(p\)
with \(Z_0\). Take \(\beta=Z_0\) for an odd high
child or \(1+Z_0\) otherwise. The next functional is
\[
 p'_j=\sum_{i\ge0}\beta_i p_{2j+i}
     =[Y^{H-2j}]\left(\sum_{i=0}^{H}p_iY^{H-i}\right)\beta(Y).
\]
Discard out-of-range terms. This is one truncated
product followed by selecting alternate bits. No
explicit series for the current class is needed.
The new \(p'_0\) is always one.

With \(h=\lfloor H/2\rfloor\), compute \(U\) through
\(\max(H-t,h)\). The parity and correlation use
\(U\) through \(H-t\), while the ratio product
uses it through \(h\). Only \(R,I\) through \(h\)
are needed as inputs. On the last split only
\(H-t\) is needed and both products are omitted.
At the first split \(R=I=1\) and
\(Z_0=\sum_{j\ge0}Y^{2^j}\), so use shifts and XORs.

## Arithmetic and annual budget

The [finite calculation](quadratic_line_radius_strip_singular_descent.py)
uses the largest possible
\(J=34359806586\), from \(T_{n-1}+\lfloor3^{13}/8\rfloor\).
The input vector occupies **4,294,975,824 bytes**.
The first correlation uses 36 possible shifts,
plus the identity term for a low child. The other
16 nonterminal splits require **32 truncated binary
polynomial products**. Their operand widths sum
to 51,538,923,463 bits, less than 1.5 input widths.
The largest individual width is 17,179,903,294 bits.
This is a sum of lengths, not an assumption that
multiplication takes linear time.

One concrete implementation budget splits each
operand into blocks of \(2^{29}\) bits (64 MiB).
For \(q\) blocks on a side, the low product needs
at most \(q(q+1)/2\) block products, accumulating
the low and high parts by XOR. This gives **1,026**
block products for the entire descent. Each full
block result is at most 128 MiB. Operand arrays may
be streamed from host storage. This arithmetic
count excludes buffers for the multiplier and
makes no assumption that all arrays fit together
on an accelerator.

As a sensitivity calculation allow one day for
the whole decoder. For example, at 60 seconds per
block pair, 24,840 seconds remain for data movement,
the initial shifts, dilations, dot products, selecting
coefficients and final readout. These are thresholds,
without a measured target-scale implementation.

Use the [previous half-odds budget](quadratic_line_radius_strip_singular_witness.md)
with 90.23–101.97 modeled T4-days for the deterministic
trace and independent replay, 75 days of reserve and
1 ms per planned visit. Keep the full 15,466,496
position allowance. The odd descent uses at most
\(n-1\) additional positions after 50 full rows,
so this allowance is conservative. The event of an
odd number of true primes has probability at least
\(g>.013775187305037\) by the same second-moment
bound. In the absence of false marks the first
odd row always returns a prime. The previous
randomness and composite-mark debits therefore
give at least **.500198216063** under Dirichlet
GRH if the exact inputs are supplied on time.

With \(S\) the cost of an ordinary scalar and \(V\)
the additional cost of the one whole vector,
a sufficient timing target after the extra day
is as follows. The vector charge includes generating
the coefficients, all intermediate work and
storage through delivery of the packed input.

| Product / square | Seconds for \(50S+V\) | Equal price if \(V=S\) | Scalar allowance if \(V=18S\) |
| ---: | ---: | ---: | ---: |
| 1 | 17,158,332 | 336,437 | 252,328 |
| 1.5 | 16,377,828 | 321,133 | 240,850 |
| 2 | 16,144,112 | 316,551 | 237,413 |

The first column of seconds uses 68 times the
previous rounded-down price minus 86,400. The
conditional arithmetic changes what must be acquired
on the winning row. It supplies neither an interior
evaluator nor a measured improvement to the
[direct estimate](quadratic_line_deep.md).

## Controls

Generate individual masks independently by
\(W_{i,j}=[q^{j-T_i}]H(q)^{-1-8j}\), where
\(H(q)=\sum q^{T_i}\) within the retained precision.
The triangular leading powers let the replay set
any desired pattern by back substitution, keeping
arbitrary other vector bits. Check each child parity
and the final choice directly from these masks.
Through width 16 also check each functional entry,
the ratio and inverse and the whole high child mask.

| Width | Prescribed odd vectors | Arbitrary odd vectors | Distinct final positions |
| ---: | ---: | ---: | ---: |
| 2 | 4 | 32 | 2 |
| 4 | 24 | 48 | 4 |
| 8 | 384 | 48 | 8 |
| 16 | 48 | 48 | 16 |
| 32 | 0 | 48 | 27 |
| 64 | 0 | 48 | 32 |

The seed was 20261219. Slack took the distinct
values \(0,n/2,n-1\) above \(T_{n-1}\).
Eight direct ternary rows at \(256\mid A\) with
30 label visits matched the full decoded masks.
All five odd rows returned a marked position.
No small-instance prime frequencies are used.

A separate prime-researcher computed the weights
by triangular elimination in \(R(F(q))H(q)=G(q)\)
through degree 120, for moduli 4 through 64.
With seed 1741, update the seed by multiplication
by 6364136223846793005 and addition of
1442695040888963407 modulo \(2^{121}\). Use its
low \(J+1\) bits with bit zero set. Five vectors
for every \(J=0,\ldots,120\) gave 605 inputs,
2,420 branch choices (1,426 low and 994 high)
and 32,940 correlation outputs, all matching.
That check included 434 splits with \(H<t\) at
partial depths. The independent V8 check took
46 ms elapsed.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_descent.py
~~~

The M4 replay took .50 CPU seconds and .53 elapsed
seconds, with 19,333,120 bytes peak RSS. It uses
small direct polynomial multiplication for controls
only. No target vector, cloud, GPU or training.

