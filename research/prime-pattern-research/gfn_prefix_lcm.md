# Exact orders across windows of the mixed power

## Protocol · December 21, 2026

The [fixed-prime comparison](gfn_transcript_order.md) preserves
the exact orders of several saved states by paying for the lcm
of their exponents in a subgroup index. A large index can exhaust
the character-sum estimate. The [digit calculation](gfn_prefix_digits.md)
bounds the gcd for the entering state alone. Test whether imposing
the full order data at every strict prefix in a 2,048-step window
can substantially increase the number of starting positions beyond
the individual exceptions. A stronger test asks whether short
integer divisions can certify all strict prefixes at once.

* Check every odd H from 3 through 16,385 at cutoff
  \(a=\lceil17\operatorname{bits}(H)/60\rceil\) and widths
  \(n=2,4,8\) steps. Use only windows entirely before the final
  bit. Reject the packing bound on any failed insertion, aggregate
  inequality or excess count. Retain examples where every prefix
  separately passes and their lcm fails. These are the pilot
  inputs, reused for the reproducible replay.
* Before the scaled replay, fix Q at the first power of each
  prime q reaching \(2^{64}\). Take \(d=35,143\) and the product
  of all primes 5 to 31. Use \(L=128,256,512,1024,2048\), with
  \(W=1\) and \(W=W_*\). Predict that all 30 inputs certify.
  Check every prefix separately by a modular recurrence. On the
  smaller exhaustive panel use every nontrivial prime power
  dividing H, retaining both types of error from rounding the
  run threshold in the wrong direction.
* Check the exact orders on reduced primes, including dropping
  the lcm as a negative control. No label ranking, selection of
  a prime candidate, device work or target-sized power. The
  prediction concerns access to a comparison theorem. A loss
  of access at any position gives no verdict on the candidate.

## Fixing every order in a window

Write \(p=1+B^L\) prime on the [shift-four grid](gfn_shift_four.md),
\(L=2^{23},\ B=2^s d,\ 4\le s\le10,\ 2^{39}<B<2^{40}\).
Here d is odd and coprime to three. Write \(F=2^{sL}\),
\(W_*=\prod_{q\mid d}\min\{q^k:q^k\ge2^{37}\}\), with q
running over distinct primes. Take W the retained subproduct,
\(H=d^L/W,\ \ell=\operatorname{bits}(H),\ M=p-1=FWH\).
The strict prefixes are
\[
 e_i=\lfloor H/2^{\ell-i}\rfloor,\qquad
 g_i=\gcd(e_i,H),\qquad 1\le i<\ell .
\]
For any nonempty set I of these positions put
\[
 D_I=\operatorname{lcm}_{i\in I}g_i,\qquad
 m_I=\gcd\left(M,FW_*\operatorname{lcm}_{i\in I}e_i\right)
 \le FW_*D_I .
\]
The bound follows by cancelling \(FW_*\) inside the gcd and
using \(M/(FW_*)\mid H\). The gcd with H distributes over
the lcm. There are at most nine odd prime divisors and
\(W_*<2^{333}\operatorname{rad}(d)<2^{369}\).

Use the [full-side event](gfn_transcript_order.md#which-witness-information-is-fixed)
at three. In a generator of the prime field let \(b\) be the
logarithm of three. Then \(b\) is odd and
\(\gcd(b,M)\mid W_*/\operatorname{rad}(d)\). Start at the
first position i of I with \(x=3^{e_i}u^{m_I}\) for arbitrary
nonzero u. Append every following bit by squaring and multiplying
by literal three when the bit is one. At \(j\in I\) the logarithm
of the resulting state differs from \(be_j\) by a multiple of
\(m_I\). For every \(q\mid M\),
\[
 v_q(m_I)\ge\min(v_q(M),1+v_q(be_j)).
\]
Hence every selected state has its exact original order, is an
\(e_j\)-th power, and has its actual projection to order \(m_I\).
The full-side event is stronger than a retained-side pass.
The theorem varies the entry. The actual computation fixes it.

Let \(a=(18.5-s)L\). On any window I with \(D_I<2^a\),
\(\log_2(\sqrt p/m_I)>L-369\). Thus all the
[digit and sign budgets](gfn_prefix_digits.md#digits-that-can-be-fixed-simultaneously)
apply with this stronger projection. In particular, at most
2,048 steps and the allowed 5,170,000 total bits at the ends
of the states leave more than \(\sqrt p\) distinct entries for
every regular sign assignment consistent with the equal-bit
laws. The same clipping condition and character-sum error
below \(2^{-5000}\) apply. A restriction deduced from the
unique literal entry itself can still matter.

## Packing the exceptional windows

A run is a one and its following zeros among the strict bits.
All its positions have the same gcd because H is odd. Call a
run interval bad when its lcm is at least \(2^a\). For K
pairwise disjoint bad run intervals, put \(r=\omega(H)\).
For any positive integer h with \(K+1>2^h\),
\[
                K a <
      \left(\frac{rh}{2}+\frac{K+1}{2^h}-1\right)\ell .
\]

To prove this, fix a prime \(q\mid H\) and let
\(c=v_q(H)\log_2 q\). In each interval choose the **first bit
of a run** maximizing \(w=v_q(g_i)\log_2 q\) there. Each point
i satisfies \(w\le c,\ w<\min(i,\ell-i)\) by considering
the prefix and the positive remainder of H. For two chosen
points \(i<j\), the positive integer \(e_j-2^{j-i}e_i\)
is less than \(2^{j-i}\) and divisible by \(\gcd(g_i,g_j)\).
Consequently \(\min(w_i,w_j)<j-i\).

Insert the points in decreasing weight between 0 and \(\ell\).
If an insertion splits a gap into x and y, its weight is
at most \(\min(x,y,c)\). Use the continuous convex function
\[
 \Phi_c(x)=
 \begin{cases}
   x-c & x\ge c,\\
   (1-j)x/2-c/2^{j+1} & c/2^{j+1}\le x\le c/2^j,\quad j\ge0 .
 \end{cases}
\]
The pieces agree and their slopes increase with x.
For \(0<x\le y\), convexity and the adjacent-piece formula give
\[
 \Phi_c(x+y)-\Phi_c(x)-\Phi_c(y)
 \ge \Phi_c(2x)-2\Phi_c(x)=\min(x,c).
\]
Pay for each insertion from the drop in the sum of gap
potentials. The initial value is \(\ell-c\). Bound the final
\(K+1\) gaps below using the affine line for \(j=h-1\),
valid everywhere by convexity. For this prime the total weight
is at most
\[
                \frac{h\ell}{2}+
                  \left(\frac{K+1}{2^h}-1\right)c.
\]
Summing over q accounts exactly for the log lcm of each
interval. Now \(\sum c=\log_2H<\ell\) and the coefficient of c
is positive. This proves the strict bound.

### Extra positions outside the previously exceptional runs

For windows from i through \(i+n<\ell\), take each bad window's
interval of runs. Repeatedly choose the earliest finishing
interval, mark its last run, and discard all intervals containing
that run. The chosen intervals are disjoint and the marked runs
meet all bad windows. Thus at most K marked runs suffice.

A bad window starting in an individually good run contains at
least two runs. If a marked run starts later in the window,
the window starts at most n positions before its first bit.
If it starts in a marked run, the window must reach the following
run, so it starts among the last n bits of the marked run.
This gives at most \(2nK\) extra start positions. At most n
further strict starts reach H in their next n steps and are
outside this argument. Starts in individually bad runs remain
separate. A count of such runs gives no small bound on their
combined length.

Use \(\ell\le(40-s)L\) and bound r by multiplying successive
primes beginning with five. Use the trivial bound \(K\le2^h-1\)
when the strict inequality does not apply. The individual run
counts are from the [earlier estimate](gfn_prefix_digits.md#a-deterministic-bound-on-the-exceptional-runs).

| s | r at most | h | K at most | Extra starts at 2,048 | Individual bad runs at most |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 9 | 3 | 45 | 184,320 | 5 |
| 5 | 9 | 3 | 48 | 196,608 | 7 |
| 6 | 8 | 3 | 45 | 184,320 | 8 |
| 7 | 8 | 3 | 49 | 200,704 | 10 |
| 8 | 8 | 3 | 54 | 221,184 | 13 |
| 9 | 8 | 3 | 61 | 249,856 | 18 |
| 10 | 7 | 4 | 59 | 241,664 | 24 |

The fourth numerical column is below .1% of the available
strict-window starts at each shift, using
\(\ell>(39-s)L-369\). This percentage applies only to the
additional starts outside the individual bad runs.

## One certificate for the entire strict chain

For an odd prime power \(Q\mid H,\ Q>1\), write \(Y=H/Q\).
A positive strict prefix \(H\mathbin{\rm div}2^j\) is a multiple
of Q precisely when
\[
        1\le j<\operatorname{bits}(Y),\qquad
        0<Q(Y\bmod 2^j)<2^j .
\]
Indeed writing \(Y=t2^j+u\) gives the prefix
\(Qt+\lfloor Qu/2^j\rfloor\), with the last term between zero
and \(Q-1\). H odd ensures \(u>0\). A positive multiple needs
\(t>0\), ruling out leading zero padding.

Set \(b=\lfloor\log_2 Q\rfloor\). A hit forces the top b
bits of the j-bit remainder to vanish. Conversely a run of
\(b+1\) zeros anywhere in the ordinary binary representation
of Y suffices, by taking the cut immediately before that run.
A run of exactly b zeros can be ambiguous. In particular,
**absence of b consecutive zeros certifies that no strict prefix
is divisible by Q**.

For each \(q\mid d\) take the first \(Q=q^k\ge2^{64}\). If
\(Q\nmid H\) then the q-part of H already suffices. Otherwise
test the zeros of \(H/Q\). If all checks certify absence, every
q-part of the lcm of all \(g_i\) is at most \(q^{k-1}<2^{64}\).
Thus \(D_{\rm all}<2^{576}\) on this grid. This also controls
individual runs of any length. At most nine divisions by at
most 75-bit divisors and nine linear bit scans suffice given H,
since all odd grid primes are at most 2,017. A failed check
leaves that certificate inconclusive.

For a certified H take \(m=m_{\rm all}\). Varying the first
entry over \(3(\mathbb F_p^*)^m\) and applying the literal
updates realizes the full coset at **any** chosen later strict
start, since \(M/m\) is odd and squaring permutes the subgroup.
This gives one family of trajectories preserving every strict
order. The sign and digit support bound applies to each allowed
window separately. For the [adaptive circuit result](gfn_transcript_order.md#circuit-budget),
at most 576 bits need be subtracted from the earlier full-projection
budget, giving \(g+r\le132540982\) at shift four and
\(g+r\le82209334\) at shift ten, where r here denotes the
transcript information in that result. The final exponent H
was deliberately excluded.

## Replay and cost

The [checker](gfn_prefix_lcm.py) covered 180,528 windows on
8,192 small H. There were 10,539 lcm exceptions, including
8,816 with an individually good start and 3,795 with all their
individual gcds below threshold. For \(H=175=(10101111)_2\),
the third through fifth prefixes give gcds 5, 5, 7 at threshold
8, hence lcm 35. At most three disjoint bad intervals were
found per panel. All 8,033 insertion checks and 36,880 affine
bounds passed. The insertion diagnostic uses floating logs
with tolerance \(10^{-9}\). The affine and final bounds use
integer inequalities.

The quotient replay checked 230,847 cuts for 19,128 prime
powers, of which 5,495 had at least one divisible prefix.
Requiring the longer run would miss 1,146 hits, first at
\(H=15,Q=3,Y=(101)_2\). Treating the shorter run alone as
a hit gives 982 false alarms, first at \(H=33,Q=3,Y=(1011)_2\).
All 30 scaled H certified across 130 quotients, with maximum
zero run 19. Separate forward modular updates found no zero
in 2,674,726 strict prefix checks. This gives no probability
estimate for the physical grid.

The order replay used \(p=(2d)^L+1\) at \(L=2,4\) and odd
\(5\le d<500\) coprime to three. Use the first two per L
where three proves primality by full predecessor order and
the all-prefix m strictly lies between \(F\operatorname{rad}(d)\)
and \(p-1\), with \(W=1,\ W_*=\operatorname{rad}(d)\) in
this reduced control. Check up to 128 nonidentity variations
per coset by direct powers. Of 17,048 states across the two
cosets, all full constraints passed. Dropping the lcm caused
450 order failures.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_prefix_lcm.py
~~~

The single low-priority M4 replay used .79 CPU / 1.01 wall
seconds with peak RSS 19,087,360 bytes. The packing and pricing
pilots used .22 CPU / .30 wall seconds. No GPU, cloud use,
physical prime labels or model training. Computing these
quotients in an actual search would add work. The certificate
gives no early rejection and earns zero savings, 1.0000×.
The [sustained schedule](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds)
retains its 1,570,382 initial jobs, 3,128,327 retry starts,
screening, proof and independent replay at a conditional
113,261.547 T4-years for roughly 50% discovery and proof odds.
The next direct test of the all-prefix certificate is to inspect
the quotients on a preselected physical H when its odd exponent
is generated. Any new exact rejection must still account for
the literal entering value beyond the preserved data.
