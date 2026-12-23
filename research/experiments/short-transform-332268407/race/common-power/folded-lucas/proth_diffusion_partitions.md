# How many Euler partitions survive at the actual coefficient?

At \(m=332192807\) and \(N=29\cdot2^{m-3}\), **more than
\(2^{332192796}\) distinct tag degrees** have a three-part
Euler partition contributing one after summing over every
allowed placement. At each of more than \(2^{166096398}\)
other tag degrees there are at least
\(2^{\,2^{166096400}}\) different contributing partitions.

These bounds apply to the [partition method](proth_diffusion_three.md)
with every factor present. They rule out listing even just the
nonzero partitions. Different partitions at the same tag can
cancel, as the [full small rows](proth_diffusion_tag_edge.md)
demonstrate. The argument leaves a direct sum over all partitions
open. [Replay](proth_diffusion_partitions.py)

## A unique placement

In the binary Euler product each positive odd squarefree part
\(j\) occurs exactly once for each odd \(d>0\), with possible
term \(T^j x^{j e_d}\), \(e_d=d8^{w(d)-1}\). Here \(w\)
counts set bits. The least two possible degrees per copy are
\(e_1=1\) and \(e_3=24\). Every other degree is at least 40.
Each \(e_d\) is either one or divisible by eight.

Take an odd squarefree \(t\equiv5\bmod8\) and distinct odd
squarefree parts \(j_i>t\) with
\[
 \sum_i j_i=N-3-24t,\qquad
 k=1+t+\sum_i j_i=N-2-23t>21\cdot2^{m-3}.
\]
Use the Euler partition consisting of \(1,t\) and the \(j_i\).
It cannot contribute at either smaller target since \(k\)
already exceeds them. At \(N\), after reserving \(x^2\) for
the shift \(S=\sum_{s>0\ {\rm odd}}x^{2^s}\), the available excess
over the minimum is \(N-k-2=23t\). Moving any \(j_i\) off
\(d=1\) costs at least \(23j_i>23t\).

The part \(t\) can therefore use only \(d=1\) or 3. At 1 it leaves
\(23t+3\equiv6\bmod8\) for the part of size one and the shift.
Their possible residues sum to \(0,1,2,3\bmod8\). At 3 the
remaining degree is three and the unique solution takes \(d=1\)
and shift two. All Euler parts are distinct, so assigning several
to \(d=1\) is allowed. This proves an integer count of exactly one.

## A squarefree count

For an arithmetic progression of \(L\) consecutive steps,
an odd prime square \(p^2\) excludes at most \(L/p^2+1\)
positions from a linear form with slope coprime to \(p\).
Use
\[
 \sum_{p\ {\rm odd\ prime}}p^{-2}
 \le \sum_{j\ge3,\ j\ {\rm odd}} j^{-2}
 =\pi^2/8-1<23/98 .
\]
With two odd positive forms of size at most \(N\), fewer
than \(2\sqrt N\) further positions need be subtracted for
the rounding errors, in addition to \(46L/98\). Primes
dividing a slope are treated directly.

For \(N/128<t<N/96\), \(t\equiv5\bmod8\), choose the single
part \(q=N-3-24t\). Here \(q>t\) and the tag meets the size
condition. As \(t\) advances by eight, \(q\) changes by \(-192\).
It is odd and nonzero modulo three since \(3\nmid N\).
The count with both \(t,q\) squarefree exceeds
\[
 (1-46/98)\frac{N}{384\cdot8}-1-2\sqrt N
   >N/6144>2^{m-11}.
\]
Every accepted \(t\) gives a different tag \(N-2-23t\).

## Many partitions per tag

Write \(D=2^{(m-3)/2}\), so \(N=29D^2\). This time choose
\(D<t<2D\) with the same residue and squarefree condition.
There are more than \(D/16\) choices by the single-form bound
\((1-23/98)D/8-1-2\sqrt D\). The optional pool of odd
squarefree parts in \((3D,4D)\) has size \(M>D/4\) from
the analogous bound with step two.

Take any even subset of that pool, with sum \(W<4D^2\).
Choose a fixed odd squarefree \(B\) in \((2D^2,3D^2)\).
Such a choice follows from the same single-form bound.
Put \(R=N-3-24t-W-B\). This is even. Choose odd
\(4D^2<C<5D^2\) such that \(C,R-C\) are both squarefree.
The two-form bound guarantees a choice since
\((1-46/98)D^2/2-1-2\sqrt N>0\).
The last part \(R-C\) exceeds \(16D^2\). All ranges are
disjoint and the completed parts sum to \(N-3-24t\).
Recovering the optional subset from its range shows that all
\(2^{M-1}\ge2^{D/4}\) partitions are distinct. Each has exactly
one placement by the same excess argument.

These numerical estimates hold already at \(D=2^{20}\).
Dividing each bound by its leading power of \(D\) shows
the relative error decreases thereafter.

## Controls

The replay enumerated all \(e_d\) through the target at five
smaller exponents and counted placements by integer addition.
The three-part checks total 606. The larger construction used
all 128 even subsets of eight optional parts at each admissible
\(t\) for \(m=15,17\). Those 2,560 partitions also each had
exactly one placement.

| \(m\) | Three-part checks | Split partitions checked |
|---:|---:|---:|
| 11 | 3 | |
| 13 | 8 | |
| 15 | 30 | 768 |
| 17 | 109 | 1,792 |
| 19 | 456 | |

For example \(m=11,t=77\) gives \(q=5573\) and \(k=5651\).
This partition contributes one, yet the full tag at 5651
is zero. Such cancellations motivate doing the sum before
separating the partitions.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_partitions.py
~~~

One low-priority local CPU thread used 0.0426 CPU seconds in the
script, 0.28 seconds elapsed and 34,422,784 bytes peak resident
memory. GPU and Colab use was zero.
