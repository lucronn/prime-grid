# An unshifted fifth power for the dense search

The [dense 27-byte query](grid_parallel_pelldiskmiddense.md) can use
one unary series raised to the fifth power and only sections retaining
multiples of two. There is an exact split at valuation **83,048,211**.
The entire upper part gives the following 27-byte contribution at the
prize exponent, with coefficient zero in the low bit.

~~~text
6894884fcaed65c9ffadb099ea45dd41e6e08a4f097f4411102b8e
~~~

The lower part remains unknown. It must cancel at least the upper
part's contribution at label zero before division.
[Three additional layers](grid_parallel_pelldiskmiddensebelow.md)
vanish at the prize exponent, lowering the cutoff to 83,048,208.
[Changing the center](grid_parallel_pelldiskmiddenseangle.md)
isolated 16,699 pairs below it, all on previously eliminated labels.
The [finite rank bound](grid_parallel_pelldiskmiddensetransfer.md)
also rules out a short sum of products for one intermediate prefix.
A separate
restriction below shows that any fixed linear recurrence from the
start producing a **nonzero** answer at prize depth must have order
at least 83,048,203. This restriction concerns the actual output bits,
where the [earlier degree bound](grid_parallel_pelldiskmidrepeat.md)
concerns complete series.

[Replay](grid_parallel_pelldiskmiddenseimplicit.py)

## One unary input and no shifted iterations

Use binary coefficients. Write
\[
 g(i)=i(5i+1)/2,\qquad T(z)=\sum_{i\in\mathbb Z} z^{g(i)},\qquad
 U=\Lambda_{2,0}.
\]
The operator \(\Lambda_{b,c}\) selects exponents \(bj+c\) and
returns them at j. For the [original product](grid_parallel_pelldiskmidtheta.md#the-eight-products)
\(F=S_{24,1}S_{10,1}\), one has
\[
 F=\Lambda_{15,2} T^5,\quad
 \Lambda_{16,2}^s F=\Lambda_{15,2}U^{4s}T^5,\quad
 \Lambda_{4,0}\Lambda_{16,2}^s F=\Lambda_{30,1}U^{4s+1}T^5.
 \tag{1}
\]
Indeed \(15\cdot2+2=32\), giving the second equality inductively
from the first. For \(q=4(s+1),\ Q=2^q,\ k=1+30j\), the mark at
\(N_j=1+Qk\) is therefore \([z^{2^{q-3}k}]T^5\).

For the first equality note that \(T=S_{40,1}\) by choosing
the sign of an odd square root to be one modulo ten.
Since \(T^5=T(z)T(z^4)\), its coefficient at \(15n+2\) counts
\[
                   x^2+4y^2=5(120n+17),\qquad x,y=1\bmod10
\]
with signed coordinates. Map the pair to
\(a=(x+4y)/5,\ c=2(x-y)/5\). Then \(a^2+c^2=120n+17\),
a is odd and c is divisible by four. Conversely, given a positive
odd-first pair for this sum of two squares, both squares are one
modulo five and \(4\mid c\). The unique signs producing
\(x=a+2c,\ y=a-c/2\) both one modulo ten are \(a=-1,\ c=1\bmod5\).
There are no axes by reduction modulo three. The
[Gaussian parity](grid_parallel_pelldisklog.md#compressing-the-marks)
is precisely the [chosen form parity](grid_parallel_pelldiskmidtheta.md#choosing-the-form-with-residues-at-3-and-5).
This proves (1).

## Isolating the high part

Take \(H=2^{27},\ 0\le j<H,\ q\ge44\) divisible by four, and set
\[
 m=q/2,\quad h=q/4+8,\quad
 T_{\rm hi}(z)=(U^h T)(z^{2^h}),\qquad T_{\rm lo}=T+T_{\rm hi}.
\]
For every requested coefficient the exact formula is
\[
 \boxed{\quad m_j=[z^{2^{q-3}k}]T_{\rm lo}^5+
                         [\,k\text{ is a square}\,].\quad} \tag{2}
\]
The square term equals the corresponding coefficient of
\(T_{\rm hi}^5\), and the two mixed products contribute zero.

To see this, use the signed pair above, allowing independent sign
changes while imposing \(x,y=\pm1\bmod10\). Put
\(A=(x^2-1)/40,\ B=(y^2-1)/40\).
Then \(A+4B=2^{q-3} k\). Neither can be zero. For instance,
\(A=0\) gives \(y^2=1\bmod 2^{q-2}\), forcing
\(y=\pm1\bmod2^{q-3}\). Its size forces \(y=\pm1\), impossible.
The same size argument using \(x^2=1\bmod 2^q\) rules out \(B=0\).

The valuations of A and \(4B\) agree at some a with \(2\le a<q-3\).
Indeed a valuation of A at least \(q-3\) would again imply
\(x^2=1\bmod 2^q\). Choose signs so that for odd r and t
\[
 x=1+2^{a+2}r,\qquad y=1+2^a t,\qquad
 5Qk=2^{a+3}(r+t)+2^{2a+2}(4r^2+t^2).                     \tag{3}
\]
The choice is unique since one of \(x\pm1\) has valuation one,
and similarly for y.

Suppose \(h\le a\le m-3\). In (3), \(r+t=2^{a-1}w\) and
\(w\equiv-5\bmod8\), so \(|w|\ge3\). The inequality
\(4r^2+t^2\ge4(r+t)^2/5\) gives
\[
 25Qk\ge 4\cdot 2^{4a} w^2+20\cdot 2^{2a}w
       \ge36\cdot2^{4a}-60\cdot2^{2a}>35\cdot2^{4a}.
\]
This contradicts \(k<2^{32}\) and \(4a\ge q+32\).

For \(a\ge m-2\) the linear term in (3) is divisible by \(Q/4\).
Its magnitude is at most
\[
 2|x|+8|y|+10\le10\sqrt{N_j}+10<Q/4 ,
\]
using \(m\ge22\). Thus \(t=-r\) and \(5Qk=5\cdot2^{2a+2}r^2\).
This forces \(a=m-1,\ k=r^2\).
Conversely every square k gives such a pair. Both coordinates
are \(1-2^{m-1}r\bmod5\). Since \(2^{m-1}=\pm2\bmod5\) and
\(r=\pm1\bmod5\), exactly one sign of the square root gives
coordinates equal to \(\pm1\bmod5\). Reorient both to one modulo ten.

Hence for \(a<h\) both A and B have valuation below h. For
\(a\ge h\) their only possibility is \(m-1,m-3\), both at least h.
This proves (2). The bound removes many possible valuation classes.
A direct expansion of the lower part still includes nearly every
unary term.

## Actual contribution and controls

At \(q=332192812\) the isolated valuation is 166,096,405.
The 8,461 contributing indices are
\[
 j=(r^2-1)/30,\qquad 1\le r\le \sqrt{1+30(H-1)},\qquad
 r=1,11,19,29\bmod30 .
\]
Their largest value is 134,200,980 and their sum is 378,569,044,440.
Along each of the four progressions, j has constant second difference
60. Thus modulo the [degree-216 filter R](grid_parallel_pelldiskmiddense.md#the-216-coefficients)
one can multiply \(X^j\) by a running factor, updating that factor
by \(X^{60}\) each time. The resulting remainder is

~~~text
89b4b82bd54c61006be3fea69519cf60f572ea749882057254a550
~~~

The replay converted this to the tail above. Independently, with
\(C=X^{216}R(1/X)\) and \(n=H-216\), each impulse from position j
has output at i given by the inner product of the first 216
coefficients of \(1/R\) and the coefficient vector of
\(X^{n+i-j}\bmod C\). This is the forward recurrence for the impulse.
All j are below n. Summing these vectors before taking the inner
product gave the same 216 bits.

A separate sweep at \(q=44\) and the full width tested 113,511
positive y values with \(y=\pm1\bmod10\) and
\(y=\pm1\bmod2^{h+2}\). For each it lifted the signed x root modulo Q
of \(x^2=5+5Q-4y^2\bmod 2Q\). The positive bound is below \(Q/2\)
so at most one sign contributes. The complete list matched all 8,461
indices including multiplicity. Direct products checked (1) on
32,768 initial coefficients and 8,738 samples over four depths.

## Arbitrarily long gaps at the actual output

Keep the fixed width and vary \(q_s=4(s+1)\) over integer depths
\(s\ge0\). Write \(V_s\) for the actual 216-bit tail at depth s.
For **any finite list of depths** there is a common positive shift
that makes every one of their mark vectors zero, hence their tails
zero. The shift can be required to be a multiple of any given
positive integer.

For each listed s and every label j let \(n=1+2^{q_s}k\).
Choose a common positive P divisible by every multiplicative order
of 16 modulo these odd \(n^2\), and by the optional prescribed
integer. The shifted label \(n(t)=1+2^{q_s+4Pt}k\) then satisfies
\(n(t)=n\bmod n^2\). Its quotient by n is an integer coprime to n.
Since n is a nonsquare modulo three, any mark at \(n(t)\) forces
the quotient to be a square by the prime-times-square criterion.

For any positive integer L there is at most one t per listed pair
in \(L\le t\le3L/2\) with square quotient. Otherwise write
\(n(t_i)=n u_i^2\) at two such positions with \(t_1<t_2\).
Then \(2^{q_s+4Pt_1}\mid (u_2-u_1)(u_2+u_1)\), and just one factor
has valuation one. But \(0<u_1<u_2<2^{2Pt_2}\), so
\(u_2+u_1<2^{3PL+1}<2^{q_s+4Pt_1-1}\), impossible.
Take L twice the number of listed pairs. There is a t left over,
so \(Pt\) is a common shift. The replay checks this argument for
the first label at depth zero with \(P=34,\ t=2,3\).

In particular every finite arithmetic progression of depths can be
shifted to a zero progression of the same length and residue.
Consider a fixed scalar linear recurrence over any field generating
an output bit or the vector \(V_s\) from depth zero. If its order is
d, a shifted block of d zeros propagates forward forever. It also
propagates backward until the first index with a nonzero lag
coefficient in the recurrence, so all outputs from index d onward
are zero. Equivalently, discard the initial zero coefficients of
its annihilating polynomial and invert the remaining recurrence on
the corresponding tail. For a fixed d-dimensional linear transition
and linear output the same conclusion follows by Cayley–Hamilton.
A nonzero result at depth 83,048,202 would require
\(d\ge83048203\). An invertible transition is already excluded by
the [nonzero depth-zero replay](grid_parallel_pelldiskmiddense.md#tests-at-actual-grid-width).
This argument covers a uniform exact recurrence across all depths.
It leaves open specialized evaluation at one depth.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenseimplicit.py
~~~
