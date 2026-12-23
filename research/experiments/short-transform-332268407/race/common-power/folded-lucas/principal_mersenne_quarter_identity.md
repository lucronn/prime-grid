# Limits on affine floor sums for the two-bit count

For odd \(p\ge3\) write \(M=2^p-1\), \(B=2^{\lfloor p/3\rfloor}\).
On \(0\le x\le(M-1)/2\) the [two-bit count](principal_mersenne_quarter.md)
counts the zeroes of
\[
 f(x)=\left\lfloor 2x^2/M+1/2\right\rfloor\bmod2.
\]

Consider partitioning the x range into L consecutive pieces. On each
piece take an arbitrary real affine phase \(\{\alpha x+\beta\}\) and
return the membership bit for a half-open circular interval. Allow E
individual wrong bits. For \(B\ge4096\),
\[
                 L-1+E > B^2/(4096\cdot3).
\]
The same order of growth holds with **six arithmetic progression
corrections per piece**, even with arbitrary moduli. Each correction can
apply any fixed unary Boolean map on one residue class. The parameters
can vary between pieces. At the minimal digit threshold \(p\ge332192807\)
the bounds are

| Representation | Lower bound |
|---|---:|
| Affine interval alone, \(L-1+E\) | \(2^{221461856}\) |
| Six corrections with unrelated moduli, \(L-1+E\) | \(2^{221461791}\) |
| Exact [floor-sum block](principal_mersenne_parity_blocks.py) representation with six common-modulus corrections and up to 13 pieces per block, number of blocks | \(2^{221461843}\) |

The existing construction uses \(2^{p-1-\lfloor p/3\rfloor}\) blocks.
Thus the exponent \(2p/3+O(1)\) is necessary for this type of pointwise
decomposition. An identity operating on the aggregate directly, or an
algorithm evaluating many such blocks in one operation, is outside the
bound. [Integer replay](principal_mersenne_quarter_identity.py)

## Many short windows

Fix an integer W with \(B\ge\max(4096,256W^2)\). Take odd
\(B/2\le a<3B/4\) and \(B\le d<2B\) with \((a,d)=1\).
Use the closed window centered at \(z=Ma/(4d)\) of radius \((4W-3)d\).
The centers lie between \(M/16\) and \(3M/16\), and the windows fit the
input range since \(8WB<M/16-1\).

There are \(B^2/8\) pairs before requiring coprimality. Every rejected
pair has a common odd divisor \(3\le n<B\). For each such n the count
is at most \((B/(8n)+1)(B/n+1)\). Using
\(\sum_{n\ge3}1/n^2\le 1/9+1/3\) and summing the errors leaves at least
\[
 B^2\left(5/72-(9\log B/8+1)/B\right)> B^2/16
\]
windows. Distinct reduced fractions separate their centers by at least
\(M/(16B^2)\). Any real point therefore belongs to at most
\(1+64(4W-3)B^3/M\le256W\) windows.

If every window requires either a boundary between pieces or an
individual error, charge each window to one such point, placing cut
points halfway between the neighboring integers. The overlap bound gives
\[
                   L-1+E > B^2/(4096 W).
\]

## Every circular run occurs

Inside **each** window choose any \(m\ge2,\ K\ge1\) with \(mK\le W\).
Put \(h=4dK\). As x varies, the words
\((f(x+th))_{t=0}^{m-1}\) contained in the window include every single
circular run of ones and both constants. These are \(m(m-1)+2\) words.

Indeed the phase is exactly
\[
  2x^2/M+1/2=(a/d)x+\beta+2(x-z)^2/M,\qquad
  \beta=1/2-Ma^2/(8d^2).
\]
The linear part increases by the even integer \(4aK\) each step h.
Choose a run \(i\le t\le j\), center \(c=(i+j)/2\), half-length
\(R=(j-i+1)/2\), and outside bit \(b\in\{0,1\}\). Put
\(A=2h^2/M\). Modulo two, the linear part over x traverses a grid
of spacing \(1/d\) because \((a,2d)=1\). Choose the residue class
modulo \(2d\) nearest the target \(b-AR^2\), then its lift x nearest
\(z-ch\). Every sampled integer lies within \((m-1)h+d\) of z.
Writing \(\delta=(x-z+ch)/h\), the phases modulo two are
\[
 b+\epsilon+A\big((t-c+\delta)^2-R^2\big),
 \quad |\delta|\le1/4,\qquad |\epsilon|\le 1/(2d)<A/16.
\]
Here \(8/d<A<129K^2/B\) since \(B^3-1\le M<4B^3\).
Inside the run \(|t-c+\delta|\le R-1/4\), outside it is at least
\(R+1/4\). The squared distances thus differ from \(R^2\) by at least
\(3/16\) with the desired signs. The entire displacement from b is less
than one in absolute value, since \(Am^2<129/256\) and
\(|\epsilon|\le1/(2d)\). The parity is \(1-b\) in the run and b outside.
Taking complements covers wrapping runs as well as the constants.

## Why affine intervals fail

For a union of at most r half-open circular intervals, the corresponding
affine word can only change at the \(2rm\) translated endpoints as
\(\{\alpha x+\beta\}\) travels around the circle. It has at most \(2rm\)
distinct values. Taking \(K=1,\ W=m=2r+1\) forces two more values in
the quadratic word. This gives the first bound with \(r=1\).

For the remaining arguments use one interval, \(r=1\). A correction
on residue \(v\bmod q\) has order \(q/(q,h)\) along a progression.
If the order is at least m, at most one position in a word is affected.
If the order is one, the map acts on all positions or none. Independent
of x, the possible unary maps on a whole word give at most \(4m+2\)
words, allowing the complements and the two constants.

To tolerate six arbitrary changed positions, use words of length
\(m=13\ell\) obtained by repeating each bit of a circular run of length
\(\ell\) thirteen times. These are still circular runs, and every two
distinct words differ in at least thirteen places. Thus each possible
predicted word before the six changes can account for at most one of the
\(\ell(\ell-1)+2\) requested words.

### Six corrections with a common modulus

Use \(W=2184\). Start with \(h=4d\). If the order is at least 364,
take \(m=364,\ \ell=28\). The 758 requested words exceed \(2m=728\).
If the order is smaller, choose K equal to that order and use \(h=4dK\).
All corrections now have order one. Take \(m=6\). The 32 requested
words exceed \(4m+2=26\). In either case \(mK\le W\).

For each block of the existing routine, the parity of the difference of
the two linear floors is a circular interval bit, possibly complemented.
The two offsets each require corrections for three quadratic inequalities.
Each inequality changes its truth value at most twice within a block.
Cutting at all such switches gives at most 13 pieces, each with at most
six common-modulus residue corrections. Hence an exact representation
by such blocks needs more than \(B^2/(13\cdot4096\cdot2184)\) blocks.

### Six corrections with separate moduli

Take \(m=702,\ \ell=54,\ W=702^7\). Start at \(K=1\). If any order
is strictly between 1 and m, multiply K by that order and recalculate
the orders with the new step \(4dK\). The selected order becomes one
and remains one. After at most six iterations \(K\le702^6\). Each
remaining large-order correction affects at most one position.
Outside those six positions there is a uniform unary map of the
original word, even if the corrections were interleaved.
The 2,864 requested words exceed \(4m+2=2810\).

## Replay

A direct scan of 40,960 starting points at \(p=37\) found all eight
triples. Separately, 3,080 small affine controls gave at most six.
For the constructive argument the script checked 4,466,744 individual
bits by modular squaring, using exponents through 1,279. It recovered
all 758 requested words at \(p=95\), all 32 in each short-order control
and all 2,864 in each of the mixed-modulus controls. It uses the
nearest-grid formulas with integer arithmetic, without factoring M.
Runtime on this machine was 3.62 user CPU seconds at low priority with
16.7 MB peak resident memory.

~~~sh
rtk proxy nice -n 19 python3 -B principal_mersenne_quarter_identity.py
~~~
