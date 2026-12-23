# Eight translated paths evaluate the mixed term at every layer

For \(L=83\,048\,203,\ Y=2^L,\ g=2^r,\ W=Y/g\), take the
[three-part layer formula](proth_diffusion_fareylayers.md)
at \(2\le r\le L-2\). Its mixed count has exact parity
\[
 \boxed{B_p(g,W)=[p=1,\ r=3]\qquad(p=1,3,5,7).}                  \tag{1}
\]
This evaluates \(332\,192\,800\) layer-height parities. Only
the **mixed** part is covered here. The two endpoint layers
and the symmetric corrections still enter the full triangle.
[Finite certificate and direct checks](proth_diffusion_fareycorrelate.py)

## From the matrix count to a translated sum

Use the [crossing and edge definitions](proth_diffusion_fareycross.md).
An edge with columns \((a,2i),(b,2j)\) of determinant two is
recorded by \((i,j)\bmod32\) up to the signed rotations
\((i,j)\mapsto(j,-i)\). Exactly one choice has \(i\) even,
\(j\equiv1\bmod4\). The 128 indices give a binary vector space.
Write \(P(k,W)\) for the edge vector of the path from \((1,0)\)
to \((k,W)\), summing modulo two. It is periodic in \(k\)
with period \(W\), since adding the second coordinate to the first
preserves every edge index. Reversing the path preserves the vector.

Let \(B_p(v,w)\) denote the bilinear pairing of path vectors
obtained by summing the mixed crossing table at absolute label
one. Its entry for \((i,j),(s,t)\) is the XOR over both signs
and all positive odd \(A,B,C,D\) with \(AB+CD=4p\) of
\[
           [Ajt+Bis\pm(Dit-Cjs)\equiv\pm1\bmod32].
\]
The two signs outside the expression are independent of the
absolute label test. Signed rotation changes the choice of
direction of an edge and preserves crossing parity. Transpose
gives symmetry. The diagonal vanishes by pairing the rows
under \(C,D\) exchange and sign reversal. The table includes
symmetric matrices because their correction has its own term.

For \(u\equiv1\bmod4\), the two segments of the cut are
\([V,Z]\) and \([X,Z]\) with \(V=(1,0), Z=(u,W), X=V+gZ\).
Complete \(X\) to a determinant-one basis with second column
chosen to give \(Z=(u',W)\) in that basis. In the mixed sum
change the basis on the **right alone**. This reindexes all
integral determinant-\(p\) matrices bijectively. The selected
first entry becomes \(Q(V,X)\equiv(1+gu)Q_{11}\bmod32\).
The new mark is exactly absolute label one. As
\(u'^{-1}\equiv u^{-1}+g\bmod W\), define
\[
    v(t)=P((1+4t)^{-1}\bmod W,W),\qquad d=g/4.
\]
Bilinearity of crossing on splitting either path gives
\[
                B_p(g,W)=\bigoplus_{t\bmod W/4} B_p(v(t),v(t+d)).   \tag{2}
\]
The inverse of \(u\equiv1\bmod4\) ranges over the same classes.

## The finite vector space for eight simultaneous paths

Take \(256\mid W\) for now. Define the stack
\[
  \mathcal P(a,c)=\big(P(a+jc/8,c)\big)_{0\le j<8}
\]
for the first column of a matrix in
\(\Gamma_0(256)\subset{\rm SL}_2(\mathbb Z)\), including
\(\mathcal P(a,0)=0\). Let \(\sigma_e\) multiply both lower
indices of every edge by odd \(e\bmod32\), using signed rotation
to normalize the result. For matrices \(G,H\) in this group,
with bottom row \((c,e)\) of \(G\),
\[
            \mathcal P(GH)=\mathcal P(G)+\sigma_e\mathcal P(H).     \tag{3}
\]
To prove this, conjugate both matrices by
\(T_j=(1,j/8;0,1)\). The conjugated matrix of \(G=(a,b;c,e)\)
has entries
\[
 a+jc/8,\quad b+j(e-a)/8-j^2c/64,\quad c,\quad e-jc/8 .
\]
These are integral since \(e\equiv a\bmod8\). Its lower right
entry is \(e\bmod32\). It preserves the tree and sends the half
second coordinate \(i\) to \(ei\bmod32\). Concatenating the path
of \(G\) with the image of the path of \(H\), in each conjugate,
cancels repeated edges in pairs. This gives (3). The stack for
any odd \(a\) coprime to \(c\) is allowed, since such a column
can be completed to a determinant-one matrix.

Use the [coset generation argument](proth_diffusion_fareysymbol.md)
at level 256. The representatives are \((1,0;t,1)\) for
\(0\le t<256\) and \((0,-1;1,t)\) for even \(0\le t<256\).
Multiplication on the right by \(S=(0,-1;1,0)\) and
\(T=(1,1;0,1)\), followed by removal of the new representative,
gives 514 distinct generators. Take the binary span of their
stacks and their eight odd dilations up to sign. Equation (3)
and its inverse version put every stack in this span.

## What the certificate checks

On that span use the bilinear form
\(\mathscr B_p(x,y)=\sum_{j=0}^7 B_p(x_j,y_j)\).
The replay uses integer bit sets for exact binary elimination.

* The span has dimension 175. It is closed under the eight
  dilations and the cyclic shift \(R(x)_j=x_{j+1\bmod8}\).
* For \(p=3,5,7\) the three forms vanish. For \(p=1\) there
  are two linear functionals \(\alpha,\beta\) with
  \(\mathscr B_1(x,y)=\alpha(x)\beta(y)+\beta(x)\alpha(y)\).
  Take two basis vectors with pairing one. Their two duals
  and the sum of those duals give the three candidate
  nonzero functionals. Choose \(\beta\) by the generator
  test below and either remaining dual for \(\alpha\).
  The replay checks all four identities on every ordered
  pair of basis vectors, 122,500 evaluations in total.
* Both functionals are unchanged by odd dilation and
  \((\alpha(Rx),\beta(Rx))=(\alpha(x)+\beta(x),\beta(x))\).
  For each generator \(G=(a,b;c,e)\), the value
  \(\beta(\mathcal P(G))=[a\equiv\pm3\bmod8]\).
  This extends to the full group by (3), since the indicator
  is additive on multiplication of odd integers and the top
  left entries multiply modulo eight.

The finite calculation is independent of \(L\). The point of
the two-dimensional formula is that \(\alpha\) need never be
computed at the actual denominator.

## Summing a complete period

Set \(n=W/32\) and \(X_t=(v(t+jn))_{0\le j<8}\).
For \(u=1+4t\) we have
\[
        (u+jW/8)^{-1}\equiv u^{-1}-jW/8\bmod W .
\]
Indeed \(64\mid W\) and \(u^{-2}\equiv1\bmod8\).
Thus \(X_t\) is the stack with the eight entries in reverse
cyclic order \(0,7,\ldots,1\). This simultaneous permutation
preserves the pairing and turns the shift into its inverse,
which has the same effect on the two functional values.
Write \(A_t\) for the first functional on the original stack.
The second is \(b_t=[u^{-1}\equiv\pm3\bmod8]=t\bmod2\).
Consequently
\[
                A_{t+n}=A_t+b_t,\qquad b_{t+n}=b_t .
\]
In (2) group the eight translates for each \(0\le t<n\).
The three nonsquare sums vanish. For \(p=1\) we obtain
\[
      \sum_{0\le t<n}\big(A_t b_{t+d}+b_t A_{t+d}\big)
           =\sum_{j=0}^{d-1} b_j b_{j-d}\pmod2 .
\]
For the equality, \(b_{t+d}=b_{t-d}\), so the left side is
the difference of two length-\(n\) sums of \(A_t b_{t-d}\)
starting at zero and at \(d\). The difference is the sum of
the first \(d\) terms and their shifts by \(n\), also when
\(d>n\). The result is zero for odd \(d\) and \(d/2\bmod2\)
for even \(d\). Since \(d=2^{r-2}\), only \(r=3\) remains.

Finally \(W<256\) at the target implies \(W\mid2g\).
Then \(B_p=0\) directly by the mixed count. This proves (1).

## Checks and cost

The direct path calculation tested 264 correlations across
\(W=16,32,\ldots,16384\), using every \(g\ge4\) with \(2g<W\)
and every height. The first 40 also matched direct positive
product enumeration. The replay checks the predicted formula
for these data from \(W=32\) onward. The proof above uses
\(256\mid W\) or \(W\mid2g\), which covers every target layer.

The final low-priority M4 replay used 2.26 internal CPU seconds,
4.23 seconds elapsed and 41,975,808 peak resident bytes.
Development and independent checks were additional. GPU and
Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareycorrelate.py
~~~
