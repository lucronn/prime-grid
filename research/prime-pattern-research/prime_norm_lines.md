# Exact periods and the size of a fixed norm fiber

## Setting · 2026-12-19

Use the [signed and trimmed branches](prime_norm_blocks.md)
on the [two-band sampler](prime_scalar_bands.md). Write
\[
 k=166096420,\quad d=111070071,\quad X=2^{2k},\quad
 l=2^{21}-1,\quad w=v_2(s)\ge d+1,
 \qquad V=s/(3\cdot2^w)>2^{2k-w-24}.
\]
At a node \(L=2^{b-1}\le2^{63}\), the shortened stride
is \(R'=2^p V\), with \(p=w-5-\log_2 L\). Use an odd
\(h\mid V\) with \(h\le 2^{k-w-88}\), so the block size
\(D=h2^{p+62}\) is at most \(2^{k-31}/L\). Put
\[
 G=LD=h2^{w+57},\qquad B=2^{k+1}/G=2^{k-w-56}/h .
\]
The original clips \(0\le e,f<ls/96\), with
\(e=(x^2-1)/24,\ f=(y^2-9)/32\), bound both
absolute coordinates by \(2^k\).
Trimming both ends to whole \(D\)-blocks preserves every
hit on the requested diagonals. All of the geometric
bounds below hold even in the larger signed box
\(|x|,|y|<2^k\).

Fix one parameter residue modulo \(D\) in each branch.
The signed steps in \(x,y\) are \(12G,16G\). We prove
the same bounds for the larger fiber
\[
        x=x_*+4G u,\qquad y=y_*+16G v,\qquad u,v\in\mathbb Z.
                                                               \tag{1}
\]
This permits both \(x\) branches. At the end enforce
\(3\nmid x\), the signed classes \(x=1\bmod4,\ y=3\bmod16\),
and the original branch intervals. Each positive point
has just one such signed representative. Both block-index
spans in (1) are below \(B\).

## No short odd period

On one branch \(P(n)=\alpha n^2+\beta n+\gamma\),
where \(\alpha=6L\) or \(8L\) and \(\beta\) is odd.
At a fixed residue \(n\bmod D\) the sequence in the
block number \(t\) is
\[
 P(n+tD)=a t^2+c t+P(n),\qquad
 a=\alpha D^2,\quad c=(2\alpha n+\beta)D .
\]
If a shift \(q\) gives the same values modulo \(V\)
at two consecutive block numbers, subtract the two
equations to get \(2aq=0\bmod V\). Since \(V\) is odd,
this implies \(aq=cq=0\bmod V\). Conversely these
conditions give equality at every block. The least
period is exactly
\[
 \frac{V}{\gcd(V,a,c)}
 \ \ge\ \frac{V}{3h^2}
 \ >\ 2^{w+150}.
\]
It exceeds \(B\) by a factor above
\(2^{k+32}/(3h)>2^{w+118}\). Thus an ordered pair of
consecutive values never repeats within the actual
clipped interval. The proof allows arbitrary prime
powers in \(V\). Individual values can repeat.

## At most two hits

First consider an affine line of integer block indices
in (1) with primitive direction \((a_1,a_2)\). Three
distinct hits at integer parameters \(t_1,t_2,t_3\)
would each satisfy \(4x^2+3y^2-A=0\bmod V\). The
quadratic in \(t\) has leading coefficient
\(64G^2(a_1^2+12a_2^2)\). Multiplying the three
value equations by the adjugate of the Vandermonde
matrix and removing the dyadic factors gives
\[
 V\mid h^2(a_1^2+12a_2^2)
          \prod_{j<j'}(t_{j'}-t_j).
\]
With \(U=\max(|a_1|,|a_2|)\), the parameter span is
at most \(B/U\). The nonzero absolute value on the
right is at most \(13h^2B^3<V\), a contradiction.
This line bound uses the odd congruence alone.

In fact the **whole fiber** has at most two genuine
hits. For differences \((u,v)\) from a genuine
point \((x,y)\) in the fiber, the norm difference is
\[
 s(i'-i)=32G\big(xu+3yv+G(2u^2+24v^2)\big).             \tag{2}
\]
Since \(v_2(32G)=w+62\), all slot differences are
multiples of \(2^{62}\), hence zero. Every difference
therefore obeys \(xu+3yv=0\bmod 2^{w+57}\).
For two differences, eliminate the second coordinate.
Their determinant times the odd \(x\) is zero modulo
\(2^{w+57}\). Its absolute value before multiplication
by \(x\) is at most \(2B^2<2^{w+57}\), using
\(3w-2k\ge1017376\). It must vanish as an integer.
All points lie on one line, which meets the given
positive definite ellipse at most twice.

## Solving one specified fiber

Put \(N_*=4x_*^2+3y_*^2\) in (1). First require
\(2^w\mid N_*-A\). By (2) the only possible slot
is the least residue
\[
     i=\frac{N_*-A}{2^w}(s/2^w)^{-1}\bmod 2^{62} .
\]
Reject \(i\ge l\) or nonintegral
\(Q=(A+i s-N_*)/(32G)\). A necessary equation is
\[
      x_*u+3y_*v=Q\bmod M,\qquad M=2^{w+57}.
\]
All its candidates in the box are collinear by the
same small determinant argument, even before testing
the exact norm. Solve for \(u=c v+e_0\bmod M\) using
the odd \(x_*\). In the integer box
\(u_-\le u\le u_+,\ v_-\le v\le v_+\) obtained from
\(|x|,|y|<2^k\), a given \(v\) has at most one candidate
since \(B<M\). Count candidates up to \(v=z\) by
\[
 \sum_{v=v_-}^{z}\left(
    \left\lfloor\frac{u_+-cv-e_0}{M}\right\rfloor-
    \left\lfloor\frac{u_--1-cv-e_0}{M}\right\rfloor\right).
\]
Use two Euclidean floor sums per prefix and bisection
to locate the first and last candidates. If there
are zero or one, finish directly. Otherwise divide
their difference by the gcd of its two entries to
obtain a primitive direction. Substitute the line
into the exact norm and test its at most two integer
roots against (1), the slot, the chosen residues and
both trimmed intervals. The count and first two
slot moments follow by multiplying the surviving
count by \(1,i,i^2\).

This gives a finite procedure for one specified pair
of within-block residues. The initial matching modulo
\(2^p\) alone admits one second-parameter residue for
every first-parameter residue on each signed branch,
by the dyadic permutation. Here \(p\ge111070004\).
Even scanning just these residue pairs is unaffordable.
The result gives no method for locating the occupied
fibers in aggregate.

## Before the 62 extra bits

For the bare dyadic fiber take \(D_0=2^p\) and
\(G_0=LD_0=2^{w-5}\) in (1). For each fixed slot
the same line argument from (2) applies modulo \(G_0\)
because \(2(2^{k-w+6})^2<G_0\). Thus there are at
most two hits per slot and at most \(2l\) overall.
The argument does not require a block to fit the trim.

An additional population bound applies simultaneously
to all these fibers. At any fixed legal slope put
\[
        R_0=d-4,\quad B_0=2^{k-d+5}=2^{55026354},
        \qquad K=2^{k+400}.
\]
Two distinct signed points on the **same** slot in
one fiber have differences \(4G_0u,16G_0v\) with
\(|u|,|v|<B_0\). Write \((u,v)=t(a,c)\) with
\(t>0,\ \gcd(a,c)=1,\ n=\max(|a|,|c|)\). Equation (2)
gives
\[
      ax+3cy=-tG_0(2a^2+24c^2)=0\bmod 2^{R_0}.
\]
Both \(a,c\) are odd since \(x,y\) are odd. For each
fixed \((a,c,t)\) all integer solutions of this line,
if any, have step \((3c/g,-a/g)\) with
\(g=\gcd(a,3c)\in\{1,3\}\). Its first component is
odd and its largest absolute component is at least
\(n/3\). The norm condition modulo \(2^{R_0}\)
reduces to
\[
       (12c^2+a^2)x^2=3c^2(A_0+i s)\bmod 2^{R_0}
\]
since \(2^{R_0}\mid m\) for anchor step \(m\).
The leading coefficient is odd. At most four
residues of the line parameter are possible modulo
\(2^{R_0}\), giving at most \(4(1+3B_0/n)\) choices
in the signed box. Each point fixes at most one
anchor at the specified slot.

Sum over at most \(8n\) primitive directions and
\(B_0/n\) positive multiples for each \(n\le B_0\).
The total over all anchors at one slot is at most
\[
         32 B_0^2(4+3\log B_0)<2^{110052740},
\]
with natural logarithm. Divide by \(K\) and the
uniform two-guard acceptance lower bound .803,
then multiply by \(l\). The probability of any
same-slot repeat is below \(2^{-56044057}\),
uniformly at fixed slope.

For **different** slots, a common bare fiber implies
equal \(e\bmod 2^{w-5}\), since the two signed \(x\)
coordinates differ by a multiple of \(4G_0\).
Apply the [cross-slot shell argument](prime_norm_budget.md)
at exponent level \(b_*=d-4\). Its proof uses the
four roots modulo \(2^{b_*+2}\), still covered by
the dyadic part \(2^{d+1}\) of both progression
steps. Every tile counts exactly this restricted
residue set, so the relative tile errors are
unchanged. The per-read probability averaged over
the prescribed step-seven slope is at most
\(1.725\cdot2^{42-b_*}<2^{-111070024}\).

By a union bound, except with probability below
\(2^{-56044056}\) on an accepted read, **every**
bare fiber has at most one point. The statement
also covers the finer fibers and both signed
\(x\) branches together. It uses no prime-density
assumption. The cross-slot part is an average over
the actual slope law, so it requires a new check
if that law changes.
