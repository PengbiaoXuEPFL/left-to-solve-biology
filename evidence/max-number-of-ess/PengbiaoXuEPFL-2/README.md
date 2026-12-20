# An integer game with exactly 3,021,783,856 ESSs on 54 strategies

For the [maximum ESS problem](https://lefttosolve.com/biology/p/max-number-of-ess), the explicit symmetric integer matrix $A$ in `run.py` satisfies

$$
U(A)=3{,}021{,}783{,}856,\qquad U_{54}\ge U(A),\qquad
1.498167712696<U(A)^{1/54}<1.498167712697.
$$

The printed interval is for $U(A)$. It gives a lower bound on the unknown $U_{54}$. The rate interval is for this particular game.

The gain over the 54-strategy block of [PR 1063](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1063) is **19,001,296** ESSs. That submission uses a direct sum of two copies of the same game, each with 3,002,782,560 ESSs. Its masks come from [PR 993](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/993). See also the 54-strategy blocks in [PR 1060](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1060) and [PR 1058](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1058). A larger 57-strategy block in [PR 1104](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1104) has a higher rate. The result here improves the count at order 54.

## Reproduction and discovery

Run `python3.12 -I run.py` with assertions enabled. The program needs only the Python standard library. The complete ordered support list is defined by `support_list()`. The verifier checks all labeled split placements and counts the singleton assignments by exact coefficient extraction. The proof below gives stationarity, strict complementarity and positive leading minors of the negative projected form uniformly over each such class. For an additional check the program directly solves one member per row tree by integer elimination, including the inactive inequalities. It does not expand three billion masks one by one.

I retained the five-row grid of PR 993 and changed the payoffs. Following the possibility illustrated in PR 1104, I allowed distinct parameters on columns having the same retained rows. The search started from the 54-strategy coefficients in PR 1063. At the unperturbed margins, the only tight split-column tests involve the two columns of a length-two branch from the tree centroid. Labeling those columns separately gives 524 first-order inequalities in this instance. I used linear feasibility tests to improve the weighted count, searched exchanges of failed tests using dual infeasibility certificates, then reduced the coefficient sizes and rounded to integers. The discovery search used NumPy and SciPy. The certificate uses the final integers alone, with independent exact enumeration and no first-order approximations.

## Matrix

Use five rows numbered 0 to 4 and $w=18$ labeled columns. The masks in order are

$$
(7,7,13,13,14,14,14,21,21,22,22,25,25,26,26,26,26,28).
$$

Retain cell $(i,c)$ if bit $i$ in mask $c$ is set. Number the 54 strategies by increasing $5c+i$. Each tuple in `DATA` gives the three $h^c_{ij}$ in lexicographic order of retained pairs $i<j$, then the three $u^c_i$ in increasing row order. Set

$$
L=10^{10},\quad S=18L,\quad T=10^{70},\quad
q=(2,3,3,3,3),\quad d=(-79,-7,29,63,-6).
$$

Let $C$ be the unsigned incidence matrix, with one row per row node and one per column node. The target $b$ has row entries $q_i L+4L/5-4d_i$ and column entries $L$. Each side sums to $S$. For distinct retained rows in column $c$, put $P^c_{ij}=L+5h^c_{ij}=P^c_{ji}$. Define $Q$ to have entries $-P^c_{ij}$ on these pairs, zero elsewhere, and $f_{ic}=Lu_i^c$. The matrix constructed in `matrix()` is

$$
A=S^2Q+S(f\mathbf1^T+\mathbf1 f^T)
-T(SC-b\mathbf1^T)^T(SC-b\mathbf1^T).
$$

For a simplex vector $p$ use mass variables $x=Sp$. Then $p^TAp=F(x)=x^TQx+2 f^Tx-T\|Cx-b\|^2$. The verifier checks $0.99L\le P^c_{ij}\le1.01L$ and $|u_i^c|\le L/100$. Thus $\|Q\|_2\le 4L$ by absolute row sums.

## Candidate trees and exact reference flows

Choose a tree on the five row nodes. Give its four edges distinct column labels, each retaining both endpoints. For all other columns choose one retained row each, using $q_i$ singletons in row $i$. This gives an incidence tree on 23 nodes with 22 edges.

Orient the row tree away from its centroid. In a tree on five vertices there is a unique vertex whose removal leaves branches of size at most two. The verifier checks this for every generated tree. At the target margins give each singleton mass $L$. For a split column from parent $i$ to child $j$ with child subtree $H$, give $j$ the mass

$$
b'=L-|H|L/5-4\sum_{k\in H} d_k
$$

and give $i$ mass $a=L-b'$. Indeed the residual row demand of the subtree must be met by its $|H|-1$ internal columns and this entering amount. Both masses exceed $L/10$. This constructs a vector $y$ with $Cy=b$ for **every** candidate. The enumeration below produces at least one candidate, so a feasible comparison vector exists independently of any local optimality claim.

## Why no other support can maximize locally

At any local maximum $x$, use the feasible direction $y-x$. The first derivative inequality and the entry bounds give

$$
T\|Cx-b\|^2\le (Qx+f)^T(x-y)
\le 4LS^2+2L^2 S<T.
$$

All margins differ from their targets by less than 1 and are positive. Hence every row and column is occupied. A cycle in the graph of positive entries admits a two-sided alternating motion preserving both margins. Each column traversed adds $2P^c_{ij}>0$ to its quadratic coefficient, contradicting local maximality.

In a connected component with row set $I$ and $j$ columns, its two sides have equal mass. Thus

$$
\left|\sum_{i\in I}(q_i+4/5)L-jL\right|
<23+4\sum_i |d_i|<L/5.
$$

The left side is a multiple of $L/5$, so it vanishes. Reducing the resulting equation modulo five gives $5\mid |I|$. Every component contains a row, hence the support is connected and has exactly 22 entries. At least 14 columns are singletons. No row can hold $q_i+1$ of them because $(q_i+1)(L-1)>b_i+1$. Since the quotas sum to 14, equality holds for all quotas and each remaining column has degree two. Contracting these four split columns gives exactly one of the candidate row trees. This argument includes points with inactive ties or fewer active cells.

## Verification on every candidate face

Let $I$ now denote the 22 active strategies in a candidate, with $C_I$ its incidence submatrix. For a vector $v$ on its tree, delete an edge and subtract the sums of the two types of margins on one side of the cut. This recovers the edge coefficient up to sign. By Cauchy–Schwarz,

$$
\|v\|^2\le 22\cdot23\|C_I v\|^2.
$$

Therefore $G=TC_I^TC_I-Q_{II}\succeq \beta I_{22}$ with $\beta=\lfloor T/(22\cdot23)\rfloor-4L>0$. For any prefix $J$ of the tangent basis of differences with the last active coordinate,

$$
-J^TA_{II}J=S^2J^TGJ\succeq S^2\beta J^TJ\succ0.
$$

This gives positive leading principal minors of the negative projected matrix simultaneously on all these faces.

With $h=(Qy+f)_I$, the supported stationary solution in mass coordinates is explicitly

$$
x_I=y_I+G^{-1}(h-\lambda\mathbf1),\qquad
\lambda=\frac{\mathbf1^TG^{-1}h}{\mathbf1^TG^{-1}\mathbf1}.
$$

It is unique since $G$ is positive definite. The displacement has sum zero, so taking its inner product against the stationarity equation yields
$\|x-y\|\le\|h\|/\beta\le100L^2/\beta<L/10$. The solution is positive on $I$ and $p=x/S$ solves the required bordered system.

For an absent cell $e$, add one on it and alternate signs on the tree path between its endpoints to form $D_e$. This preserves every margin and the mass. The corresponding cycle has at most 23 edges, so $\|D_e\|<5$. The change in the half derivative from reference to stationary point satisfies

$$
|D_e^TQ(x-y)|\le5\cdot4L\cdot100L^2/\beta<1.
$$

At the reference point all such derivatives are integers. At the stationary point their signs are the signs of the inactive payoffs minus the common active payoff, since all supported payoffs are equal and $D_e$ has just one outside entry.

### Computing the signs

Choose row potentials $v_i$ so that $v_i+(Qy+f)_{ic}$ is constant among active rows in each column. Set the centroid potential to zero. The split from $i$ to $j$ in column $c$ gives

$$
v_j-v_i=L(u_i^c-u_j^c)+P^c_{ij}(a-b').
$$

For its remaining row $k$, the reference half derivative is

$$
g=v_k-v_i+L(u_k^c-u_i^c)+P^c_{ij}b'-P^c_{ki}a-P^c_{kj}b'.
$$

The potentials and column constants cancel on the alternating cycle. For a singleton in row $i$, the analogous expression is $v_k-v_i+L(u_k^c-u_i^c)-P^c_{ki}L$. The verifier checks the potential range is below $0.9L^2$ on every completable labeled placement, so the latter is at most $(0.9+0.02-0.99)L^2<0$. It verifies every split gap is nonzero. All signs therefore persist. Each placement with no positive gap contributes one strict local maximum per completion, by strict complementarity and negative tangent curvature. A positive gap gives a profitable feasible direction. There are no undecided zero gaps.

## Labeled enumeration and independent checks

The 125 Prüfer words generate 125 distinct row trees. For each, `placements` assigns all possible distinct labels to the four ordered edges, respecting the masks. With split labels $F$, the number of singleton completions is

$$
[z_0^{q_0}\cdots z_4^{q_4}]\prod_{c\notin F}\left(\sum_{i\in\mathrm{rows}(c)}z_i\right).
$$

The recurrence `completions` removes one labeled column and decrements one positive quota. Every completion is unique because a support determines the split columns, their row pairs and all singletons. The row potentials, the split gaps and the uniform singleton estimate used above hold for every completion in the class.

| Positive split gaps | Completable split placements | Completed supports |
|---:|---:|---:|
| 0 | 74,786 | 3,021,783,856 |
| 1 | 2,773 | 111,334,360 |
| 2 | 13 | 488,168 |
| Total | 77,572 | 3,133,606,384 |

For every row tree, `direct` takes a concrete passing support, constructs the full projected system directly from the entries of $A$ and performs fraction-free Bareiss elimination. The successive pivots are its leading principal minors. Back substitution scaled by the determinant checks positive masses, equality of all active payoffs and strict inequalities at every other strategy. No numerical tolerances are used in the certificate.
