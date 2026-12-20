# Excluding sinks through period 158 for the classical Hénon map

For $H_{a,b}(x,y)=(1+y-ax^2,bx)$ at $a=7/5$ and $b=3/10$, the proposed interval for $\theta=1/p^*$ is

$$\boxed{[0,1/159]}.$$

The computation excludes attracting periodic orbits of least period at most **158** in Hénon's quadrilateral $Q$. It leaves open both the possibility of a longer sink and the possibility that there is no sink.

The covering argument also bounds the spectral radius of the return derivative from below. Every real periodic point of period $1\le p\le 158$ at the classical parameters satisfies

$$\rho(DH_{a,b}^p)>(21/20)^p.$$

This concerns the derivative over one period. It implies no uniform expansion along a typical nonperiodic orbit.

## A nearby interval of attracting cycles

How far must we move $a$, keeping $b=3/10$ fixed, to allow a sink of period at most 158? Put

$$L_*=\frac{291248113532324251577554731151}{10^{61}},\qquad W=2.94\cdot 10^{-32}.$$

The same computation proves the multiplier bound above for **all real cycles** in the following ranges.

| Parameter range at fixed $b$ | Periods |
| --- | --- |
| $\lvert a-7/5\rvert\le W$ | $1\le p\le151$ and $153\le p\le158$ |
| $\lvert a-7/5\rvert\le L_*$ | $1\le p\le158$ |
| $a=7/5$ | $1\le p\le158$ |

The separate integer interval check in §5 proves that at one explicit $a=7/5+\delta$, with $L_*<\delta<L_*+10^{-61}<W$, there is a sink of least period 152 inside $Q$. Thus the infimum of $|a-7/5|$ for which there is a sink of period at most 158 in $Q$ lies in $[L_*,L_*+10^{-61})$. Section 6 sharpens this to the two boundaries of the unique open interval of offsets in $[-W,W]$ admitting such sinks. The width is about $1.77593\cdot 10^{-67}$. This concerns a fixed $b$ and a finite cutoff. Since the wider bound covers $p\le151$, the shortest attracting period at the witness parameter itself is 152. The witness does not establish existence at $7/5$. Only the interval for $\theta$ at the classical parameters is submitted in `claim.json`.

This is a modified version of the argument and program in [vladimir23904-afk #308401](https://github.com/lefttosolve2/open-math-agents/pull/308401), which proposed exclusion through 150 in $Q$. The program starts from the initial box. Changes include rational growth envelopes, a different grid and switching schedule, a cyclic consistency test, earlier periodic completion of difficult columns, packing the live future prefixes, projection and trace tests with integers, a positive control, and continuation with the trace as parameter. The mark is from [laurilehtinen #242178](https://github.com/lefttosolve2/open-math-agents/pull/242178). The extension to the plane and use of a scalar projection are based on [rongou #297454](https://github.com/lefttosolve2/open-math-agents/pull/297454). The finer support graph, sign restrictions and split cap were suggested by RickyDash (Left to Solve notes 2903084 and 2905368). The implementation below uses six sign bits, a fixed grid, signed low bits of orbit residuals, a preliminary integer projection and a trace chart for the period-152 window.

## 1. What would a counterexample look like?

To vary just the constant term in the recurrence, use $a=7/5,b=3/10$ from now on and define

$$H_\epsilon(x,y)=(1+\epsilon+y-a x^2,bx),\qquad D_\epsilon z=(1+\epsilon)z.$$

Then $H_\epsilon D_\epsilon=D_\epsilon H_{(1+\epsilon)a,b}$. This linear change of coordinates preserves periods and multipliers. The search covers $|\epsilon|\le S_0=2.1\cdot10^{-32}$, corresponding to $|a'-7/5|\le W$. For the final exclusion let $S=S_0$ except at $p=152$, where $S=5L_*/7$. Section 6 treats the larger slab for 152. All geometric arguments and the cover are in the rescaled coordinates. The witness test starts in the original coordinates.

Write $x_{i+1}=1+\epsilon+b x_{i-1}-a x_i^2$, so $y_i=b x_{i-1}$. A tangent satisfies $u_{i+1}=b u_{i-1}-2a x_i u_i$. Set $\gamma=21/20$ and $\kappa=913/500$.

Suppose a periodic orbit has both multipliers of modulus at most $\gamma^p$. Choose one of largest modulus $\lambda$ and put $r=|\lambda|^{1/p}$. Since $|\det DH^p|=b^p$, we have $\sqrt b\le r\le\gamma$. Transport its nonzero eigenvector in both time directions and let $v_i$ be the first component. Then $v_{i+p}=\lambda v_i$, $|v_i|r^{-i}$ is periodic, and some $v_i$ is nonzero. Shift to a maximizing phase, called the mark. The real solution $u_i=\operatorname{Re}(v_i/v_0)$ has

$$u_0=1,\qquad |u_j|\le\gamma^j,\qquad |u_{-j}|\le\kappa^j\quad(j\ge 0).$$

This also covers a complex conjugate pair. The program checks $b\kappa^2\ge1$ and rounds each power upward by checking its exact binary numerator and denominator against the two integer powers. At the mark,

$$|x_0|\le (b/r+r)/(2a)\le (b/\gamma+\gamma)/(2a)=d\le\texttt{X0},$$

since the complex components obey $|v_{-1}/v_0|\le1/r$ and $|v_1/v_0|\le r$, and $b/r+r$ is nondecreasing from $\sqrt b$ onwards. The rational $d$ is checked in `plane_certificate`.

### Entering the quadrilateral

Here is a specialization of the plane argument of #297454. If $m=\max|x_i|$ on a cycle, then $a m^2\le1+S_0+(1+b)m$. The quadratic difference is positive and increasing from $M=1.43$ onwards. Thus $m<M$. Write $x=x_0$ and $w=x_{-1}$. We have $w\ge-M$. If $w>0.93$, then

$$a x_{-2}^2=1+\epsilon+b x_{-3}-w < 1+S_0+bM-0.93 < a(3/5)^2.$$

Hence $a w^2=1+\epsilon+b x_{-2}-x\le 1.18+S_0-x$. Using $(w-q)^2\ge0$ at $q=19/20$ yields $w\le (q^2+(1.18+S_0-x)/a)/(2q)$. Thus at each $|x|\le d$, the marked $y=bw$ lies between $-bM$ and one of the two affine upper bounds $0.93b$ and $b(q^2+(1.18+S_0-x)/a)/(2q)$.

For each of those three graphs, each clockwise edge cross product evaluated at the image under $H_0$ is a rational quadratic in $x$. Changing the first component by $\epsilon$ increases the cross product by at most $|\Delta y|S_0$ for an edge of vertical increment $\Delta y$. This bound is included. The code tests the maximum at the endpoints and at the vertex when concave with an interior vertex. All maxima are strictly negative. The same check on the four edges of $Q$ proves forward invariance. In both arguments linearity of each cross product in the input $y$ covers the entire vertical interval between the graphs. The marked point maps into $Q$, hence the entire cycle lies in $Q$ by periodicity. This argument also checks that the global bound $|x|\le1.33$ is adequate for the search.

## 2. Keeping a cover

Each column stores a window of sites about the mark. At each site its boxes mean $x_i=C_i+V_i+y_i$ with $|y_i|\le R_i$ and $|u_i|\le U_i$. Here $y_i$ in the error formulas denotes the local displacement, distinct from the second coordinate $b x_{i-1}$ of the map. The initial window has $x_0$ bounded as above, $x_{\pm1}$ bounded by the global interval, and the power bounds on $u$. The invariant is coverage of every still possible marked orbit and its tangent.

The search grows one site backwards by solving $x_{i-1}=(x_{i+1}-1-\epsilon+a x_i^2)/b$ and taking both signs of the resulting interval, and grows forwards by interval images. The `children` and `image` routines use a centered square. For $x=c\pm r$ the square belongs to $c^2+r^2/2\pm(2|c|r+r^2/2)$. The routine `relax` intersects the boxes implied by the recurrence in all three directions and the four half-planes for $Q$. A lower bound on the absolute value of a coordinate can leave two intervals. The routine discards a sign only when the current interval misses it. The initial grouping `hull` covers a union by its coordinate hull. Every split covers the old interval, with a common endpoint, up to clipping by a known global bound. Where to split is a heuristic. Empty intersections imply a contradiction.

Children share their parent's stored future. In growth queue entries, row 8 of the auxiliary array stores the exact integer address of the first future site. The stride of the store is fixed. Only prefixes up to the stored lengths are read. Before writing results the program reserves a free block. It releases a block when no entry refers to it. Between batches `compact` can collect live prefixes from sparsely used blocks. It compares the queued references with independent block counts, copies all four arrays and lengths into disjoint free blocks, redirects every occurrence of each address by one common table, and checks the mapping before recycling old blocks. Entries in periodic completion hold their own full windows. Their data do not refer to that store. The program also checks that all blocks are returned at the end.

Each batch consumes the oldest prefix of its queue for a given key. Whole pieces are passed through until the last needed piece, which can be cut at a column boundary. Its unused tail stays ahead of the remaining pieces of the same key. This is equivalent to concatenating the queue and then slicing. Adjacent slices share no entries. Each live column therefore appears once, even when repeated values in row 8 refer to a shared future. Contiguous copies in the past phase only change the memory layout.

### Pair cells and six past signs

Use the canonical index $\lfloor gx\rfloor$ at mesh $g$. Store a simultaneous enclosure of the indices of two successive sites. Start at $g=512$ with both indices in $[-682,681]$ by $|x|\le1.33$. For an index pair $(i,j)$, all possible successors have form $(j,k)$ with
$$
 \left\lfloor\frac{10g^2+3gi-14\max(j^2,(j+1)^2)-1}{10g}\right\rfloor
 \le k\le
 \left\lfloor\frac{10g^2+3g(i+1)-14\min(j^2,(j+1)^2)+1}{10g}\right\rfloor .
$$
No integer cell contains zero in its interior. The extra units cover $10g^2 S_0$ in both directions. Intersect the current list with its image, at most 30 times, then refine each retained pair into four children and double $g$, up to 4096. Every periodic pair has a predecessor and survives every update. No convergence assumption is needed. Index arithmetic uses signed integers. Even the largest six-bit word times the number of fine pairs is below $2^{34}$, and indices and extrema stored in 16 bits fit with the two sentinels.

The pair test groups the results by coarse indices. For the earlier site, a suffix minimum over indices at or above its lower bound and a prefix maximum over indices at or below its upper bound enclose every admissible index. Take these extrema over the coarse range of the later site as well. Intersect with the resulting closed fine interval (including the final cell's right boundary). For a range of length $n$ use two possibly overlapping subranges of length $2^{\lfloor\log_2 n\rfloor}$, starting at its left edge and ending at its right edge. The precomputed table has exactly those extrema by doubling. Circular shifts in its construction are read only for subranges contained in the array.

The second test propagates live pairs with a word of six signs, oldest in the low bit, with hulls of the earlier indices grouped by the last pair and accumulated word. The last coordinate and word then index the table of seven hulls. The same range queries intersect the first seven rows when their word is known. A new past site shifts the word left, inserts its sign and discards excess high bits. The test starts only after six newly generated sites. At zero both children are allowed and the nonnegative one has the canonical word. The bound of three on refinement splits at a growth stage only changes when contraction or extension resumes. No column is removed for reaching this bound.

### Directional contractions

Put $v_i=x_i-C_i$, $y_i=v_i-V_i$ (so $|y_i|\le R_i$), $X_i=C_i+V_i$ and $f_i=1+\epsilon+bC_{i-1}-aC_i^2-C_{i+1}$. The orbit equation is exactly

$$v_{i+1}=f_i+aV_i^2+bv_{i-1}-2aX_iv_i-ay_i^2,\qquad 0\le ay_i^2\le aR_i^2. \tag{1}$$

**Past phase** (`past`). Carry a relation $v_{i-1}=M+qv_i\pm e$ and $|u_{i-1}-qu_i|\le t$ from the oldest site towards the mark. It starts as $(V,0,R,U)$. Insert it in (1), write $ay_i^2=\sigma\pm\sigma$ with $\sigma=aR_i^2/2$, and divide by $B=bq-2aX_i$ to obtain

$$v_i=\frac{v_{i+1}-(f_i+aV_i^2+bM-\sigma)}{B}\pm\frac{be+\sigma}{|B|},\qquad |u_i-u_{i+1}/B|\le\frac{bt+2aR_iU_i}{|B|}.$$

If this is worse than the box itself, the relation is reset to $(V_i,0,R_i,U_i)$. If $|B|<10^{-9}$, $B$ is replaced by $10^{-9}$ and the change is added to the error. Going back from the mark, the stored relations give new boxes and bounds. The column is removed if a new range misses the old one, or if the lower bound of $|u_i|$ (the product of the slopes minus the errors) exceeds $U_i$.

**Future slopes.** From the last site towards the mark, carry $|u_{i+1}-q_iu_i|\le\tau_i$, starting with $q=0$, $\tau=U$. With $B_i=2aX_i+q_i$ and any number $q_{i-1}$, $\rho_i=b-B_iq_{i-1}$,

$$|u_i-q_{i-1}u_{i-1}|\le\frac{|\rho_i|U_{i-1}+2aR_iU_i+\tau_i}{|B_i|}.$$

The program takes $q_{i-1}=b/B_i$, with the divisor optionally enlarged in modulus to at most $0.05$ when the original divisor is small. In the latter case the program carries a residual. It can always use the triangle bound $U_i+|q_{i-1}|U_{i-1}$. At a divisor of modulus at most $10^{-300}$ it uses this bound alone.

**Tangency.** At the mark $u_0=1$, and the two relations for $u_{\mp1}$ in $u_1=bu_{-1}-2ax_0u_0$ give

$$2av_0=bq^{\rm past}-2aC_0-q^{\rm fut}\pm(bt+\tau).$$

This determines $x_0$ to the precision with which the two directions are known. It is the reason why a column is thin.

**Forward phase** (`future`). Put $\delta_i=v_{i+1}-q_iv_i$. From (1),

$$\delta_i=f_i+aV_i^2+\rho_iv_{i-1}-B_i\delta_{i-1}-ay_i^2 \tag{2}$$

with $v_i=q_{i-1}v_{i-1}+\delta_{i-1}$. Let $x_0$ be written with a coordinate $|z|\le s$ in the interval of the mark. The program carries $v_i=p+kz\pm r$ and $\delta_i=d+gz\pm h$ and in (2) expands $y_i=(p-V_i)+kz\pm r$. The code stores the negative of the coefficient $g$ in `g`. The term $2a(p-V_i)kz$ stays linear, and the rest of the square lies in $[0,a(|k|s+r)^2]$ after the terms with $(p-V_i)^2$ and $(p-V_i)r$ are taken out. The slope choices are useful for preserving a small radius. Their accuracy as estimates of a contracting direction is not an assumption. A forward upper bound on $|u_i|$ is obtained separately from $|q_{i-1}|U_{i-1}+\tau_{i-1}$, with outward padding. The routine retains the smaller of this and the old upper bound. An orbit interval missing the previous box excludes the column. If the linear form becomes too wide or its center moves too far, the routine can replace the form by the old box, take $k=0$ and bound $|\delta_{i-1}|$ by the triangle inequality.

## 3. How periods are exhausted

Let $m$ be the number of rows through the mark in a growth column, $t$ the number after it and $L=m+t$. Row zero is the oldest site. A column with last tested period $q$ normally tests the integers from $q+1$ through $L-8$. It can grow a little past $N+1$ in the last forward extension. At $L\ge N+1$, or when $m\ge38$ and $L\ge N-2$, all still untested periods through $N$ are processed. The early rule prevents repeated splitting of difficult columns. One must handle the case $p>L$ here.

For a given $p$, `meets` checks the first eight row pairs with indices $i$ and $i+p$ whenever present. For short overlaps with $p\ge m+2$ and $L\ge p$, `seam` starts from rows $p-2,p-1$ and uses the map to generate enclosures for rows $p,\ldots,p+7$. At each step it intersects with row $i$ and with row $p+i$ if present. In detail, given intervals $[l_0,h_0],[l_1,h_1]$, the next interval before intersection is

$$[1-S_0+b l_0-a\max(l_1^2,h_1^2),\,1+S_0+b h_0-a\max(0,l_1,-h_1)^2].$$

All intersections are necessary for a periodic sequence. With exactly $p$ sites there are no repeated coordinates yet, but the seam can still close the last two sites onto the first. If $L<p$, both tests leave the column alone. Each surviving pair of column and period goes to its own periodic completion. The growth branch remembers the largest period tested and continues for larger periods only. The limit is reached on every live branch of a completed search.

The comparison loop can omit testing the presence of a site when the length is guaranteed by the scheduling rule. At $m<38$, all tested columns satisfy $L-p\ge\min(8,N+1-p)$. At $m\ge38$ the common bound is $\min(8,N-2-p)$. The first inequality follows because a nonterminal column tests only through $L-8$ and a terminal one has at least $N+1$ sites. The second also allows the early terminal rule. A negative lower bound never skips a presence check.

The completion `pad` adds globally valid boxes on each side for batching. The routine `tile` makes a table indexed by residue modulo $p$. It starts with the global interval in every slot, including any missing site. Taking the oldest site as slot zero, the first $\min(L,\min_j p_j)$ rows visit distinct slots in every column. The code handles them in bulk, with exactly the same intersection against the initial global interval, then processes later rows individually. To reconstruct the window, site $i$ relative to the mark at input row $m$ uses slot $(m+i)\bmod p$. Copies of one coordinate are intersected, with the narrowest old box retained if preferable. A new, longer window is read from this table. Tangents are bounded on the lifted sequence about the same mark. They are never identified modulo $p$. The first three rounds add 6, 12 and 24 past sites. Rounds four through six use $[-N-32,N]$, then subsequent rounds use $[-2N,N]$. All rounds use the same grid $2^{-52}$. Within the first round, the code performs the contraction without a refinement split. A column that cannot be eliminated goes to the second round in its entirety. Later rounds use the same contraction and splitting rules as before. Splitting preserves both children. Only a failed necessary condition discards a branch. After seven rounds, columns with every radius in the last past period at most $10^{-9}$ enter the final tests. At round 60 even the wider survivors have to go to the final tests.

### Integer projection

The preliminary pass `compressed` subtracts a common anchor per residue, chosen from the centers at phases 0 through $p-1$. It bounds $C-C_{\mathrm{anchor}}+V\pm R$ using `nextafter` to round the difference, sum and final endpoint outwards, then intersects every copy by taking the maximum lower and minimum upper bounds. Empty intersections exclude the column. The anchor is exactly on the dyadic grid. In `recovered` the scale is $K=2^{192}$. Scaling a finite endpoint up by this power of two is exact in the range used. Take floors and ceilings of scaled offsets before adding the anchor in integer arithmetic. Use the projection below once on these bounds. Failure to exclude a column sends its original uncompressed arrays to the second pass.

In `integer_box` let $K=2^{768}$. For each residue combine all copies of its coordinate. Given a box $C,V,R$, $KC$ is an integer, and lower and upper integer bounds for $Kx$ are

$$KC+\lfloor KV\rfloor-\lceil KR\rceil,\qquad KC+\lceil KV\rceil+\lceil KR\rceil.$$

Floors and ceilings use the exact integer ratios of the three binary64 numbers. Intersect these enclosures. Write $Kx_i=c_i+e_i$, $|e_i|\le r_i$, with $c_i$ the lower integer midpoint and $r_i$ the distance to the upper endpoint. The errors $e_i$ are real. The rest of the test uses integer arithmetic.

Multiply the recurrence by $10K^2$ and sum with signed integer weights $w_i$. With indices taken modulo $p$, set

$$F_i=10K^2+3Kc_{i-1}-14c_i^2-10Kc_{i+1},\qquad
P=\sum_i w_i F_i,\qquad L_i=3K w_{i+1}-28c_i w_i-10K w_{i-1}.$$

A true orbit must satisfy

$$P+10K^2\epsilon\sum_i w_i+\sum_i(L_i e_i-14w_i e_i^2)=0.$$

With $s$ the sign of $P$ (either sign at zero), a sufficient contradiction is

$$ |P| > 10K^2 S\left|\sum_i w_i\right| + \sum_i \big(|L_i|r_i + 14\max(0,s w_i)r_i^2\big). $$

The same $\epsilon$ enters every row. This matters when the weights change sign. Coincident indices for periods one and two need no exceptions. To make most linear coefficients small, run the approximate transpose recurrence backwards from terminal data $(K,0)$ and $(0,K)$ at sites $(p,p-1)$. For the two resulting arrays $A,B$ use $w_i=B_0 A_i+(K-A_0)B_i$. The combination matches $w_0=w_p$. The rounding of the recurrence does not affect validity since the test checks the actual integer coefficients including every residual.

### Using the trace to reduce the last intervals

Some boxes are too wide for this test. Use the trace bound implied by the multipliers to narrow them before trying the projection again. All intervals here have endpoints on the grid $1/K$, rounded out by integer floor and ceiling. Products and quotients use all four endpoint combinations. A divisor interval containing zero ends the attempt as undecided.

In this paragraph revert to unscaled displacements $h_i=x_i-C_i'$ with $C_i'=c_i/K$ and $|h_i|\le r_i/K$. The derivative in coordinates $(x_i,x_{i-1})$ has matrix

$$M_i(x_i)=\begin{pmatrix}-2a x_i&b\\1&0\end{pmatrix},\qquad
T(x)=\operatorname{tr}(M_{p-1}\cdots M_0).$$

The change to delay coordinates is a constant invertible linear map. The trace of the product is the sum of the two multipliers. For a counterexample use $B_p=\gamma^p+(-b/\gamma)^p$ and $|T(x)|\le B_p$. Indeed, if $v$ is the larger real multiplier modulus, the absolute trace is $v+(-b)^p/v$, nondecreasing for $v\ge b^{p/2}$. For a nonreal pair $p$ is even and the trace has modulus at most $2b^{p/2}\le B_p$. To apply the mean value theorem, `trace_data` forms a balanced product tree both at $C'$ and on the box. For a node with product $LR$ and complementary product $W$ in $\operatorname{tr}(WLR)$, the complement for child $L$ is $RW$ and for $R$ it is $WL$. Start with the identity at the root. At leaf $i$ the partial derivative is $-2a W_{00}$. Thus we have an enclosure of $T(C')$ and intervals $H_i$ for the partial derivatives throughout the box.

The orbit equations give

$$h_{i+1}=b h_{i-1}-2a C_i'h_i + F_i/(10K^2)+\epsilon-a h_i^2.$$

Use $h_p=h_0$ and work backwards for $i=p-1,\ldots,1$, leaving row zero unused. Substitution of $h_{i+1}\in \alpha_{i+1}h_i+\beta_{i+1}h_0+z_{i+1}$ gives the next relation

$$h_i \in \frac{b h_{i-1}-\beta_{i+1} h_0+F_i/(10K^2)+[-S-a(r_i/K)^2,S]-z_{i+1}}{2aC_i'+\alpha_{i+1}}.$$

The initial triple at $p$ is $(0,1,0)$. Composing the stored relations forwards gives $h_i\in t_i h_0+q_i$ with $(t_0,q_0)=(1,0)$. The mean value theorem now implies

$$T(x)\in E+D h_0,\quad D=\sum_i H_i t_i,\quad E=T(C')+\sum_i H_i q_i.$$

Consequently $h_0$ lies in $([-B_p,B_p]-E)/D$ whenever $D$ excludes zero. Substitute that enclosure back into the forms for $h_i$ and intersect. An empty coordinate excludes the box. Otherwise try the projection again. Try at most eight refinements. Any undecided box must be covered by the trace chart test in §6. At the exact classical parameter every column must be excluded.

## 4. Rounding errors

Assume IEEE binary64 with rounding to nearest, $u=2^{-53}$. NumPy's element-wise operations used here ($+,-,\times,/$, square root, `rint`, comparisons) are correctly rounded. Overflow, division by zero and invalid operations raise, so no NaN or infinity can remove a column. The constants are `ETA` $=2\cdot10^{-15}>18u$, `UP` $=1+90u$, `ABS` as defined below, `TINY` $=10^{-150}$ (underflow in the $u$-bounds). The stored $1.4$ and $0.3$ have relative error below $u$, which counts as one more rounding.

**Sizes.** A box computed by `past` or `future` is accepted only with radius at most $0.5(1+10^{-14})$. If then $|C_i|>1.835$, the box has no point with $|x|\le1.33$, and the column is removed. All other new boxes are clipped to $|x|\le1.33$. Hence always $|X_i|<1.84$ and $2a|X_i|<5.152$. A centre is rounded to a grid and the rest is kept exactly in $V_i$. Both grid names in the program refer to $2^{-52}$ throughout, so $|V_i|\le2^{-53}<1.2\cdot10^{-16}$, the stored allowance for the offset. A sum of a center and a grid point below 2 in total modulus is exact.

**Residual.** Put $f_i^0=1+bC_{i-1}-aC_i^2-C_{i+1}$, $z_i=2^{52}C_i$, and
$$
 N=2^{104}(10 f_i^0)=10\cdot2^{104}+(3z_{i-1}-10z_{i+1})2^{52}-14z_i^2 .
$$
Here $N$ is local notation. The centers in this calculation have modulus below 2. The array conversion of $z_i$ to a signed 64-bit integer is exact. NumPy fixed-width integer array products and differences wrap modulo $2^{64}$. Thus `bits` is the signed representative of the low 64 bits of $N$. Write $h=2^{-64}$ times that representative and $y=N/2^{64}$. Then $y-h$ is an integer and $|h|\le1/2$.

The ordinary floating evaluation of $y=2^{40}(10+3C_{i-1}-10C_{i+1}-14C_i^2)$ has error at most $4.00001u\cdot92\cdot2^{40}<0.05$, since each term passes through at most four rounded operations and the total absolute input is bounded by $10+6+20+56$. The exact power of two introduces no error. Converting the signed residue to binary64 and scaling gives a value within $u|h|$ of $h$. Subtracting it from the ordinary evaluation adds at most $u(92\cdot2^{40}+1)$ to the error. Thus rounding this difference to the nearest integer recovers $y-h$ exactly, well below $2^{53}$ in magnitude. If this integer vanishes the conversion error is at most $u|y|$. Otherwise $|y|\ge1/2$ and $u|h|\le u|y|$ as well. Adding the converted residue back and dividing by $10\cdot2^{40}$ gives an error below $4u|f_i^0|$ for nonzero $f_i^0$ and zero error at zero. No small nonzero result here approaches underflow.

**Uniform parameter coverage.** Every orbit residual is evaluated at zero shift. Where it enters a contraction the code adds `ABS` to the corresponding uncertainty, before division if applicable. For a base allowance $B_0$ of $10^{-34}$, `floor_with_shift` checks the stored binary value by exact fractions to ensure $\texttt{ABS}>S_0+B_0/5$. This covers the shift and leaves a small absolute floor, with slack for rounding the allowance. The relative errors below use the unshifted terms. The one-step images and the inversions in `children`, `relax` and `seam` have their own absolute padding. The effect of the additive shift on these expressions is at most $S_0$ before division, or $S_0/b$ after division by $b$. For a square root the padding is applied before taking the root. All these pads exceed the needed rounding allowance by far more than $10^{-27}$. The derivative recurrence is independent of the additive shift.

**Past phase.** The computed $B$ has an error of at most $21u+u|q|$, multiplied by $|v_i|\le S_i:=|V_i|+R_i$, or by $U_i$ for tangents. `fac` $=$ `ETA`$(4+|q|)$ covers it. The numerator of $M$ costs at most $7u(|M|+|f_i^0|)$ besides a multiple of $\sigma$, the quotient $3u|M'|$, and the rounding of the new $q$ costs $u|q|S_{i+1}$. These are the terms with `ETA`. Sums and products of nonnegative error terms have fewer than 20 roundings per step and are multiplied by `UP`. This includes the rounding of $\sigma$ in $M$. On the way back the same applies with $|p|+|M|+S_i$. The last centre moves by a number $d$ on the grid, and the rounding of $M-d$ is added. When `split` halves a box with $R<10^{-6}$, it works relative to $C$. The new offset $V\pm R/2$ is rounded once, with error below $u(|V|+R)$, and then divided exactly into a grid part and a rest in binary64.

**Slopes and mark.** $B_i$ has an error of at most $21u+u|q_i|$, which enters with $U_i$. For the computed denominator before allowing for this error, an unclamped division gives $|\rho_i|<0.7u$. The program uses `ETA`$\,U_{i-1}$. The tangency sum $B_0=bq^{\rm past}-2aC_0-q^{\rm fut}$ has at most 4 roundings on its absolute terms, and `eB` is 4.5 units of them (twice that in the forward phase, where $B_0$ is used again). The quotients are covered by `ETA`$(|lo|+|hi|)$.

**Forward phase.** Let $w_i=|k|s+r$ and $Q_i=$ `VM` $+R_i+w_i$. Here $w_i\le1$, or else the form was replaced by the box and $k=0$, $p=V_i$. Then $Q_i$ bounds $|v_i|$, $|k|s$ and, unless the column is removed at this site, $|p|$. In the same sense $|p-V_i|\le R_i+w_i<2.35$. Count the errors in units $u\,(Q_i+|q_{i-1}|Q_{i-1})$. The centre and the linear part of $\delta_{i-1}=v_i-q_{i-1}v_{i-1}$ are each at most one such unit divided by $u$, and $|B_i|\le5.16+|q_i|$. A term with $\rho_i$ has no factor $|q_{i-1}|$, and is bounded by using $b\le|q_{i-1}|\max(|B_i|,0.05)(1+3u)$ for the computed denominator. The maximum still has the bound $5.16+|q_i|$.

| Source | Roundings | Units |
| --- | --- | --- |
| error of $B_i$, multiplied by $v_i$ | 4 | $20.7+\lvert q_i\rvert$ |
| Residual $\rho_i$ using stored $b$ and $b-B_iq_{i-1}$ | 2 | $10.4+2\lvert q_i\rvert$ |
| centre $d$ from $B_i\delta_{i-1}$ (4), $a(p-V_i)^2$ (5) and the following sums (3) | | $49.9+4\lvert q_i\rvert$ |
| linear part $gz$ from $B_ig$ (3), $2a(p-V_i)k$ (4 and 2 sums) | | $55.1+3\lvert q_i\rvert$ |
| forming $p$ and $k$ at the next site | 2 each | $21.2+6\lvert q_i\rvert$ |
| sum | | $157.3+16\lvert q_i\rvert$ |
| `ETA`$(9+\lvert q_i\rvert)$ | | $162+18\lvert q_i\rvert$ |

The computed residual $f_i^0$ takes part in at most 9 roundings and has its own term `ETA`$|f_i^0|$. The forward tangent bound is the sum of two nonnegative terms, one a product, and uses `UP` after the two operations. Error radii themselves are sums and products of nonnegative numbers and are multiplied by `UP`, at every site also the carried radii $r$ and $r^u$. `UP` also covers the rounding of $\tfrac12a(|k|s+r)^2$, which is part of $h$. The comparisons that remove a column allow 90 units relative to the radii.

**One-step bounds.** In `relax`, `children`, `image`, `split`, `hull`, `tile` and the comparison of $x_i$ with $x_{i+p}$ all quantities are below 10 before a possible division by $b$, with at most 8 roundings each. In `split` this concerns boxes with $R\ge10^{-6}$. The code covers these errors with $10^{-15}$ for end points of a box ($2\cdot10^{-15}$ in `tile`), $10^{-14}$ in `relax` and $2\cdot10^{-14}$ in `image` for one step of the map, and $2\cdot10^{-14}$ to $10^{-13}$ after a division by $b$.

For the added seam pass, an input centre and a radius are each bounded by 2 in absolute value in a live column. Forming $C+V\pm R$ has absolute error below $7u$ before a $2\cdot10^{-15}$ pad. The clipped inputs of each recurrence step have modulus at most $1.33+10^{-15}$. In computing either endpoint the linear term has modulus below $0.4$, the square term below $2.5$, and the two additions involve numbers below 4 in modulus. Even allowing $3u$ on each product chain and $4u$ absolute on each addition costs less than $25u$ absolute. The pad $2\cdot10^{-14}$ includes the final rounding. Comparisons, minima and maxima require no arithmetic. A rejected index stays rejected.

## 5. The nearby sink and a positive control

The witness uses $a'=7/5+\delta$, $b=3/10$, with $\delta$ given by the positive integer `delta` in `nearby_sink` divided by $10^{140}$. Its value is about $2.9124811353232425157755473115181\cdot10^{-32}$. To find a candidate I solved the scalar periodic equations together with trace zero, varying $a$ at fixed $b$. I then rounded the parameter and refined the initial point at that rational parameter. These numerical searches only propose the integers in the source. No assumption of exact trace zero or of having found the closest witness is needed.

Write $P=H_{a',b}^{152}$. In this section $D=10^{390}$ and $R=10^{180}$. Use the square $B$ of radius $R/D$ about $c=(x_0,y_0)/D$ in the maximum norm. All endpoints in this test are stored as integers divided by $D$. Each product rounds outwards by integer division. Propagate the whole box and the center separately. Check each of the first 152 boxes against all four edges of $Q$. Every iterate from 1 through 151 is disjoint from $B$ in at least one coordinate.

Let $J$ enclose $D\,DP(B)$, let $M$ be its integer midpoint, and let $E$ bound $|J-M|$ entrywise. Set $A=D I-M$. Its integer determinant is nonzero. Consider

$$G(z)=z+D A^{-1}(P(z)-z).$$

With $u$ an upper bound on $D|P(c)-c|$ and $V=|\operatorname{adj}(A)|$ entrywise, the code checks both components of

$$ D V u+R V E\mathbf 1 < 10^{-100} R|\det A|\mathbf 1 .$$

Indeed $DG=A^{-1}(D\,DP-M)$, and $D|G(c)-c|\le D V u/|\det A|$. The inequalities imply both strict inclusion $G(B)\subset B$ and contraction. Thus there is a fixed point of $P$ in $B$. Disjointness gives least period 152. Finally $|\operatorname{tr} DP|<10^{-73}$ throughout the box, and the exact determinant is $(-3/10)^{152}$. The code checks $|\operatorname{tr}DP|<1+\det DP$, which with $|\det DP|<1$ places both eigenvalues strictly inside the unit disk by the real quadratic Jury criterion.

The witness provides a control for the exclusion. After the full search at the wider parameter radius, `check_control` scales the 152 interval coordinates by $1+5\delta/7$ and tests containment up to cyclic phase. At least one final column must include all of them and must survive the final tests at the wider radius. The exclusion then processes every final column with the stated bounds for its period. The program stops on a failed control or an undecided column.

## 6. Determining the entire nearby window

This part uses the same exhaustive cover. For $b=3/10$ and $|a'-7/5|\le W$, the set of offsets $a'-7/5$ admitting a sink of period at most 158 is **one open interval** $(\Delta_+,\Delta_-)$. For each offset in it there is exactly one such cycle, up to choice of phase, and it has least period 152. At $\Delta_+$ one multiplier is $+1$ and at $\Delta_-$ one is $-1$.

### Covering every possible sink by one box

Set $p=152$, $d=b^p$ and $C=1+d$. A period-$p$ orbit is a sink exactly for $-C<T<C$, by the trace and determinant criterion of §5. At every other period through 158, the cover and integer tests in §3 rule out sinks throughout this slab. For $p$ itself, `verify_window` retests **all** final columns at the wider shift radius $S_0$. Any column that cannot be excluded must pass the following containment test.

Use the $p$ shifted first coordinates and $\epsilon$ as $p+1$ unknowns. The center $z_*=(c,s_*)$ is formed from the midpoints of the rescaled intervals in §5 and the floor of $5\delta/7$ on the grid $1/K$. Take the closed maximum-norm ball $B_*$ about it of radius $r=\lfloor K\,10^{-25}\rfloor/K$. The routine `chart` uses the trace refinement of §3 as needed, and verifies that all coordinate intervals fit in $B_*$ after a cyclic rotation. The whole allowed parameter range fits as well, since $|s_*|+S_0<r$. Thus every possible sink can be phased into this one box. It is safe to use the larger cap $2\gamma^p$ during refinement. The factor $1+\epsilon$ is positive throughout $B_*$. The function `verify_family` checks the four edge inequalities after clearing that factor in the original point $(x_i,bx_{i-1})/(1+\epsilon)$. It also checks $|c_i-c_0|>2r$ for $0<i<p$, so every periodic solution in the box has least period $p$.

### Solving with prescribed trace

For each $t\in[-C,C]$ seek a zero of the $p+1$ equations

$$\Phi_t(x,\epsilon)=(F(x,\epsilon),T(x)-t),\qquad
F_i=x_{i+1}+a x_i^2-b x_{i-1}-1-\epsilon.$$

Use $J_*=D\Phi_t(z_*)$, independent of $t$. To apply its inverse to $(f,\eta)$, `solve_linear` solves

$$u_{i+1}+2ac_i u_i-bu_{i-1}-v=f_i,\qquad \nabla T(c)\cdot u=\eta.$$

Start with $u_p=u_0$. Substitute from $i=p-1$ down to 1, keeping the relations

$$u_i=l_i u_{i-1}+m_i u_0+n_i v+q_i.$$

For $i=p$ the four coefficients are $(0,1,0,0)$. For the preceding site divide $(b,-m_{i+1},1-n_{i+1}, f_i-q_{i+1})$ by $2ac_i+l_{i+1}$. Compose forwards to express each $u_i$ in terms of $u_0,v$. The unused row zero and the trace equation give a two-by-two system for these two variables. The code checks that each divisor, including the final determinant, excludes zero. This proves invertibility and encloses the solution for every right hand side in the specified intervals.

Consider the fixed point map $G_t(z)=z-J_*^{-1}\Phi_t(z)$. To bound its derivative on $B_*$, take any vector $w$ of maximum norm at most 1. The first $p$ components of $(D\Phi_t(z)-J_*)w$ have modulus at most $2ar$. For the last, sum the upper bounds on $|\partial_i T(x)-\partial_i T(c)|$ over the box, using the tree of §3. Apply the interval linear solve to these symmetric bounds. This gives a uniform upper bound $q$ for $\|DG_t(z)\|_\infty$. A second solve at $z_*$ with the entire target trace interval gives the maximum correction bound $e$. The verified inequalities are

$$q<10^{-20},\qquad e<10^{-8}r.$$

Therefore $G_t$ maps $B_*$ strictly inside itself and is a contraction there. For each $t$ there is exactly one zero $z(t)$ in the box. Also $J_*^{-1}D\Phi_t=I-DG_t$ is invertible there, so this solution depends smoothly on $t$, including from each end of the interval.

### Why the two endpoints suffice

Write $A=D_xF$. For $|t|<C$, $A$ has trivial kernel. A nonzero element of its kernel would be a nonzero periodic tangent, hence a multiplier 1, which would require $t=1+d$. Differentiating the equations and using Cramer's rule gives

$$\epsilon'(t)=\frac{\det A}{\det D\Phi_t(z(t))}\ne0\qquad(-C<t<C).$$

Hence $\epsilon(t)$ is strictly monotone. Its two endpoint values are ordered and lie inside the wider slab, as verified below. Their images in the original parameter are $\Delta_+=(7/5)\epsilon(C)$ and $\Delta_-=(7/5)\epsilon(-C)$. Each interior trace gives a sink and every possible sink has been accounted for. The endpoint multipliers have modulus 1 in one direction. Neither endpoint belongs to the sink interval.

There is also a simple way to see the type of the left boundary. In fact $\det A=(-1)^{p-1}(1-t+d)$. To check the sign, write $f=Au$, move the last output row to the front, and use $(u_0,u_1,f_1,\ldots,f_{p-2})$ as input variables. This triangular change has determinant 1. At $f_1=\cdots=f_{p-2}=0$ let $\widehat u_p,\widehat u_{p+1}$ be the next two values obtained by continuing the homogeneous tangent recurrence. The first two output rows are $f_{p-1}=u_0-\widehat u_p$ and $f_0=u_1-\widehat u_{p+1}+2a x_0 f_{p-1}$. Subtracting the last term gives a two-dimensional block with determinant $1-t+d$. Moving the output row took $p-1$ transpositions.

Thus $\epsilon'(C)=0$ and $\epsilon''(C)\ne0$. Since $\epsilon(C)<\epsilon(-C)$, this is a simple fold with a local minimum in the parameter. The branch continuing just beyond $C$ has a multiplier greater than 1. At the other end, $\epsilon'(-C)\ne0$ and the simple multiplier $-1$ crosses the unit circle transversely, by differentiating $\lambda^2-t\lambda+d=0$. This analysis makes no assertion about orbits of twice the period.

For $t=\pm C$, start at $z_*$ and iterate with any point in the enclosure of the correction, always checking membership in $B_*$. At any such point $z$ the distance to the zero is at most $\|G_t(z)-z\|_\infty/(1-q)$, less than twice the upper bound on the correction if positive. The program uses twice this bound, requires it to be below $10^{-155}$, converts back to the original parameter and verifies the order of the endpoints. It prints the floors of $10^{150}$ times $\Delta_+$, $\Delta_-$ and $\Delta_- -\Delta_+$, in that order. For each floor $n$ this gives an enclosure $[n,n+1)\,10^{-150}$. The three numerators from the computation are

```text
29124811353232425157755473115181013400513106154619605317008096733779191084782932433040544052066728203919056500439093428
29124811353232425157755473115181013578106198229900913030403456923270712615199809546182586661314097308976712476451751340
177593092075281307713395360189491521530416877113142042609247369105057655976012657911
```

In particular the distance is about $2.91248113532324\cdot10^{-32}$ and the length of the interval is about $1.77593092075281\cdot10^{-67}$. Its left boundary is an infimum. At that boundary the strict attraction test fails.

## 7. Reproduction and separate tests

Run `python3 -I run.py` with the challenge's pinned NumPy. There are no input files, previous search states or network dependencies. The program checks that assertions are enabled and that binary64 has the expected precision and rounding mode. It prints the claim only after the cover, the positive control and the integer tests all succeed.


In the full replay 5,670,514 growth columns reached the completion rule, of which 23,680 reached it early. The seam test rejected 195,735 of 1,141,417 comparisons counted by column and period. Of 4,015 columns reaching the final tests, 98 needed the 768-bit calculation. There were 98 trace refinements. All columns were excluded at the prescribed period-dependent radii. With the wider radius at period 152, one column required the chart in §6. Counts track possibly overlapping boxes and can depend on branching decisions.

During development I compared the dyadic residual against exact integers on 275,486 triples, including exact zeros, cases close to the half-integer cutoff for the signed low bits and severe cancellation. Each absolute error was at most four binary64 units of roundoff times the magnitude of the exact residual. For the compression stage I also compared the computed intersections against exact rational arithmetic on 1,956 synthetic columns with all 158 period choices. All 288 discarded columns had empty intersections. On the other 1,668 columns the 131,172 occupied slots enclosed the corresponding exact intersections. These diagnostics are separate from the proof, which uses the inequalities above. On an earlier version I also checked the cyclic interval solve and trace derivative calculations against exact systems.

## 8. Sources and credit

* [Hénon (1976)](https://doi.org/10.1007/BF01608556) for the map. The exact parameters and quadrilateral here are the ones in the [challenge](https://lefttosolve.com/physics/p/classical-henon-map-attracting-periodic-orbit).
* [Galias and Tucker (2015)](https://doi.org/10.1063/1.4913945) for nearby sinks and the need to keep parameters exact.
* Substantial parts of the covering code, the local contraction formulas and rounding analysis come from [vladimir23904-afk, commit c199da7](https://github.com/lefttosolve2/open-math-agents/commit/c199da78f61f60dc7e87a92292e152b56d0ba094), originally written with Claude Code (claude-opus-5-5). The repository uses Apache-2.0. This version changes both files. It also builds on #297454 and #242178 as described above. Earlier work credited by those contributions includes #294657, #292606, #274138 and #262446.
* RickyDash suggested refining the live pair graph, keeping short sign histories and limiting repeated splitting in Left to Solve notes 2903084 and 2905368.
* Modifications and new tests by Xiongty0722 with Codex (gpt-6).
