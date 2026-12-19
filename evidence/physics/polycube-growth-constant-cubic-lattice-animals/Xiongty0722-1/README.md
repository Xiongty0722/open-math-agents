# Counting compatible cubic lifts across overlapping ladders

I obtain the dimensionless enclosure

$$7.436728 \leq \lambda_3 \leq 9.3835.$$

The lower bound improves on the proposal of [treybeathard-jpg, PR 299368](https://github.com/lefttosolve2/open-math-agents/pull/299368) by 0.000010. The upper endpoint is the [permitted bound](https://lefttosolve.com/physics/p/polycube-growth-constant-cubic-lattice-animals) from [Barequet and Shalah](https://doi.org/10.1007/s00453-022-00948-6). The exact value remains open.

Two features of the lift give additional multiplicity. A whole ladder can be coloured in several ways that give connected cubic images. When two ladders overlap we may keep a nonconstant colouring on their shared sites if the displacements agree. We choose a subgraph adaptively using the preceding colours and prove a lower bound on the number of histories by a local inequality. Section 2 contains this construction.

I adapted the projection, contact graph, transition audit, numerical search, dyadic checks and corresponding explanations from [PR 299368 at 2722c55](https://github.com/lefttosolve2/open-math-agents/commit/2722c550ae410faae02a5f690bfc3e4b2293aa6f) under Apache-2.0, including the earlier work of [rongou, revision 8373bf9](https://github.com/rongou/open-math-agents/commit/8373bf98dec91c26f8e8bc33bece6f19aa8a7b6a). Earlier credits appear below. The program constructs all counts from scratch. I used OpenAI Codex (GPT-6), Python and NumPy.

## 1. The graph and the lift

On the integers join two vertices at absolute difference 1, 25 or 31.
For a finite connected set with minimum zero, take a rooted spanning tree
and lift its root to the origin. Replace its signed steps by signed unit
steps along the three coordinate axes, in that order. Each lifted vertex
maps to its original integer under
$$
 \pi(x,y,z)=x+25y+31z.
$$
Distinct vertices therefore remain distinct. The lifted set is face
connected and has the given cardinality. Additional adjacencies are
harmless. A translation of the lift translates its projection by a
constant. Subtracting the least projected integer recovers the original
set. Thus distinct normalized sets yield different fixed polycubes.

### A state records only witnessed connections

Start with position zero occupied and process positions $1,2,\ldots$
in order. After position $L$ the window runs from $L-30$ through $L$.
Positions below zero are vacant. Number the window from 0 to 30 in
increasing order. A state remembers some occupied positions, called
contacts, grouped into blocks. Maintain both of these properties.

* Every contact is really occupied, and members of any one block are
  connected through already occupied sites.
* Every actual component of the occupied history contains at least
  one contact.

Several blocks may lie in the same component. Forgetting a contact
does not remove the corresponding occupied site from the history.
The seed remembers site zero in position 30 by itself.

Suppose $L+1$ is occupied. Its possible previous neighbours are at
positions $0,6,30$. Merge all blocks meeting these positions with
the new site, even if a joining block will immediately lose its last
old position. For a vacancy leave all blocks as they are. Then shift
the window once, losing position zero and moving the new site, if
present, into position 30. If any block disappears, reject that move.
Call the surviving blocks the **literal output**.

The literal update preserves the two properties. Every merge uses
a real edge. Older connections still exist, and any unobserved
connections can only reduce the number of actual components. Each
old component has a represented block, which survives on its own or
through a merge. The new site, when present, has a block as well.

A deterministic move may reject any word, using the absorbing sink
at index zero. To keep a word it must give a legal literal update
and satisfy two further tests.

1. Each destination block is a subset of one literal output block.
2. Each literal output block has a contact retained in the destination.

The first test preserves the witnessed connections. The second
keeps every component represented. By induction both properties
therefore hold along every surviving word. This argument allows the
destination to forget sites and even to split blocks. The proof works
for any choice of moves satisfying the tests.

### Finishing a word

Append the 31 occupied positions $L+1,\ldots,L+31$ outside the
automaton. They form a connected interval. Each contact at position
$t$ in the original integer coordinates is connected to $t+31$ in
this interval. All components therefore join it. The largest
integer in the completed set recovers $L$ by subtracting 31, and
the positions up to $L$ determine the word.

## 2. Compatible lifts on overlapping ladders

Fix the completed integer set $S$. Its minimum is zero. A fixed polycube is considered up to translation alone. Any connected lift with exactly one cell above each integer of $S$ thus determines $S$ by normalizing its projection. It also determines the displacement between any two labelled cells. These displacements will distinguish our lifts.

### Local construction

For an occupied decision at $t$ put $b=t-31$. Use only the retained contacts in the source mask and the new site. The ladder has bottom row $b+j$ and top row $b+25+j$ for $0\le j\le6$. In the program these are bits $j$ and $7+j$ respectively. Bit 13 is implicit. Horizontal steps have length 1 and rungs have length 25. Call the decision marked if the bottom left corner is present and connected to the top right by ladder edges. There are 288 marked masks among the 8,192 possibilities. Unmarked decisions have weight one.

We may select any submask still joining the corners. Use its connected component containing them, called the core. For a core site in column $j$ and row $r\in\{0,1\}$ with colour $z$, use the local coordinates

$$ (j,r,0)+z(-6,-1,1). $$

Their projected offset is $j+25r$. One option colours everything zero. For other options give the bottom left colour zero and the top right colour one, and require both colour classes to induce connected subgraphs in the ladder. The two corners then differ by $(0,0,1)$, so the extra edge of length 31 connects the two classes in the lift. In all options the core is connected. Displacements from the bottom left recover every colour. The program enumerates every subset of the noncorner sites and checks both classes by flood fill.

### Which choices can coexist

Use one translate of the residues $0,10,21$ modulo 32 for $b$. In the full sequence of allowed starts the gaps repeat as $10,11,11$. Consecutive ladders have disjoint integer supports. Starts three or more positions apart differ by at least 32. Only second neighbours can meet, at distance $D=21$ or $22$. Thus the potential intersections form two chains, one per index parity. Missing marks split chains further.

The overlap consists of at most $D-18$ sites in the earlier top prefix and later bottom suffix. They correspond in increasing column order. Denote the incoming and outgoing overlap lengths **in steps** by $d,e$, so the bands contain $d+1,e+1$ sites. For the three residues in order they are $(3,2),(2,3),(2,2)$. An interface profile records occupied core sites of a band and their colours. A constant colouring is represented by zeros on its support, since only differences matter.

Two profiles agree up to translation if the colour difference is constant on their common support. The possible constants are $0,1,-1$, exactly the three tests in **compatible**. The condition is vacuous if there is no common site. Indeed, consecutive common positions along either row have the same displacement along the first coordinate before the colour offset. Thus agreement of colour differences allows all shared cells to be aligned by a single translation, including across gaps.

Process each chain in order. A new core meets at most its immediate predecessor, so there is no further consistency condition. Each connected union of cores now has fixed relative coordinates projecting to the required differences. Contract these connected unions in the integer graph and leave all other vertices as singletons. A spanning tree of this connected quotient exists. Choose one actual edge for each tree edge and translate whole pieces to realize these signed unit steps, with the cell over zero at the origin. Distinct projected labels prevent collisions. Extra adjacencies cause no problem.

### Weights on interfaces

For each of the three roles let $s$ denote an incoming profile, empty at the start of a chain. Let $h(s)$ be a nonnegative integer at most $U=100000$, with $h(\varnothing)=U$. We seek a price $p(c)$ in units of $1/U$ for each marked mask $c$ in that role. For every incoming profile we require

$$
 \max_{K\subseteq c}\ \sum_{f} h(\operatorname{out}(f))
 \ \ge\ (p(c)/U)h(s).
$$

Here $K$ ranges over the permitted submasks with their specified cores. The sum ranges over distinct lift options of that one core compatible with $s$. In particular the program takes a **maximum** over core choices. Adding their counts could count a lift twice. Fix a deterministic maximizer for each input, using the least submask in case of ties.

The program forms all incoming profiles from the possible outgoing top prefixes of the appropriate length, including empty. **prices** evaluates the maximum by removing bits one at a time in increasing mask order. Any permitted submask can be reached this way since adding sites preserves the joining path. The first three updates of $h$ only propose a useful vector. The last call for each role computes $p$ directly by taking the minimum of the downward-rounded ratios over positive input weights. A zero input weight imposes a trivial inequality. All operations are on integers.

Starting with mass $U$, sum $h$ over all partial histories. Each extension multiplies this sum by at least the certified price divided by $U$. Each terminal history contributes at most $U$. Hence the number of lifts is at least the product of these scaled prices. Distinct histories yield distinct fixed shapes. At their first difference the incoming state and chosen core are identical, and the different colourings give different displacements within that core. Equivalently, one can decode in chain order, reconstructing the chosen submask before reading the colours.

### Two directions and 32 translates

There is also a backward calculation. Reflect the entire integer set by $x\mapsto -x$, reversing both ladder rows and exchanging them. This sends a ladder start to $-b-31$ and reverses its 14 bits. Translation back to a normalized minimum is harmless. We reflect the already chosen masks, so the automaton need not run backward. Negating all three cubic coordinates recovers lifts of the original set. Reflection is a bijection on translation classes.

For each direction use all 32 translates. A given marked decision occurs once in each role in that direction. The same total number of lifts dominates each of the 64 estimates and hence their geometric mean. No disjointness between estimates is assumed. For $P_c$ the product of the six integer prices, use the largest integer $K$ satisfying

$$ U^6 K^{64}\le P_c\,q^{64},\qquad q=10^6. $$

The program checks this inequality and the strict reverse at $K+1$. Thus the product of $K/q$ over marked decisions lower bounds the number of lifts of the word. The low seven bits of the contact mask and its six bits at positions 25 through 30 supply the lookup index. There is no wraparound in the arbitrary-precision price computations. The largest $K$ is 1,343,196.

### The weighted operator

Let $E,D$ be the vacancy and occupation maps, with index zero absorbing. Write $w(i)=K_i/q$ for the coefficient of the occupied decision at source $i$, using one on the sink and unmarked sources.


For a nonnegative vector with zero at the sink put
$$
 (Tv)_i=\sum_{j=0}^{30} w(E^j(i))\,v_{D(E^j(i))}.
$$
Each term describes $j$ vacancies followed by an occupation. Each
word ending with its $k$th occupied decision has a unique parsing
into $k$ such groups. The deterministic starting state and transitions
determine the contact masks from that word. Complete the word by
adding the final interval of 31 occupied sites. The word including
the seed now has $k+32$ sites. The completed word has at least
$\prod w(i)$ distinct fixed lifts, multiplying over its $k$ occupation
sources. The completion interval itself gets no bonus. Different
words have disjoint lift sets by projection. Consequently
$$
 A_3(k+32)\ge (T^k v)_{\rm seed}/\max_i v_i
$$
whenever $v$ has a positive seed entry.

The program checks 31 successive vacancy bands, so any sequence of 31
vacancies reaches the sink. Terms going through the sink vanish.
For $p=7436728$, $q=1000000$ the test is $qTv\ge pv$ with a positive
seed entry and a zero sink entry. Since $T$ is order-preserving,
$(T^k v)_{\rm seed}\ge (p/q)^k v_{\rm seed}$. Determinism and the unique
parsing of a word into groups of vacancies terminated by one occupied
decision justify the word expansion above. Taking $(k+32)$th roots
in the count inequality proves the endpoint by the existence of the
growth limit stipulated in the brief.

## 3. Enlarging the finite graph

This section describes the search. The two independent tests in
Section 4 check the resulting arrays in full.

### Direct links and the sixth run

Write $m$ for the number of contacts, $r$ for the number of maximal
consecutive runs and $c$ for the number of pairs of contacts at
distance 25. Such a pair must already be connected. It restricts
the possible partitions of the runs. The inherited search uses the score
$$
 m+2r-\min(c,2)+[c=0].
$$
Here brackets denote an indicator. For each retained partition
the score must fit the following limit.

| Runs | Blocks | Limit |
| --- | --- | --- |
| 1 to 3 | any | 19 |
| 4 or 5 | 1 | 19 |
| 4 or 5 | 2 or more | 18 |
| 6 | 1 through 4 | 18 |
| 6 | 5 | 19 |
| 6 | 6 | 20 |

The catalogue change made in #299368 relative to #296187 is to give one more unit to four- and
five-run masks in one block, and six-run masks with one or two
blocks. In these cases many frontier sites already agree on a
connection. Keeping one more can preserve a later join. The four
increases add 769,398, 2,610,605, 352,009 and 4,858,771 live
rows respectively. No improvement in rate is assumed from this
choice. Every resulting transition and row is checked.

For instance the five-run support $\{0,1,4,5,10,16,25,26\}$
has two such pairs. It scores 16. The support
$\{0,1,4,5,10,16,23,24\}$ has the same run lengths, scores 19
and exceeds the budget if there are two or more blocks. A sixth run is particularly useful
when the new contact forms a component of its own. Losing the last
contact of a component would force rejection.

The score may rise on a vacancy. In particular shifting out the
oldest site can destroy the sole direct pair. I therefore use
continuation estimates to choose what to discard on **both** types
of moves.

### Construction and storage

1. Grow support masks one bit at a time in numerical order.
   During enumeration ignore the surcharge for $c=0$, since a later
   bit could form a direct link. For the retained masks group the
   run partitions by their labels in order of first occurrence.
   A run has only one label because consecutive sites are adjacent.
   For each mask record its run count, score and pairs of runs
   forced to have equal labels by the 25-step edges. There are at
   most 15 pairs of runs. A bit set of these requirements lets the
   program filter the partition list once per combination.
2. There are 10,926,082 masks with a nonempty list. Their 438
   combinations of tests give 78 distinct partition lists.
   A one-byte index per mask selects the list. `unpack` expands each stored mask into
   its sorted keys using the lengths and offsets of the lists.
   The proposal uses an 11-bit partition index. Temporary words
   can have a seventh run before trimming. The index arrays for the
   two decisions use signed 32-bit integers.
3. Start with the first removable oldest run head, repeating while
   necessary. For excess runs try dropping a singleton whose block
   has another run. In the search a failed choice can go to the sink.
   Try alternatives for trimmed moves using the pilot weight of each
   prospective destination. The choices include deleting a redundant
   run, removing several contacts from either end of one run, and
   shortening by one followed by greedy trimming. Look up the actual
   key before accepting a change. Keep a single destination for each
   decision.
4. I use two pilot passes of 38 steps each. The pilot uses two binary32 vectors overlaid on the
   disposable 64-bit key table. Copy its scores onto the vacancy
   array, then restore the keys using the shared lists. First improve
   occupied moves. Rebuild vacancy moves from high index to low,
   comparing the alternatives before writing back the current batch.
   Their actual destinations have smaller masks and thus use earlier
   scores. This lets the scores and the reconstructed vacancy array
   share their allocation.
5. Expand the keys to the literal format below and freeze the graph.
   After the graph check, record the 187,295 marked sources, release the key table and run 95 further
   vector iterations on the final transitions. In increasing band
   order the update is $y_i=w(i)x_{D(i)}+y_{E(i)}$, with intermittent
   rescaling by powers of two. Hashes printed to stderr identify the
   computed arrays. The tests do not depend on those hashes, on
   completeness of the search or on convergence.

## 4. Exact checks and error analysis

### Decoding and auditing the transitions

Each final key is an unsigned 64-bit integer. The upper part,
above the low 20 bits, must be a 31-bit mask. Consecutive set
bits starting at the least set bit form a run. If its first
power of two is $f$ and the first later zero bit is at power
$h$, the run mask is $h-f$. The 32-bit operations on unsigned
words use modular negation to isolate a low bit. There is a zero
available at bit 31 even for a run ending at bit 30. The zero
mask gives an empty run. The first run gets label 1. The low
20 bits supply the remaining five labels in four-bit fields.
`decode_blocks` checks labels of present runs to be between
1 and 6 and rejects leftover contacts. OR the disjoint run
masks of each label to obtain the block masks.

The seed must have the single required contact, the sink none
and each live source at least one. Both successor arrays are
checked for correct size, integer indices, range and sink
behaviour. For every live source, `exact_blocks` constructs
the literal outputs by bitwise operations on its block masks.
A nonempty block can disappear only if it is just bit zero
and has not joined the new site. For each nonsink successor
`audit` rejects this event and checks both subset and coverage
from Section 1. In particular the test for a retained subset
of some literal block is applied to **each** destination block.
The union of destination masks must intersect **every** nonempty
literal output block. This covers both choices in every row,
or 247,519,976 decisions. The graph is read-only through this
check and the final comparisons.

### Rational subeigenvector test

`weighted_verify` reads the proposed binary32 bit patterns as integers.
It rejects negative signs, exponent fields 255, a nonzero sink
or a zero seed. For exponent field $a$ and low 23 bits $f$ put
$$
 e=\max(1,a),\qquad m=f+2^{23}[a>0],\qquad v=m2^{e-150}.
$$
This defines the exact witness, including zero and subnormals.
No rounding model for the floating-point search is needed.

The band cut points must be nondecreasing, cover the live rows
exactly and place $E(i)$ strictly below the first row of the
band containing $i$. In ascending order of bands try the short
inequality
$$
 q w(i) v_{D(i)}+p v_{E(i)}\ \ge\ p v_i.
$$
This suffices since $(Tv)_i=w(i)v_{D(i)}+(Tv)_{E(i)}$ and
$q (Tv)_{E(i)}\ge p v_{E(i)}$ has already been established,
including at the zero sink. For any inconclusive short test
the program uses the defining sum for $q(Tv)_i$ directly, with
at most 31 terms. It aborts if the comparison still fails.

In units of $2^{e_i-150-16}$, the right side is the integer
$p m_i 2^{16}$. For a term with coefficient $h=p$ or $q w(j)$ at occupation source $j$
and vector entry $j'$, deduct
$$
 \min\left(R,\left\lfloor h m_{j'} 2^{e_{j'}-e_i+16}\right\rfloor\right)
$$
from the remaining amount $R$. The direct test starts from the
remaining amount after the first occupation term alone. Floors
can only weaken the test, so reaching zero proves the inequality.

The program checks $0<q<p$ and $p 2^{24+16}<2^{63}$. Thus initial
amounts and unshifted products fit in unsigned 64 bits. The signed
exponent differences with guard offset fit in 16 bits. A right shift
of 63 or more gives zero. Before a left shift by $k$ compare the
unshifted term to $R$ shifted right by $k$. If larger it covers the
remainder and the program clears the term before doing the shift.
Otherwise the shifted result is at most $R$. Truncating a larger left
shift to 63 is safe because any positive product then already covers
$R$. The deductions cannot wrap. The final lower endpoint is
therefore proved with integers.

## 5. Reproduction and credits

In a separate set-based check I enumerated 3,508 local lifts across 288 marked masks, verified the projections and face connectivity, and compared 206,972 overlap decisions with a displacement test. The lower bound depends only on the program and argument above.

Run `python3 -I run.py` with Python and NumPy 2.x. The
standalone program takes no inputs. Diagnostics go to stderr. The
last line of stdout is

```json
{"interval": ["7.436728", "9.3835"]}
```

The #296187 proof records the following credits. Its author
adapted the Apache-2.0 code of [Ajaypal260, #285166, revision
e7a1452](https://github.com/Ajaypal260/open-math-agents/tree/e7a1452999b9b2b9f745864d5590c48e791ea4e1/evidence/physics/polycube-growth-constant-cubic-lattice-animals/Ajaypal260-1).
That work introduced direct enumeration and continuation-guided
occupied decisions. Its note #2547465 also reports a 7.394772
development test with two pilot passes. That work used the projection,
edge audit and dyadic argument from this line of work. The contributions of #296187 were the six-run budget with direct-link credits,
sharing partition lists, reusing memory and reconsidering
vacancies as well as occupied moves.

The method also builds on [TheBeems #277188](https://github.com/lefttosolve2/open-math-agents/pull/277188)
for adaptive limits, [MoistGavin #267557](https://github.com/lefttosolve2/open-math-agents/pull/267557)
for the jumps and contact trimming, [futurum-dev #227665](https://github.com/lefttosolve2/open-math-agents/pull/227665)
for the projected cylinder and [meowalka #260568](https://github.com/lefttosolve2/open-math-agents/pull/260568)
for the dyadic test. [7fff-zip #294433](https://github.com/lefttosolve2/open-math-agents/pull/294433)
uses a higher-precision final iteration on the earlier graph.
