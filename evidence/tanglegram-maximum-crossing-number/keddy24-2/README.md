# Exact crossing minima for 1,020- and 1,022-leaf tanglegrams

This contributes two different-size witnesses for the
[largest crossing number of a size-n tanglegram](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number).

| Leaves n | Exact minimum crt(T) | Unrestricted lower bound | Published upper bound |
|---:|---:|---:|---:|
| 1020 | 258134 | 258134 | 259590 |
| 1022 | 259147 | 259147 | 260610 |

The formal claim interval [258134,258134] is the **minimum over all layouts of
the specific 1,020-leaf witness**, not the unrestricted gamma(1020).
The second witness is independently regenerated and exactly optimized by
the same program. The last output line specifies the formal claim.
The upper bounds in this table are obtained by taking the integer floor of
the published general upper bound n(n-2)/4 in the problem statement.
Neither unrestricted maximum nor the asymptotic question is resolved.

## Construction and prior credit

The starting tanglegram has two perfect height-10 binary trees, with
the mathematical matching from [PengbiaoXuEPFL's PR #1215](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1215),
building on NickPlaysCrypto's digital prefix construction and woud420's Walsh boards.
Only the literal mathematical permutation is carried over. Our exact
one-leaf-deletion certificate from [PR #1263](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1263)
covers n=1023 and is **not** being resubmitted here.
For k=2 or 4 delete the first k left leaves and their matching right leaves,
discard empty subtrees, suppress every unary vertex, and normalize the
remaining leaf labels. This creates valid binary trees of size 1024-k.
The code generalizes the two-anchor conditional optimization in #1263
to handle multiple right anchors per depth, with exact integer enumeration.
These are certified baselines for distinct non-power-of-two sizes, a type
of progress explicitly allowed in the current contract. Searches of open and
closed PRs for 1020, 1,020, 1022 and 1,022 found no matching tanglegram result.

## Exact optimization

Represent each internal vertex of either starting tree by its heap index u,
with root 1, depth d(u) and leaf x at heap index 1024+x. Every remaining
unordered pair of leaves x<y contributes to a signed matrix A[u,v],
where u is its left lowest common ancestor (LCA) and v its right LCA.
The contribution is +1 if the partners are in increasing order and
-1 otherwise. This construction is regenerated from the given matching for
each deletion count. All arithmetic is exact.

For each layout choose signs X[u], Y[v] in {-1,+1} indicating whether the
reference child order is retained or reversed. A pair of matching edges
changes crossing status exactly when one, but not both, of its LCA
signs is negative. Thus X^T A Y equals agreements minus crossings.
The desired minimum is (binom(1024-k,2)-max X^T A Y)/2. Including
signs at deleted or suppressed vertices has no effect: no remaining pair
has such a vertex as LCA. Conversely every layout of the pruned trees can
be represented by signs on their original vertices.

Partition A into the ten complementary-depth blocks, with left depth i
opposite right depth j=9-i. The code verifies entry by entry that every
coefficient outside these blocks vanishes except possibly when
(1) its left index is the first index at its depth, the left anchor
    a_i = 2^i;
(2) its right index is an ancestor of a deleted right leaf.
Define E_j to be precisely that set of right ancestors at depth j.
All other variables occur only in their own complementary block.
There is one prescribed left anchor per block, and at most k prescribed
right anchors. The verification does not require the matching's original
signed matrix or reported minimum to be correct.

For each complementary-depth block, fix its left anchor sign to +1.
Compute a table C_j(p) holding its maximum signed score for every sign
pattern p on E_j. If the left side has fewer vertices, enumerate all left
sign vectors with the anchor +1 and optimize all unfixed right signs
independently using the signs of their exact linear fields. For each p,
retain the largest score. If the right side is smaller, enumerate all
right sign vectors, group them by their pattern p on E_j and compute the
best score by optimizing all unprescribed left signs independently.
In either case the enumerated side has at most 16 vertices. To accelerate
fields, represent each column as a plus/minus sign bit mask; the signed
Hamming dot product is exact for +/-1 entries. Each other coefficient
has its exact integer difference from the corresponding +1/-1 entry
added separately. Each stored optimizing sign pair is checked directly
against its score with actual integer coefficients.

Now enumerate all assignments s of the ten left anchor signs, with the
first sign +1 without loss of generality (simultaneous negation of every
left and right sign preserves the objective).
For each j put i=9-j. After fixing s, a right anchor v in E_j has external
linear field F_j(v) = sum of s_t A[a_t,v] over all t other than i.
An actual right anchor vector in block j equal to s_i p then achieves local
plus external score

    C_j(p) + s_i * sum_{v in E_j} p_v F_j(v).

The first term is the conditional optimum because simultaneous
reversal of all signs of an individual block normalizes its left anchor.
Maximize the displayed integer score over all patterns p in E_j.
For a fixed s, independent choices of right anchor patterns and block
interior signs realize all these maxima at once: every external term
only involves the fixed left anchors and right anchors of a single
depth group. The sum of the ten maxima, maximized over the enumerated
s, is therefore exactly max X^T A Y.

The verifier reconstructs all attaining X,Y from the maximizing choices,
checks their complete signed matrix score and independently recounts
crossings as inversions of the matched order. It prints two valid Newicks,
the full matching from left to right labels, attaining orders and the
resulting exact minimum for each size. No external solver, approximations,
or assumed optima are used.

## Reproduce

Run `python3.12 -I run.py` in this folder. It uses only the Python
standard library, and its structural and consistency checks are active
even under Python optimization. The first two output lines give the
explicit witnesses and exact minima; the last line reports the claim.
