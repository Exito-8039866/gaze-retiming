# Lexicographic minimax for 38

## Objective and scope

For each connected delay component use the archived difference constraints \(C\), including hard pins. The utilities are the negatives of the absolute corrections \(|x_i-Q_i|\). Maximizing the sorted utilities from worst to best is equivalent to minimizing the vector of corrections in nonincreasing order. The objective follows [Abernethy, Schapire and Syed (2024)](https://proceedings.mlr.press/v238/abernethy24a.html). The sparse exact algorithm and its certificates below exploit this application's difference constraints. Solving each component independently retains the same sorted optimum on their union, because merging a fixed multiset with both alternatives preserves their lexicographic order.

All vertices, including hard pins, contribute once to the ordered vector. In the table, the index of vertex \((i,j)\) is \(i n_d+j\), zero-based in playback-major order with \(n_d\) delay columns. No weights, area multiplicities, P solution, edit radius from a competing method, tolerance or random tie breaking enter this solver. The first radius must agree with the independently scored minimax radius. That comparison is made after sealing solutions.

## Exact stage computation

Let \(U\) be the indices still to rank. Incorporate all earlier mandatory coordinates into the point bounds \(l,u\) as equalities. Write \(d(i,j)\) for the shortest directed path cost from \(i\) to \(j\), with self-distance zero. An edge \(i\to j\) of cost \(c\) encodes \(x_j-x_i\le c\). In maxima below, omit unreachable terms. Define

\[
 B_i=\max_j(l_j-d(i,j)),\qquad
 Y_i=\max_{j\in U}(Q_j-d(i,j)).
\]

A missing \(Y_i\) contributes no bound. For a nonnegative radius \(r\), the least feasible lower labels are \(\max(B_i,Y_i-r)\). The original bounds require \(B_i\le u_i\). Comparing the lower labels with \(u_i\) for every index and \(Q_i+r\) for every unranked index gives the stage optimum

\[
 r=\max\left\{0,\ \max_i(Y_i-u_i),\
 \max_{i\in U}(B_i-Q_i),\
 \tfrac12\max_{i\in U}(Y_i-Q_i)\right\}.
\]

The maximum over all indices includes previously fixed coordinates. The upper envelope is obtained by propagating the upper bounds along the original arcs, using \(\min(u_i,Q_i+r)\) on \(U\). Both envelopes satisfy every box and directed edge. Their values are attained simultaneously as least and greatest feasible vectors, respectively. A coordinate is frozen exactly when both envelopes coincide there and its correction has magnitude \(r\). A vertex fixed by an original pin but lying strictly inside this radius remains unranked.

For \(r>0\), a coordinate whose absolute deviation equals \(r\) everywhere on the optimal face must have constant sign by convexity. Every other coordinate admits a witness with less than \(r\) error. Averaging one such witness per nonmandatory coordinate yields a feasible point strictly inside the radius on all those coordinates. Therefore some coordinate must be mandatory at the optimum and the next radius strictly decreases if any coordinates remain. Shrinking the next radius preserves all earlier optimal faces. A zero stage fixes every remaining coordinate to Q. This also proves uniqueness of the full lexicographic correction on this convex feasible set.

The implementation uses \(\texttt{lex38-envelope-1}\), a sparse label-correcting queue with signed costs and Python integers. A stage uses two lower propagations and one upper propagation. No dense all-pairs matrix is needed. Every input cost, bound and Q value is an integer multiple of \(1/s\) for the component's common denominator \(s\). Internally all labels are in units of \(1/(2s)\). In these units \(Q\) and the arc costs are even integers. Each finite \(Y_i\) remains even, independently of earlier pins, so the only halving in the formula is exact at every stage. The method rejects an empty face, a negative circuit, an inconsistent envelope or a nonshrinking stage. The hard constraints and optimality certificates are checked with zero tolerance.

## Independent proof checks

The verifier uses the final vector and the original arc list. It does not call the optimizer, its closure routine or its radius formula. It verifies overall feasibility and independently computes the largest remaining absolute deviation at each stage. This supplies an upper bound on the stage optimum. Every coordinate attaining that deviation must match the claimed frozen list.

On an edge tight at the final vector, a lower bound at its head propagates to its tail and an upper bound at its tail propagates to its head. Mark roots at active physical bounds, previously verified pins and the current radius box. Reachability on tight arcs must prove both lower and upper labels at every claimed coordinate. In particular, at a positive deviation \(+r\), a lower path certifies \(x_i\ge Q_i+r\) throughout this face. Its bound remains valid under any smaller radius, contradicting the tightened upper box. A negative deviation has the symmetric upper path. This proves the lower radius bound and the necessity of each fixation. At zero, nonnegativity gives the lower bound directly. The final vector has strictly smaller error on all remaining coordinates, certifying that none was missed. A verifier failure invalidates the reported optimum.

Stage rows give equal certified lower and upper bounds in degrees, the full list of mandatory indices separated by spaces, sign totals, path counts for positive stages and the number of remaining coordinates with strict witnesses. All positive stages and an explicit terminal zero stage when applicable count toward the reported stage total. If Q is feasible, a single zero row documents the shortcut and the positive-stage count is zero. Full signed corrections and per-vertex physical values remain private. Any numerical tie threshold used for downstream comparisons has no effect on this procedure.

