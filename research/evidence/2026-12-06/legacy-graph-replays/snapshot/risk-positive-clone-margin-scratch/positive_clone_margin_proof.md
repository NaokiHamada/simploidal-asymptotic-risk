
# Strictly positive clone margins preserve one-hub weak hardness

The symmetric-capacity unequal-clone family in R235 can have every left and right margin strictly positive. It retains one shared hub, a bipartite support graph, and two eligible unit-fee openings per private component. All transport data can be integral. The decision remains weakly NP-complete, and an FPTAS would imply \(\mathrm P=\mathrm{NP}\).

## Perturbed arc simulation

Start from the directed construction in R234 on positive integer weights \(w_i\), with \(m\) items and integer target \(0<B<\sum_i w_i\). The trivial target cases can be decided directly or mapped to a fixed positive yes-instance \((1,1;1)\) or no-instance \((2,2;1)\). In item \(i\), the original arcs are the four-cycle \(r\to a_i\to c_i\to d_i\to r\) and the symmetric pair \(b_i\leftrightarrow c_i\), all with cap \(w_i\). Each private label has equal margins \(w_i\). Only \(a_i,b_i\) may open, with zero free diagonal and offered cap \(w_i\). Vertices \(c_i,d_i\) have free diagonal cap \(w_i\). The root has both margins \(B\) and no diagonal.

Put \(\eta=1/(4m+1)\). Leave \(b_i\leftrightarrow c_i\) unchanged. Replace each directed cycle arc \(u\to v\) of cap \(w=w_i\) by the three symmetric edges \(u-P-Q-v\), with cap \(w\) in each direction. Give \(P\) margins \((\eta,w+\eta)\) and \(Q\) margins \((w+\eta,\eta)\), and give both free diagonal cap \(\eta\). Neither can buy a diagonal. All auxiliary vertices are fresh.

For a saturated transport, write \(f(x,y)\) for an actual directed load. On this gadget define
\[
x=f(u,P)-f(P,u),\quad z=f(P,Q)-f(Q,P),\quad y=f(Q,v)-f(v,Q).
\]
The outgoing minus incoming balances at \(P,Q\), with the diagonals cancelled, are \(-x+z=-w\) and \(-z+y=w\). Thus \(x=y\) and \(z=x-w\). The middle reverse cap gives \(z\ge-w\), so \(x\ge0\); the first forward cap gives \(x\le w\). The actual endpoint contribution at \(u\) is \(x\) outgoing plus a balanced correction \(\alpha=f(P,u)\) in each direction. At \(v\) it is \(x\) incoming plus a balanced correction \(\beta=f(v,Q)\). In both cases
\[
0\le\alpha,\beta\le\min(\eta,w-x),
\]
since \(P\)'s left margin and \(Q\)'s right margin are \(\eta\), and the forward outer arcs have cap \(w\).

These correction choices are independently attainable. For a given \(0\le x\le w\), choose the two unwanted outer loads \(\alpha,\beta\), the two forward outer loads \(x+\alpha,x+\beta\), middle loads \(f(P,Q)=0\) and \(f(Q,P)=w-x\), and free diagonal loads \(\eta-\alpha,\eta-\beta\). In particular the original arc is recovered with both corrections zero.

## Item choices and integer separation

All corrections are balanced at original labels. There, equal clone margins and cancellation of diagonals give conservation for the effective cycle arcs together with the unchanged symmetric pair. Thus each effective cycle arc carries a common \(q_i\in[0,w_i]\), and both \(b_i,c_i\) contact arcs carry a common \(s_i\ge0\). The outgoing degree at \(c_i\) includes \(q_i+s_i\) plus nonnegative corrections, so \(q_i+s_i\le w_i\).

Closing \(b_i\) fixes \(s_i=w_i\) exactly, hence \(q_i=0\). Closing \(a_i\) requires its outgoing degree \(w_i\) from \(q_i\) and two corrections of at most \(\eta\) each, hence \(q_i\ge w_i-2\eta>0\). Both cannot stay closed. With opening budget \(m\), precisely one opens per item.

Let \(S\) be the items with \(a_i\) closed. The hub outgoing row equals the effective total plus \(E\), where \(0\le E\le2m\eta\). The selected integer sum equals that same effective total plus \(D\), where
\[
D=\sum_{i\in S}(w_i-q_i)\in[0,2m\eta].
\]
All other \(q_i\) are zero. Thus \(B-\sum_{i\in S}w_i=E-D\), of absolute value at most \(2m\eta<1\). The two integers agree.

Conversely original yes-witnesses extend by zero outer corrections and auxiliary diagonal loads \(\eta\). The original at-most-\(m+1\) witness for every in-range target extends the same way. Therefore the optimum is \(m\) exactly for a subset-sum yes-instance and \(m+1\) otherwise. Asking for a \((1+\delta)\)-approximation with \(\delta=1/(m+2)\) would recover this integral optimum.

The positive hub target ensures all original left and right margins are strictly positive. Auxiliary margins are \(\eta\) and \(w_i+\eta\), also positive. Multiply all margins and capacities by \(4m+1\) to obtain positive integral margins and integral capacities, adding only \(O(\log(m+1))\) bits to each input number. The graph subdivision has constant size per item, with 12 private vertices and the same two eligible opening sites. After deleting the hub each item is connected. Odd-length replacement preserves bipartiteness, and each auxiliary pair has equal total left and right margins. NP membership is by bounded flow for a specified opening set. The affine-port grid algorithm in R235 gives a pseudopolynomial bound with two eligible sites per component.

## Optional exact shape of the local one-opening port set

For an item of weight \(w\) with artificial hub degree \(t\), \(\eta<w/4\) suffices for the one-opening load set to be exactly
\[
[0,2\eta]\ \cup\ [w-2\eta,w+\eta].
\]

If \(a\) opens and \(b\) stays closed, then \(q=0,s=w\); keep all corrections zero except the two hub corrections, which can attain every sum in \([0,2\eta]\) independently. If \(b\) opens and \(a\) stays closed, \(q\in[w-2\eta,w]\). The resulting hub degree satisfies \(t\ge q\) and \(t\le q+2\min(\eta,w-q)\le w+\eta\). To realize \(t\in[w-2\eta,w]\), take \(q=t\), zero hub corrections, and corrections at \(a\) summing to \(w-q\). To realize \(t\in[w,w+\eta]\), take \(q=w-\eta\), corrections at \(a\) summing to \(\eta\), and hub corrections summing to \(t-q\). In all these latter cases take \(s=0\), keep corrections at \(c,d\) zero, and fill the remaining private degrees with their free or opened diagonals. The chain construction permits these independent endpoint choices.

## Exact replay

Run check_positive_clone_margins.py beside directed_oracle.py. It uses exact rational max flow and complete opening-set enumeration, checks the chain sign conditions independently, checks both local interval branches at exact rational loads, and compares the rational and integer-scaled constructions on nontrivial subset-sum targets and binary-wide yes/no instances.
