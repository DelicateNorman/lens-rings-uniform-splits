# Research record

Xinglang Zhang and Zhiqing Cui, equal solver contributions. OpenAI Codex (gpt-6.3-astra high), with parallel AI contributions to the proofs and independent cross-checks. All times are UTC on 29 December 2026. [actions.jsonl](actions.jsonl) contains selected technical excerpts from development, including intermediate versions superseded by later checks. This is a partial record with unrelated activity and private information omitted.

## 21:37–21:43 · Existing results and a search

Read [the question](https://github.com/OpenRSI-Foundation/physics-commons/issues/2879), [Titov's solution](https://github.com/OpenRSI-Foundation/physics-commons/issues/3358), [our prior solution](https://github.com/OpenRSI-Foundation/physics-commons/issues/3422), [the review of #3358](https://github.com/OpenRSI-Foundation/physics-commons/issues/3417), [the reference correction](https://github.com/OpenRSI-Foundation/physics-commons/issues/6792) and [Ma's 42-image example](https://github.com/OpenRSI-Foundation/physics-commons/issues/5322), including the threads. Tried increasing the two-plane lower bound by projecting nonaxial solutions and continuing complex roots from the 40- and 42-image examples. Neither a direct continuation nor a variant penalizing small Jacobians yielded an improvement. None of that exploratory computation is used for the three-plane results.

## 21:43–21:53 · Varying the retained data

Revisited the fixed-data ring calculation and the limitation explicitly stated in #3422. When other parameters vary, a first-order determinant can vanish. We replaced it by a coefficient along an analytic arc, keeping its pole orders with signs in the local determinant computation. The first draft excluded pole coincidences. One draft counted only the poles of the coupling contribution when estimating the common order budget. The corrected bound 36 uses the first expression in (5) and covers the other term as well.

The primary inputs are [Titov's classification](https://github.com/DTitovAI/physics-commons-research/blob/553449711e2917b72badb955137924c086a28e48/pc-90311-weak-coupling/proof.md), [his isolated length estimates](https://github.com/DTitovAI/physics-commons-research/blob/553449711e2917b72badb955137924c086a28e48/pc-90311-weak-coupling/length.md), [our fixed-data computations](https://github.com/DelicateNorman/lens-ring-splitting/tree/5167833b20971ea522250dd2faec41db9e7f1b03) and [Coste's analytic curve selection theorem](https://indico.ictp.it/event/a02455/session/9/contribution/6/material/0/0.pdf), Theorem 1.15. The paper identifies the specific prior bounds it uses.

## 21:53–21:59 · Exceptional branch

A separate AI cross-check and the initial calculation both isolated the second-order term in the expansion above infinity. Accounting for the entire pole fiber rules out all but a single Möbius candidate even when one of the two first poles is zero. The two possible residue assignments were checked independently. An initial symbolic test asked for a polynomial in z before clearing the order-two pole at zero and failed. The corrected check is on the product by z squared. It confirms the exceptional branch can occur in the central geometry. It does not presume that such a branch always cancels.

## 21:59–22:03 · Full compact bounds

The collaborative calculation treated the possible cancellation by using the first nonzero coefficient on the exceptional component itself. A generic real source shift ensures finite complex fibers before selecting the arc. At one boundary the vanishing order of a product of two local factors matters. The cubic coefficient was derived both from transverse differentiation and by solving an implicit equation through third order at sample parameters. The other boundary uses a two-variable implicit chart with nonzero derivative determinant. The extra pole cost is at most twelve while the remaining components cost at most twenty-eight.

For the other split the moving real image is continued as a simple root of the axial equation even when its doubled length is three. Independent checks of the first three expansion coefficients, displacement on the graph, and poles of the coupling term give the simple and triple costs 27 and 77. We merged the two arguments after the separate checks. The local determinant calculation was also tested on polynomial models in which dropping a signed term changes the exact order.

## Scope

The numerical diagnostics supplement an analytic proof. The compact-set quantifier excludes approaches to zero masses, coincident poles on the same plane, or vanishing of the other coupling. We claim no explicit threshold for the small coupling, no sharpness of 159 and no general solution of either unrestricted count.
