# Design card: branchloom (phylo)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| fasttree | 0.565 | 0.667 |
| raxml-ng-fast | 0.584 | 0.548 |
| veryfasttree | 0.565 | 0.667 |
| iqtree-fast | 0.737 | 0.738 |
| veryfasttree-cuda | 0.565 | 0.667 |

iqtree-fast explains the largest share of this tool's components alone (0.738).

## Outside the library

RUS is 0.048: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 9 unmapped items as explained gives RUS 0.036; counting them as unexplained gives 0.412.

The reference tools score 0.000 to 0.139 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: fasttree 0.000, raxml-ng-fast 0.083, veryfasttree 0.000, iqtree-fast 0.139, veryfasttree-cuda 0.000. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.048, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| topology_search | `topology_search/stochastic_search/iterated_perturbation_search/random_nni_perturbation` | published_in_field | IQ-TREE perturbs a tree of its candidate set by 0.5(n-3) random NNIs, hill-climbs, and stops after 100 unsuccessful perturbations; its predecessor IQPNNI removed a random fraction of taxa and reinserted them by important quartet puzzling. | main.cpp:438-438; main.cpp:450-450; main.cpp:445-445; main.cpp:448-448; main.cpp:558-558 |

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| distance_estimation | Distant SPR targets are ranked by a smoothed mismatch fraction between confidence-filtered ancestral-state calls for disjoint subtrees. | No method fits literally: profile_node_distance requires per-site subtree state-frequency profiles and no sequence-by-sequence matrix, whereas these summaries are hard ancestral-state calls and this program also builds a pairwise matrix. Candidate restriction is in scope and is represented in SPR search, but the distance mechanism has no matching method. |
| starting_tree | For an alignment with no variable observed column, the program constructs input-order binary groups with zero branch lengths and returns without search. | No family or method fits deterministic input-order construction: it uses neither distances, parsimony placement, likelihood placement nor quartet assembly, and random_topology requires a random draw. This is an automatic initial-tree method, not merely output formatting. |
| rate_heterogeneity | Initial pairwise-distance scoring analytically integrates a continuous gamma rate distribution. | The parametric distribution family fits, but no method fits continuous gamma integration: discrete_gamma requires a categorical approximation, and neither invariant_sites nor free_rate applies. Its role in pairwise distances is also described in the mapped distance component. |
| likelihood_evaluation | Model fitting and topology search can use evenly sampled subsets of alignment sites, with a smaller shifted subset providing a variance-based SPR rejection screen before larger-score evaluation. | No method captures approximation by site subsampling or its statistical move screen. local_move_scoring describes the scope of branch reoptimisation, not omission of observations; sparse_difference_likelihood requires reference differences and a short-branch expansion. This is not exact pattern compression, and the screen does not test whole-search overfitting. |
| topology_search | If time permits, a second distance tree is constructed under parameters fitted during the first search, optimised and compared with the current tree, retaining the better score. | No method fits this dependent conditional restart literally: independent_multi_start specifies independent searches from different starts, while this start inherits fitted parameters from the first search. No learned difficulty prediction or perturbation of an existing topology defines this restart. Reusing the same joining method is not a second starting-tree component. |
| parameter_optimisation | Gamma shape, nucleotide exchangeabilities and optional nucleotide frequency coordinates are fitted by bounded golden-section searches in transformed coordinates. | The univariate family fits but no method names pure golden-section search. Brent search also brackets a derivative-free optimum, but its named algorithm is not established by the supplied golden-section implementation; Newton-Raphson requires derivatives. No new method node is invented. |
| parameter_optimisation | Full-alignment cleanup aggregates branch derivatives, proposes simultaneous damped diagonal-Newton updates on eligible branches and accepts a batch only after a complete score gain. | No method fits the joint update literally: the available Newton-Raphson node belongs to one-parameter-at-a-time search, while quasi_newton specifies BFGS or L-BFGS-B with an approximate Hessian rather than simultaneous steps from exact per-edge second derivatives. Branches near accepted NNI changes may be skipped, contrary to the comment's claim about all branches. |
| parameter_optimisation | Full-alignment gamma-shape cleanup compares a few log-shape offsets and, when their scores are concave, also tests a quadratic interpolation. | The univariate family fits but no method fits this finite candidate search with a single interpolation: it is not derivative-based Newton-Raphson and the extraction does not establish a Brent bracketing algorithm. |
| parameter_optimisation | Branch passes and successive model-coordinate fitting rounds are interleaved with topology search and time-dependent cleanup. | The schedule family fits, but alternating_rounds additionally specifies repetition until parameter-round score gain falls below a threshold. The extraction establishes interleaving and bounded or time-limited phases, not that convergence rule, so the sole schedule method is not asserted. |

Slots in which the mapping found no component: model_selection, branch_support.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 193 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 01774f69d309.
- Reference library: phylo_sota_v1 (fasttree, raxml-ng-fast, veryfasttree, iqtree-fast, veryfasttree-cuda).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
