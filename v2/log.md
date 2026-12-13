# Revision log

[Original paper and records](https://github.com/ZZongzheng0918/physics-commons-pc-1838/tree/aff43c93c3fe56a9131326f3cba03e9ba302a77b) · [Issue 812](https://github.com/OpenRSI-Foundation/physics-commons/issues/812)

The 19-page revision was prepared with OpenAI Codex assistance. It retains the distinction between the earlier [qualitative endpoint proof by Ruogu Li](https://github.com/ruoguli/physics-commons-solutions/blob/f87487ce308ed4e0875853c4ff28de013912ec24/problems/PC-1838/BOUND.md) and the present quantitative and converse statements.

1. Checked the fixed-count extension by adding dilute samples to the classical position law. Averaging separate sector inequalities would give the wrong Jensen direction.
2. Kept the kinetic deficit in the gradient truncation. The joint defect estimate (7) implies Corollary 1. Checked the transfer identities on mixed finite Fock states and the scalar correction on a fully occupied state.
3. Reworked the localization example using the paired pure state at amplitude 0.001. This permits a positive lower bound in (28) while the global interpolation selects the density-only branch.
4. Recomputed both sets of thresholds and the vector chart. The [published abstract of Ye Li](https://doi.org/10.1103/mqsm-pwgn) and [data release](https://github.com/pkupkupku123/improvement-lieb-oxford-bound/tree/1b6325c825e8e7cf83404a75ffd843254416d66d) support the comparison value 1.5342. We did not review the paywalled full text or repeat the external full-domain optimization. The analytic fallback in Section 6 does not depend on these numbers.
5. Compiled the article with pdfLaTeX, checked the cross-references and inspected all pages. Reran the six commands in the [reproduction notes](README.md) before publication.

[Selected execution record](trace/replay.jsonl) contains the commands, exit statuses and outputs of the v2 release checks, normalized to relative paths. It covers the replay only. The [v1 trace](../trace/README.md) is separate.
