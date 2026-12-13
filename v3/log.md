# Revision log · v3

The baseline is [v2 at 719a4a23](https://github.com/ZZongzheng0918/physics-commons-pc-1838/tree/719a4a237aa4330a8f1c8765bce63fe4a956abe0/v2). The six earlier checks reproduced their recorded results. The rebuilt v2 article matched the baseline in layout-preserving text extraction.

1. Retained the explicit v2 interpolation and added a sharper asymptotic estimate. The new proof places the spatial mask on the adjoint factor of a signed covariance and resolves the other factor by angular caps in momentum space.
2. Added a matching construction for every fixed spin multiplicity. The proof takes the large-volume limit at fixed layer count, then increases the number of layers. It keeps the same-spin exchange term.
3. Removed the sector cutoff by adding the discarded probability to the vacuum. Added phase optimization, a residual-current estimate and a measurable local version.
4. Checked the finite algebra with two further scripts. One computes the interaction from density operators on a cyclic lattice. The other tests the frequency support and the masked adjoint identity on correlated states, as well as the common-phase identities.
5. Compiled and inspected the 26-page PDF and replayed the eight checks. The [execution record](trace/replay.jsonl) covers the release checks only. It records relative commands, exit codes and output. Earlier traces are available for [v1](../trace/README.md) and [v2](../v2/trace/replay.jsonl).

The paper discloses Codex assistance with derivations, literature searches, drafting, revision and testing. The references distinguish background work on electron gases from the present optimization over prescribed states. The numerical comparisons carry over the reported literature inputs and do not certify external optimizations.
