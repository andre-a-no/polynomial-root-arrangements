# Checks on the v2.0 verification files

The [data manifest](../../anc/rolle7/public-SHA256SUMS) pins the four ZIPs. The [guide](../../anc/rolle7/README.md) gives the commands. These results describe the files distributed with the release. The [earlier record](../2026-12-12/replay.json) refers to the original research archives.

| Check | Observed result |
| --- | --- |
| Degree six | All 53 stages passed, with 2,706 realizable words and no unresolved words. |
| Unit tests | 6 passed for degree six and 12 for degree seven, including 4 installer tests. |
| Positive witnesses | 49,322 lists of roots and 3,074 coefficient vectors passed 10,636,388 exact sign checks. Counting reflections gives 104,792 words. |
| First linear exclusion | 290,727 reversal pairs excluded by exact linear identities. |
| Stage 43 | 78 new complete covers, 397,624 closed leaves, 5,810 oriented words excluded. The symbolic check reconstructed 9,324 polynomials across 222 models. |
| Stage 44 transition | 224 effective exclusions out of 226 proposals. The residual fell from 75,043 to 74,819 pairs. |
| Stage 45 accounting | The ledger check left 16,111 pairs. This run used `--ledger-only`. |
| Stage 45 controls | All 64 sampled exclusions were reproduced. No false exclusion occurred among 61 realized controls. The 125 records matched the reference. The corner check isolated 2,520 markers at 120 corners. |
| Stage 85 | The standard cross-check and the parent check with GMP and UBSan returned equal reports for the final 28 pairs. |
| Full partition | 963,493 initial pairs, 52,396 witnessed, 911,097 excluded, zero open. The ledger also passed against the new degree-six verification report. |
| Distribution integrity | The early archive has 4,477 manifest entries. The late chain has 2,451 non-ZIP files across 41 nested checkpoints. Parent ZIP digests and the corresponding source files were checked. |
| Manuscript | The seven-file source archive built a 19-page PDF identical to the distributed PDF in the same TeX environment with the same timestamp. |

The data support inspection of the inherited exclusions. The common partition replay checks set membership and bookkeeping. It does not independently establish every obstruction in stages 2–84. The claim of equality in degree seven remains conditional.
