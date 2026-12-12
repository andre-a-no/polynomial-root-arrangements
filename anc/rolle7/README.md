# Degree seven

This directory separates the computation of examples, the generation of candidates, the accounting of the 85 stages and the mathematical replay of selected exclusions. Start in `anc/rolle7` with Python 3.11 or later. Do not use `-O` or `-OO`. The final checker also needs Linux and g++ with C++17.

## What runs from a checkout

```sh
python3 -m unittest discover -s tests -v
python3 example.py 0 1 3 7 15 31 63
python3 audit.py enumerate
python3 table.py > /tmp/rolle7-table.tex
cmp /tmp/rolle7-table.tex ../../stage7_table.tex
```

[example.py](example.py) constructs rational brackets and verifies a word from seven integer roots. If the brackets cannot separate all roots, the computation yields no decision. [audit.py](audit.py) checks the sextic witnesses, selects all insertion positions, applies the Kostov–Shapiro filters, and quotients by reversal. It gives **23,178,480** formal words, **1,961,720** lifts, **1,926,986** filtered words and **963,493** pairs. [table.py](table.py) generates Appendix B from [ledger.tsv](ledger.tsv).

## Checks with the companion files

The mathematical inputs and historical sources are distributed separately. This checkout alone cannot verify all 104,792 realizations. If you have `Rolle7_companion_v2.zip`, extract it at repository root and check `sha256sum -c anc/rolle7/COMPANION.sha256` there. The companion provides `work/`, `history/` and the input files expected under `final/`. From `anc/rolle7` run

```sh
python3 audit.py lower
python3 linear.py
python3 audit.py ledger
python3 final/verify85.py --parallel --cross
```

* [lower85.py](final/lower85.py) evaluates 10,636,388 nonzero integer signs on 29 boundaries per polynomial. It verifies 49,322 lists of roots and 3,074 coefficient vectors. Reflection gives exactly 104,792 distinct words. The lower bound can also be checked without any degree-six files by running `python3 final/lower85.py`.
* [linear.py](linear.py) verifies the first 290,727 excluded pairs by exact identities between mean equalities and positive gap, rank and partial-mean inequalities. With the sextic classification this leaves an upper bound of 1,345,532.
* The ledger replay compares all residual sets, known witnesses and the final derivative table. For stages 1–14 and 44–85 it also checks separate lists of exclusions. At stages 15–43 the exclusion sets are reconstructed by difference. The SHA-256 columns hash lexicographically sorted canonical words, each terminated by a single LF, including the last. Hashes and accounting cannot establish the validity of the historical obstructions.
* [verify85.py](final/verify85.py) reconstructs the exact trees of the last 28 pairs. It checks all branches, 441 splits, 147,553 bound updates and 469 leaves. The cross-check builds the linear rows a second way. [search85.py](final/search85.py) supports optional discovery with NumPy and SciPy. Discovery is separate from proof verification.

To check against a fresh sextic replay, use

```sh
(cd ../rolle6_artifact && python3 -m rolle6 verify --output-dir verification_output)
python3 audit.py ledger --six-report ../rolle6_artifact/verification_output/verification.json
```

## Restore from original archives

[restore.py](restore.py) checks SHA-256 before extraction and refuses to replace a different file. Its inputs are the following research archives. Set the corresponding shell variables to local paths. The original ZIPs are not downloaded automatically.

| Variable | File | SHA-256 |
| --- | --- | --- |
| BASE | Rolle_words_degree7_certificates_2026-11-17.zip | `286347facbc99f5abee453a8d50ee397a49a56c4d8e82654cb16b17a0b643b0f` |
| DELTA | Rolle_words_degree7_stage43_history_delta.zip | `92267da61590e94ff111546aa5717a6165544a76a056630d5ddbc128289d5503` |
| FULL | Rolle_words_degree7_stage85_checkpoint.zip | `50c6636c93a7ea7671458c6da46b4e1eba9bfe99c94be125362d36106164c9f6` |
| SMALL | Rolle_words_degree7_stage85_compact.zip | `d731d484caaf7db7284072beb75f0cbe9e65511b82cbce6f05bafaaef16629e0` |
| CONTROL | Rolle_degree7_stage45_independent_controls.zip | `55bbc6a724a87a8f4ba39b3c7ad8726871cff1a86385ead5f20cd59f62d55513` |

```sh
python3 restore.py final "$FULL"  # "$SMALL" also suffices here
python3 restore.py ledger "$FULL" --base "$BASE" --delta "$DELTA"
python3 restore.py sources "$FULL" --base "$BASE" --delta "$DELTA" --controls "$CONTROL"
```

The first command installs inputs for the lower bound and final replay. The second extracts only ledger dependencies. The third reconstructs the historical source tree of 2,074 files, including optional independent controls, with an account-specific link removed from one archive template. Its result has been compared with the source files in the companion. Local inputs and extracted archives are ignored by Git.

## Historical calculations and their limits

| Stages | Where to start after restoration |
| --- | --- |
| 1–15 | `history/rolle7_experiment/rolle7/enumerate.py`, `audit.py` and `audit_stageN.py` in the same package |
| 16–18 | `history/rolle7_experiment/audit_stageN.py` and the corresponding proof notes |
| 19–43 | The stage-numbered scripts in `history/rolle7_experiment/`, including `stage43_verify_certificates.py` and `stage43_verify_polynomials.py` |
| 44 | `history/rolle7_stage45/restore44.py` reconstructs 224 effective exclusions from 226 proposals. The stage 45 replay also covers those 224. |
| 45–48 | `verify_stage45.py` and then `verifyNN.py` in the respective stage folders. These contain the last new positive records. |
| 49–84 | `history/rolle7_stageNN/verifyNN.py` and stage-specific modules. Use individual original checkpoints for their full proof data. |
| 85 | `final/` contains the exact verifier and the optional search program. |

The companion omits large intermediate proof trees. Full stage-specific replays need the original ZIPs. The early history can be rebuilt in a new directory by running

```sh
python3 history/restore_stage43.py --base "$BASE" --delta "$DELTA" --destination work/early
```

For later stages extract one checkpoint and its parent at a time into a clean directory, for example

```sh
python3 restore.py stage "$FULL" --stage 45 --dest work/check45
(cd work/check45/rolle7_stage45 && python3 verify_stage45.py --ledger-only)
python3 restore.py stage "$FULL" --stage 85 --dest work/check85
(cd work/check85/rolle7_stage85 && python3 verify85.py --parallel --cross --parent --unbounded)
```

The last command needs GMP C++ headers and UBSan. It checks the SHA-256 of stage 84, compares the three inherited files and replays the last stage using arbitrary precision for wide operations. Preservation of the previous checkpoint and successful replay of the last step do not validate every earlier mathematical argument.

The catalogue has 52,396 witnessed and 911,097 excluded pairs with zero open pairs. The exact count is conditional on the sextic result and validity of the inherited exclusions at stages 2–84. The 1,820 sextic words with witnesses are established constructively. The assertion that the other 886 have no lift uses that same hypothesis.
