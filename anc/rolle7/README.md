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

## Availability and verification scope

The [historical verification sources](history) and the [final verifier](final) are in this checkout. The [run record](../../validation/2026-12-12/replay.json) reports previous computations. A clean checkout can regenerate the candidate set and check the counts in the table. It cannot yet replay the 52,396 witnesses or the full history of exclusions. The data files below have been prepared, but their public release is pending.

| File in [the SHA-256 manifest](public-SHA256SUMS) | Purpose |
| --- | --- |
| `rolle7-replay.zip` | Witnesses, first linear certificates, residual sets, stage 85 trees and reference outputs |
| `rolle7-stages01-43.zip` | Early verifier inputs, including proof records and realization sources |
| `rolle7-stages45-85.zip` | Nested checkpoints, including the transition from stage 43 through 44 to 45 |
| `rolle7-controls45.zip` | Additional checks for stage 45 and their reference outputs |

The manifest identifies the intended download bytes. It is not evidence of a successful mathematical replay. The ZIPs do not need to be extracted manually. Set `DATA` to the absolute directory containing the downloaded files. The installer validates the requested file before extraction and refuses to replace different content. To check all four at once, run

```sh
MANIFEST="$PWD/public-SHA256SUMS"
(cd "$DATA" && sha256sum -c "$MANIFEST")
```

## Witnesses, first exclusion, partition and final trees

From `anc/rolle7` run

```sh
python3 restore.py replay --from-dir "$DATA"
(cd final && sha256sum -c SHA256SUMS)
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

## Stage-by-stage checks

### Stages 1–43

```sh
python3 restore.py early --from-dir "$DATA"
cd work/early/rolle7_experiment
sha256sum -c SHA256SUMS
python3 stage43_verify_certificates.py --workers 4
python3 stage43_verify_polynomials.py
```

The commands illustrate one increment. Use the following entry points from the extracted experiment directory. Some early scripts write results. Use a fresh extraction with `--dest` when running them independently. Symbolic checks require SymPy. Some historical modules also use NumPy and SciPy.

| Stages | Entry points |
| --- | --- |
| 1–15 | [Package](history/rolle7_experiment/rolle7), `python3 -m rolle7.audit` and `python3 -m rolle7.audit_stageN` for N from 2 to 15. See also `verify_stage15_independent.py`. |
| 16–18 | `verify_stageN_certificates.py` and the corresponding polynomial, boundary or height checks |
| 19–43 | `stageN_verify_certificates.py` and `stageN_verify_polynomials.py` |

For stages 19–43 the archive includes 1,329 indexed proof files. The witness records for stages 30–43 include the input files named in each realization source index. Only completion records needed by the early checkers are kept from worker logs.

### Stages 44–85

Return to `anc/rolle7`. Stage 44 has no separate ZIP. The [transition code](history/rolle7_stage45/restore44.py) checks the compressed stage 43 residual, reconciles 226 proposals with two words already absent and produces 224 effective exclusions. The resulting residual has 74,819 pairs. The stage 45 verifier covers the effective exclusions.

```sh
python3 restore.py stage --stage 45 --from-dir "$DATA"
python3 history/rolle7_stage45/restore44.py "$DATA/rolle7-stages01-43.zip" work/bridge
(cd work/checkpoints/rolle7_stage45 && python3 verify_stage45.py --ledger-only)
python3 restore.py controls --from-dir "$DATA"
python3 restore.py stage --stage 85 --from-dir "$DATA"
(cd work/checkpoints/rolle7_stage85 && python3 verify85.py --parallel --cross --parent --unbounded)
```

Omit `--ledger-only` for the full stage 45 check. The additional controls have their own README under `work/controls45`. Request a stage from 46 to 84 in the same way and run its `verifyNN.py` in the extracted `rolle7_stageNN` directory. Each extracted checkpoint after stage 45 contains the previous ZIP. Extract one at a time to limit disk use. The last command needs GMP C++ headers and UBSan. It checks the stage 84 digest and the three transferred files, then uses arbitrary precision for wide operations.

The distribution omits account links and local paths. Repacking the nested archives changed their ZIP digests. The stage-specific checkers pin the corresponding repacked parents. Avoid mixing the original and repacked trees.

## Original research archives

The positional arguments in the preprint still apply to the original files. In a separate checkout, set the shell variables to their absolute paths.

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
python3 restore.py stage "$FULL" --stage 85 --dest work/original
(cd work/original/rolle7_stage85 && python3 verify85.py --parallel --cross --parent --unbounded)
```

The original final importer checks that the source differs only in the parent ZIP digest and adjusts its manifest entry. Use the isolated original checkpoint for the parent check.

## Interpretation

The catalogue has 52,396 witnessed and 911,097 excluded pairs with zero open pairs. The exact count is conditional on the sextic result and validity of the inherited exclusions at stages 2–84. The 1,820 sextic words with witnesses are established constructively. The assertion that the other 886 have no lift uses that same hypothesis.
