# Counting Rolle words in degrees six and seven

**Andrey A. Novikov · Preprint v2.0 · 12 December 2026 · Not peer reviewed**

[Download verification files](https://github.com/andre-a-no/polynomial-root-arrangements/releases/tag/rolle-v2.0) · [Read the paper](main.pdf) · [LaTeX source](main.tex) · [Degree six](anc/rolle6_artifact/README.md) · [Degree seven](anc/rolle7/README.md) · [Source package](submission/README.md)

A Rolle word records the derivative order at each zero of a polynomial and its nonconstant derivatives, read from left to right. We require every root to be real and all roots in the combined list to be distinct. A word and its reversal count separately.

| Degree | Formal words | Result | Evidence |
| --- | ---: | --- | --- |
| 6 | 33,592 | **2,706** | Integer witnesses and 53 checked exclusion stages |
| 7 | 23,178,480 | **At least 104,792** | 52,396 integer polynomials and their reflections |
| 7 | | **104,792 conditional on the inherited exclusions** | The 85-stage partition ends with zero open pairs |

The degree-seven lower bound stands independently of the sextic catalogue. The calculation of equality uses the sextic classification and the soundness of the exclusions in stages 2–84. The [ledger](anc/rolle7/ledger.tsv) checks membership and counts. A proof of impossibility for a removed word still requires its stage-specific argument. The preprint describes the first linear certificates and the final 28 exclusion trees.

## Start here

Use Python 3.11 or later with assertions enabled. These commands need no external archives.

```sh
(cd anc/rolle6_artifact && python3 -m unittest discover -s tests -v)
(cd anc/rolle6_artifact && python3 -m rolle6 verify --output-dir verification_output)
(cd anc/rolle7 && python3 -m unittest discover -s tests -v)
(cd anc/rolle7 && python3 example.py 0 1 3 7 15 31 63)
(cd anc/rolle7 && python3 audit.py enumerate)
```

[Degree-seven verification sources](anc/rolle7/history) are included. The sextic verifier is self-contained. For degree seven, download [rolle7-replay.zip](https://github.com/andre-a-no/polynomial-root-arrangements/releases/download/rolle-v2.0/rolle7-replay.zip) to check the witnesses, first linear exclusions, 85-stage partition and final trees. The [release](https://github.com/andre-a-no/polynomial-root-arrangements/releases/tag/rolle-v2.0) also provides the early proofs, late checkpoints and additional controls. See the [reproduction guide](anc/rolle7/README.md) for all commands and checksums.

Build the paper with `latexmk -pdf main.tex` or use pdfLaTeX, BibTeX and two further pdfLaTeX passes.

## Provenance and scope

ChatGPT (OpenAI) generated most of the mathematical development, software, certificates and manuscript under the direction of the human author. The author takes responsibility for submitted versions. The paper and the [original provenance note](anc/rolle6_artifact/AI_PROVENANCE.md) describe the roles in detail. No independent human audit of the full chain or certification of publication priority is claimed.

The counts concern root orders. Connected components of coefficient space and the asymptotic density problem are separate questions. The manuscript discusses Shapiro and Shapiro, Kostov, Kostov and Shapiro, and Ferudun.

Version 2.0 is a proposed revision. No distribution license has been selected here.
