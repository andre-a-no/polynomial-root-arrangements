# Manuscript source archive

[arxiv-source.zip](arxiv-source.zip) contains the seven files needed to build version 2.0. Use `main.tex` as the entry point. The bibliography is supplied both as BibTeX source and as a compiled BBL. No shell escape, computational data or external downloads are needed for typesetting.

| File | Purpose |
| --- | --- |
| `main.tex` | Main document, sextic proof and disclosures |
| `degree7.tex` | Septic results and certificate arguments |
| `replay7.tex` | Reproduction scope and instructions |
| `stage_table.tex`, `stage7_table.tex` | Separate ledgers for the two degrees |
| `main.bib`, `main.bbl` | References |

Unlike the v1.1 ZIP, this revision packages the manuscript separately from the computation. The [sextic artifact](../anc/rolle6_artifact/README.md) remains in the repository. The [septic guide](../anc/rolle7/README.md) lists the checks and provides commands for downloading the [public verification files](https://github.com/andre-a-no/polynomial-root-arrangements/releases/tag/rolle-v2.0). The PDF at repository root is excluded from the ZIP.

Rebuild with [these commands](../README_submission.md). Check [SHA256SUMS](SHA256SUMS) from the repository root. [metadata.txt](metadata.txt) is a draft for the author. No submission of this revision has been made.
