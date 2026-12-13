# Proposed revision 2.0

**Counting Rolle words in degrees six and seven**
Andrey A. Novikov · 12 December 2026 · 19 pages

[PDF](main.pdf) · [Manuscript source ZIP](submission/arxiv-source.zip) · [Metadata and abstract](submission/metadata.txt) · [Verification guide](anc/rolle7/README.md)

The revision retains the degree-six argument and adds the constructive lower bound for degree seven, the lifting count, the first linear obstruction, the final exclusion trees and the 85-stage ledger. The conditional equality depends on the earlier exclusions. The disclosure of substantial AI assistance and the limits of verification are on the title page and in Section 11.

## Build and check

Run these commands at repository root.

```sh
latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex
python3 submission/build.py
sha256sum -c submission/SHA256SUMS
```

The source archive is sufficient for a standalone pdfLaTeX build. The computation is documented in the repository. The [historical verification programs](anc/rolle7/history) are included in the repository. The [verification files](https://github.com/andre-a-no/polynomial-root-arrangements/releases/tag/rolle-v2.0) are distributed with the tagged source tree. See [the package notes](submission/README.md) for the contents and the change from version 1.1.

The suggested categories remain math.CA and math.CO. This is a proposed revision only. No new submission, license selection or endorsement is asserted.
