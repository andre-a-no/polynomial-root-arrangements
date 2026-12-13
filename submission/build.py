"""Create a deterministic, manuscript-only source archive after the PDF build."""
import hashlib
from pathlib import Path
import zipfile

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "submission"
SOURCES = ("main.tex", "main.bib", "main.bbl", "degree7.tex",
           "stage_table.tex", "stage7_table.tex", "replay7.tex")


def main():
    archive = OUT / "arxiv-source.zip"
    with zipfile.ZipFile(archive, "w") as z:
        for name in SOURCES:
            info = zipfile.ZipInfo(name, (2026, 12, 12, 0, 0, 0))
            info.external_attr = 0o100644 << 16
            z.writestr(info, (ROOT / name).read_bytes(), compress_type=zipfile.ZIP_DEFLATED)
    files = [ROOT / "main.pdf", archive, OUT / "metadata.txt"]
    (OUT / "SHA256SUMS").write_text("".join(
        f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.relative_to(ROOT)}\n" for p in files
    ))


if __name__ == "__main__":
    main()
