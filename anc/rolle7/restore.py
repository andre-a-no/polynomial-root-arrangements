"""Install local inputs for the degree-seven checkers from hash-pinned research ZIPs."""
import argparse
import hashlib
import shutil
import tempfile
import zipfile
from pathlib import Path, PurePosixPath

HERE = Path(__file__).resolve().parent
BASE = "286347facbc99f5abee453a8d50ee397a49a56c4d8e82654cb16b17a0b643b0f"
DELTA = "92267da61590e94ff111546aa5717a6165544a76a056630d5ddbc128289d5503"
FULL = "50c6636c93a7ea7671458c6da46b4e1eba9bfe99c94be125362d36106164c9f6"
SMALL = "d731d484caaf7db7284072beb75f0cbe9e65511b82cbce6f05bafaaef16629e0"
CONTROL = "55bbc6a724a87a8f4ba39b3c7ad8726871cff1a86385ead5f20cd59f62d55513"
CODE = {".py", ".cpp", ".hpp", ".inc", ".c", ".h"}
TABLES = {"candidates_canonical.txt.gz", "unresolved_canonical.txt.gz",
          "certificates_n7.jsonl.gz", "certificates_n7_new.jsonl.gz",
          "exclusion_ledger.tsv.gz", "new_exclusion_ledger.tsv.gz",
          "stage43.txt.gz", "stage44.txt.gz", "stage44_excluded.txt.gz",
          "witnesses.jsonl.gz", "new_witnesses.jsonl.gz", "positive.jsonl",
          "excluded45.txt.gz", "excluded_by_depth.tsv.gz", "excluded_canonical.txt.gz"}
TABLES.update(f"linear_{i}_8.jsonl.gz" for i in range(8))


def checksum(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def check(path, *allowed):
    if not path or checksum(path) not in allowed:
        raise ValueError(f"Missing or different input: {path}")


def install(root, relative, data):
    name = PurePosixPath(relative)
    if not name.parts or name.is_absolute() or ".." in name.parts or "\\" in relative:
        raise ValueError(relative)
    target = root / name
    if not target.resolve().is_relative_to(root.resolve()):
        raise ValueError(relative)
    if target.exists():
        if target.read_bytes() != data:
            raise FileExistsError(f"Will not overwrite a different file: {target}")
        return
    target.parent.mkdir(parents=True, exist_ok=True)
    with target.open("xb") as f:
        f.write(data)


def selected(z, root, *, tables=False, sources=False, all_files=False, prefix=""):
    for member in z.infolist():
        if member.is_dir() or not member.filename.startswith(prefix):
            continue
        name = member.filename[len(prefix):]
        p = PurePosixPath(name)
        if all_files or (sources and p.suffix in CODE) or (tables and p.name in TABLES):
            data = z.read(member)
            if sources and p.name == "stage43_archive.py":
                # Drop an account-specific URL embedded in a packaging template.
                data = b"".join(line for line in data.splitlines(True) if b"libfile_" not in line)
            install(root, name, data)


def history(checkpoint, dest, mode, stage):
    # At most two intermediate ZIPs are live, even for stage 45.
    with tempfile.TemporaryDirectory() as tmp:
        current = checkpoint
        for n in range(85, 44, -1):
            with zipfile.ZipFile(current) as z:
                folder = f"rolle7_stage{n}"
                if n == stage:
                    selected(z, dest, all_files=True)
                    return
                if n < 85 and mode != "stage":
                    selected(z, dest, tables=mode == "ledger", sources=mode == "sources")
                if n == 45:
                    break
                child = Path(tmp) / f"{n-1}.zip"
                with z.open(f"{folder}/stage{n-1}.zip") as src, child.open("wb") as out:
                    shutil.copyfileobj(src, out, 1024 * 1024)
            if current != checkpoint:
                current.unlink()
            current = child


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["final", "ledger", "stage", "sources"])
    parser.add_argument("checkpoint", type=Path)
    parser.add_argument("--base", type=Path)
    parser.add_argument("--delta", type=Path)
    parser.add_argument("--controls", type=Path)
    parser.add_argument("--stage", type=int, choices=range(45, 86), metavar="45..85")
    parser.add_argument("--dest", type=Path)
    args = parser.parse_args()
    check(args.checkpoint, FULL, SMALL if args.mode == "final" else FULL)
    if args.mode == "final":
        # Keep the repository checker. Require byte equality with its archived source.
        dest = args.dest or HERE / "final"
        with zipfile.ZipFile(args.checkpoint) as z:
            prefix = "rolle7_stage85/"
            for name in z.namelist():
                if name.startswith(prefix) and not name.endswith(("/", ".zip")):
                    install(dest, name[len(prefix):], z.read(name))
    else:
        dest = args.dest or HERE / ("history" if args.mode == "sources" else "work")
        if args.mode == "stage":
            if args.stage is None:
                parser.error("stage needs --stage N")
        else:
            if args.stage is not None:
                parser.error("--stage is only used in stage mode")
            check(args.base, BASE)
            check(args.delta, DELTA)
            for path in (args.base, args.delta):
                with zipfile.ZipFile(path) as z:
                    selected(z, dest, tables=args.mode == "ledger", sources=args.mode == "sources")
            if args.mode == "sources" and args.controls:
                check(args.controls, CONTROL)
                with zipfile.ZipFile(args.controls) as z:
                    selected(z, dest / "controls45", sources=True)
        history(args.checkpoint, dest, args.mode, args.stage)
    print("Installed", args.mode, "in", dest)


if __name__ == "__main__":
    main()
