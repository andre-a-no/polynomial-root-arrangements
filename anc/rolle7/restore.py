"""Install degree-seven data from SHA-256 pinned distribution or original ZIPs."""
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


FILES = {"replay": "rolle7-replay.zip", "early": "rolle7-stages01-43.zip",
         "stage": "rolle7-stages45-85.zip", "controls": "rolle7-controls45.zip"}


def archive(mode, source):
    """Validate a distribution ZIP before accessing any of its members."""
    name = FILES[mode]
    digests = {k: v for v, k in (s.split() for s in
               (HERE / "public-SHA256SUMS").read_text().splitlines())}
    path = source / name
    check(path, digests[name])
    return path


def release(mode, source, dest, stage):
    path = archive(mode, source)
    roots = {"replay": HERE.parents[1], "early": HERE / "work" / "early",
             "controls": HERE / "work" / "controls45", "stage": HERE / "work" / "checkpoints"}
    dest = dest or roots[mode]
    if mode == "stage":
        history(path, dest, mode, stage)
    else:
        with zipfile.ZipFile(path) as z:
            selected(z, dest, all_files=True)
    print("Installed", mode, "in", dest)


def legacy_final(path, dest):
    """The original and distribution checkers pin different stage 84 ZIPs."""
    prefix = "rolle7_stage85/"
    with zipfile.ZipFile(path) as z:
        old = z.read(prefix + "verify85.py")
        checker = (HERE / "final/verify85.py").read_bytes()
        # The only permitted source edit is the stage 84 parent ZIP digest.
        if checker != old.replace(
                b"d41d560a88e7a2db85e582d22a9caa58b0dc977f6a379460d145ad670614b3da",
                b"f682a4bf23cb55f79cef8077b1abe22466851979c2d61c95a35585091080e621"):
            raise ValueError("Unexpected change in the stage 85 checker")
        for name in z.namelist():
            if name.startswith(prefix) and not name.endswith(("/", ".zip")):
                relative = name[len(prefix):]
                data = z.read(name)
                if relative == "verify85.py":
                    data = checker
                elif relative == "SHA256SUMS":
                    data = data.replace(hashlib.sha256(old).hexdigest().encode(),
                                        hashlib.sha256(checker).hexdigest().encode())
                install(dest, relative, data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=[*FILES, "final", "ledger", "sources"])
    parser.add_argument("checkpoint", type=Path, nargs="?", help="original research ZIP")
    parser.add_argument("--from-dir", type=Path, help="folder containing distribution ZIPs")
    parser.add_argument("--base", type=Path)
    parser.add_argument("--delta", type=Path)
    parser.add_argument("--controls", type=Path)
    parser.add_argument("--stage", type=int, choices=range(45, 86), metavar="45..85")
    parser.add_argument("--dest", type=Path)
    args = parser.parse_args()
    if (args.mode == "stage") != (args.stage is not None):
        parser.error("use --stage N exactly in stage mode")
    if args.from_dir is not None:
        if args.mode not in FILES or any((args.checkpoint, args.base, args.delta, args.controls)):
            parser.error("--from-dir requires replay, early, stage or controls without legacy ZIPs")
        release(args.mode, args.from_dir, args.dest, args.stage)
        return
    if args.mode in FILES and args.mode != "stage":
        parser.error("provide the distribution ZIP directory with --from-dir")
    if not args.checkpoint:
        parser.error("pass a checkpoint or use --from-dir with the distribution ZIPs")
    check(args.checkpoint, FULL, SMALL if args.mode == "final" else FULL)
    if args.mode == "final":
        dest = args.dest or HERE / "final"
        legacy_final(args.checkpoint, dest)
    else:
        dest = args.dest or HERE / "work"
        if args.mode == "sources":
            dest = args.dest or HERE / "work" / "legacy-sources"
        if args.mode != "stage":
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
