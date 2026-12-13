"""Installation tests with miniature ZIPs. No research data are needed."""
import hashlib
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import zipfile

import restore


class DistributionTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.target = self.root / "dest"

    def make_zip(self, mode, entries):
        name = restore.FILES[mode]
        path = self.root / name
        with zipfile.ZipFile(path, "w") as z:
            for item, data in entries.items():
                z.writestr(item, data)
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        (self.root / "public-SHA256SUMS").write_text(f"{digest}  {name}\n")
        return path

    def test_distribution_inventory(self):
        rows = (restore.HERE / "public-SHA256SUMS").read_text().splitlines()
        names = []
        for line in rows:
            digest, name = line.split("  ")
            self.assertRegex(digest, r"^[0-9a-f]{64}$")
            names.append(name)
        self.assertCountEqual(names, restore.FILES.values())

    def test_bad_digest_before_extraction(self):
        path = self.make_zip("replay", {"anc/rolle7/work/a": b"1"})
        with path.open("ab") as f:
            f.write(b"damaged")
        with patch.object(restore, "HERE", self.root), self.assertRaises(ValueError):
            restore.release("replay", self.root, self.target, None)
        self.assertFalse(self.target.exists())

    def test_early_and_existing_content(self):
        name = "rolle7_experiment/results/stage43/a"
        self.make_zip("early", {name: b"proof"})
        with patch.object(restore, "HERE", self.root):
            for _ in range(2):
                restore.release("early", self.root, self.target, None)
            self.assertEqual((self.target / name).read_bytes(), b"proof")
            (self.target / name).write_bytes(b"different")
            with self.assertRaises(FileExistsError):
                restore.release("early", self.root, self.target, None)

    def test_nested_checkpoint(self):
        parent = self.root / "stage84.zip"
        with zipfile.ZipFile(parent, "w") as z:
            z.writestr("rolle7_stage84/results/a", b"stage 84")
        self.make_zip("stage", {"rolle7_stage85/stage84.zip": parent.read_bytes(),
                                "rolle7_stage85/results/a": b"stage 85"})
        with patch.object(restore, "HERE", self.root):
            restore.release("stage", self.root, self.target, 84)
        self.assertEqual((self.target / "rolle7_stage84/results/a").read_bytes(), b"stage 84")
        self.assertFalse((self.target / "rolle7_stage85").exists())


if __name__ == "__main__":
    unittest.main()
