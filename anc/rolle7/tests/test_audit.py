import csv
import tempfile
import unittest
from pathlib import Path

import audit
from example import example
from final import algebra85, lower85
from linear import verify
from restore import install
from rolle6.words import enumerate_words


class Checks(unittest.TestCase):
    def test_lifts(self):
        for n in range(2, 7):
            lifted = [w for tail in enumerate_words(n-1) for w in audit.lifts(tail)]
            self.assertEqual(sorted(lifted), list(enumerate_words(n)))

    def test_example_and_damage(self):
        w, data = example([0, 1, 3, 7, 15, 31, 63])
        lower85.check(w, data)
        self.assertEqual(w, example([0, -1, -3, -7, -15, -31, -63])[0])
        data["boundaries"][2] = data["boundaries"][1]
        with self.assertRaises(AssertionError):
            lower85.check(w, data)

    def test_symmetric_collision(self):
        with self.assertRaises(ValueError):
            example(list(range(-3, 4)))

    def test_bad_dual(self):
        w, _ = example([0, 1, 3, 7, 15, 31, 63])
        for rows in ([], [[0, 1]], [[0, -1]], [[0, 1], [0, 1]]):
            with self.assertRaises(ValueError):
                verify(w, {"positive": rows, "equalities": []})

    def test_no_double_count(self):
        self.assertEqual(audit.transition({"a", "b"}, set(), {"a"}, {"b"}, 1), {"b"})
        for after, gained, excluded in [({"x"}, set(), set()), ({"a"}, {"a"}, set()),
                                         (set(), set(), set()), (set(), {"a"}, {"a"})]:
            with self.assertRaises(ValueError):
                audit.transition({"a"}, after, gained, excluded, 1)

    def test_algebra(self):
        self.assertEqual(algebra85.identities(), 1331)

    def test_restore_safety(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            for name in ("../escape", "/absolute", "a/../b"):
                with self.assertRaises(ValueError):
                    install(directory, name, b"test")
            install(directory, "a", b"v1")
            with self.assertRaises(FileExistsError):
                install(directory, "a", b"v2")

    def test_ledger(self):
        with (audit.HERE / "ledger.tsv").open() as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        self.assertEqual(len(rows), 85)
        left, positive = 963493, 0
        for i, row in enumerate(rows, 1):
            self.assertEqual(int(row["stage"]), i)
            gains, drops = int(row["new_pairs"]), int(row["excluded_pairs"])
            self.assertGreaterEqual(min(gains, drops), 0)
            left -= gains + drops
            positive += gains
            self.assertEqual((left, positive), (int(row["open_pairs"]), int(row["witness_pairs"])))
        self.assertEqual((left, positive), (0, 52396))


if __name__ == "__main__":
    unittest.main()
