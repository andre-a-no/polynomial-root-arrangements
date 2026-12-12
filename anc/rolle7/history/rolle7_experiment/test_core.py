import unittest,gzip,json,copy
from pathlib import Path
from rolle7.words import count_words,validate_word
from rolle7.enumerate import shifted_tableau_count,lifts
from rolle7.witnesses import verify_witness,VerificationError,_unique_object
from rolle7.audit import check_linear_nodes,reflect

ROOT=Path(__file__).resolve().parent

class ExactCoreTests(unittest.TestCase):
    def test_two_counts(self):
        for n,expected in enumerate([1,1,2,12,286,33592,23178480],1):
            self.assertEqual(count_words(n),expected)
            self.assertEqual(shifted_tableau_count(n),expected)
    def test_simple_example_and_reflection(self):
        row=json.loads((ROOT/'results/simple_example.json').read_text());w=row['word'];c=row['certificate']
        verify_witness(w,c,7);verify_witness(w[::-1],reflect(c),7)
        bad=copy.deepcopy(c);bad['boundaries'][1]=bad['boundaries'][0]
        with self.assertRaises(ValueError):verify_witness(w,bad,7)
    def test_bad_word_rejected(self):
        with self.assertRaises(ValueError):validate_word('0'*28,7)
    def test_duplicate_json_keys_rejected(self):
        with self.assertRaises(ValueError):json.loads('{"x":1,"x":2}',object_pairs_hook=_unique_object)
    def test_linear_identity_tampering(self):
        with gzip.open(ROOT/'results/linear_0_8.jsonl.gz','rt') as f:row=json.loads(next(f))
        check_linear_nodes(row['word'],row['certificate'])
        bad=copy.deepcopy(row['certificate']);bad['positive'][0][1]*=-1
        with self.assertRaises(ValueError):check_linear_nodes(row['word'],bad)
        bad=copy.deepcopy(row['certificate']);bad['positive'][0][1]+=1
        with self.assertRaises(ValueError):check_linear_nodes(row['word'],bad)

if __name__=='__main__':unittest.main()
