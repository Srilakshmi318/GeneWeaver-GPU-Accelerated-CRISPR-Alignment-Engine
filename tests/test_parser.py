
import unittest
import tempfile
from pathlib import Path

from src.parser import parse_fasta


class TestFASTAParser(unittest.TestCase):

    def setUp(self):
        self.temp_dir = tempfile.TemporaryDirectory()
        self.fasta_path = Path(self.temp_dir.name) / "test.fasta"

    def tearDown(self):
        self.temp_dir.cleanup()

    def test_parse_multiple_sequences(self):
        self.fasta_path.write_text(
            ">Chromosome_1\nATCGATCG\n"
            ">Chromosome_2\nGCTAGCTA\n",
            encoding="utf-8"
        )

        records = parse_fasta(self.fasta_path)

        self.assertEqual(len(records), 2)
        self.assertEqual(records[0]["id"], "Chromosome_1")
        self.assertEqual(records[0]["sequence"], "ATCGATCG")
        self.assertEqual(records[0]["length"], 8)

    def test_empty_file(self):
        self.fasta_path.write_text("", encoding="utf-8")

        with self.assertRaises(ValueError):
            parse_fasta(self.fasta_path)

    def test_invalid_sequence(self):
        self.fasta_path.write_text(
            ">Chromosome_1\nATCGXYZ\n",
            encoding="utf-8"
        )

        with self.assertRaises(ValueError):
            parse_fasta(self.fasta_path)


if __name__ == "__main__":
    unittest.main()
