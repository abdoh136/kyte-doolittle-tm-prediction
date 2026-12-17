import tempfile
import unittest
from pathlib import Path
from protein_sequence_reading_cleaning import clean_sequence, get_protein_id, read_fasta

class TestProteinSequenceCleaning(unittest.TestCase):
    def test_uppercase_and_whitespace(self):
        self.assertEqual(clean_sequence(" acdE F\nGH "), "ACDEFGH")

    def test_terminal_stop_symbol(self):
        self.assertEqual(clean_sequence("MKT*"), "MKT")

    def test_nonstandard_symbol_is_reported(self):
        with self.assertRaisesRegex(ValueError, "X"):
            clean_sequence("ACDX", "test")

    def test_empty_sequence_is_rejected(self):
        with self.assertRaises(ValueError):
            clean_sequence("   ")

    def test_fasta_multiple_lines_and_records(self):
        content = ">sp|TEST1|Protein one\nacde\nfgh\n>sp|TEST2|Protein two\nMKT*\n"
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "test.fasta"
            path.write_text(content, encoding="utf-8")
            result = read_fasta(path)
        self.assertEqual(result["TEST1"], "ACDEFGH")
        self.assertEqual(result["TEST2"], "MKT")

    def test_uniprot_accession_is_used_as_id(self):
        self.assertEqual(get_protein_id("sp|P02945|BACR_HALSA Bacteriorhodopsin"), "P02945")
        self.assertEqual(get_protein_id("tr|A0A000|SOME_ID Some protein"), "A0A000")

    def test_plain_header_uses_first_word(self):
        self.assertEqual(get_protein_id("my_protein description here"), "my_protein")

    def test_file_with_bom_from_notepad(self):
        content = ">sp|P1|TEST Test protein\nMKT\n"
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "bom.fasta"
            path.write_text(content, encoding="utf-8-sig")
            result = read_fasta(path)
        self.assertEqual(result, {"P1": "MKT"})

if __name__ == "__main__":
    unittest.main()
