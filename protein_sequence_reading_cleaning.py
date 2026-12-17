"""
Module 1: Protein Sequence Reading and Cleaning
Project: Predicting Transmembrane Regions Using the Kyte-Doolittle Method

Reads protein sequences from FASTA files, removes formatting characters,
converts sequences to uppercase, and reports non-standard amino-acid symbols.

Output format:
    {protein_id: cleaned_sequence}

The output dictionary is designed to be passed to Module 2
(hydropathy score table).
"""

from pathlib import Path
from typing import Dict, Union

# The 20 standard amino-acid one-letter codes.
STANDARD_AMINO_ACIDS = set("ACDEFGHIKLMNPQRSTVWY")



def get_protein_id(header: str) -> str:
    """
    Get the protein ID from a FASTA header (without the '>').

    UniProt headers look like "sp|P02945|BACR_HALSA Bacteriorhodopsin ...".
    For these, the accession in the middle (P02945) is returned, so the ID
    matches the UniProt entry used for the known TM regions in Module 4.
    For any other header, the first word is returned.
    """
    first_word = header.split()[0]
    parts = first_word.split("|")
    if len(parts) >= 3 and parts[0] in ("sp", "tr") and parts[1]:
        return parts[1]
    return first_word

def clean_sequence(sequence: str, protein_id: str = "unknown") -> str:
    """
    Clean one protein sequence.

    Removes whitespace and digits, converts letters to uppercase, and
    removes terminal stop symbols (*). Non-standard amino-acid symbols
    are reported with their positions and are not silently deleted.

    Returns:
        A cleaned sequence containing only standard amino-acid symbols.

    Raises:
        ValueError: If a non-standard amino-acid symbol is found.
    """
    cleaned = "".join(
        character.upper()
        for character in sequence
        if not character.isspace() and not character.isdigit()
    )

    # A stop symbol at the end can occur in some FASTA sequence exports.
    cleaned = cleaned.rstrip("*")

    invalid_positions = [
        (position, amino_acid)
        for position, amino_acid in enumerate(cleaned, start=1)
        if amino_acid not in STANDARD_AMINO_ACIDS
    ]

    if invalid_positions:
        details = ", ".join(
            f"'{amino_acid}' at position {position}"
            for position, amino_acid in invalid_positions
        )
        raise ValueError(
            f"Protein '{protein_id}' contains non-standard amino-acid "
            f"symbol(s): {details}. The sequence was not modified."
        )

    if not cleaned:
        raise ValueError(f"Protein '{protein_id}' has an empty sequence.")

    return cleaned


def read_fasta(file_path: Union[str, Path]) -> Dict[str, str]:
    """
    Read and clean all protein sequences from a FASTA file.

    FASTA headers begin with '>'. The protein ID comes from
    get_protein_id(): the UniProt accession (e.g. P02945) for UniProt
    headers, otherwise the first word after '>'. The complete header is
    kept by read_fasta_records().

    Returns:
        Dictionary in the form {protein_id: cleaned_sequence}.
    """
    records = {}
    current_id = None
    current_sequence_parts = []

    file_path = Path(file_path)

    if not file_path.is_file():
        raise FileNotFoundError(f"FASTA file not found: {file_path}")

    with file_path.open("r", encoding="utf-8-sig") as fasta_file:
        for line_number, line in enumerate(fasta_file, start=1):
            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):
                # Save the previous record before starting a new one.
                if current_id is not None:
                    if current_id in records:
                        raise ValueError(
                            f"Duplicate FASTA ID '{current_id}' found."
                        )
                    raw_sequence = "".join(current_sequence_parts)
                    records[current_id] = clean_sequence(
                        raw_sequence, current_id
                    )

                header = line[1:].strip()
                if not header:
                    raise ValueError(
                        f"Empty FASTA header at line {line_number}."
                    )

                current_id = get_protein_id(header)
                current_sequence_parts = []

            else:
                if current_id is None:
                    raise ValueError(
                        f"Sequence data found before the first FASTA "
                        f"header (line {line_number})."
                    )
                current_sequence_parts.append(line)

    # Save the final record.
    if current_id is not None:
        if current_id in records:
            raise ValueError(f"Duplicate FASTA ID '{current_id}' found.")
        raw_sequence = "".join(current_sequence_parts)
        records[current_id] = clean_sequence(raw_sequence, current_id)

    if not records:
        raise ValueError("No protein sequences were found in the FASTA file.")

    return records


def read_fasta_records(file_path: Union[str, Path]):
    """
    Read FASTA records while retaining each full header description.

    Returns:
        A list of dictionaries with 'id', 'description', and 'sequence'.
    """
    records = []
    current_header = None
    current_sequence_parts = []

    file_path = Path(file_path)

    if not file_path.is_file():
        raise FileNotFoundError(f"FASTA file not found: {file_path}")

    def save_record(header, sequence_parts):
        if header is None:
            return
        protein_id = get_protein_id(header)
        sequence = clean_sequence("".join(sequence_parts), protein_id)
        records.append({
            "id": protein_id,
            "description": header,
            "sequence": sequence
        })

    with file_path.open("r", encoding="utf-8-sig") as fasta_file:
        for line_number, line in enumerate(fasta_file, start=1):
            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):
                save_record(current_header, current_sequence_parts)
                current_header = line[1:].strip()
                if not current_header:
                    raise ValueError(
                        f"Empty FASTA header at line {line_number}."
                    )
                current_sequence_parts = []
            else:
                if current_header is None:
                    raise ValueError(
                        f"Sequence data found before the first FASTA "
                        f"header (line {line_number})."
                    )
                current_sequence_parts.append(line)

    save_record(current_header, current_sequence_parts)

    if not records:
        raise ValueError("No protein sequences were found in the FASTA file.")

    ids = [record["id"] for record in records]
    if len(ids) != len(set(ids)):
        raise ValueError("Duplicate protein IDs were found in the FASTA file.")

    return records


def save_cleaned_fasta(sequences: Dict[str, str],
                       output_path: Union[str, Path]) -> None:
    """Save cleaned sequences as a FASTA file."""
    output_path = Path(output_path)

    with output_path.open("w", encoding="utf-8") as output_file:
        for protein_id, sequence in sequences.items():
            output_file.write(f">{protein_id}\n")
            for start in range(0, len(sequence), 60):
                output_file.write(sequence[start:start + 60] + "\n")


def self_test() -> None:
    """Run small checks for the cleaning function."""
    assert clean_sequence(" acdE F\nGH ") == "ACDEFGH"
    assert clean_sequence("MKT*") == "MKT"
    assert get_protein_id("sp|P02945|BACR_HALSA Bacteriorhodopsin") == "P02945"
    assert get_protein_id("my_protein test") == "my_protein"

    try:
        clean_sequence("ACDX", "test_protein")
    except ValueError as error:
        assert "X" in str(error)
    else:
        raise AssertionError("A non-standard amino-acid symbol was not detected.")

    print("All Module 1 self-tests passed.")


if __name__ == "__main__":
    self_test()
