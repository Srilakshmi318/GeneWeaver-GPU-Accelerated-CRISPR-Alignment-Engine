
from pathlib import Path

from src.parser import parse_fasta
from src.chunker import split_sequence
from src.cpu_engine import find_matches


# Project configuration
FASTA_FILE = Path("data/input/sample_genome.fasta")
GUIDE_SEQUENCE = "ATCGAT"
CHUNK_SIZE = 20
OVERLAP = 8
MAX_MISMATCHES = 1


def main():
    print("=" * 55)
    print("       GENEWEAVER - CRISPR ALIGNMENT ENGINE")
    print("=" * 55)

    # Step 1: Check FASTA file
    if not FASTA_FILE.exists():
        print(f"Error: FASTA file not found: {FASTA_FILE}")
        return

    # Step 2: Parse FASTA file
    print("\n[1] Reading FASTA genome...")

    try:
        records = parse_fasta(FASTA_FILE)
    except (ValueError, OSError) as error:
        print(f"FASTA parsing error: {error}")
        return

    print(f"Successfully loaded {len(records)} sequences.")

    # Step 3: Process each chromosome
    total_matches = 0

    for record in records:
        chromosome = record["id"]
        genome = record["sequence"]

        print(f"\n[2] Processing: {chromosome}")
        print(f"Genome length: {len(genome)} bases")

        chunks = split_sequence(
            genome,
            chunk_size=CHUNK_SIZE,
            overlap=OVERLAP
        )

        print(f"Number of chunks: {len(chunks)}")

        # Step 4: CPU alignment
        print("\n[3] Running CPU alignment...")

        results, elapsed = find_matches(
            genome,
            GUIDE_SEQUENCE,
            MAX_MISMATCHES
        )

        total_matches += len(results)

        print(f"Matches found: {len(results)}")
        print(f"Execution time: {elapsed:.6f} seconds")

        # Step 5: Display results
        for result in results:
            print(
                f"Position: {result['position']} | "
                f"Mismatches: {result['mismatches']}"
            )

    # Final summary
    print("\n" + "=" * 55)
    print("             GENEWEAVER SUMMARY")
    print("=" * 55)
    print(f"Total chromosomes scanned: {len(records)}")
    print(f"Guide sequence: {GUIDE_SEQUENCE}")
    print(f"Maximum mismatches: {MAX_MISMATCHES}")
    print(f"Total matches found: {total_matches}")
    print("\nGenome scanning completed successfully!")


if __name__ == "__main__":
    main()
