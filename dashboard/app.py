
import sys
from pathlib import Path

from textual.app import App, ComposeResult
from textual.containers import Vertical
from textual.widgets import Header, Footer, Static, ProgressBar
from rich.text import Text

PROJECT_ROOT = Path(__file__).resolve().parent.parent

if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from src.parser import parse_fasta
from src.cpu_engine import find_matches


class GeneWeaverApp(App):

    TITLE = "GENEWEAVER - CRISPR GPU ENGINE"
    SUB_TITLE = "Genomic Analysis Dashboard"

    CSS = """
    Screen {
        align: center middle;
    }

    #dashboard {
        width: 95%;
        height: 90%;
        border: round green;
        padding: 1 2;
    }

    .info {
        color: cyan;
        margin: 1 0;
    }

    #results {
        height: 1fr;
        overflow-y: auto;
        color: white;
        margin: 1 0;
    }

    #status {
        color: green;
        margin: 1 0;
    }
    """

    GUIDE_SEQUENCE = "ATCGAT"
    MAX_MISMATCHES = 1

    def compose(self) -> ComposeResult:

        yield Header()

        with Vertical(id="dashboard"):

            yield Static(
                "GENEWEAVER - INTEGRATED CRISPR ENGINE",
                classes="info"
            )

            yield Static("GPU: Checking availability...", id="gpu")

            yield Static("Status: Initializing...", id="status")

            yield Static("Chromosomes: 0", id="chromosomes")

            yield Static("Total DNA bases: 0", id="bases")

            yield Static(
                f"Guide sequence: {self.GUIDE_SEQUENCE}",
                id="guide"
            )

            yield Static("Total matches: 0", id="total_matches")

            yield Static(
                "CPU execution time: Waiting...",
                id="time"
            )

            yield Static("Scan progress: 0%", id="progress_text")

            yield ProgressBar(
                total=100,
                show_eta=False,
                id="progress"
            )

            yield Static(
                "MATCH RESULTS (Green = Match, Red = Mismatch)",
                classes="info"
            )

            yield Static(
                "Waiting for scan...",
                id="results"
            )

        yield Footer()

    def on_mount(self):

        self.records = []
        self.current_index = 0
        self.total_matches = 0
        self.total_elapsed = 0.0
        self.all_results = []

        try:
            from numba import cuda

            if cuda.is_available():
                gpu_message = (
                    "GPU: CUDA available "
                    "(current dashboard scan uses CPU)"
                )
            else:
                gpu_message = (
                    "GPU: Not available locally - use Google Colab"
                )

        except Exception:
            gpu_message = "GPU: CUDA check unavailable"

        self.query_one("#gpu", Static).update(gpu_message)

        fasta_file = (
            PROJECT_ROOT
            / "data"
            / "input"
            / "sample_genome.fasta"
        )

        try:
            self.records = parse_fasta(fasta_file)

        except Exception as error:

            self.query_one("#status", Static).update(
                f"Status: FASTA loading error: {error}"
            )
            return

        chromosome_count = len(self.records)

        total_bases = sum(
            record["length"] for record in self.records
        )

        self.query_one("#chromosomes", Static).update(
            f"Chromosomes: {chromosome_count}"
        )

        self.query_one("#bases", Static).update(
            f"Total DNA bases: {total_bases}"
        )

        self.query_one("#status", Static).update(
            "Status: FASTA loaded successfully - scanning..."
        )

        self.query_one("#results", Static).update(
            "Preparing chromosome scanning..."
        )

        self.scan_timer = self.set_interval(
            0.2,
            self.scan_next_chromosome
        )

    def scan_next_chromosome(self):

        if self.current_index >= len(self.records):

            self.scan_timer.stop()

            self.query_one("#status", Static).update(
                "Status: Genome scanning completed!"
            )

            self.query_one("#total_matches", Static).update(
                f"Total matches: {self.total_matches}"
            )

            self.query_one("#time", Static).update(
                f"CPU execution time: {self.total_elapsed:.6f} seconds"
            )

            self.query_one("#progress_text", Static).update(
                "Scan progress: 100%"
            )

            self.query_one("#progress", ProgressBar).update(
                progress=100
            )

            self.query_one("#results", Static).update(
                self.format_results()
            )

            return

        record = self.records[self.current_index]

        try:

            matches, elapsed = find_matches(
                record["sequence"],
                self.GUIDE_SEQUENCE,
                self.MAX_MISMATCHES
            )

            for match in matches:
                match["chromosome"] = record["id"]

            self.all_results.extend(matches)

            self.total_matches += len(matches)
            self.total_elapsed += elapsed

            self.current_index += 1

            percentage = int(
                self.current_index / len(self.records) * 100
            )

            self.query_one("#progress", ProgressBar).update(
                progress=percentage
            )

            self.query_one("#progress_text", Static).update(
                f"Scan progress: {percentage}%"
            )

            self.query_one("#total_matches", Static).update(
                f"Total matches: {self.total_matches}"
            )

            self.query_one("#time", Static).update(
                f"CPU execution time: {self.total_elapsed:.6f} seconds"
            )

            self.query_one("#status", Static).update(
                f"Status: Scanning {record['id']}..."
            )

            self.query_one("#results", Static).update(
                self.format_results()
            )

        except Exception as error:

            self.scan_timer.stop()

            self.query_one("#status", Static).update(
                f"Status: Scanning error: {error}"
            )

    def format_results(self):

        output = Text()

        if not self.all_results:
            output.append("No matching sequences found.")
            return output

        for match in self.all_results:

            guide = self.GUIDE_SEQUENCE
            target = match["target"]

            output.append(
                f"\nChromosome: {match['chromosome']}\n",
                style="bold cyan"
            )

            output.append(
                f"Position: {match['position']}\n"
            )

            output.append("Guide:  ")

            for base in guide:
                output.append(base, style="green")

            output.append("\nTarget: ")

            for guide_base, target_base in zip(guide, target):

                if guide_base == target_base:
                    output.append(target_base, style="green")
                else:
                    output.append(
                        target_base,
                        style="bold red"
                    )

            output.append(
                f"\nMismatches: {match['mismatches']}\n"
            )

            output.append(
                f"Mismatch positions: "
                f"{match['mismatch_positions']}\n"
            )

            output.append(
                "------------------------------\n",
                style="dim"
            )

        return output


if __name__ == "__main__":

    GeneWeaverApp().run()
