"""Read-level taxonomic composition from the Kraken2 host-removal report.

PhageFlow already runs Kraken2 in the host-removal step (module 02) to
classify every input read, and the per-read report is written to
``reports/02_host_removal/<sample>/<sample>_k2.report``. That report is a
rich, read-level taxonomic profile of the whole sample, but until now it was
used only to drive host extraction and a sub-sampled contamination screen —
the full profile was never surfaced.

This module parses that existing report (no new tool, no new database, no
extra Kraken2 run) into:

  * a persistent composition table
    (``<sample>_read_composition.tsv``) with the super-kingdom breakdown
    (unclassified / Viruses / Bacteria / Eukaryota / Archaea) and the top
    species, and
  * a small set of headline QC metrics, chiefly the **viral read fraction**
    (a pre-assembly indicator of how phage-rich the library is) and the
    bacterial read fraction (residual host / co-culture signal).

It is strictly read-only and never fatal: a missing or malformed report
degrades to ``None`` / skipped, and nothing here removes or rewrites reads.

Bioinformatic value for the manuscript
  The viral read fraction and the super-kingdom profile characterise each
  library independently of assembly outcome, letting a single genome and a
  set of incomplete fragments be interpreted against the composition of the
  reads they came from.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

from rich.table import Table
from rich import box

from phageflow.utils.logger import console, log_detail, log_info, is_compact

__all__ = ["ReadComposition", "parse_report", "write_composition"]

# Kraken2 report rank codes.
_RANK_UNCLASSIFIED = "U"
_RANK_DOMAIN = "D"          # super-kingdom: Bacteria / Viruses / Eukaryota / Archaea
_RANK_SPECIES = "S"

_DOMAINS = ("Viruses", "Bacteria", "Eukaryota", "Archaea")
_TOP_SPECIES = 5            # how many species rows to keep in the table / log


@dataclass
class ReadComposition:
    """Headline read-composition metrics parsed from a Kraken2 report."""

    sample_id: str
    total_reads: int = 0
    unclassified_pct: float = 0.0
    viral_pct: float = 0.0
    bacterial_pct: float = 0.0
    eukaryota_pct: float = 0.0
    archaea_pct: float = 0.0
    classified_pct: float = 0.0
    # (name, pct, clade_reads) ordered by pct desc
    top_species: list[tuple[str, float, int]] = field(default_factory=list)

    @property
    def viral_read_fraction(self) -> float:
        """Viral reads as a fraction of all reads (0–1)."""
        return round(self.viral_pct / 100.0, 6)


def _rows(report: Path):
    """Yield (pct, clade_reads, rank, name) tuples from a Kraken2 report."""
    with open(report) as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 6:
                continue
            try:
                pct = float(parts[0])
                clade_reads = int(parts[1])
            except ValueError:
                continue
            rank = parts[3].strip()
            name = parts[5].strip()
            yield pct, clade_reads, rank, name


def parse_report(report: Path, sample_id: str) -> ReadComposition | None:
    """Parse a Kraken2 report into a :class:`ReadComposition`.

    Returns ``None`` when the report is absent or unreadable. Never raises.
    """
    if not report or not Path(report).exists():
        return None

    comp = ReadComposition(sample_id=sample_id)
    domain_pct: dict[str, float] = {}
    species: list[tuple[str, float, int]] = []
    root_reads = 0

    try:
        for pct, clade_reads, rank, name in _rows(report):
            if rank == _RANK_UNCLASSIFIED:
                comp.unclassified_pct = pct
                root_reads += clade_reads
            elif rank == "R" and name == "root":
                root_reads += clade_reads
            elif rank == _RANK_DOMAIN and name in _DOMAINS:
                domain_pct[name] = pct
            elif rank == _RANK_SPECIES:
                species.append((name, pct, clade_reads))
    except OSError:
        return None

    comp.total_reads = root_reads
    comp.viral_pct = domain_pct.get("Viruses", 0.0)
    comp.bacterial_pct = domain_pct.get("Bacteria", 0.0)
    comp.eukaryota_pct = domain_pct.get("Eukaryota", 0.0)
    comp.archaea_pct = domain_pct.get("Archaea", 0.0)
    comp.classified_pct = round(max(0.0, 100.0 - comp.unclassified_pct), 4)
    comp.top_species = sorted(species, key=lambda x: -x[1])[:_TOP_SPECIES]
    return comp


def _write_tsv(comp: ReadComposition, out_tsv: Path) -> None:
    lines = ["category\trank\tname\tpct_reads\tclade_reads"]
    lines.append(f"summary\t-\tunclassified\t{comp.unclassified_pct:.4f}\t-")
    lines.append(f"summary\t-\tclassified\t{comp.classified_pct:.4f}\t-")
    lines.append(
        f"summary\t-\tviral_read_fraction\t{comp.viral_read_fraction:.6f}\t-"
    )
    for name, pct in (
        ("Viruses", comp.viral_pct),
        ("Bacteria", comp.bacterial_pct),
        ("Eukaryota", comp.eukaryota_pct),
        ("Archaea", comp.archaea_pct),
    ):
        lines.append(f"domain\tD\t{name}\t{pct:.4f}\t-")
    for name, pct, reads in comp.top_species:
        lines.append(f"species\tS\t{name}\t{pct:.4f}\t{reads}")
    out_tsv.write_text("\n".join(lines) + "\n")


def _render(comp: ReadComposition) -> None:
    table = Table(box=box.SIMPLE, show_edge=False, pad_edge=False)
    table.add_column("composition", style="cyan")
    table.add_column("reads %", justify="right")
    table.add_row("Viruses", f"{comp.viral_pct:.2f}")
    table.add_row("Bacteria", f"{comp.bacterial_pct:.2f}")
    if comp.eukaryota_pct:
        table.add_row("Eukaryota", f"{comp.eukaryota_pct:.2f}")
    if comp.archaea_pct:
        table.add_row("Archaea", f"{comp.archaea_pct:.2f}")
    table.add_row("unclassified", f"{comp.unclassified_pct:.2f}")
    console.print(table)


def write_composition(
    report: Path, rpt_dir: Path, sample_id: str
) -> ReadComposition | None:
    """Parse the Kraken2 report and persist a composition table.

    Writes ``<sample>_read_composition.tsv`` into ``rpt_dir`` and returns the
    parsed metrics (or ``None`` if the report is unavailable). Never fatal.
    """
    try:
        comp = parse_report(report, sample_id)
    except Exception:  # defensive: never break host removal
        return None
    if comp is None:
        return None

    try:
        out_tsv = Path(rpt_dir) / f"{sample_id}_read_composition.tsv"
        _write_tsv(comp, out_tsv)
    except OSError:
        pass

    line = log_detail if is_compact() else log_info
    line(
        f"  Read composition: viral {comp.viral_pct:.1f}% · "
        f"bacterial {comp.bacterial_pct:.1f}% · "
        f"unclassified {comp.unclassified_pct:.1f}%"
    )
    if not is_compact():
        _render(comp)
    return comp
