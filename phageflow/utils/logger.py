"""PhageFlow logging utilities using Rich.

Console verbosity is controlled with :func:`set_verbosity`:

  QUIET  (0) — only warnings and errors.
  NORMAL (1) — the default: step rules, INFO, OK, WARN, ERROR.
  VERBOSE(2) — also per-item detail lines (:func:`log_detail`).

Repetitive per-item output (one line per hit / CDS / contig) goes through
:func:`log_detail` so it is hidden at NORMAL and never saturates the console;
the structured Rich panels still summarise it. Warnings and errors print at
every level so nothing safety-relevant is ever silenced.
"""

from datetime import datetime
from rich.console import Console
from rich.theme import Theme

_THEME = Theme({
    "info":    "cyan",
    "ok":      "bold green",
    "warn":    "bold yellow",
    "error":   "bold red",
    "step":    "bold cyan",
    "muted":   "dim white",
})

console = Console(theme=_THEME)

VERBOSITY_QUIET   = 0
VERBOSITY_NORMAL  = 1
VERBOSITY_VERBOSE = 2

_verbosity = VERBOSITY_NORMAL


def set_verbosity(level: int) -> None:
    """Set the console verbosity (one of the VERBOSITY_* constants)."""
    global _verbosity
    _verbosity = int(level)


def get_verbosity() -> int:
    return _verbosity


def _ts() -> str:
    return datetime.now().strftime("%H:%M:%S")


def log_info(msg: str) -> None:
    """Normal progress line (shown at NORMAL and VERBOSE)."""
    if _verbosity >= VERBOSITY_NORMAL:
        console.print(f"[muted]\\[{_ts()}][/muted] [info]INFO [/info]  {msg}")


def log_detail(msg: str) -> None:
    """Per-item detail line (shown only at VERBOSE) — keeps the console from
    being saturated by one line per hit / CDS / contig at NORMAL."""
    if _verbosity >= VERBOSITY_VERBOSE:
        console.print(f"[muted]\\[{_ts()}][/muted] [muted]····[/muted]  {msg}")


def log_ok(msg: str) -> None:
    """Success line (shown at NORMAL and VERBOSE)."""
    if _verbosity >= VERBOSITY_NORMAL:
        console.print(f"[muted]\\[{_ts()}][/muted] [ok]OK   [/ok]   {msg}")


def log_warn(msg: str) -> None:
    """Warning (shown at every level, including QUIET)."""
    console.print(f"[muted]\\[{_ts()}][/muted] [warn]WARN [/warn]  {msg}")


def log_error(msg: str) -> None:
    """Error (shown at every level, including QUIET)."""
    console.print(f"[muted]\\[{_ts()}][/muted] [error]ERROR[/error] {msg}")


def log_step(title: str) -> None:
    """Section rule (shown at NORMAL and VERBOSE)."""
    if _verbosity >= VERBOSITY_NORMAL:
        console.rule(f"[step]{title}[/step]", style="cyan")
