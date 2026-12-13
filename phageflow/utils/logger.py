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

import shutil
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


def _console_width() -> int:
    """Use the full terminal width, with a 120-column floor so a piped log — where
    Rich cannot detect the width and would fall back to 80 — stays readable, and a
    200-column cap so panels/tables do not over-stretch on very wide monitors.
    ``COLUMNS`` (honoured by ``shutil.get_terminal_size``) overrides detection,
    e.g. ``COLUMNS=200 phageflow run … | tee log`` for a wider piped log."""
    cols = shutil.get_terminal_size(fallback=(120, 40)).columns
    return max(120, min(cols, 200))


# Panels and tables inherit this width; no call passes an explicit width, so the
# whole console scales together with the terminal.
console = Console(theme=_THEME, width=_console_width())


def panel_width() -> int:
    """Current panel width (the shared console width). Kept as a function so call
    sites read intent; equals ``console.width``."""
    return console.width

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


# ── Compact per-candidate output ────────────────────────────────────────────────
# When a sample has several annotation-ready candidates, modules 07–14 would each
# print a full bordered panel per candidate — dozens of boxes scrolling past in one
# console. Compact mode collapses each candidate to a single OK/WARN line and lets
# the runner print one header per module instead. Full detail still lives in the
# per-candidate report TSVs and the final/ bundle. Off by default (single-candidate
# and standalone module commands keep their panels); the runner enables it
# automatically when a sample has >1 candidate, unless --full is passed.
_compact = False


def set_compact(value: bool) -> None:
    """Enable/disable compact per-candidate output (one line instead of a panel)."""
    global _compact
    _compact = bool(value)


def is_compact() -> bool:
    return _compact


# ── Summary per-candidate output ────────────────────────────────────────────────
# Compact mode still prints one OK line per candidate. For a sample with many
# candidates (a virome yields dozens), even that is a flood: modules 07–14 would
# emit hundreds of OK lines. Summary mode collapses the routine per-candidate OK
# line to a hidden detail line (still visible with -v and always in the report
# TSVs / final Resumen table); WARN completions still print so nothing
# safety-relevant is silenced. The runner enables it automatically above a
# candidate threshold (unless --full) and drives a coarse progress heartbeat for
# the slow annotation step. Summary implies compact.
_summary = False


def set_summary(value: bool) -> None:
    """Enable/disable summary per-candidate output (routine OK lines hidden)."""
    global _summary
    _summary = bool(value)


def is_summary() -> bool:
    return _summary


class _NullProgress:
    """No-op stand-in for :class:`rich.progress.Progress` used in summary mode.

    A live progress widget cannot animate in a piped (non-TTY) log — it only
    leaves one blank line per candidate — so a many-candidate run replaces it
    with this. Supports the ``add_task``/``update``/``advance`` API the modules
    use so call sites need no further guarding."""

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def add_task(self, *args, **kwargs):
        return 0

    def update(self, *args, **kwargs):
        pass

    def advance(self, *args, **kwargs):
        pass


def make_progress(*columns, enabled: bool = True, **kwargs):
    """Return a :class:`rich.progress.Progress` bound to the shared console, or a
    no-op :class:`_NullProgress` in summary mode (or when ``enabled`` is False).

    Per-candidate modules call this instead of constructing ``Progress``
    directly, so that a many-candidate run does not render (and, under ``tee``,
    scatter blank lines from) one progress widget per candidate. The runner's
    coarse heartbeat provides progress for those runs instead.

    ``enabled=False`` also forces the no-op: rich permits only one live display
    at a time, so a caller running several candidates concurrently passes it to
    keep the shared console free of clashing ``Live`` widgets."""
    if _summary or not enabled:
        return _NullProgress()
    from rich.progress import Progress
    kwargs.setdefault("console", console)
    return Progress(*columns, **kwargs)


def log_completion(label: str, summary: str, render_full, *, warn: bool = False) -> None:
    """Emit a per-candidate module result.

    Summary mode routes the routine OK line to :func:`log_detail` (hidden at
    NORMAL) so a many-candidate run does not print hundreds of lines; a *warn*
    completion still prints. Compact mode prints a single ``label  summary`` line
    (OK, or WARN when *warn*). Otherwise it calls *render_full* (a zero-arg
    callable that prints the module's full Rich panel). Modules keep building
    their panel as before and pass a concise one-line *summary* for the
    compact/summary path.
    """
    if _summary:
        (log_warn if warn else log_detail)(f"{label}  {summary}")
    elif _compact:
        (log_warn if warn else log_ok)(f"{label}  {summary}")
    else:
        render_full()


def log_module_header(title: str) -> None:
    """A single section rule a per-candidate module loop prints once in compact
    mode (in place of the per-candidate rules each ``run`` would otherwise emit)."""
    if _verbosity >= VERBOSITY_NORMAL:
        console.rule(f"[step]{title}[/step]", style="cyan")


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
