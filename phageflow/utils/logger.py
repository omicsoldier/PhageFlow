"""PhageFlow logging utilities using Rich."""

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


def log_info(msg: str) -> None:
    ts = datetime.now().strftime("%H:%M:%S")
    console.print(f"[muted]\\[{ts}][/muted] [info]INFO [/info]  {msg}")


def log_ok(msg: str) -> None:
    ts = datetime.now().strftime("%H:%M:%S")
    console.print(f"[muted]\\[{ts}][/muted] [ok]OK   [/ok]   {msg}")


def log_warn(msg: str) -> None:
    ts = datetime.now().strftime("%H:%M:%S")
    console.print(f"[muted]\\[{ts}][/muted] [warn]WARN [/warn]  {msg}")


def log_error(msg: str) -> None:
    ts = datetime.now().strftime("%H:%M:%S")
    console.print(f"[muted]\\[{ts}][/muted] [error]ERROR[/error] {msg}")


def log_step(title: str) -> None:
    console.rule(f"[step]{title}[/step]", style="cyan")
