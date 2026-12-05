"""PhageFlow external tool execution utilities."""

from __future__ import annotations
import shlex
import shutil
import subprocess
import sys
from pathlib import Path
from typing import List, Optional, Union

from .logger import log_info, log_warn, log_error


# ---------------------------------------------------------------------------
# Tool validation
# ---------------------------------------------------------------------------

def check_tool(name: str) -> bool:
    """Check if an external tool is available in PATH."""
    return shutil.which(name) is not None


def require_tools(*tools: str) -> None:
    """Exit with error if any required tool is missing."""
    missing = [t for t in tools if not check_tool(t)]
    if missing:
        log_error(f"Required tools not found in PATH: {', '.join(missing)}")
        log_error("Please activate the correct conda environment.")
        sys.exit(1)


def get_tool_version(name: str, *flags: str) -> str:
    """Return the first line of a tool's version output, or "not found".

    ``flags`` defaults to ``--version``. Pass the tool-specific flag(s) for
    programs that use another convention (e.g. ``blastn -version``,
    ``bwa-mem2 version``). Returns "not found" if the tool is absent from
    PATH and "unknown" if it is present but refuses to report a version.
    """
    if shutil.which(name) is None:
        return "not found"
    for flag in (flags or ("--version",)):
        try:
            result = subprocess.run(
                [name, flag], capture_output=True, text=True, timeout=10,
            )
        except Exception:
            continue
        out = (result.stdout + result.stderr).strip().splitlines()
        if out:
            return out[0].strip()
    return "unknown"


# ---------------------------------------------------------------------------
# Command execution
# ---------------------------------------------------------------------------

def run(
    cmd: Union[str, List[str]],
    log_file: Optional[Path] = None,
    check: bool = True,
    shell: bool = False,
    cwd: Optional[Path] = None,
    env: Optional[dict] = None,
) -> subprocess.CompletedProcess:
    """
    Run an external command, optionally logging stdout/stderr to a file.

    Parameters
    ----------
    cmd       : command as list (preferred) or string (shell=True)
    log_file  : path to append stdout+stderr
    check     : raise CalledProcessError on non-zero exit
    shell     : run via shell (avoid when possible)
    cwd       : working directory
    env       : environment variables override
    """
    if isinstance(cmd, list):
        cmd_str = " ".join(str(c) for c in cmd)
    else:
        cmd_str = cmd

    log_info(f"  $ {cmd_str}")

    if log_file:
        log_file.parent.mkdir(parents=True, exist_ok=True)
        with open(log_file, "a") as lf:
            lf.write(f"\n$ {cmd_str}\n")
            lf.flush()  # header must precede the child's output in the log
            result = subprocess.run(
                cmd, stdout=lf, stderr=lf,
                shell=shell, cwd=cwd, env=env,
            )
    else:
        result = subprocess.run(
            cmd, capture_output=False,
            shell=shell, cwd=cwd, env=env,
        )

    if check and result.returncode != 0:
        raise subprocess.CalledProcessError(result.returncode, cmd)

    return result


def run_silent(
    cmd: Union[str, List[str]],
    log_file: Optional[Path] = None,
    check: bool = True,
    cwd: Optional[Path] = None,
    shell: bool = False,
    env: Optional[dict] = None,
) -> subprocess.CompletedProcess:
    """Run command silently (capture all output).

    ``env`` replaces the child's environment when given (pass a copy of
    ``os.environ`` with the overrides you need).
    """
    if isinstance(cmd, list):
        cmd_str = " ".join(str(c) for c in cmd)
    else:
        cmd_str = cmd

    if log_file:
        log_file.parent.mkdir(parents=True, exist_ok=True)
        with open(log_file, "a") as lf:
            lf.write(f"\n$ {cmd_str}\n")
            # Flush before the child writes to the same fd, otherwise the
            # buffered "$ cmd" header lands *after* the tool's output.
            lf.flush()
            result = subprocess.run(
                cmd, stdout=lf, stderr=lf, cwd=cwd, shell=shell, env=env,
            )
    else:
        result = subprocess.run(
            cmd, capture_output=True, text=True, cwd=cwd, shell=shell, env=env,
        )

    if check and result.returncode != 0:
        if log_file:
            log_warn(f"  Non-zero exit ({result.returncode}) — see {log_file}")
        raise subprocess.CalledProcessError(result.returncode, cmd)

    return result


def q(path) -> str:
    """Shell-quote a path/argument for use inside a shell pipeline string."""
    return shlex.quote(str(path))


def run_pipeline(
    cmd: str,
    log_file: Optional[Path] = None,
    check: bool = True,
    cwd: Optional[Path] = None,
) -> subprocess.CompletedProcess:
    """Run a shell pipeline under ``bash -o pipefail``.

    With plain ``/bin/sh`` a pipeline's exit status is that of its *last*
    command, so a crash in e.g. ``bwa-mem2 | samtools ...`` would go unnoticed
    and leave truncated outputs behind.  ``pipefail`` propagates the failure.
    Callers must quote paths with :func:`q`.
    """
    return run_silent(
        ["bash", "-o", "pipefail", "-c", cmd],
        log_file=log_file, check=check, cwd=cwd,
    )


# ---------------------------------------------------------------------------
# File utilities
# ---------------------------------------------------------------------------

def count_fasta(path: Path) -> int:
    """Count sequences in a FASTA file."""
    if not path.exists():
        return 0
    count = 0
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                count += 1
    return count


def fasta_stats(path: Path) -> dict:
    """Return basic stats for a FASTA file."""
    if not path.exists():
        return {"n": 0, "total_bp": 0, "largest_bp": 0, "n50": 0}

    lengths = []
    length = 0
    with open(path) as f:
        for line in f:
            line = line.rstrip()
            if line.startswith(">"):
                if length:
                    lengths.append(length)
                length = 0
            else:
                length += len(line)
    if length:
        lengths.append(length)

    if not lengths:
        return {"n": 0, "total_bp": 0, "largest_bp": 0, "n50": 0}

    lengths.sort(reverse=True)
    total = sum(lengths)
    cumsum = 0
    n50 = 0
    for ln in lengths:
        cumsum += ln
        if cumsum >= total / 2:
            n50 = ln
            break

    return {
        "n":          len(lengths),
        "total_bp":   total,
        "largest_bp": lengths[0],
        "n50":        n50,
    }


def human_size(path: Path) -> str:
    """Return human-readable file size."""
    if not path.exists():
        return "N/A"
    size = path.stat().st_size
    for unit in ["B", "KB", "MB", "GB"]:
        if size < 1024:
            return f"{size:.1f}{unit}"
        size /= 1024
    return f"{size:.1f}TB"


def mkdirs(*paths: Path) -> None:
    """Create directories, including parents."""
    for p in paths:
        Path(p).mkdir(parents=True, exist_ok=True)


def fasta_header_tags(path: Path, keys) -> dict:
    """Parse ``[key=value]`` tags from a FASTA file's first header line.

    PhageFlow's annotation-ready candidate FASTAs carry metadata as
    ``[completeness=97.3%] [topology=DTR] [checkv=Complete] [length=50000]`` in
    the header. Returns the requested *keys* that are present (trailing ``%``
    stripped); absent keys are simply omitted. Multi-contig candidates with plain
    headers yield ``{}``. Never raises.
    """
    out: dict = {}
    try:
        with open(path) as f:
            for line in f:
                if not line.startswith(">"):
                    continue
                for key in keys:
                    tag = f"[{key}="
                    i = line.find(tag)
                    if i == -1:
                        continue
                    j = line.find("]", i)
                    if j != -1:
                        out[key] = line[i + len(tag):j].strip().rstrip("%")
                break  # only the first header carries the tags
    except Exception:
        return out
    return out


def resolve_hmm(db, prefer=()) -> Optional[Path]:
    """Resolve a configured HMM database to a single ``.hmm`` file.

    *db* may be a ``.hmm`` file (returned as-is) or a directory; in a directory
    the names in *prefer* are tried first, then the first ``*.hmm`` found.
    Returns ``None`` when nothing usable is present.
    """
    if not db:
        return None
    db = Path(db)
    if db.is_file():
        return db
    if db.is_dir():
        for name in prefer:
            if (db / name).exists():
                return db / name
        hmms = sorted(db.glob("*.hmm"))
        if hmms:
            return hmms[0]
    return None


def find_annotation_proteins(ann_dir: Path, candidate_id: str) -> Optional[Path]:
    """Return the predicted-protein FASTA of a Module 07 annotation directory.

    Pharokka genome mode names its amino-acid FASTA after the gene caller
    (``phanotate.faa`` for a single contig, ``prodigal-gv.faa`` in meta mode,
    ``prodigal.faa`` with ``-g prodigal``) — never ``<prefix>.faa``, which only
    ``pharokka_proteins.py`` writes. Phold's ``<prefix>_aa.fasta`` carries the
    same locus tags and is used as a fallback.
    """
    ann_dir = Path(ann_dir)
    pk = ann_dir / "pharokka"
    for p in (pk / "phanotate.faa", pk / "prodigal-gv.faa", pk / "prodigal.faa",
              pk / f"{candidate_id}.faa",
              ann_dir / "phold" / f"{candidate_id}_aa.fasta"):
        if p.exists() and p.stat().st_size > 0:
            return p
    return None


def safe_extract_zip(zip_path: Path, dest_dir: Path) -> None:
    """Extract a ZIP, refusing members that escape *dest_dir*.

    Downloaded archives are untrusted input. ``zipfile`` has no ``filter=``
    guard (unlike ``tarfile`` since PEP 706), so member paths are validated
    manually to block path traversal (``../``) and absolute paths before any
    file is written.
    """
    import zipfile

    dest_dir = Path(dest_dir).resolve()
    dest_dir.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(zip_path) as z:
        for member in z.namelist():
            target = (dest_dir / member).resolve()
            if target != dest_dir and dest_dir not in target.parents:
                raise ValueError(
                    f"Refusing unsafe path in {zip_path.name}: {member!r}"
                )
        z.extractall(dest_dir)
