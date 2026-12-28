"""Install-layout helpers: repo root, XDG config, and executable lookup.

Config is read from:

1. ``$SAMOVAR_CONFIG`` — exclusive override (even an empty ``{}``). Used by
   tests and one-shot custom paths.
2. Else the absolute path recorded in ``<repo>/build/config_path`` (written by
   ``./install.sh`` / ``write_config``).
3. Else ``$XDG_CONFIG_HOME/samovar/config.json`` (default
   ``~/.config/samovar/config.json``), with an optional mirror under
   ``<repo>/build/config.json``.
"""

from __future__ import annotations

import fcntl
import json
import os
import shlex
import shutil
import subprocess
import sys
import threading
from contextlib import contextmanager
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence

from samovar.main_config import (
    as_install_config,
    compiler_python,
    compiler_python_libs,
    compiler_r,
    compiler_r_libs,
    compilers_of,
    disk_payload,
    iter_tools,
    ncbi_email_from_cfg,
    test_genome_dirs_from_cfg,
    tool_env_prefix as tool_entry_env_prefix,
    tool_path as tool_entry_path,
)
from samovar.version import get_version

PACKAGE_VERSION = get_version()

KNOWN_TOOLS = (
    "kraken2",
    "kaiju",
    "kraken",
    "krakenuniq",
    "metaphlan",
    "metaphlan4",
    "motus",
    "motus3",
    "sylph",
    "bracken",
    "kmcp",
    "centrifuge",
    "metax",
    "iss",
    "nextflow",
    "opal.py",
    "opal",
    "multiqc",
    "camisim",
    "simulator.py",
    "nanosim",
    "art_illumina",
    "wgsim",
    "seqtk",
    "samtools",
    "megahit",
    "spades",
    "flye",
    "minimap2",
    "coverm",
    "skani",
    "R",
    "Rscript",
    "snakemake",
    "python",
    "python3",
)


def _code_repo_root() -> Path:
    """Package checkout root from this file (no config I/O)."""
    return Path(__file__).resolve().parent.parent.parent


def _install_root_candidates() -> List[Path]:
    """Roots that may contain ``build/config_path`` (avoid config recursion)."""
    roots: List[Path] = []
    seen = set()

    def add(raw: Optional[str]) -> None:
        text = str(raw or "").strip()
        if not text:
            return
        try:
            path = Path(text).expanduser().resolve()
        except OSError:
            path = Path(text).expanduser()
        key = str(path)
        if key in seen:
            return
        seen.add(key)
        roots.append(path)

    add(os.environ.get("SAMOVAR_ROOT", ""))
    add(str(_code_repo_root()))
    return roots


def default_user_config_dir() -> Path:
    """Default XDG install dir when no custom config path is recorded."""
    xdg = os.environ.get("XDG_CONFIG_HOME", "").strip()
    if xdg:
        return Path(xdg) / "samovar"
    return Path.home() / ".config" / "samovar"


def install_config_pointer_file(root: Optional[Path] = None) -> Path:
    """``<repo>/build/config_path`` — one-line absolute path to ``config.json``."""
    base = root if root is not None else Path(
        os.environ.get("SAMOVAR_ROOT", "").strip() or _code_repo_root()
    )
    return Path(base).expanduser() / "build" / "config_path"


def recorded_config_path() -> Optional[Path]:
    """Absolute config.json path from ``build/config_path``, if present.

    When ``SAMOVAR_ROOT`` is set, only that install's pointer is consulted
    (so tests / alternate checkouts do not inherit another tree's path).
    """
    env_root = os.environ.get("SAMOVAR_ROOT", "").strip()
    roots = [Path(env_root).expanduser()] if env_root else _install_root_candidates()
    for root in roots:
        pointer = install_config_pointer_file(root)
        try:
            text = pointer.read_text(encoding="utf-8").strip()
        except OSError:
            continue
        if not text:
            continue
        return Path(text.splitlines()[0].strip()).expanduser()
    return None


def write_install_config_pointer(config_file: Path, root: Optional[Path] = None) -> Optional[Path]:
    """Record ``config_file`` in ``build/config_path`` next to the install.

    Parallel writers queue on the pointer lock. The line is published with
    tmp+rename; the tmp is removed when the rename finishes.
    """
    try:
        dest = Path(config_file).expanduser().resolve()
    except OSError:
        dest = Path(config_file).expanduser()
    pointer = install_config_pointer_file(root)
    tmp = pointer.with_name(f".{pointer.name}.{os.getpid()}.tmp")
    try:
        pointer.parent.mkdir(parents=True, exist_ok=True)
        with _exclusive_config(pointer):
            tmp.write_text(str(dest) + "\n", encoding="utf-8")
            os.replace(tmp, pointer)
        return pointer
    except OSError:
        return None
    finally:
        tmp.unlink(missing_ok=True)


def user_config_path() -> Path:
    """Active main install config JSON.

    Order: ``$SAMOVAR_CONFIG`` → ``build/config_path`` → default XDG file.
    """
    override = os.environ.get("SAMOVAR_CONFIG", "").strip()
    if override:
        return Path(override).expanduser()
    recorded = recorded_config_path()
    if recorded is not None:
        return recorded
    return default_user_config_dir() / "config.json"


def user_config_dir() -> Path:
    """Directory holding ``config.json``, ``env``, and optional R sidecar scripts."""
    return user_config_path().parent


def default_samovar_database_dir(config_dir: Optional[Path] = None) -> Path:
    """Genome library next to the install config (local samovar)."""
    base = Path(config_dir).expanduser() if config_dir is not None else user_config_dir()
    return base / "genomes"


def repo_root() -> Path:
    env = os.environ.get("SAMOVAR_ROOT", "").strip()
    if env:
        return Path(env).resolve()
    cfg = _read_json(user_config_path())
    root = (cfg or {}).get("root")
    if root:
        root_path = Path(root)
        try:
            usable = root_path.is_dir()
        except OSError:
            usable = False
        if usable:
            try:
                return root_path.resolve()
            except OSError:
                return root_path
    return _code_repo_root()


def workflow_dir() -> Path:
    return repo_root() / "workflow"


def test_genomes_dir() -> Path:
    cfg = load_config()
    tests = test_genome_dirs_from_cfg(cfg)
    override = (tests[0] if tests else "") or os.environ.get("SAMOVAR_TEST_GENOMES", "")
    if override:
        return Path(override)
    return repo_root() / "data" / "test_genomes"


def _run_dir() -> Optional[Path]:
    """Active pipeline outdir from ``SAMOVAR_RUN_DIR`` (set by generated ``samovar.sh``)."""
    env = os.environ.get("SAMOVAR_RUN_DIR", "").strip()
    return Path(env).expanduser() if env else None


def user_cache_dir() -> Path:
    """SamovaR cache root.

    Preference order (large artifacts must not land in ``$HOME``):

    1. ``$XDG_CACHE_HOME/samovar``
    2. ``$SAMOVAR_RUN_DIR/.cache/samovar`` (pipeline outdir)
    3. ``~/.cache/samovar`` (install-time / interactive only)
    """
    xdg = os.environ.get("XDG_CACHE_HOME", "").strip()
    if xdg:
        return Path(xdg) / "samovar"
    run = _run_dir()
    if run is not None:
        return run / ".cache" / "samovar"
    return Path.home() / ".cache" / "samovar"


def configured_genome_store() -> Path:
    """Genome library from ``SAMOVAR_DATABASE``, else ``genomes.samovar_database``.

    When neither is set, the library is ``default_samovar_database_dir()``
    (next to the install config), not the git checkout and not the run cache.
    """
    env = os.environ.get("SAMOVAR_DATABASE", "").strip()
    if env:
        return Path(env).expanduser()
    cfg = load_config()
    from samovar.main_config import genomes_block

    block = genomes_block(cfg) if cfg else {}
    raw = str(
        (block.get("samovar_database") if isinstance(block, dict) else "")
        or (cfg.get("samovar_database") if isinstance(cfg, dict) else "")
        or ""
    ).strip()
    if raw:
        return Path(raw).expanduser()
    return default_samovar_database_dir()


def genome_download_dir() -> Path:
    """NCBI gzip cache: ``SAMOVAR_GENOMES``, else ``<samovar database>/raw``."""
    env = os.environ.get("SAMOVAR_GENOMES", "").strip()
    if env:
        return Path(env).expanduser()
    return configured_genome_store() / "raw"


def processed_genomes_dir() -> Path:
    """Indexed FASTA: ``SAMOVAR_PROCESSED_GENOMES``, else ``<samovar database>/processed``."""
    env = os.environ.get("SAMOVAR_PROCESSED_GENOMES", "").strip()
    if env:
        return Path(env).expanduser()
    return configured_genome_store() / "processed"


def update_config(updates: Dict[str, Any], also_repo_build: bool = True) -> Dict[str, Any]:
    """Merge ``updates`` into the install config and write it back."""
    from samovar.main_config import apply_legacy_updates

    dest = user_config_path()
    with _exclusive_config(dest):
        cfg = dict(load_config())
        before = disk_payload(cfg)
        apply_legacy_updates(cfg, updates)
        after = disk_payload(cfg)
        if before != after or not dest.is_file():
            _write_config_unlocked(cfg, also_repo_build=also_repo_build, replace_tools=True)
    return as_install_config(cfg)


# CLI aliases for the pipeline run directory (snakemake ``--directory``).
OUTPUT_DIR_FLAGS = (
    "--output_dir",
    "--output-dir",
    "--outdir",
    "--directory",
    "-o",
    "-d",
)


def add_output_dir_argument(parser: Any, **kwargs: Any) -> None:
    """``--output_dir`` / ``--outdir`` / ``--directory`` → ``dest='output_dir'``."""
    kwargs.setdefault("dest", "output_dir")
    kwargs.setdefault(
        "help",
        "Pipeline run directory (aliases: --outdir, --directory, -o, -d)",
    )
    parser.add_argument(*OUTPUT_DIR_FLAGS, **kwargs)


def token_is_output_dir_flag(tok: str) -> bool:
    raw = str(tok or "")
    head = raw.split("=", 1)[0]
    return head in OUTPUT_DIR_FLAGS


def argv_has_output_dir(argv: Sequence[str]) -> bool:
    return any(token_is_output_dir_flag(tok) for tok in argv)


def shell_outdir_override_snippet() -> str:
    """Bash: honor ``--directory`` / ``-d`` / ``-o`` after baked ``out_dir``."""
    return r"""
while [[ $# -gt 0 ]]; do
  case "$1" in
    --directory|--output_dir|--output-dir|--outdir|-o|-d)
      if [[ $# -lt 2 ]]; then
        echo "$0: $1 requires a path" >&2
        exit 1
      fi
      out_dir="$2"
      shift 2
      ;;
    --directory=*|--output_dir=*|--output-dir=*|--outdir=*|-o=*|-d=*)
      out_dir="${1#*=}"
      shift
      ;;
    -h|--help)
      echo "Usage: $0 [--directory DIR | -d DIR | -o DIR]"
      exit 0
      ;;
    *)
      echo "$0: unknown option $1 (use --directory DIR)" >&2
      exit 1
      ;;
  esac
done
case "$out_dir" in
  /*) ;;
  *) out_dir="$(pwd)/$out_dir" ;;
esac
"""


def absolute_path(path: Optional[str]) -> str:
    """Resolve ``path`` against the current working directory.

    Used at ``samovar prepare`` so generated YAML/scripts do not depend on cwd
    at ``samovar exec`` (e.g. Slurm ``cd $OUT``).
    """
    if path is None:
        return ""
    raw = str(path).strip()
    if not raw:
        return raw
    candidate = Path(raw).expanduser()
    if not candidate.is_absolute():
        candidate = Path.cwd() / candidate
    try:
        return str(candidate.resolve())
    except OSError:
        return str(candidate.absolute())


def _read_json(path: Path) -> Optional[Dict[str, Any]]:
    try:
        with open(path, encoding="utf-8") as handle:
            data = json.load(handle)
        return data if isinstance(data, dict) else None
    except (OSError, json.JSONDecodeError, TypeError):
        return None


def load_config() -> Dict[str, Any]:
    override = os.environ.get("SAMOVAR_CONFIG", "").strip()
    if override:
        # Exclusive: tests and one-shot overrides must not inherit another
        # install's ~/.config or build/config.json.
        data = _read_json(Path(override).expanduser())
        return as_install_config(data if isinstance(data, dict) else {})

    candidates: List[Path] = []
    seen = set()

    def add(path: Path) -> None:
        try:
            key = str(path.expanduser().resolve())
        except OSError:
            key = str(path.expanduser())
        if key in seen:
            return
        seen.add(key)
        candidates.append(path)

    add(user_config_path())
    add(repo_root() / "build" / "config.json")
    merged: Dict[str, Any] = {}
    # Later files overlay earlier so the mirror can fill gaps; primary wins last.
    for path in reversed(candidates):
        data = _read_json(path)
        if data is not None:
            merged.update(data)
    return as_install_config(merged)


def python_path(cfg: Optional[Dict[str, Any]] = None) -> str:
    cfg = load_config() if cfg is None else cfg
    configured = compiler_python(cfg).strip()
    if not configured:
        return sys.executable
    path = Path(configured).expanduser()
    if not path.is_file() or not os.access(path, os.X_OK):
        raise FileNotFoundError(f"Configured SAMOVAR Python is unavailable: {configured}")
    return str(path)


def _split_path_value(value: Any) -> List[str]:
    if value is None:
        return []
    if isinstance(value, (list, tuple)):
        items: List[str] = []
        for part in value:
            items.extend(_split_path_value(part))
        return items
    text = str(value).strip()
    if not text or text.startswith("_"):
        return []
    return [
        piece.strip()
        for piece in text.replace(";", ":").split(":")
        if piece.strip() and piece.strip() not in {"$PATH", "${PATH}"}
    ]


def _dir_for_path_entry(raw: str, *, env_prefix: bool = False) -> Optional[str]:
    """Directory to prepend to PATH for an executable or a conda/module prefix."""
    text = str(raw).strip()
    if not text:
        return None
    path = Path(text).expanduser()
    # Bare command names live on PATH; they are not directories to prepend.
    if not path.is_absolute() and len(path.parts) == 1:
        return None
    try:
        is_file = path.is_file()
        is_dir = path.is_dir()
        bindir_ok = (path / "bin").is_dir()
    except OSError:
        is_file = False
        is_dir = False
        bindir_ok = False
    if is_file:
        return str(path.resolve().parent)
    bindir = path / "bin"
    if is_dir:
        if path.name == "bin":
            return str(path.resolve())
        if bindir_ok:
            return str(bindir.resolve())
        return str(path.resolve())
    # Not on disk yet (other HPC / module not loaded). Keep .../bin as-is;
    # treat other env_prefix values as conda/module prefixes.
    if path.name == "bin":
        return str(path)
    if env_prefix:
        return str(bindir)
    if path.name in KNOWN_TOOLS or path.suffix:
        parent = path.parent
        return None if str(parent) in {".", ""} else str(parent)
    return str(path)


def collect_runtime_path_dirs(cfg: Optional[Dict[str, Any]] = None) -> List[str]:
    """Bin directories from config so bare ``bash .log/samovar.sh`` finds tools.

    Sources, in order:

    * repo ``bin/``
    * ``python_path`` / ``iss_path`` / ``r_path`` parent dirs
    * ``path`` / ``extra_path`` (string or list) — extra env ``bin/`` dirs
    * parent dirs of ``tools.*`` executables
    * ``tool_envs.<name>`` conda/module prefixes (``<prefix>/bin``)
    """
    cfg = dict(cfg or load_config())
    ordered: List[str] = []
    seen = set()

    def add(raw: Optional[str], env_prefix: bool = False) -> None:
        if not raw:
            return
        directory = _dir_for_path_entry(str(raw), env_prefix=env_prefix)
        if not directory or directory in seen:
            return
        seen.add(directory)
        ordered.append(directory)

    add(str(repo_root() / "bin"))
    add(compiler_python(cfg))
    add(tool_entry_path((iter_tools(cfg).get("iss")), "iss") or str(cfg.get("iss_path") or ""))
    add(compiler_r(cfg))
    tools_map = iter_tools(cfg)
    add(tool_entry_path(tools_map.get("opal.py") or tools_map.get("opal"), "opal.py") or str(cfg.get("opal_path") or ""))
    add(tool_entry_path(tools_map.get("multiqc"), "multiqc") or str(cfg.get("multiqc_path") or ""))
    add(tool_entry_path(tools_map.get("nextflow"), "nextflow"))
    add(tool_entry_path(tools_map.get("nanosim") or tools_map.get("simulator.py"), "nanosim"))
    add(tool_entry_path(tools_map.get("art_illumina") or tools_map.get("art"), "art_illumina"))
    for extra in compiler_python_libs(cfg) or _split_path_value(cfg.get("path") or cfg.get("extra_path")):
        add(extra, env_prefix=True)
    for name, spec in tools_map.items():
        add(tool_entry_path(spec, name))
        prefix = tool_entry_env_prefix(spec, name)
        if prefix:
            add(prefix, env_prefix=True)
    envs = cfg.get("tool_envs") if isinstance(cfg.get("tool_envs"), dict) else {}
    for key, value in envs.items():
        if str(key).startswith("_"):
            continue
        add(str(value) if value is not None else "", env_prefix=True)
    return ordered


def runtime_path_prefix(cfg: Optional[Dict[str, Any]] = None) -> str:
    return ":".join(collect_runtime_path_dirs(cfg))


def iss_executable() -> str:
    """ISS CLI: config ``iss_path``, then PATH."""
    cfg = load_config()
    configured = (
        tool_entry_path(iter_tools(cfg).get("iss"), "iss").strip()
        or str(cfg.get("iss_path") or "").strip()
        or "iss"
    )
    resolved = resolve_executable(configured, tool_key="iss")
    token = command_argv(resolved or "iss")[0]
    if token and Path(token).is_file() and os.access(token, os.X_OK):
        return str(Path(token).resolve())
    found = shutil.which(token) or shutil.which("iss")
    return found or token or "iss"


def ncbi_email() -> str:
    for key in ("NCBI_EMAIL", "ENTREZ_EMAIL", "SAMOVAR_EMAIL"):
        value = os.environ.get(key, "").strip()
        if value:
            return value
    cfg = load_config()
    email = ncbi_email_from_cfg(cfg)
    if email:
        return email
    return "anonymous@example.com"


def command_argv(command: str) -> List[str]:
    """Split a command while preserving a raw executable path containing spaces."""
    text = str(command or "").strip()
    if not text:
        return []
    if Path(text).expanduser().is_file():
        return [str(Path(text).expanduser())]
    return shlex.split(text)


def resolve_executable(
    name_or_path: Optional[str], tool_key: Optional[str] = None,
    cfg: Optional[Dict[str, Any]] = None, *, allow_python_script: bool = False,
) -> str:
    """Resolve a tool path; interpreter-driven callers may allow non-executable .py files."""
    if not name_or_path:
        return ""
    raw = str(name_or_path).strip()
    if not raw:
        return raw
    parts = command_argv(raw)
    token = parts[0]
    rest = parts[1:]
    token_path = Path(token).expanduser()
    if (
        (token_path.is_absolute() or "/" in token)
        and token_path.is_file()
        and (os.access(token_path, os.X_OK) or (allow_python_script and token_path.suffix == ".py"))
    ):
        return shlex.join([str(token_path.resolve()), *rest]) if rest else str(token_path.resolve())

    cfg = load_config() if cfg is None else cfg
    tools_map = iter_tools(cfg)
    name = Path(tool_key or token).name
    mapped = tool_entry_path(tools_map.get(name) or tools_map.get(Path(name).stem), name)
    env_root = tool_entry_env_prefix(
        tools_map.get(name) or tools_map.get(Path(name).stem), name
    )
    envs = cfg.get("tool_envs") if isinstance(cfg.get("tool_envs"), dict) else {}
    env_root = env_root or str(envs.get(name) or envs.get(Path(name).stem) or "").strip()
    env_candidates: List[str] = []
    if env_root:
        root = Path(env_root).expanduser()
        env_candidates.append(str(root / "bin" / name))
        env_candidates.append(str(root / name))

    # Other-env prefixes in tool_envs beat a same-named binary already on PATH
    # (and beat tools.* discovered at install time).
    candidates = [*env_candidates, mapped, *_companion_siblings(name, tools_map), token]
    for cand in candidates:
        if not cand:
            continue
        path = Path(cand).expanduser()
        if path.is_file() and (os.access(path, os.X_OK) or (allow_python_script and path.suffix == ".py")):
            resolved = str(path.resolve())
            return shlex.join([resolved, *rest]) if rest else resolved
        if path.is_absolute():
            continue
        which = shutil.which(cand)
        if which:
            return shlex.join([which, *rest]) if rest else which
    return raw


def _companion_siblings(name: str, tools_map: Dict[str, Any]) -> List[str]:
    """Binaries that ship next to an already registered tool."""
    from samovar.install_ask import ASK_TOOLS

    found: List[str] = []
    for spec in ASK_TOOLS:
        if name not in spec.companions:
            continue
        parent = tool_entry_path(tools_map.get(spec.name), spec.name)
        if not parent:
            continue
        parent_path = Path(parent).expanduser()
        found.append(str(parent_path.parent / name))
        found.append(str(parent_path.parent / "src" / name))
        prefix = tool_entry_env_prefix(tools_map.get(spec.name), spec.name)
        if prefix:
            found.append(str(Path(prefix).expanduser() / "bin" / name))
    return found


def _exclusive_config(dest: Path):
    """Queue writers of one file. The same thread may re-enter that file."""
    local = _exclusive_config.local
    held = getattr(local, "held", None)
    if held is None:
        held = set()
        local.held = held
    try:
        key = str(Path(dest).expanduser().resolve())
    except OSError:
        key = str(Path(dest).expanduser())
    if key in held:
        yield
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    lock_path = dest.parent / f".{dest.name}.lock"
    handle = lock_path.open("a+")
    try:
        fcntl.flock(handle.fileno(), fcntl.LOCK_EX)
        held.add(key)
        try:
            yield
        finally:
            held.discard(key)
    finally:
        fcntl.flock(handle.fileno(), fcntl.LOCK_UN)
        handle.close()


_exclusive_config = contextmanager(_exclusive_config)
_exclusive_config.local = threading.local()


def _same_config_file(left: Path, right: Path) -> bool:
    try:
        return left.expanduser().resolve() == right.expanduser().resolve()
    except OSError:
        return str(left.expanduser()) == str(right.expanduser())


def _writing_install_config(dest: Path) -> bool:
    """True when ``dest`` is the recorded user config, not a SAMOVAR_CONFIG override."""
    override = os.environ.get("SAMOVAR_CONFIG", "").strip()
    if not override:
        return True
    recorded = recorded_config_path()
    return recorded is not None and _same_config_file(Path(override), recorded)


def _merge_existing_config(
    dest: Path,
    data: Dict[str, Any],
    *,
    replace_tools: bool = False,
) -> Dict[str, Any]:
    """Fold ``data`` into the user config already on disk.

    A parallel ``write_config`` adds its keys. ``update_config`` passes
    ``replace_tools`` so a tool deleted from the loaded document stays deleted.
    Bare names match versioned keys (``keep`` and ``keep:9.4``).
    """
    existing = _read_json(dest)
    if not existing:
        return data
    from samovar.main_config import apply_legacy_updates

    merged = apply_legacy_updates(dict(existing), data)
    if not replace_tools:
        return merged
    incoming = data.get("tools") if isinstance(data, dict) else None
    tools = merged.get("tools") if isinstance(merged, dict) else None
    if isinstance(incoming, dict) and isinstance(tools, dict):
        from samovar.tool_spec import bare_tool_name

        wanted = {
            bare_tool_name(key).lower()
            for key in incoming
            if not str(key).startswith("_") and incoming[key] is not None
        }
        for key in list(tools):
            if str(key).startswith("_"):
                continue
            if bare_tool_name(key).lower() not in wanted:
                tools.pop(key, None)
    return merged


def _publish_text(dest: Path, text: str) -> None:
    """Queue is the caller. Publish through a checkpoint and a pid tmp, then remove both."""
    checkpoint = dest.with_name(f".{dest.name}.checkpoint")
    tmp = dest.with_name(f".{dest.name}.{os.getpid()}.tmp")
    try:
        checkpoint.write_text(f"{os.getpid()}\n", encoding="utf-8")
        tmp.write_text(text, encoding="utf-8")
        os.replace(tmp, dest)
    finally:
        tmp.unlink(missing_ok=True)
        checkpoint.unlink(missing_ok=True)


def _write_config_unlocked(
    data: Dict[str, Any],
    also_repo_build: bool = True,
    *,
    replace_tools: bool = False,
) -> Path:
    dest = user_config_path()
    # SAMOVAR_CONFIG names a private file. The shared user config is merged.
    if _writing_install_config(dest):
        data = _merge_existing_config(dest, data, replace_tools=replace_tools)
    payload = disk_payload(data)
    payload.setdefault("version", PACKAGE_VERSION)
    payload.setdefault("root", str(repo_root()))
    dest.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(payload, indent=2) + "\n"
    _publish_text(dest, text)
    # An override must not retarget build/config_path for every other process.
    if also_repo_build and _writing_install_config(dest):
        write_install_config_pointer(dest, root=repo_root())
        try:
            build = repo_root() / "build"
            build.mkdir(parents=True, exist_ok=True)
            mirror = build / "config.json"
            try:
                same = _same_config_file(mirror, dest)
            except OSError:
                same = False
            if not same:
                _publish_text(mirror, text)
        except OSError:
            pass
    return dest


def write_config(data: Dict[str, Any], also_repo_build: bool = True) -> Path:
    """Write main config, record ``build/config_path``, and optionally mirror JSON."""
    with _exclusive_config(user_config_path()):
        return _write_config_unlocked(data, also_repo_build=also_repo_build)


def shell_source_install_env_snippet(*, root_expr: str = '"$SAMOVAR_ROOT"') -> str:
    """Bash: source the selected config env, preserving explicit taxdump overrides."""
    return f"""# Load the explicit config's env, else the recorded install env.
XDG_CONFIG_HOME="${{XDG_CONFIG_HOME:-$HOME/.config}}"
_SAMOVAR_CALLER_PATH="$PATH"
_SAMOVAR_CALLER_TAXDUMP="${{SAMOVAR_TAXDUMP-}}"
_SAMOVAR_CALLER_TAXDUMP_SET="${{SAMOVAR_TAXDUMP+x}}"
_SAMOVAR_CFG="${{SAMOVAR_CONFIG:-}}"
if [ -z "$_SAMOVAR_CFG" ] && [ -f {root_expr}/build/config_path ]; then
  _SAMOVAR_CFG="$(cat {root_expr}/build/config_path)"
fi
if [ -n "$_SAMOVAR_CFG" ]; then
  export SAMOVAR_CONFIG="$_SAMOVAR_CFG"
  if [ -f "$(dirname "$_SAMOVAR_CFG")/env" ]; then
    # shellcheck disable=SC1090
    . "$(dirname "$_SAMOVAR_CFG")/env"
  fi
  # Caller-provided taxonomy takes precedence over a stale install-env path.
  if [ -n "$_SAMOVAR_CALLER_TAXDUMP_SET" ]; then
    export SAMOVAR_TAXDUMP="$_SAMOVAR_CALLER_TAXDUMP"
  fi
  export SAMOVAR_CONFIG="$_SAMOVAR_CFG"
elif [ -f "$XDG_CONFIG_HOME/samovar/env" ]; then
  # shellcheck disable=SC1090
  . "$XDG_CONFIG_HOME/samovar/env"
  if [ -n "$_SAMOVAR_CALLER_TAXDUMP_SET" ]; then
    export SAMOVAR_TAXDUMP="$_SAMOVAR_CALLER_TAXDUMP"
  fi
fi
export PATH="$_SAMOVAR_CALLER_PATH"
unset _SAMOVAR_CFG _SAMOVAR_CALLER_PATH _SAMOVAR_CALLER_TAXDUMP _SAMOVAR_CALLER_TAXDUMP_SET
"""


def discover_tools() -> Dict[str, str]:
    found: Dict[str, str] = {}
    for name in KNOWN_TOOLS:
        path = shutil.which(name)
        if path:
            found[name] = path
    opal = discover_opal()
    if opal:
        found.setdefault("opal.py", opal)
    multiqc = discover_multiqc()
    if multiqc:
        found.setdefault("multiqc", multiqc)
    try:
        from samovar.camisim import discover_camisim as _discover_camisim

        camisim = _discover_camisim()
        if camisim:
            found.setdefault("camisim", camisim)
    except Exception:
        pass
    nxt = shutil.which("nextflow")
    if nxt:
        found.setdefault("nextflow", nxt)
    nano = discover_nanosim()
    if nano:
        found.setdefault("simulator.py", nano)
        found.setdefault("nanosim", nano)
    art = discover_art()
    if art:
        found.setdefault("art_illumina", art)
    wgs = discover_wgsim()
    if wgs:
        found.setdefault("wgsim", wgs)
    # which_tool asks for these names, not the short config keys.
    for name in ("anvi-gen-contigs-database", "DAS_Tool", "spades.py"):
        path = shutil.which(name)
        if path:
            found.setdefault(name, path)
    if found.get("anvi-gen-contigs-database"):
        found.setdefault("anvio", found["anvi-gen-contigs-database"])
    if found.get("DAS_Tool"):
        found.setdefault("dastool", found["DAS_Tool"])
    if found.get("spades.py"):
        found.setdefault("spades", found["spades.py"])
    return found


def discover_opal() -> Optional[str]:
    """Locate ``opal.py`` from env, config, PATH, or the install Python's scripts dir.

    ``cami-opal`` ships ``opal.py`` as a setuptools script (often under the
    interpreter's ``bin/`` or ``~/.local/bin``, which may not be on PATH).
    """
    cfg = load_config()
    candidates: List[str] = []

    def add(raw: Optional[str]) -> None:
        text = str(raw or "").strip()
        if text:
            candidates.append(command_argv(text)[0])

    add(os.environ.get("SAMOVAR_OPAL_PATH") or os.environ.get("SAMOVAR_OPAL_BIN"))
    add(str(cfg.get("opal_path") or ""))
    add(tool_entry_path(iter_tools(cfg).get("opal.py") or iter_tools(cfg).get("opal"), "opal.py"))
    add(shutil.which("opal.py"))
    add(shutil.which("opal"))

    py = compiler_python(cfg).strip() or sys.executable
    py_path = Path(py).expanduser()
    if py_path.is_file():
        add(str(py_path.resolve().parent / "opal.py"))
        add(str(py_path.resolve().parent / "opal"))
    try:
        import sysconfig

        scripts = sysconfig.get_path("scripts")
        if scripts:
            add(str(Path(scripts) / "opal.py"))
            add(str(Path(scripts) / "opal"))
    except Exception:
        pass
    add(str(Path.home() / ".local" / "bin" / "opal.py"))
    add(str(Path.home() / ".local" / "bin" / "opal"))

    seen = set()
    for raw in candidates:
        if raw in seen:
            continue
        seen.add(raw)
        path = Path(raw).expanduser()
        if path.is_file():
            return str(path.resolve())
    return None


def discover_multiqc() -> Optional[str]:
    """Locate the MultiQC CLI (optional, same pattern as OPAL)."""
    cfg = load_config()
    candidates: List[str] = []

    def add(raw: Optional[str]) -> None:
        text = str(raw or "").strip()
        if text:
            candidates.append(command_argv(text)[0])

    add(os.environ.get("SAMOVAR_MULTIQC_PATH") or os.environ.get("SAMOVAR_MULTIQC_BIN"))
    add(str(cfg.get("multiqc_path") or ""))
    add(tool_entry_path(iter_tools(cfg).get("multiqc"), "multiqc"))
    add(shutil.which("multiqc"))

    py = compiler_python(cfg).strip() or sys.executable
    py_path = Path(py).expanduser()
    if py_path.is_file():
        add(str(py_path.resolve().parent / "multiqc"))
    try:
        import sysconfig

        scripts = sysconfig.get_path("scripts")
        if scripts:
            add(str(Path(scripts) / "multiqc"))
    except Exception:
        pass
    add(str(Path.home() / ".local" / "bin" / "multiqc"))

    seen = set()
    for raw in candidates:
        if raw in seen:
            continue
        seen.add(raw)
        path = Path(raw).expanduser()
        if path.is_file():
            return str(path.resolve())
    return None


def annotation_regenerate_r() -> Optional[Path]:
    """Locate the optional R regenerator script.

    Lookup order (first hit wins):

    1. ``$SAMOVAR_R_REGENERATE`` / ``$SAMOVAR_ANNOTATION_REGENERATE_R``
    2. config key ``annotation_regenerate_r``
    3. ``~/.config/samovar/annotation_regenerate.R`` written by ``./install.sh R-package``

    There is no R driver under ``workflow/`` on the Python tree.
    """
    for key in ("SAMOVAR_R_REGENERATE", "SAMOVAR_ANNOTATION_REGENERATE_R"):
        env = os.environ.get(key, "").strip()
        if env:
            return Path(env)
    cfg = load_config()
    override = str(cfg.get("annotation_regenerate_r") or "").strip()
    if not override:
        regen = iter_tools(cfg).get("annotation_regenerate.R")
        override = tool_entry_path(regen, "annotation_regenerate.R") if regen else ""
    if override:
        return Path(override)
    xdg = user_config_dir() / "annotation_regenerate.R"
    if xdg.is_file():
        return xdg
    return None


def cxx_compiler() -> Optional[str]:
    env = os.environ.get("CXX", "").strip()
    configured = str(compilers_of(load_config()).get("cpp") or "").strip()
    for name in (env, configured, "g++", "c++", "clang++"):
        if not name:
            continue
        found = shutil.which(name)
        if found:
            return found
    return None


def cpp_binary_loadable(path: Path) -> bool:
    """False when a copied binary was linked against a newer glibc than this host."""
    binary = Path(path)
    if not binary.is_file() or not os.access(binary, os.X_OK):
        return False
    try:
        proc = subprocess.run(
            [str(binary), "--help"],
            capture_output=True,
            text=True,
        )
    except OSError:
        return False
    text = f"{proc.stdout}\n{proc.stderr}"
    if "GLIBC_" in text and "not found" in text:
        return False
    if "error while loading shared libraries" in text or "Exec format error" in text:
        return False
    return proc.returncode == 0


def smoke_test() -> List[str]:
    """Return a list of problem strings (empty means OK)."""
    problems: List[str] = []
    try:
        import samovar  # noqa: F401
    except Exception as exc:  # pragma: no cover
        problems.append(f"import samovar failed: {exc}")
    iss = iss_executable()
    if not (iss and (Path(iss).is_file() or shutil.which(iss) or shutil.which("iss"))):
        problems.append("iss CLI not on PATH (install InSilicoSeq / insilicoseq)")
    if not shutil.which("snakemake"):
        problems.append("snakemake not on PATH")
    root = repo_root()
    if not (root / "workflow" / "annotators" / "Snakefile").is_file():
        problems.append(f"workflow Snakefiles missing under {root}")
    if cxx_compiler() is None:
        problems.append("no C++ compiler (g++/c++/clang++) for annotation combiner")
    try:
        from samovar.viz_annotation import require_viz_backend

        require_viz_backend()
    except Exception as exc:
        problems.append(str(exc))
    return problems


def sidecar_envs_dir() -> Path:
    """Conda prefixes for fragile optional tools (NanoSim, ART, …).

    Prefer ``$SAMOVAR_ENVS``, then ``$SAMOVAR_ROOT/.cache/samovar/envs`` (or the
    repo root) — never default to ``~/.cache`` (home quota).
    """
    env = os.environ.get("SAMOVAR_ENVS", "").strip()
    if env:
        return Path(env).expanduser()
    root = os.environ.get("SAMOVAR_ROOT", "").strip()
    if root:
        return Path(root) / ".cache" / "samovar" / "envs"
    return repo_root() / ".cache" / "samovar" / "envs"


def tool_env_prefix(name: str, cfg: Optional[Dict[str, Any]] = None) -> Optional[str]:
    """Absolute conda/module prefix from nested tools or ``tool_envs.<name>``."""
    cfg = dict(cfg or load_config())
    tools_map = iter_tools(cfg)
    aliases = (name, name.replace("-", "_"), Path(name).stem)
    for key in aliases:
        prefix = tool_entry_env_prefix(tools_map.get(key), key)
        if prefix:
            path = Path(prefix).expanduser()
            try:
                if path.is_dir():
                    return str(path.resolve())
            except OSError:
                return prefix
    envs = cfg.get("tool_envs") if isinstance(cfg.get("tool_envs"), dict) else {}
    aliases = (name, name.replace("-", "_"), Path(name).stem)
    for key in aliases:
        raw = str(envs.get(key) or "").strip()
        if not raw:
            continue
        path = Path(raw).expanduser()
        try:
            if path.is_dir():
                return str(path.resolve())
        except OSError:
            continue
        return str(path)
    return None


def _first_existing_executable(candidates: List[str]) -> Optional[str]:
    seen = set()
    for raw in candidates:
        text = str(raw or "").strip()
        if not text or text in seen:
            continue
        seen.add(text)
        path = Path(text).expanduser()
        try:
            if path.is_file() and os.access(path, os.X_OK):
                return str(path.resolve())
        except OSError:
            continue
        found = shutil.which(text)
        if found:
            return found
    return None


def discover_nanosim() -> Optional[str]:
    """Locate NanoSim ``simulator.py`` (optional; keep it out of the main env)."""
    cfg = load_config()
    candidates: List[str] = []

    def add(raw: Optional[str]) -> None:
        text = str(raw or "").strip()
        if text:
            candidates.append(command_argv(text)[0])

    add(os.environ.get("SAMOVAR_NANOSIM") or os.environ.get("SAMOVAR_NANOSIM_BIN"))
    add(str(cfg.get("nanosim_path") or ""))
    tools_map = iter_tools(cfg)
    add(tool_entry_path(tools_map.get("simulator.py") or tools_map.get("nanosim") or tools_map.get("nanosim3"), "nanosim"))
    prefix = tool_env_prefix("nanosim", cfg) or tool_env_prefix("nanosim3", cfg)
    if prefix:
        add(str(Path(prefix) / "bin" / "simulator.py"))
        add(str(Path(prefix) / "bin" / "nanosim"))
    default_prefix = sidecar_envs_dir() / "nanosim"
    add(str(default_prefix / "bin" / "simulator.py"))
    add(shutil.which("simulator.py"))
    add(shutil.which("nanosim"))
    return _first_existing_executable(candidates)


def discover_art() -> Optional[str]:
    """Locate ``art_illumina`` (optional ART Illumina simulator)."""
    cfg = load_config()
    candidates: List[str] = []

    def add(raw: Optional[str]) -> None:
        text = str(raw or "").strip()
        if text:
            candidates.append(command_argv(text)[0])

    add(os.environ.get("SAMOVAR_ART") or os.environ.get("SAMOVAR_ART_ILLUMINA"))
    add(str(cfg.get("art_path") or ""))
    tools_map = iter_tools(cfg)
    add(tool_entry_path(tools_map.get("art_illumina") or tools_map.get("art"), "art_illumina"))
    prefix = tool_env_prefix("art", cfg) or tool_env_prefix("art_illumina", cfg)
    if prefix:
        add(str(Path(prefix) / "bin" / "art_illumina"))
    add(str(sidecar_envs_dir() / "art" / "bin" / "art_illumina"))
    add(shutil.which("art_illumina"))
    return _first_existing_executable(candidates)


def discover_wgsim() -> Optional[str]:
    cfg = load_config()
    candidates: List[str] = []

    def add(raw: Optional[str]) -> None:
        text = str(raw or "").strip()
        if text:
            candidates.append(command_argv(text)[0])

    add(os.environ.get("SAMOVAR_WGSIM"))
    add(str(cfg.get("wgsim_path") or ""))
    add(tool_entry_path(iter_tools(cfg).get("wgsim"), "wgsim"))
    prefix = tool_env_prefix("wgsim", cfg)
    if prefix:
        add(str(Path(prefix) / "bin" / "wgsim"))
    add(shutil.which("wgsim"))
    return _first_existing_executable(candidates)


def conda_prefix_for_executable(exe: Optional[str]) -> Optional[str]:
    """If ``exe`` lives in ``<prefix>/bin``, return that conda-style prefix."""
    if not exe:
        return None
    path = Path(exe).expanduser()
    try:
        if not path.is_file():
            return None
        parent = path.resolve().parent
    except OSError:
        return None
    for ancestor in (parent, *parent.parents):
        if (ancestor / "conda-meta").is_dir():
            return str(ancestor)
    if parent.name == "bin" and parent.parent.is_dir():
        return str(parent.parent)
    return None


def _first_token(value: Any) -> str:
    """Executable token, preserving a path with spaces; empty for blank values."""
    parts = command_argv(str(value or ""))
    return parts[0] if parts else ""


def _existing_tool(name: str) -> Optional[str]:
    """Executable from the install config, including another conda env, else PATH."""
    resolved = resolve_executable(name, tool_key=name)
    token = _first_token(resolved)
    if not token:
        return None
    path = Path(token)
    try:
        if path.is_file() and os.access(path, os.X_OK):
            return str(path.resolve())
    except OSError:
        pass
    return shutil.which(name)


# Row label in the status report -> config tool names to resolve.
_STATUS_TOOL_KEYS = {
    "snakemake": ("snakemake",),
    "kraken2": ("kraken2",),
    "kaiju": ("kaiju",),
    "metaphlan": ("metaphlan", "metaphlan4"),
    "motus": ("motus", "motus3"),
    "sylph": ("sylph",),
    "bracken": ("bracken",),
    "kmcp": ("kmcp",),
    "centrifuge": ("centrifuge",),
    "metax": ("metax",),
    "OPAL": ("opal", "opal.py"),
    "MultiQC": ("multiqc",),
    "Nextflow": ("nextflow",),
    "NanoSim": ("nanosim", "simulator.py"),
    "ART": ("art", "art_illumina"),
    "wgsim": ("wgsim",),
    "seqtk": ("seqtk",),
    "R": ("R", "Rscript"),
}


def _cuml_marker() -> Optional[str]:
    """Path of the ``cuml`` wrapper, or the importable ``cuml.ensemble`` module."""
    recorded = _existing_tool("cuml")
    if recorded:
        return recorded
    try:
        import importlib.util

        spec = importlib.util.find_spec("cuml.ensemble")
    except Exception:
        return None
    if spec is None or not spec.origin:
        return None
    return spec.origin


def install_status_rows() -> List[Dict[str, Any]]:
    """Required and optional tools: path, role, how to install, config key."""
    cfg = load_config()
    iss = iss_executable()
    iss_tok = _first_token(iss)
    iss_ok = bool(iss_tok and (Path(iss_tok).is_file() or shutil.which(iss_tok)))
    combiner = repo_root() / "bin" / "samovar_combine_annotations"
    viz = ""
    try:
        from samovar.viz_annotation import require_viz_backend

        viz = require_viz_backend()
    except Exception:
        viz = ""

    def row(
        name: str,
        *,
        required: bool,
        role: str,
        path: Optional[str],
        config_key: str,
        install: str,
    ) -> Dict[str, Any]:
        found = bool(path)
        return {
            "name": name,
            "required": required,
            "role": role,
            "path": path or "",
            "found": found,
            "config_key": config_key,
            "install": install,
        }

    py = python_path()
    rows = [
        row(
            "python",
            required=True,
            role="SamovaR runtime",
            path=py if Path(py).is_file() else shutil.which("python3"),
            config_key="python_path",
            install="conda env create -f environment.yml",
        ),
        row(
            "iss",
            required=True,
            role="InSilicoSeq read simulation (default generate)",
            path=iss if iss_ok else None,
            config_key="iss_path",
            install="pip install 'insilicoseq>2.0.0'  (or conda: insilicoseq)",
        ),
        row(
            "snakemake",
            required=True,
            role="Annotator workflow runner",
            path=shutil.which("snakemake"),
            config_key="tools.snakemake",
            install="pip install 'snakemake>=7.0'  (or conda: snakemake-minimal)",
        ),
        row(
            "C++ combiner",
            required=True,
            role="Merge annotator reports",
            path=str(combiner) if combiner.is_file() else cxx_compiler(),
            config_key="",
            install="g++ / make -C src/cpp  (install.sh builds this)",
        ),
        row(
            "viz backend",
            required=True,
            role="Pipeline plots (cnsplots or altair)",
            path=viz or None,
            config_key="",
            install="pip install 'cnsplots>=0.6.0' altair",
        ),
        row(
            "kraken2",
            required=False,
            role="k-mer LCA annotator",
            path=_existing_tool("kraken2"),
            config_key="tools.kraken2 / tool_envs.kraken2",
            install="./install.sh Kraken2",
        ),
        row(
            "kaiju",
            required=False,
            role="protein-level annotator",
            path=_existing_tool("kaiju"),
            config_key="tools.kaiju / tool_envs.kaiju",
            install="./install.sh Kaiju",
        ),
        row(
            "SPAdes",
            required=False,
            role="short-read / hybrid assembler",
            path=_existing_tool("spades") or _existing_tool("spades.py"),
            config_key="tools.spades / tool_envs.spades",
            install="./install.sh SPAdes",
        ),
        row(
            "metaphlan",
            required=False,
            role="marker-gene profiler",
            path=_existing_tool("metaphlan") or _existing_tool("metaphlan4"),
            config_key="tools.metaphlan / tool_envs.metaphlan",
            install="conda install -c bioconda metaphlan",
        ),
        row(
            "motus", required=False, role="mOTUs3 sample-level profiler",
            path=_existing_tool("motus"), config_key="tools.motus / tool_envs.motus",
            install="./install.sh mOTUs3",
        ),
        row(
            "kmcp", required=False, role="per-read taxonomic annotator / index builder",
            path=_existing_tool("kmcp"), config_key="tools.kmcp / tool_envs.kmcp",
            install="./install.sh KMCP",
        ),
        row(
            "bracken", required=False, role="Kraken2 abundance profiler / distribution builder",
            path=_existing_tool("bracken"), config_key="tools.bracken / tool_envs.bracken",
            install="./install.sh Bracken",
        ),
        row(
            "phanta", required=False, role="Phanta sample-level profiler",
            path=_existing_tool("phanta"), config_key="tools.phanta",
            install="./install.sh Phanta",
        ),
        row(
            "sylph",
            required=False,
            role="sample-level profiler / sketch builder",
            path=_existing_tool("sylph"),
            config_key="tools.sylph / tool_envs.sylph",
            install="./install.sh Sylph",
        ),
        row(
            "centrifuge",
            required=False,
            role="optional annotator",
            path=_existing_tool("centrifuge"),
            config_key="tools.centrifuge / tool_envs.centrifuge",
            install="conda install -c bioconda centrifuge",
        ),
        row(
            "metax",
            required=False,
            role="optional coverage-aware annotator",
            path=_existing_tool("metax"),
            config_key="tools.metax / tool_envs.metax",
            install="./install.sh Metax",
        ),
        row(
            "OPAL",
            required=False,
            role="CAMI HTML profile assessment (metrics always computed in Python)",
            path=discover_opal(),
            config_key="opal_path",
            install="./install.sh OPAL",
        ),
        row(
            "MultiQC",
            required=False,
            role="HTML report of SamovaR plots",
            path=discover_multiqc(),
            config_key="multiqc_path",
            install="./install.sh MultiQC",
        ),
        row(
            "CAMISIM",
            required=False,
            role="Optional generate backend (community design / ART / NanoSim / wgsim)",
            path=None,
            config_key="camisim_path",
            install="./install.sh CAMISIM",
        ),
        row(
            "Nextflow",
            required=False,
            role="CAMISIM 2.0 runner (table mode does not need it)",
            path=shutil.which("nextflow") or str(cfg.get("nextflow_path") or "") or None,
            config_key="nextflow_path / tool_envs.nextflow",
            install="conda install -c bioconda nextflow   or https://nextflow.io",
        ),
        row(
            "NanoSim",
            required=False,
            role="ONT reads for CAMISIM --camisim-mode ont|hybrid (separate env)",
            path=discover_nanosim(),
            config_key="nanosim_path / tool_envs.nanosim",
            install="./install.sh NanoSim",
        ),
        row(
            "ART",
            required=False,
            role="Illumina reads for CAMISIM --camisim-mode illumina|hybrid",
            path=discover_art(),
            config_key="art_path / tool_envs.art",
            install="./install.sh ART",
        ),
        row(
            "wgsim",
            required=False,
            role="Simple paired reads for CAMISIM --camisim-mode wgsim",
            path=discover_wgsim(),
            config_key="wgsim_path / tool_envs.wgsim",
            install="conda install -c bioconda wgsim   (or ./install.sh ART which can share samtools)",
        ),
        row(
            "seqtk",
            required=False,
            role="FASTQ subsample / rarefaction (e.g. max depth before prepare)",
            path=shutil.which("seqtk") or _existing_tool("seqtk"),
            config_key="tools.seqtk / tool_envs.seqtk",
            install="./install.sh seqtk",
        ),
        row(
            "R",
            required=False,
            role="Optional samovaR regenerator (GitHub r-package branch)",
            path=shutil.which("R") or str(cfg.get("r_path") or "") or None,
            config_key="r_path",
            install="./install.sh R-package",
        ),
        row(
            "SparseDOSSA2",
            required=False,
            role="Optional table generators (fit / Stool / Vaginal / IBD) and fitCV scorer",
            path=str(cfg.get("sparsedossa2_r") or "") or None,
            config_key="sparsedossa2 / tools.sparsedossa2-fit",
            install="./install.sh SparseDOSSA2",
        ),
        row(
            "cuml",
            required=False,
            role="RandomForest on GPU (--gpu)",
            path=_cuml_marker(),
            config_key="tools.cuml",
            install="./install.sh cuml",
        ),
    ]
    try:
        from samovar.camisim import discover_camisim as _dc

        cam = _dc()
    except Exception:
        cam = str(cfg.get("camisim_path") or "") or None
    for item in rows:
        if item["name"] == "CAMISIM":
            item["path"] = cam or ""
            item["found"] = bool(cam)
        if item["name"] == "Nextflow":
            nxt = (
                tool_entry_path(iter_tools(cfg).get("nextflow"), "nextflow")
                or cfg.get("nextflow_path")
                or shutil.which("nextflow")
            )
            token = _first_token(nxt)
            found = ""
            if token and Path(token).is_file():
                found = str(Path(token).resolve())
            else:
                found = shutil.which("nextflow") or ""
            item["path"] = found
            item["found"] = bool(found)
        if item["name"] == "SparseDOSSA2":
            try:
                from samovar.sparsedossa2 import sparsedossa2_available

                found = sparsedossa2_available()
            except Exception:
                found = bool(cfg.get("sparsedossa2"))
            item["found"] = bool(found)
            if found:
                try:
                    from samovar.sparsedossa2 import driver_script

                    item["path"] = str(driver_script())
                except Exception:
                    item["path"] = str(
                        cfg.get("sparsedossa2_r") or "SparseDOSSA2 R package"
                    )
            elif not item["path"]:
                item["path"] = str(cfg.get("sparsedossa2_r") or "")
    # An import into another conda env is not on PATH. Prefer that binary.
    for item in rows:
        names = _STATUS_TOOL_KEYS.get(str(item["name"]))
        if not names:
            continue
        found = ""
        for name in names:
            found = _existing_tool(name) or ""
            if found:
                break
        if found:
            item["path"] = found
            item["found"] = True
    return rows


def format_install_status() -> str:
    """Required/optional programs for ``install.sh``. CLI status appends this report."""
    rows = install_status_rows()
    lines = [
        "SamovaR tool status",
        "===================",
        "Required:",
    ]
    for item in rows:
        if not item["required"]:
            continue
        mark = "ok" if item["found"] else "MISSING"
        loc = item["path"] or item["install"]
        lines.append(f"  [{mark:7}] {item['name']:<14} {loc}")
    lines.append("Optional:")
    for item in rows:
        if item["required"]:
            continue
        mark = "ok" if item["found"] else "—"
        loc = item["path"] if item["found"] else item["install"]
        lines.append(f"  [{mark:7}] {item['name']:<14} {loc}")
        if not item["found"]:
            lines.append(f"           {item['role']}")
            if item["config_key"]:
                lines.append(f"           config: {item['config_key']}")
    missing = [i["name"] for i in rows if i["required"] and not i["found"]]
    if missing:
        lines.append("")
        lines.append("Required tools missing: " + ", ".join(missing))
    else:
        lines.append("")
        lines.append("All required programs are present.")
    return "\n".join(lines)


def shell_runtime_exports() -> str:
    """Shell assignments for configured pipeline executables, without tool PATHs."""
    return "\n".join(
        "export " + key + "=" + shlex.quote(value)
        for key, value in (
            ("PYTHON_PATH", python_path()),
            ("SNAKEMAKE", command_argv(resolve_executable("snakemake", tool_key="snakemake"))[0]),
        )
    )


def shell_runtime_snippet() -> str:
    """Ask the canonical launcher for runtime selection in generated scripts."""
    launcher = shlex.quote(str(repo_root() / "bin" / "samovar"))
    return f'runtime_exports="$({launcher} _runtime-env)"\neval "$runtime_exports"\n'
