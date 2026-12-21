"""``samovar tools import`` — register a binary in the install config."""

from __future__ import annotations

import argparse
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path
from typing import List, Optional, Sequence, Tuple

from samovar.main_config import (
    DEFAULT_SCORING_INPUTS,
    TOOL_GROUPS,
    iter_tools,
    lookup_tool_record,
    normalize_tool_group,
    parse_tool_entry,
    set_tool,
    tool_path,
)
from samovar.paths import load_config, update_config
from samovar.tool_contracts import format_contract, run_contract_pytest


def resolve_import_path(
    *,
    name: str,
    exec_name: str,
    exec_path: str,
    env: str,
) -> str:
    """Return the path stored in ``tools.<name>``."""
    raw = str(exec_path or "").strip()
    exe = str(exec_name or name).strip() or name
    if raw:
        candidate = Path(raw).expanduser()
        if candidate.is_file():
            return str(candidate.resolve())
        if candidate.is_dir():
            if name.lower() == "camisim":
                from samovar.camisim import _camisim_kind

                if _camisim_kind(candidate):
                    return str(candidate.resolve())
            for nested in (candidate / "bin" / exe, candidate / exe):
                try:
                    if nested.is_file():
                        return str(nested.resolve()) if env.lower() != "conda" else str(candidate.resolve())
                except OSError:
                    continue
            if env.lower() == "conda":
                return str(candidate.resolve())
            raise FileNotFoundError(
                f"--exec-path {raw} is a directory but {exe} was not found under bin/"
            )
        if candidate.is_absolute():
            raise FileNotFoundError(f"--exec-path not found: {raw}")
        which = shutil.which(raw)
        if which:
            return str(Path(which).resolve())
        raise FileNotFoundError(f"--exec-path not found on PATH: {raw}")
    which = shutil.which(exe) or shutil.which(name)
    if which:
        return str(Path(which).resolve())
    raise FileNotFoundError(
        f"Could not resolve executable {exe!r}. Pass --exec-path or put it on PATH."
    )


def collect_bibtex_args(
    bibtex: Optional[Sequence[str]] = None,
    bibtex_file: Optional[Sequence[str]] = None,
) -> Tuple[List[str], List[str]]:
    """Split CLI ``--bibtex`` / ``--bibtex-file`` into inline text vs paths.

    ``--bibtex @FILE`` is the same as ``--bibtex-file FILE``. ``--bibtex -``
    is left as ``-`` for ``register_tool_citations`` to read stdin.
    """
    inline: List[str] = []
    files: List[str] = []
    for raw in list(bibtex or []):
        text = str(raw or "").strip()
        if not text:
            continue
        if text.startswith("@") and "{" not in text:
            files.append(text[1:])
            continue
        inline.append(text)
    for raw in list(bibtex_file or []):
        text = str(raw or "").strip()
        if text:
            files.append(text)
    return inline, files


def _flags_with_import_mem(
    name: str,
    flags: str,
    mem_mb: Optional[int],
    flags_translate: str = "",
) -> str:
    """Append the tool's memory flag when ``--mem`` was given at import.

    The spelling comes from flags-translate (the default table or
    ``--flags-translate``). A tool with no ``--mem_mb`` entry needs that map.
    """
    if mem_mb in (None, 0):
        return flags
    from samovar.tool_spec import mem_cli_token

    record = {"flags-translate": flags_translate} if str(flags_translate or "").strip() else None
    token = mem_cli_token(name, mem_mb, record)
    if not token:
        raise ValueError(
            f"{name} has no --mem_mb translation. "
            'Pass --flags-translate "--mem_mb:-m@mb" '
            "(units: @bytes, @gb, @mb, or a constant such as --asm-coverage@40)."
        )
    dest = token.split()[0]
    if dest in flags.split():
        return flags
    return f"{flags} {token}".strip()


_SHORT_OPTION = re.compile(r"(?<![\w-])-([A-Za-z])\b")


def refuse_nonexecutable_annotator(command: str, *, allow_python_script: bool = False) -> None:
    """Stop before launch when this command is a file without ``+x``.

    ``resolve_executable`` skips that file and the run falls through to
    ``custom.sh``, whose error never reaches the task log. A ``.py`` file
    launched by the interpreter (``allow_python_script``) is not executed
    itself, so it does not need ``+x``.
    """
    from samovar.paths import command_argv, load_config

    token = command_argv(command)[0] if command else ""
    if not token or token in {"python", "python3"}:
        return
    path = Path(token).expanduser()
    candidates = [path] if path.is_file() else []
    if not candidates:
        tools = iter_tools(load_config())
        mapped = tool_path(tools.get(path.name) or tools.get(path.stem), path.name)
        if mapped:
            candidates.append(Path(mapped).expanduser())
    for exe in candidates:
        if allow_python_script and exe.suffix == ".py":
            continue
        if exe.is_file() and not os.access(exe, os.X_OK):
            raise PermissionError(
                f"Permission denied: {exe} is not executable. chmod +x {exe}"
            )


def warn_if_not_executable(path: str, *, name: str) -> None:
    """An annotator is executed as this file. A missing +x fails later with an empty log."""
    exe = Path(path).expanduser()
    if not exe.is_file() or os.access(exe, os.X_OK):
        return
    print(
        f"[WARNING] {name}: Permission denied: {exe} is not executable. "
        f"chmod +x {exe} before samovar exec.",
        file=sys.stderr,
    )


def warn_direct_samovar_flags(path: str, *, name: str, flags_translate: str) -> None:
    """Warn when a custom annotator binary's ``--help`` has no ``-i`` and ``-o``.

    SamovaR launches that binary with ``-i/-I/-d/-o``. A tool that only documents
    its own flags (kraken2's ``--output``) still imports; the warning says to pass
    ``--flags-translate`` or check it with ``--pytest``.
    """
    if str(flags_translate or "").strip():
        return
    exe = Path(path).expanduser()
    if exe.name == "kmcp" or exe.name == name and name in {"kaiju", "kraken2"}:
        return  # Native search/profile adapter owns the SAMOVAR CLI contract.
    if not (exe.is_file() and os.access(exe, os.X_OK)):
        return
    try:
        proc = subprocess.run(
            [str(exe), "--help"],
            capture_output=True,
            text=True,
            timeout=5,
            check=False,
        )
    except (OSError, subprocess.TimeoutExpired):
        return
    blob = f"{proc.stdout or ''}\n{proc.stderr or ''}"
    shorts = set(_SHORT_OPTION.findall(blob))
    if "i" in shorts and "o" in shorts:
        return
    print(
        f"[WARNING] {name}: {exe.name} --help does not list -i and -o. "
        "A custom annotator is launched with -i/-I/-d/-o. "
        "Pass --flags-translate, or check the tool with --pytest.",
        file=sys.stderr,
    )


def _external_program(group: str, name: str) -> bool:
    """True when install records this name as the external program, not an adapter."""
    from samovar.install_ask import ASK_TOOLS

    group = normalize_tool_group(group)
    raw = str(name or "").strip().lower()
    norm = raw.replace("-", "_")
    for spec in ASK_TOOLS:
        if normalize_tool_group(spec.type) != group:
            continue
        for token in (spec.name, *spec.which):
            text = str(token or "").strip().lower()
            if text == raw or text.replace("-", "_") == norm:
                return True
    return False


def reserved_builtin(group: str, name: str) -> str:
    """Builtin this import name would select instead of the adapter, or ``""``.

    Names that install stores as an external program (``iss``, ``camisim``,
    ``sparsedossa2``, ``multiqc``, …) are not reserved: that record is the
    program path.
    """
    raw = str(name or "").strip()
    if not raw or _external_program(group, raw):
        return ""
    group = normalize_tool_group(group)
    low = raw.lower().replace("-", "_")
    if group == "reprofiler":
        from samovar.reprofilers import _BUILTIN_ALIASES

        return _BUILTIN_ALIASES.get(low, "")
    if group == "export":
        from samovar.abundance_correctors import _BUILTIN_ALIASES as aliases

        return aliases.get(low, "")
    if group == "reads_generator":
        from samovar.reads_generators import _BUILTIN_ALIASES as aliases

        return aliases.get(low, "")
    if group == "metagenome_generator":
        from samovar.metagenome_generators import _BUILTIN_ALIASES as aliases

        return aliases.get(low, "")
    if group == "table_reads_generator":
        from samovar.regenerate import resolve_regeneration_mode

        kind, canon = resolve_regeneration_mode(raw)
        return canon if kind == "builtin" else ""
    if group == "feature_importance":
        from samovar.feature_importance import BUILTIN_NAMES, NONE_TOKENS

        folded = {str(item).lower().replace("-", "_") for item in BUILTIN_NAMES}
        if low in folded:
            return "builtin"
        skipped = {str(item).lower().replace("-", "_") for item in NONE_TOKENS if item}
        return "none" if low in skipped else ""
    if group == "sample_filtering":
        from samovar.sample_filters import BUILTIN_FILTERS

        return BUILTIN_FILTERS.get(low) or BUILTIN_FILTERS.get(raw.lower(), "")
    if group == "sample_scoring":
        from samovar.sample_scorers import BUILTIN_SAMPLE_SCORERS

        folded = {str(item).lower().replace("-", "_") for item in BUILTIN_SAMPLE_SCORERS}
        return "bray_curtis" if low in folded else ""
    if group == "table_scoring":
        from samovar.table_scorers import BUILTIN_TABLE_SCORERS, canonicalize_table_scorer

        folded = {str(item).lower().replace("-", "_") for item in BUILTIN_TABLE_SCORERS}
        return canonicalize_table_scorer(raw) if low in folded else ""
    if group == "concordance":
        return "mantel" if low == "mantel" else ""
    if group == "annotation_converter":
        from samovar.annotation_convert import is_builtin_format, normalize_format

        return normalize_format(raw) if is_builtin_format(raw) else ""
    if group == "scoring":
        from samovar.scorers import _is_builtin_scorer_name

        return raw.lower() if _is_builtin_scorer_name(raw) else ""
    return ""


def reserved_import_error(group: str, name: str, canon: str) -> ValueError:
    return ValueError(
        f"{name!r} is reserved for the built-in {group} {canon!r}. "
        "The import was not written. Choose another name. "
        f"Remove an existing tools.{name} entry with "
        f"`samovar tools import --remove -n {name}`."
    )


def remove_imported_tool(name: str, *, also_repo_build: bool = True) -> str:
    """Delete ``tools.<name>`` (including ``name:version``) from the install config."""
    from samovar.main_config import lookup_tool_record

    name = str(name or "").strip()
    if not name:
        raise ValueError("--name is required with --remove")
    if lookup_tool_record(load_config(), name) is None:
        raise ValueError(f"tools.{name} is not in the install config")
    update_config({"tools": {name: None}}, also_repo_build=also_repo_build)
    return name


def hybrid_from_cli(items: Optional[Sequence[str]]) -> Optional[dict]:
    """Parse --hybrid. A bare flag asks on a terminal and errors otherwise."""
    if not items:
        return None
    from samovar.tool_contracts import parse_hybrid_dictionary

    given = [str(item) for item in items if str(item or "").strip()]
    if len(given) != len(items):
        if not sys.stdin.isatty():
            raise ValueError("noninteractive --hybrid needs role=slot pairs")
        print("hybrid role=slot, one pair per line; empty line ends", file=sys.stderr)
        while True:
            line = input().strip()
            if not line:
                break
            given.append(line)
    return parse_hybrid_dictionary(given)


def import_tool(
    *,
    name: str,
    tool_type: str,
    env: str = "",
    exec_name: str = "",
    exec_path: str = "",
    flags: str = "",
    inputs: str = "",
    lazy_install: str = "",
    flags_translate: str = "",
    mem_mb: Optional[int] = None,
    version: str = "",
    hybrid: Optional[dict] = None,
    also_repo_build: bool = True,
    bibtex: Optional[list] = None,
    bibtex_file: Optional[list] = None,
) -> list:
    """Write ``tools.<name:version>`` object record; return list spec for callers."""
    name = str(name or "").strip()
    if not name:
        raise ValueError("--name is required")
    group = normalize_tool_group(tool_type)
    canon = reserved_builtin(group, name)
    if canon:
        raise reserved_import_error(group, name, canon)
    env = str(env or "").strip()
    exe = str(exec_name or "").strip() or name
    path = resolve_import_path(name=name, exec_name=exe, exec_path=exec_path, env=env)
    if group == "annotator":
        warn_if_not_executable(path, name=name)
        warn_direct_samovar_flags(path, name=name, flags_translate=flags_translate)
    workflow = env if env else "bash"
    glob = str(inputs or "").strip()
    if group == "scoring" and not glob:
        glob = DEFAULT_SCORING_INPUTS
    from samovar.repro import load_lazy_install_text

    lazy = load_lazy_install_text(str(lazy_install or ""))
    citation_refs: list = []
    inline, files = collect_bibtex_args(bibtex, bibtex_file)
    if inline or files:
        from samovar.citations import register_tool_citations

        citation_refs = register_tool_citations(name, inline=inline, files=files)
    cfg = load_config()
    stored_flags = _flags_with_import_mem(
        name, str(flags or "").strip(), mem_mb, flags_translate
    )
    kwargs = dict(
        path=path,
        env=env,
        workflow=workflow,
        group=group,
        flags=stored_flags,
        lazy_install=lazy or None,
        flags_translate=flags_translate or None,
        version=str(version or "").strip() or None,
        citation=citation_refs or None,
        hybrid=hybrid,
    )
    if glob:
        kwargs["inputs"] = glob
    set_tool(cfg, name, **kwargs)
    from samovar.tool_spec import bare_tool_name

    stored = dict.get(cfg, "tools") or {}
    disk_key = name
    for key in stored:
        if bare_tool_name(key) == name:
            disk_key = key
            break
    rec = stored.get(disk_key)
    if not isinstance(rec, dict):
        rec = lookup_tool_record(cfg, name) or {}
    update_config({"tools": {disk_key: rec}}, also_repo_build=also_repo_build)
    return parse_tool_entry(iter_tools(load_config()).get(name), name)


DATABASE_TYPES = {"database", "db", "databases"}


def is_database_type(value: str) -> bool:
    return str(value or "").strip().lower().replace("-", "_") in DATABASE_TYPES


def resolve_database_path(exec_path: str) -> str:
    raw = str(exec_path or "").strip()
    if not raw:
        raise FileNotFoundError("--exec-path is required for --type database")
    candidate = Path(raw).expanduser()
    if candidate.exists():
        return str(candidate.resolve())
    prefix = Path(str(candidate) + ".1.cf")
    if prefix.is_file():
        return str(candidate)
    parent = candidate.parent
    stem = candidate.name
    if parent.is_dir():
        try:
            for child in parent.iterdir():
                if child.name == stem or child.name.startswith(stem + "."):
                    return str(candidate)
        except OSError:
            pass
    raise FileNotFoundError(f"--exec-path not found: {raw}")


def import_database(
    *,
    name: str,
    tool: str = "",
    exec_path: str = "",
    flags: str = "",
    lazy_download: str = "",
    version: str = "",
    url: str = "",
    also_repo_build: bool = True,
) -> dict:
    """Write ``databases.<tool>.<name:version>``; return the object record."""
    from samovar.db_spec import lookup_database_record, parse_tool_and_name, ready_catalog_database
    from samovar.main_config import set_database
    from samovar.repro import load_lazy_install_text

    annotator, db_name = parse_tool_and_name(name, tool)
    if not annotator:
        raise ValueError("--tool is required for --type database (or pass -n kraken2:dbname)")
    if not db_name:
        raise ValueError("--name is required")
    lazy = load_lazy_install_text(str(lazy_download or ""))
    if lazy or str(url or "").strip():
        raw = str(exec_path or "").strip()
        if not raw:
            raise FileNotFoundError("--exec-path is required for --type database")
        path = str(Path(raw).expanduser().resolve())
    else:
        path = resolve_database_path(exec_path)
    cfg = load_config()
    rec = set_database(
        cfg,
        annotator,
        db_name,
        path=path,
        flags=str(flags or "").strip(),
        lazy_download=lazy or None,
        version=str(version or "").strip() or None,
        url=str(url or "").strip() or None,
    )
    candidate = {"databases": {annotator: {db_name: rec}}}
    if Path(path).is_dir() and not ready_catalog_database(annotator, rec.get("name") or db_name, candidate):
        if not lazy and not str(url or "").strip():
            raise ValueError(
                f"Database {annotator}/{db_name} is incomplete at {path}. "
                "Build the index first, or pass --lazy-download/--url for a future download."
            )
    update_config({"databases": cfg.get("databases") or {}}, also_repo_build=also_repo_build)
    stored = lookup_database_record(load_config(), annotator, rec.get("name") or db_name) or rec
    return stored


def ensure_database(*, tool: str, name: str, path: str = "", url: str = "", download: bool = True) -> str:
    """Reuse this catalog index, or run its stored download recipe and register it."""
    from samovar.db_spec import lazy_download_for, lookup_database_record, ready_catalog_database
    from samovar.paths import user_config_dir

    cfg = load_config()
    rec = lookup_database_record(cfg, tool, name) or {}
    dest = Path(path or rec.get("path") or (user_config_dir() / "databases" / tool / name)).expanduser().absolute()
    candidate = {"databases": {tool: {name: {"path": str(dest)}}}}
    ready = ready_catalog_database(tool, name, cfg) or ready_catalog_database(tool, name, candidate)
    if ready:
        if str(rec.get("path") or "") != ready:
            import_database(name=name, tool=tool, exec_path=ready, flags=str(rec.get("flags") or ""),
                            lazy_download=str(rec.get("lazy-download") or ""), url=url or str(rec.get("url") or ""))
        return ready
    if not download:
        raise FileNotFoundError(f"Database {tool}/{name} is not installed; download is disabled")
    recipe = rec.get("lazy-download") or lazy_download_for(tool, name, str(rec.get("_version") or ""), url or rec.get("url") or "")
    if not recipe:
        raise ValueError(f"Database {tool}/{name} has no download recipe; build or import it first")
    dest.mkdir(parents=True, exist_ok=True)
    # Recipes use PREFIX, as in reproduction bundles; their logs are not CLI data.
    subprocess.run(["/bin/bash", "-e", "-c", recipe], env={**os.environ, "PREFIX": str(dest)},
                   stdout=2, check=True)
    ready = ready_catalog_database(tool, name, candidate)
    if not ready:
        raise ValueError(f"Download did not produce a usable {tool}/{name} index at {dest}")
    import_database(name=name, tool=tool, exec_path=ready,
                    flags=str(rec.get("flags") or ""), lazy_download=recipe, url=url or str(rec.get("url") or ""))
    return ready


def format_import_status(cfg: Optional[dict] = None) -> str:
    """List tools and databases stored in the install config."""
    from samovar.db_spec import iter_database_records
    from samovar.main_config import iter_tool_records
    from samovar.paths import load_config

    if cfg is None:
        cfg = load_config()
    lines = ["Tools", "name\ttype\tstatus\tpath"]
    tools = iter_tool_records(cfg)
    if not tools:
        lines.append("(none)")
    else:
        for name in sorted(tools):
            rec = tools[name]
            exe = rec.get("exec") or {}
            path = str(exe.get("path") or "")
            kind = str(rec.get("type") or "")
            shown = _resolved_tool_path(rec, name) or path
            mark = _file_status(shown)
            lines.append(f"{name}\t{kind}\t{mark}\t{shown}")
    lines.extend(["", "Databases", "tool\tname\tstatus\tpath\tflags\turl\tlazy-download"])
    rows = []
    for tool, grouped in iter_database_records(cfg).items():
        for key, rec in grouped.items():
            path = str(rec.get("path") or "")
            rows.append(
                (
                    tool,
                    key or str(rec.get("name") or ""),
                    _path_status(path, tool=tool, name=key, cfg=cfg),
                    path,
                    str(rec.get("flags") or ""),
                    str(rec.get("url") or ""),
                    "yes" if str(rec.get("lazy-download") or "").strip() else "no",
                )
            )
    if not rows:
        lines.append("(none)")
    else:
        for tool, name, mark, path, flags, url, lazy in sorted(rows):
            lines.append(f"{tool}\t{name}\t{mark}\t{path}\t{flags}\t{url}\t{lazy}")
    return "\n".join(lines)


def format_status(cfg: Optional[dict] = None) -> str:
    """Same report for ``samovar tools --status`` and ``samovar import status``."""
    from samovar.paths import format_install_status

    return format_import_status(cfg) + "\n\n" + format_install_status()


def _resolved_tool_path(record: dict, name: str) -> str:
    """Binary for a tools.* record, including ``<conda prefix>/bin/<name>``."""
    from samovar.main_config import tool_path
    from samovar.tool_spec import bare_tool_name

    bare = bare_tool_name(name) or name
    resolved = str(tool_path(record, bare) or "").strip()
    if not resolved:
        return ""
    candidate = Path(resolved).expanduser()
    try:
        if candidate.is_file():
            return str(candidate.resolve())
    except OSError:
        return ""
    return ""


def _file_status(path: str) -> str:
    text = str(path or "").strip()
    if not text:
        return "missing"
    try:
        return "ok" if Path(text).expanduser().is_file() else "missing"
    except OSError:
        return "missing"


def _path_status(path: str, *, tool: str, name: str, cfg: dict) -> str:
    from samovar.db_spec import ready_catalog_database

    if not str(path or "").strip():
        return "missing"
    if Path(path).expanduser().is_dir():
        return "ok" if ready_catalog_database(tool, name, cfg) else "incomplete"
    return "ok" if Path(path).expanduser().exists() else "missing"


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="samovar import",
        description="Register a tool or database, or list what is already imported.",
    )
    parser.add_argument(
        "--status",
        action="store_true",
        help="List imported tools and databases (also: samovar import status).",
    )
    parser.add_argument("--ensure", action="store_true",
                        help="Reuse a named database or download and register its stored/official recipe.")
    parser.add_argument("--no-download", action="store_true",
                        help="With --ensure, fail if the named database is not already installed.")
    parser.add_argument(
        "--remove",
        action="store_true",
        help="Delete tools.<name> from the install config, including name:version.",
    )
    parser.add_argument(
        "-n",
        "--name",
        default="",
        help="Config key (e.g. kaiju). Used as --<name>-test in prepare.",
    )
    parser.add_argument(
        "--env",
        default="",
        help='Runtime env: empty (host PATH) or "conda" (sidecar prefix)',
    )
    parser.add_argument(
        "--exec",
        dest="exec_name",
        default="",
        help="Binary name (default: --name). Used inside a conda prefix bin/.",
    )
    parser.add_argument(
        "--exec-path",
        dest="exec_path",
        default="",
        help="File, conda prefix, or name on PATH. Default: resolve --exec / --name.",
    )
    parser.add_argument(
        "-t",
        "--type",
        default="",
        help=(
            f"Tool group: {', '.join(TOOL_GROUPS)} "
            "(aliases: a, reads, meta, table, table-scoring, sample-score, sample-filter, "
            "score, viz, ml, feature-importance, converter, annotation-converter, export, "
            "corrector, QC); "
            "or 'database' / 'db' to register an annotator index under databases.*"
        ),
    )
    parser.add_argument(
        "--tool",
        default="",
        help="Annotator that uses this DB (required with --type database). "
        "Also accepted as -n tool:dbname.",
    )
    parser.add_argument(
        "--url",
        default="",
        help="Official archive URL stored on the database record (feeds lazy-download).",
    )
    parser.add_argument(
        "--flags",
        default="",
        help=(
            "Native CLI flags stored on the record. For --type database they are "
            "merged into the annotator's extra at prepare (e.g. --memory-mapping)."
        )
    )
    from samovar.memory import add_mem_argument

    add_mem_argument(parser)
    parser._option_string_actions["--mem"].help = (
        "Memory budget stored on this tool through flags-translate "
        "(MEGAHIT -m bytes, SPAdes -m GB, Flye --asm-coverage 40). "
        "A bare number is MiB; 16G is accepted. "
        "Other tools need --flags-translate \"--mem_mb:<their flag>\"."
    )
    parser.add_argument(
        "--flags-translate",
        dest="flags_translate",
        default="",
        help='Map SamovaR flags to the tool CLI, e.g. "--threads:--threads --cores:-t"',
    )
    parser.add_argument(
        "--lazy-install",
        dest="lazy_install",
        default="",
        help=(
            'Install recipe for reproduce/export: a command, a @path to a bash file, '
            'or "-" for stdin. Multiline scripts are stored on the tool record.'
        ),
    )
    parser.add_argument(
        "--lazy-install-file",
        dest="lazy_install_file",
        default="",
        help="Read a bash file into lazy-install (same as --lazy-install @FILE).",
    )
    parser.add_argument(
        "--lazy-download",
        dest="lazy_download",
        default="",
        help="Database rebuild recipe (same syntax as --lazy-install). Used with --type database.",
    )
    parser.add_argument(
        "--lazy-download-file",
        dest="lazy_download_file",
        default="",
        help="Read a bash file into lazy-download (same as --lazy-download @FILE).",
    )
    parser.add_argument(
        "--tool-version",
        dest="version",
        default="",
        help="Version stored in the tools key (name:version). Default: probe --version.",
    )
    parser.add_argument(
        "--inputs",
        "--input",
        "--glob",
        dest="inputs",
        default="",
        help=(
            "Input glob under the run output dir (6th tools.* slot). "
            "Scoring/viz (--type scoring) default: *annotations. "
            "table-scoring does not use this glob. "
            "Examples: *annotations, *annotations/combined_annotation_table.csv, *_plots"
        ),
    )
    parser.add_argument(
        "--hybrid",
        action="append",
        nargs="?",
        const="",
        default=None,
        help=(
            "Native hybrid role=slot pairs, repeatable. Slots: short:pe, short:se, "
            "long:ont, long:pacbio. Example: --hybrid illumina=short:pe --hybrid ont=long:ont. "
            "A bare --hybrid asks on a terminal. Empty and NA filter rows and are not native hybrid."
        ),
    )
    parser.add_argument(
        "--pytest",
        action="store_true",
        help=(
            "Run the in→out contract pytest for --type on --exec-path before "
            "writing the config. Import only if the test passes."
        ),
    )
    parser.add_argument(
        "--db-path",
        "--database",
        dest="db_path",
        default="",
        help=(
            "Database directory for an annotator contract (--pytest). "
            "Falls back to SAMOVAR_CONTRACT_DB, then a database already "
            "imported for this tool name."
        ),
    )
    parser.add_argument(
        "--bibtex",
        "--citation",
        action="append",
        default=[],
        dest="bibtex",
        help=(
            "BibTeX entry (repeatable). Several @entries in one string become "
            "several files. Use @FILE for a path, or '-' for stdin."
        ),
    )
    parser.add_argument(
        "--bibtex-file",
        "--citation-file",
        action="append",
        default=[],
        dest="bibtex_file",
        metavar="PATH",
        help="Link a .bib/.txt file into the citation registry (repeatable).",
    )
    return parser


def _imported_database_path(name: str) -> str:
    """A database already stored for this annotator name, if the path exists."""
    from samovar.db_spec import iter_database_records
    from samovar.paths import load_config

    grouped = iter_database_records(load_config()).get(str(name or "").strip()) or {}
    for rec in grouped.values():
        raw = str((rec or {}).get("path") or "").strip()
        if not raw:
            continue
        path = Path(raw).expanduser()
        if path.exists():
            return str(path)
    return ""


def _contract_skipped(output: str) -> bool:
    text = str(output or "")
    return "skipped" in text.lower() and "passed" not in text.lower()


def main(argv: Optional[list] = None) -> int:
    if argv is None:
        argv = sys.argv[1:]
    else:
        argv = list(argv)
    if argv[:1] == ["status"]:
        argv = ["--status", *argv[1:]]
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.status:
        print(format_status())
        return 0
    if args.ensure:
        if not is_database_type(args.type) or not args.tool or not args.name:
            parser.error("--ensure requires --type database, --tool and --name")
        try:
            print(ensure_database(tool=args.tool, name=args.name, path=args.exec_path,
                                  url=args.url, download=not args.no_download))
            return 0
        except (OSError, ValueError, subprocess.CalledProcessError) as exc:
            print(f"Error: {exc}", file=sys.stderr)
            return 1
    if args.no_download:
        parser.error("--no-download requires --ensure")
    if args.remove:
        if not str(args.name or "").strip():
            parser.error("-n/--name is required with --remove")
        try:
            remove_imported_tool(args.name)
        except ValueError as exc:
            print(f"Error: {exc}", file=sys.stderr)
            return 1
        print(f"Removed tools.{args.name}")
        return 0
    if not str(args.name or "").strip() or not str(args.type or "").strip():
        parser.error("-n/--name and -t/--type are required unless --status")
    try:
        if not is_database_type(args.type):
            group = normalize_tool_group(args.type)
            canon = reserved_builtin(group, args.name)
            if canon:
                raise reserved_import_error(group, args.name, canon)
        if is_database_type(args.type):
            lazy = args.lazy_download or args.lazy_install
            extra_file = str(
                getattr(args, "lazy_download_file", "")
                or getattr(args, "lazy_install_file", "")
                or ""
            ).strip()
            if extra_file:
                lazy = "@" + extra_file
            rec = import_database(
                name=args.name,
                tool=str(getattr(args, "tool", "") or ""),
                exec_path=args.exec_path,
                flags=_flags_with_import_mem(
                    str(getattr(args, "tool", "") or args.name),
                    args.flags,
                    getattr(args, "mem_mb", None),
                    str(getattr(args, "flags_translate", "") or ""),
                ),
                lazy_download=lazy,
                version=args.version,
                url=str(getattr(args, "url", "") or ""),
            )
            print(f"Imported databases.{rec.get('tool')}.{rec.get('name')} = {rec}")
            return 0
        dest = resolve_import_path(
            name=args.name,
            exec_name=str(args.exec_name or "").strip() or args.name,
            exec_path=args.exec_path,
            env=str(args.env or ""),
        )
        group = normalize_tool_group(args.type)
        if args.pytest:
            test_dest = tool_path([args.env, "", dest, group], args.exec_name or args.name)
            print(f"Running contract pytest for {group} on {test_dest} …")
            db = str(getattr(args, "db_path", "") or "").strip()
            if not db:
                db = os.environ.get("SAMOVAR_CONTRACT_DB", "").strip()
            if not db and group in {"annotator", "profiler"}:
                db = _imported_database_path(args.name)
            try:
                candidate = load_config()
                set_tool(
                    candidate, args.name, path=dest, env=args.env,
                    workflow=args.env or "bash", group=group,
                    flags=_flags_with_import_mem(args.name, args.flags, args.mem_mb, args.flags_translate),
                    flags_translate=args.flags_translate or None,
                    version=args.version or None,
                    hybrid=hybrid_from_cli(args.hybrid),
                )
                options = {"tool_name": args.name, "config": candidate}
                if group == "annotator" and args.flags:
                    options["annotator_flags"] = args.flags
                code, output = run_contract_pytest(test_dest, group, db_path=db, **options)
            except ValueError as exc:
                print(f"Error: {exc}", file=sys.stderr)
                print(format_contract(group), file=sys.stderr)
                return 1
            if code != 0 or _contract_skipped(output):
                print(output, file=sys.stderr)
                if _contract_skipped(output):
                    print(
                        "Import blocked: contract needs a DB. "
                        "Pass --db-path or SAMOVAR_CONTRACT_DB.",
                        file=sys.stderr,
                    )
                else:
                    print("Import blocked: contract pytest failed.", file=sys.stderr)
                print(format_contract(group), file=sys.stderr)
                return 1
            print(output.rstrip() or "contract pytest passed")
        lazy = args.lazy_install
        extra_file = str(getattr(args, "lazy_install_file", "") or "").strip()
        if extra_file:
            lazy = "@" + extra_file
        try:
            hybrid = hybrid_from_cli(getattr(args, "hybrid", None))
        except ValueError as exc:
            print(f"Error: {exc}", file=sys.stderr)
            return 1
        spec = import_tool(
            name=args.name,
            tool_type=args.type,
            env=args.env,
            exec_name=args.exec_name,
            exec_path=dest,
            flags=args.flags,
            mem_mb=getattr(args, "mem_mb", None),
            inputs=args.inputs,
            lazy_install=lazy,
            flags_translate=args.flags_translate,
            version=args.version,
            bibtex=list(getattr(args, "bibtex", None) or []),
            bibtex_file=list(getattr(args, "bibtex_file", None) or []),
            hybrid=hybrid,
        )
        from samovar.install_ask import ASK_TOOLS, companion_executable, companion_tool

        parent = next((tool for tool in ASK_TOOLS if tool.name == args.name or args.name in tool.which), None)
        if parent is not None and parent.name in {"metaphlan", "megahit"}:
            for companion in parent.companions:
                if lookup_tool_record(load_config(), companion) is not None:
                    continue
                found = companion_executable(dest, companion)
                if not found:
                    print(f"  {companion}: not found next to {args.name} or on PATH")
                    continue
                import_tool(
                    name=companion,
                    tool_type=companion_tool(parent, companion).type,
                    env=args.env if Path(found).parent == Path(dest).parent else "",
                    exec_name=companion,
                    exec_path=found,
                )
                print(f"  recorded tools.{companion} -> {found}")
    except (ValueError, FileNotFoundError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1

    rec = lookup_tool_record(load_config(), args.name) or {}
    print(f"Imported tools.{args.name} = {rec}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
