import os
import shlex
import yaml
import argparse
from typing import Any, Dict, List, Optional, Sequence
from dataclasses import dataclass
from pathlib import Path
import sys

from samovar.genome_fetcher import argparse_max_genome_mb
from samovar.paths import add_output_dir_argument
from samovar.regenerate import argparse_max_genomes, parse_max_genomes


def parse_genome_tokens(values: Optional[Sequence[Any]]) -> List[str]:
    tokens: List[str] = []
    for raw in values or []:
        if raw in (None, False, ""):
            continue
        if isinstance(raw, (list, tuple)):
            tokens.extend(parse_genome_tokens(list(raw)))
            continue
        for piece in str(raw).replace(",", " ").split():
            if piece.strip():
                tokens.append(piece.strip())
    return tokens


def list_generate_genome_paths(genome_dir: str) -> List[Path]:
    """FASTAs under ``genome_dir/processed`` then ``genome_dir`` (stable sort)."""
    from samovar.seqio import is_fasta_name

    root = Path(genome_dir).expanduser() if genome_dir else Path()
    found: List[Path] = []
    seen = set()
    if not root.is_dir():
        return found
    for folder in (root / "processed", root):
        if not folder.is_dir():
            continue
        for path in sorted(folder.iterdir()):
            if not path.is_file():
                continue
            if not is_fasta_name(path.name, protein=False, nucleotide=True):
                continue
            try:
                key = str(path.resolve())
            except OSError:
                key = str(path)
            if key in seen:
                continue
            seen.add(key)
            found.append(path)
    return found


def resolve_locked_genome_paths(genome_dir: str, tokens: Sequence[str]) -> List[Path]:
    from samovar.seqio import taxid_from_fasta_name

    listed = list_generate_genome_paths(genome_dir)
    by_name = {p.name: p for p in listed}
    by_stem: Dict[str, Path] = {}
    for path in listed:
        taxid = taxid_from_fasta_name(path) or path.stem.split(".")[0]
        by_stem.setdefault(str(taxid), path)
        by_stem.setdefault(path.stem, path)
    out: List[Path] = []
    seen = set()
    for tok in tokens:
        path = Path(tok).expanduser()
        hit: Optional[Path] = None
        if path.is_file():
            hit = path
        elif tok in by_name:
            hit = by_name[tok]
        elif tok in by_stem:
            hit = by_stem[tok]
        if hit is None:
            continue
        try:
            key = str(hit.resolve())
        except OSError:
            key = str(hit)
        if key in seen:
            continue
        seen.add(key)
        out.append(hit)
    return out


def select_generate_genome_paths(
    genome_dir: str,
    max_genomes: Any = None,
    locked: Optional[Sequence[str]] = None,
) -> List[Path]:
    from samovar.regenerate import cap_sequence

    tokens = parse_genome_tokens(locked)
    if tokens:
        paths = resolve_locked_genome_paths(genome_dir, tokens)
        if paths:
            return paths
    return cap_sequence(list_generate_genome_paths(genome_dir), max_genomes)


def genome_lock_records(
    paths: Sequence[Any],
    host_genome: str = "",
) -> List[Dict[str, Any]]:
    from samovar.seqio import taxid_from_fasta_name

    host_key = ""
    if host_genome:
        try:
            host_key = str(Path(host_genome).expanduser().resolve())
        except OSError:
            host_key = str(Path(host_genome).expanduser())
    records: List[Dict[str, Any]] = []
    seen = set()
    for raw in paths:
        path = Path(raw)
        try:
            key = str(path.resolve()) if path.exists() else str(path)
        except OSError:
            key = str(path)
        if key in seen:
            continue
        seen.add(key)
        taxid = taxid_from_fasta_name(path) or path.stem.split(".")[0]
        records.append(
            {
                "taxid": str(taxid),
                "file": path.name,
                "path": key,
                "host": bool(host_key and key == host_key),
            }
        )
    if host_genome:
        host_path = Path(host_genome).expanduser()
        if host_path.is_file() and not any(rec.get("host") for rec in records):
            taxid = taxid_from_fasta_name(host_path) or host_path.stem.split(".")[0]
            records.append(
                {
                    "taxid": str(taxid),
                    "file": host_path.name,
                    "path": host_key or str(host_path),
                    "host": True,
                }
            )
    return records


def _genomes_from_generate_yaml(config_path: Optional[str]) -> Dict[str, Any]:
    if not config_path:
        return {}
    path = Path(config_path)
    if not path.is_file():
        return {}
    try:
        data = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    except Exception:
        return {}
    if not isinstance(data, dict):
        return {}
    files = data.get("genomes") or []
    used = genome_lock_records(files, str(data.get("host_genome") or ""))
    payload: Dict[str, Any] = {"used": used}
    if "max_genomes" in data:
        payload["max_genomes"] = data.get("max_genomes")
    return payload


def _finish_generate(args, result):
    identity = getattr(args, "_generation_identity", None)
    if identity and not getattr(args, "_repeat_count", None):
        _retain_generation_script(getattr(args, "output_dir", "") or "", identity["name"])
        from samovar.config import commit_generation

        commit_generation(
            getattr(args, "output_dir", "") or "",
            identity,
            str((result or {}).get("config") or (result or {}).get("yaml") or ""),
        )
    repeat = getattr(args, "_repeat_count", None)
    if repeat:
        from samovar.repeats import generated_identity, publish_package

        publish_package(
            Path(args.output_dir),
            count=int(repeat),
            base_seed=int(42 if getattr(args, "seed", None) is None else args.seed),
            kind="generated",
            identity=generated_identity(args),
            settings={"simulator": str(getattr(args, "simulator", None) or "iss")},
            allow_template=True,
        )
        from samovar.repeats import materialize_repeat_generations

        materialize_repeat_generations(args)
    try:
        from samovar.repro import _argv_from_args, _ns_to_dict, record_stage

        extra = {}
        try:
            from samovar.config import write_generated_reads_manifest

            written = write_generated_reads_manifest(getattr(args, "output_dir", "") or "", args)
            if written:
                extra["reads_manifest"] = written
        except Exception as exc:
            print(f"Warning: could not write reads manifest: {exc}", file=sys.stderr)
        locked = _genomes_from_generate_yaml((result or {}).get("config"))
        if locked.get("used"):
            extra["genomes"] = locked
        parsed = _ns_to_dict(args)
        argv = sys.argv[1:]
        generate_flags = ("--genome_dir", "--genome-dir", "--accessions", "--output_dir")
        if parsed and not any(
            str(tok).split("=", 1)[0] in generate_flags for tok in argv
        ):
            argv = _argv_from_args("generate", parsed)
        record_stage(
            "generate",
            getattr(args, "output_dir", None),
            args=args,
            argv=argv,
            extra=extra or None,
        )
    except Exception as exc:
        print(f"Warning: could not write Hydra snapshot: {exc}", file=sys.stderr)
    return result


def _materialize_generate_accessions(args):
    from samovar.genome_fetcher import default_entrez_email, materialize_accessions
    from samovar.genome_index import run_processed_dir
    from samovar.paths import processed_genomes_dir

    accessions = list(getattr(args, "accessions", None) or [])
    if not accessions:
        return
    raw_mode = getattr(args, "reindex", 1)
    reindex_mode = 1 if raw_mode is None else int(raw_mode)
    keep_raw = bool(int(getattr(args, "raw_genomes", 0) or 0))
    paths = materialize_accessions(
        accessions,
        output_dir=args.output_dir,
        email=default_entrez_email(),
        reindex_mode=reindex_mode,
        keep_raw=keep_raw,
        max_genome_mb=getattr(args, "max_genome_mb", None),
        genome_skip_list=getattr(args, "genome_skip_list", None),
    )
    if not paths:
        raise SystemExit("generate: no genomes materialized from --accessions")
    locked = parse_genome_tokens(getattr(args, "genomes", None))
    args.genomes = list(dict.fromkeys([*locked, *paths]))
    args.genome_dir = str(
        processed_genomes_dir()
        if reindex_mode == 1
        else run_processed_dir(args.output_dir)
    )


@dataclass
class ISSTestConfig:
    genome_dir: str
    output_dir: str
    host_genome: str
    n_samples: int = 10
    total_reads: int = 2000
    host_fraction: str = "RANDOM"
    seed: int = 42
    model: str = "hiseq"
    cores: int = 1
    extra_flags: str = ""
    reads_generator: str = "iss"
    metagenome_generator: str = ""
    abundance_table: str = ""
    table_reads_generator: str = ""
    max_genome_mb: float = 100.0
    genome_skip_list: str = ""
    max_genomes: float = 100.0
    locked_genomes: Optional[List[str]] = None
    reads_dir: str = ""
    config_name: str = ""
    generation: str = ""

    @classmethod
    def from_args(cls, args: argparse.Namespace) -> 'ISSTestConfig':
        from samovar.paths import absolute_path

        abundance = getattr(args, "abundance_table", None) or ""
        if abundance:
            abundance = absolute_path(abundance)
        n_samples = args.n_samples
        if abundance:
            from samovar.abundance import generation_sample_names
            n_samples = len(generation_sample_names(abundance, n_samples))
        extra = getattr(args, "extra_flags", None) or ""
        from samovar.genome_fetcher import parse_genome_skip_list, parse_max_genome_mb

        skip = getattr(args, "genome_skip_list", None)
        skip_text = ""
        if skip is not None:
            skip_text = ",".join(sorted(parse_genome_skip_list(skip, default_from_env=False)))
        max_mb = parse_max_genome_mb(
            getattr(args, "max_genome_mb", None),
            default_from_env=getattr(args, "max_genome_mb", None) is None,
        )
        max_g = parse_max_genomes(
            getattr(args, "max_genomes", None),
            default_from_env=getattr(args, "max_genomes", None) is None,
        )
        return cls(
            genome_dir=absolute_path(args.genome_dir) if args.genome_dir else "",
            output_dir=absolute_path(args.output_dir),
            host_genome=absolute_path(args.host_genome) if args.host_genome else "",
            n_samples=n_samples if n_samples is not None else 10,
            total_reads=args.total_reads if args.total_reads is not None else 2000,
            host_fraction=args.host_fraction if args.host_fraction is not None else "RANDOM",
            seed=args.seed if args.seed is not None else 42,
            model=args.model if args.model is not None else "hiseq",
            cores=args.cores if getattr(args, 'cores', None) is not None else 1,
            extra_flags=str(extra),
            reads_generator=str(getattr(args, "reads_generator", None) or "iss"),
            metagenome_generator=str(getattr(args, "metagenome_generator", None) or ""),
            abundance_table=str(abundance or ""),
            table_reads_generator=str(getattr(args, "table_reads_generator", None) or ""),
            max_genome_mb=max_mb,
            genome_skip_list=skip_text,
            max_genomes=max_g,
            locked_genomes=parse_genome_tokens(getattr(args, "genomes", None)),
            reads_dir=(
                str(Path(absolute_path(args.output_dir)) / "generations" / name)
                if (name := str(getattr(args, "generation", None) or "").strip()) not in {"", "default"}
                else ""
            ),
            config_name=f"{name}.yaml" if name not in {"", "default"} else "",
            generation=name or "default",
        )

    def generate_config(self, base_dir: str) -> str:
        """Generate ISS test config file and return its path"""
        from samovar.paths import absolute_path

        base_path = Path(absolute_path(base_dir))
        configs_dir = base_path / '.generate' / 'configs'
        configs_dir.mkdir(parents=True, exist_ok=True)
        
        config_path = configs_dir / (self.config_name or "iss_config.yaml")
        
        config = {
            'genome_dir': self.genome_dir,
            'output_dir': self.reads_dir or str(base_path / 'initial'),
            'generation': self.generation or "default",
            'host_genome': self.host_genome,
            'n_samples': self.n_samples,
            'total_reads': self.total_reads,
            'host_fraction': self.host_fraction,
            'seed': self.seed,
            'model': self.model,
            'cores': self.cores,
            'genomes': [
                str(path)
                for path in select_generate_genome_paths(
                    self.genome_dir,
                    self.max_genomes,
                    self.locked_genomes,
                )
            ],
            'reads_generator': self.reads_generator,
        }
        if self.metagenome_generator:
            config['metagenome_generator'] = self.metagenome_generator
        if self.extra_flags:
            config['extra_flags'] = self.extra_flags
            config['reads_generator_flags'] = self.extra_flags
            if self.metagenome_generator:
                config['metagenome_generator_flags'] = self.extra_flags
        if self.abundance_table:
            from samovar.abundance import generation_sample_names
            config['sample_names'] = generation_sample_names(self.abundance_table, self.n_samples)
            config['abundance_table'] = self.abundance_table
        if self.table_reads_generator:
            config['table_reads_generator'] = self.table_reads_generator
        config['max_genome_mb'] = float(self.max_genome_mb)
        config['max_genomes'] = float(self.max_genomes)
        if self.genome_skip_list:
            config['genome_skip_list'] = self.genome_skip_list
        
        with open(config_path, 'w') as f:
            yaml.dump(config, f)
        
        return str(config_path)

    def generate_pipeline(self, base_dir: str) -> str:
        """Generate the ISS test pipeline script and return its path"""
        from samovar.paths import absolute_path, repo_root
        from samovar.paths import shell_outdir_override_snippet

        base_dir = absolute_path(base_dir)
        base_path = Path(base_dir)
        generate_dir = base_path / '.generate'
        generate_dir.mkdir(parents=True, exist_ok=True)
        
        pipeline_path = generate_dir / 'generate.sh'
        
        # Get config path
        config_path = self.generate_config(base_dir)
        
        # Generate pipeline script
        root = repo_root()
        snakefile = root / "workflow" / "iss_test" / "Snakefile"
        from samovar.paths import shell_source_install_env_snippet

        from samovar.paths import shell_runtime_snippet

        env_snippet = shell_source_install_env_snippet()
        runtime_snippet = shell_runtime_snippet()
        pipeline_content = f"""# Setup
set -e
export SAMOVAR_ROOT="{root}"
{env_snippet}{runtime_snippet}export PYTHONPATH="{root / 'src'}${{PYTHONPATH:+:$PYTHONPATH}}"

out_dir="{base_dir}"
{shell_outdir_override_snippet()}
mkdir -p "$out_dir"

# Generate reads with InSilicoSeq
{"" if not self.table_reads_generator else f'''"$PYTHON_PATH" -c "from samovar.reads_generators import apply_table_regenerator; apply_table_regenerator({config_path!r})"
'''}MEM_MB="${{SAMOVAR_MEM_MB:-$("$PYTHON_PATH" -c 'from samovar.memory import memory_limit_mb; print(memory_limit_mb())')}}"
export SAMOVAR_MEM_MB="$MEM_MB"
"$SNAKEMAKE" -s {shlex.quote(str(snakefile))} \\
    --configfile {shlex.quote(config_path)} \\
    --directory "$out_dir" \\
    --cores {self.cores} \\
    --resources mem_mb=$MEM_MB
"$PYTHON_PATH" -c "import sys; from samovar.config import write_generated_reads_manifest; write_generated_reads_manifest(sys.argv[1], type('A', (), {{'reads_generator': {self.reads_generator!r}, 'simulator': {getattr(self, 'simulator', 'iss')!r}, 'seed': {self.seed!r}, 'model': {self.model!r}, 'generation': {(self.generation or 'default')!r}}})())" "$out_dir"
"""
        
        with open(pipeline_path, 'w') as f:
            f.write(pipeline_content)
        
        return str(pipeline_path)

def parse_args(argv: Optional[list] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description='SamovaR ISS Test Configuration')
    
    # Required arguments
    parser.add_argument('--genome_dir', '-g', required=False, default=None,
                       help='Directory containing reference genomes')
    add_output_dir_argument(
        parser,
        required=True,
        help='Output directory for generated files',
    )
    parser.add_argument('--host_genome', required=False, default="",
                       help='Path to host genome file')
    parser.add_argument(
        '--accessions',
        nargs='+',
        default=None,
        help='NCBI assembly accessions (GCF_*/GCA_*) to download for this generate',
    )
    parser.add_argument(
        '--reindex',
        type=int,
        default=1,
        choices=(0, 1, 2),
        help='0: download to $out/.genomes (no index); 1 (default): samovar_database + index; '
             'use selected shared paths without a run copy; 2: $out/.genomes + index',
    )
    parser.add_argument(
        '--raw-genomes', '--raw_genomes',
        type=int,
        default=0,
        choices=(0, 1),
        help='Keep raw NCBI FASTA after parsing (default 0: delete raw)',
    )
    
    # Optional arguments with defaults
    parser.add_argument('--n_samples', type=int, default=None,
                       help='Number of samples (ISS --abundance: column count by default; otherwise 10)')
    parser.add_argument('--total_reads', type=int, default=2000,
                       help=(
                           'Sequencing records per sample: paired fragments for '
                           'ISS/Illumina/wgsim, single reads for ONT'
                       ))
    parser.add_argument('--host_fraction', default="RANDOM",
                       help='Fraction of host reads')
    parser.add_argument('--seed', type=int, default=42,
                       help='Random seed for reproducibility')
    parser.add_argument(
        '--generation',
        default=None,
        help=(
            'Name of this library. Omit it for the single initial/ generation. '
            'The same name and the same effective configuration resumes; '
            'a different configuration under that name is an error. '
            'A new name adds a library without replacing earlier FASTQ.'
        ),
    )
    parser.add_argument(
        '--repeat',
        default=None,
        help=(
            'Positive integer. Omit it for one output directory. '
            '1 or more writes a package: .log/repeats.json and out_0001… '
            'This does not run the repeats; it records them.'
        ),
    )
    parser.add_argument('--model', default="hiseq",
                       help='Sequencing model to use')
    parser.add_argument(
        '--autoimport', type=int, choices=(0, 1), default=None,
        help='Omit to ask about importing or installing required tools; '
             '1: autoimport available tools, ask about the rest; 0: import nothing',
    )
    parser.add_argument('--cores', '-t', type=int, default=1,
                       help='Number of cores for snakemake')
    parser.add_argument(
        '--threads',
        type=int,
        default=None,
        help='Alias of --cores; mapped to the generator via flags-translate (--cpus for ISS)',
    )
    parser.add_argument(
        '--simulator',
        default='iss',
        choices=['iss', 'camisim'],
        help='Read/community generator: InSilicoSeq (default) or optional CAMISIM',
    )
    parser.add_argument(
        '--table-reads-generator',
        '--table_reads_generator',
        '--regeneration-mode',
        '--regeneration_mode',
        dest='table_reads_generator',
        default=None,
        help=(
            'With -i/--abundance, regenerate that table first: '
            'direct|concat_weighted|bootstrap|vae|glm|samovar, or a name from '
            '`samovar tools import --type table`'
        ),
    )
    parser.add_argument(
        '--reads_generator',
        '--reads-generator',
        dest='reads_generator',
        default=None,
        help=(
            'iss|art|wgsim|nanosim|hybrid|camisim, or a name imported with '
            '`samovar tools import --type reads`'
        ),
    )
    parser.add_argument(
        '--metagenome_generator',
        '--metagenome-generator',
        dest='metagenome_generator',
        default=None,
        help=(
            'Combined community+reads tool: camisim|hybrid|nanosim, or a name '
            'imported with `samovar tools import --type meta`'
        ),
    )
    parser.add_argument(
        '-i',
        '--abundance',
        dest='abundance_table',
        default=None,
        help='Optional abundance CSV (taxid, N_<sample>…) instead of a uniform community',
    )
    parser.add_argument(
        '--flags',
        nargs=2,
        action='append',
        metavar=('TOOL', 'FLAGS'),
        dest='tool_flags',
        default=None,
        help='Extra flags for a generator, e.g. --flags iss "--gc_bias" or --flags metagenome_generator "--model hiseq"',
    )
    parser.add_argument(
        '--camisim-mode',
        default=None,
        help='CAMISIM mode: table (abundance then ISS), illumina, ont, wgsim, hybrid',
    )
    parser.add_argument(
        '--camisim-config',
        default=None,
        help='Existing CAMISIM YAML to overlay (still overwritten by CLI critical values)',
    )
    parser.add_argument(
        '--size-gbp',
        type=float,
        default=None,
        help='CAMISIM sample size in Gbp (default: derived from --total_reads)',
    )
    parser.add_argument(
        '--max-genomes', '--max_genomes', '--top',
        dest='max_genomes',
        type=argparse_max_genomes,
        default=None,
        help='Keep this many genomes from genome_dir (default: 100). The chosen files are written to Hydra.',
    )
    parser.add_argument(
        '--genomes',
        action='append',
        default=None,
        help='Lock this run to these FASTA paths/taxids (repeatable or comma-separated). Overrides --top scan order.',
    )
    parser.add_argument(
        '--max-genome-mb',
        dest='max_genome_mb',
        type=argparse_max_genome_mb,
        default=None,
        help='Skip new NCBI downloads larger than this many MB (default: 100). Cached genomes are kept.',
    )
    parser.add_argument(
        '--genome-skip-list',
        dest='genome_skip_list',
        default=None,
        help='Comma-separated taxids/accessions not to download (already-cached copies are still used)',
    )
    from samovar.tool_spec import apply_translated_flags, parse_known_with_custom

    args, leftover = parse_known_with_custom(parser, argv)
    if leftover:
        parser.error("unrecognized arguments: " + " ".join(leftover))
    if getattr(args, "threads", None):
        args.cores = int(args.threads)
    custom = dict(getattr(args, "custom_cli_flags", None) or {})
    if custom.get("--threads"):
        try:
            args.cores = int(custom["--threads"])
        except (TypeError, ValueError):
            pass
    gen = str(getattr(args, "reads_generator", None) or args.simulator or "iss")
    canon = {"--threads": args.cores, "--cores": args.cores, **custom}
    if str(gen).lower() in {"iss", "insilicoseq"}:
        canon.pop("--threads", None)
        canon.pop("--cores", None)
    extra = apply_translated_flags(
        str(getattr(args, "extra_flags", None) or ""),
        name=gen,
        canonical=canon,
    )
    args.extra_flags = extra
    return args

def _resume_if_complete(args):
    """Admit this name before download. A finished match does not rewrite the script."""
    if getattr(args, "_repeat_count", None):
        return None
    from samovar.config import (
        admit_generation,
        effective_generation,
        generation_complete,
        generation_record,
    )

    identity = effective_generation(args)
    admit_generation(args.output_dir, identity)
    if generation_complete(args.output_dir, identity["name"]):
        record = generation_record(Path(args.output_dir), identity["name"]) or {}
        args._generation_identity = None
        return _finish_generate(
            args,
            {
                "config": record.get("config") or "",
                "pipeline": str(Path(args.output_dir) / ".generate" / "generate.sh"),
            },
        )
    args._generation_identity = identity
    return None


def _retain_generation_script(output_dir: str, name: str) -> None:
    """Keep each generation's script. A second name becomes a dispatcher."""
    root = Path(output_dir)
    script = root / ".generate" / "generate.sh"
    if not script.is_file():
        return
    folder = root / ".generate" / "generations"
    folder.mkdir(parents=True, exist_ok=True)
    saved = folder / f"{name}.sh"
    text = script.read_text(encoding="utf-8")
    saved.write_text(text, encoding="utf-8")
    saved.chmod(0o755)
    children = sorted(folder.glob("*.sh"))
    if len(children) < 2:
        return
    from samovar.paths import repo_root, shell_outdir_override_snippet

    calls = []
    for child in children:
        calls.append(
            "if [ \"${SAMOVAR_REDO:-0}\" = \"0\" ] && "
            "\"$PYTHON_PATH\" -c 'from samovar.config import generation_complete; import sys; "
            "raise SystemExit(0 if generation_complete(sys.argv[1], sys.argv[2]) else 1)' "
            f"\"$out_dir\" {shlex.quote(child.stem)}; then\n"
            f"  echo \"generation {child.stem} is complete\"\n"
            "else\n"
            f"  bash {shlex.quote(str(child))} --directory \"$out_dir\"\n"
            "fi"
        )
    script.write_text(
        "\n".join(
            [
                "# Setup",
                "set -e",
                f'export SAMOVAR_ROOT="{repo_root()}"',
                'PYTHON_PATH="${PYTHON_PATH:-python3}"',
                f'out_dir="{root.resolve()}"',
                shell_outdir_override_snippet().rstrip("\n"),
                *calls,
                "",
            ]
        ),
        encoding="utf-8",
    )
    script.chmod(0o755)


def _place_named_reads(args, result) -> None:
    identity = getattr(args, "_generation_identity", None)
    if not identity or identity["name"] == "default":
        return
    config = (result or {}).get("config") or (result or {}).get("yaml")
    if not config:
        return
    path = Path(config)
    if not path.is_file():
        return
    data = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    reads = Path(args.output_dir).resolve() / "generations" / identity["name"]
    named = path.with_name(f"{identity['name']}.yaml")
    data["output_dir"] = str(reads)
    data["generation"] = identity["name"]
    named.write_text(yaml.safe_dump(data), encoding="utf-8")
    script = Path(args.output_dir) / ".generate" / "generate.sh"
    if script.is_file() and str(path) != str(named):
        script.write_text(
            script.read_text(encoding="utf-8").replace(str(path), str(named)),
            encoding="utf-8",
        )
    result["config"] = str(named)


def _resolve_generate_seed(args, merged):
    """Resolve generator flags before identity/resume; repeat children retain derived seeds."""
    from samovar.repeats import guard_generate

    args.extra_flags = merged.get("extra_flags") or ""
    if getattr(args, "_writing_repeat_child", False):
        if merged.get("seed") is not None:
            args.extra_flags += f" --seed {args.seed}"
    elif merged.get("seed") is not None:
        args.seed = merged["seed"]
    try:
        args._repeat_count = guard_generate(args)
    except ValueError as exc:
        raise SystemExit(f"Error: {exc}") from exc


def setup_iss_test(args: Optional[argparse.Namespace] = None) -> Dict[str, str]:
    """Main function to set up the ISS or CAMISIM generate configuration"""
    if args is None:
        args = parse_args()
    from samovar.main_config import merge_flag_strings
    from samovar.metagenome_generators import (
        attach_metagenome_flags,
        flags_apply_to_metagenome_generator,
        require_known_metagenome_generator,
        resolve_metagenome_generator,
    )
    from samovar.reads_generators import (
        attach_reads_flags,
        camisim_mode_for_reads_generator,
        flags_apply_to_reads_generator,
        require_known_reads_generator,
        resolve_reads_generator,
        write_custom_generate_script,
    )

    from samovar.prepare_import import offer_prepare_imports

    meta_raw = getattr(args, "metagenome_generator", None)
    if meta_raw:
        mkind, mcanon = resolve_metagenome_generator(meta_raw)
        args.metagenome_generator = mcanon
        offer_prepare_imports(args)
        if mkind == "custom":
            require_known_metagenome_generator(mcanon)
        flag_parts = [getattr(args, "extra_flags", None)]
        for item in getattr(args, "tool_flags", None) or []:
            if not item or len(item) < 2:
                continue
            target, flags = item[0], item[1]
            if flags_apply_to_metagenome_generator(target, mcanon):
                flag_parts.append(flags)
        merged = attach_metagenome_flags(
            mcanon, {"extra_flags": merge_flag_strings(*flag_parts)}
        )
        _resolve_generate_seed(args, merged)
        resumed = _checked_resume(args)
        if resumed:
            return resumed
        _materialize_generate_accessions(args)
        if not getattr(args, "genome_dir", None):
            raise SystemExit("generate: --genome_dir or --accessions is required")
        mapped_mode = camisim_mode_for_reads_generator(mcanon, getattr(args, "camisim_mode", None))
        if mkind == "builtin" and mapped_mode is not None:
            from samovar.camisim import setup_camisim_generate

            args.camisim_mode = mapped_mode
            result = setup_camisim_generate(args)
            yaml_path = result.get("config") or result.get("yaml")
            if yaml_path:
                from pathlib import Path
                import yaml

                data = yaml.safe_load(Path(yaml_path).read_text(encoding="utf-8")) or {}
                if args.extra_flags:
                    data["extra_flags"] = args.extra_flags
                    data["metagenome_generator_flags"] = args.extra_flags
                data["metagenome_generator"] = mcanon
                Path(yaml_path).write_text(yaml.dump(data), encoding="utf-8")
            _place_named_reads(args, result)
            return _finish_generate(args, result)
        config = ISSTestConfig.from_args(args)
        config_path = config.generate_config(config.output_dir)
        pipeline_path = write_custom_generate_script(
            config.output_dir, config_path, cores=config.cores
        )
        result = {"config": config_path, "pipeline": pipeline_path}
        _place_named_reads(args, result)
        return _finish_generate(args, result)

    raw_name = getattr(args, "reads_generator", None)
    simulator = str(getattr(args, "simulator", None) or "iss").strip().lower()
    camisim_mode = getattr(args, "camisim_mode", None)
    if not raw_name:
        if camisim_mode and simulator == "iss":
            simulator = "camisim"
        if simulator == "camisim":
            mode = str(camisim_mode or "table").strip().lower()
            if mode in {"", "table", "community", "abundance", "design"}:
                raw_name = "camisim"
            elif mode in {"hybrid", "mix", "multi"}:
                raw_name = "hybrid"
            else:
                raw_name = mode
        else:
            raw_name = "iss"
    kind, canon = resolve_reads_generator(raw_name)
    args.reads_generator = canon
    offer_prepare_imports(args)
    if kind == "custom":
        require_known_reads_generator(canon)

    table_mode = str(getattr(args, "table_reads_generator", None) or "").strip()
    if table_mode and not getattr(args, "abundance_table", None):
        raise SystemExit("generate: --table-reads-generator requires -i/--abundance")
    if table_mode:
        from samovar.table_regenerators import require_known_regeneration_mode

        args.table_reads_generator = require_known_regeneration_mode(table_mode)

    flag_parts = [getattr(args, "extra_flags", None)]
    for item in getattr(args, "tool_flags", None) or []:
        if not item or len(item) < 2:
            continue
        target, flags = item[0], item[1]
        if flags_apply_to_reads_generator(target, canon):
            flag_parts.append(flags)
    merged = attach_reads_flags(canon, {"extra_flags": merge_flag_strings(*flag_parts)})
    _resolve_generate_seed(args, merged)

    resumed = _checked_resume(args)
    if resumed:
        return resumed
    _materialize_generate_accessions(args)
    if not getattr(args, "genome_dir", None):
        raise SystemExit("generate: --genome_dir or --accessions is required")

    if getattr(args, "abundance_table", None) and canon != "iss":
        config = ISSTestConfig.from_args(args)
        config_path = config.generate_config(config.output_dir)
        pipeline_path = write_custom_generate_script(
            config.output_dir, config_path, cores=config.cores
        )
        result = {"config": config_path, "pipeline": pipeline_path}
        _place_named_reads(args, result)
        return _finish_generate(args, result)

    mapped_mode = camisim_mode_for_reads_generator(canon, camisim_mode)
    if mapped_mode is not None:
        from samovar.camisim import setup_camisim_generate

        args.camisim_mode = mapped_mode
        if getattr(args, "abundance_table", None):
            # CAMISIM generate still uses genome_dir; abundance is stored on the YAML.
            pass
        result = setup_camisim_generate(args)
        yaml_path = result.get("config") or result.get("yaml")
        if yaml_path and args.extra_flags:
            from pathlib import Path
            import yaml

            data = yaml.safe_load(Path(yaml_path).read_text(encoding="utf-8")) or {}
            data["extra_flags"] = args.extra_flags
            data["reads_generator_flags"] = args.extra_flags
            data["reads_generator"] = canon
            if getattr(args, "abundance_table", None):
                from samovar.paths import absolute_path

                data["abundance_table"] = absolute_path(args.abundance_table)
            Path(yaml_path).write_text(yaml.dump(data), encoding="utf-8")
        _place_named_reads(args, result)
        return _finish_generate(args, result)

    config = ISSTestConfig.from_args(args)
    config_path = config.generate_config(config.output_dir)
    if kind == "custom":
        pipeline_path = write_custom_generate_script(
            config.output_dir, config_path, cores=config.cores
        )
    else:
        pipeline_path = config.generate_pipeline(config.output_dir)

    result = {
        "config": config_path,
        "pipeline": pipeline_path,
    }
    _place_named_reads(args, result)
    return _finish_generate(args, result)


def _checked_resume(args):
    try:
        return _resume_if_complete(args)
    except ValueError as exc:
        raise SystemExit(f"Error: {exc}") from exc 