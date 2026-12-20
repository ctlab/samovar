"""Build a reviewable prepare/exec script without changing the selected run."""
import argparse
import json
import re
import shlex
import sys
import tempfile
from pathlib import Path
from types import SimpleNamespace

import yaml

from samovar.exec_control import CHECKPOINT_STEPS, resolve_window, step_in_window


def parser():
    p = argparse.ArgumentParser(prog="samovar wizard", description=__doc__)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--web", type=Path, help="Write an offline HTML editor to a new file")
    mode.add_argument("--interactive", action="store_true", help="Prompt for a new plan")
    source = p.add_mutually_exclusive_group()
    source.add_argument("--reads", type=Path, help="Input FASTQ directory")
    source.add_argument("--manifest", type=Path, help="Existing reads manifest, schema 1")
    source.add_argument("--add-annotator", action="store_true", help="Extend an existing prepared run")
    p.add_argument("--run", type=Path, help="Pipeline output directory")
    p.add_argument("--save", type=Path, help="New plan directory, separate from the run")
    p.add_argument("--annotator", action="append", nargs=2, default=[], metavar=("NAME", "SPEC"),
                   help="Repeat with different names, e.g. kraken2-test 'kraken2 toy'")
    p.add_argument("--cores", type=int, help="Optional prepare core limit")
    p.add_argument("--through", choices=CHECKPOINT_STEPS, help="Last checkpoint of a new plan")
    p.add_argument("--link", action="append", default=[], metavar="POOL=SAMPLE,SAMPLE",
                   help="Group all manifest samples for pooled annotation")
    p.add_argument("--hybrid", action="append", nargs=3, default=[], metavar=("SAMPLE", "LIBRARY", "ROLE"),
                   help="Declare a manifest library role, e.g. S1 short illumina")
    return p


def prompt():
    args = ["--run", input("Run directory: "), "--save", input("New plan directory: ")]
    source = input("Input (reads / manifest / add): ").strip()
    if source == "add":
        args.append("--add-annotator")
    elif source in {"reads", "manifest"}:
        args += ["--" + source, input("Input path: ")]
        if source == "manifest":
            while group := input("Pool=s1,s2 (empty to finish): ").strip():
                args += ["--link", group]
            while role := input("Hybrid sample library role (empty to finish): ").strip():
                args += ["--hybrid", *shlex.split(role)]
    else:
        raise ValueError("Choose reads, manifest or add")
    while name := input("Annotator name (empty to finish): ").strip():
        args += ["--annotator", name, input("Tool and database: ")]
    if source != "add":
        print(" -> ".join(CHECKPOINT_STEPS))
        args += ["--through", input("Through checkpoint: ").strip()]
    return parser().parse_args(args)


def inputs(args):
    from samovar.config import load_reads_manifest, write_reads_manifest
    from samovar.seqio import configure_pool_groups, validate_annotation_routing

    rows = load_reads_manifest(str(args.manifest.expanduser()))
    if not rows:
        raise ValueError("Empty reads manifest")
    roles = set()
    for sample, library, role in args.hybrid:
        selected = [r for r in rows if (r["sample_id"], r["library_id"]) == (sample, library)]
        if not selected or (sample, library) in roles or not role.strip():
            raise ValueError(f"Unknown, empty or repeated hybrid assignment: {sample}/{library}")
        roles.add((sample, library))
        for row in selected:
            row["hybrid"] = role
    cfg = {"reads_manifest": "reads.tsv"}
    with tempfile.TemporaryDirectory() as tmp:
        path = write_reads_manifest(str(Path(tmp) / "reads.tsv"), rows)
        rows = load_reads_manifest(path)
        if args.link:
            groups = {}
            for binding in args.link:
                name, _, members = binding.partition("=")
                if not name or not members or name in groups:
                    raise ValueError(f"Invalid or duplicate link: {binding}")
                groups[name] = members.split(",")
            configure_pool_groups(SimpleNamespace(reads_rows=rows, output_dir=tmp), groups)
            cfg.update(pool_groups=groups, routing={"initial": {"annotator": {"pool": "pool"}}})
            validate_annotation_routing(cfg["routing"])
    return rows, cfg


def build(args):
    if not args.run or not args.save or not args.annotator:
        raise ValueError("Specify --run, --save and at least one --annotator")
    run = args.run.expanduser().resolve()
    folder = args.save.expanduser().absolute()
    if folder.exists() or folder.is_symlink() or run == folder.resolve() or run in folder.resolve().parents:
        raise ValueError("Choose a new plan directory outside the run")
    if (args.link or args.hybrid) and not args.manifest:
        raise ValueError("--link and --hybrid require a manifest")
    argv = ["samovar", "prepare", "--output_dir", str(run)]
    if args.cores is not None:
        if args.cores < 1:
            raise ValueError("--cores must be positive")
        argv.extend(["--cores", str(args.cores)])
    cfg = None
    if args.add_annotator:
        if args.through or args.cores is not None:
            raise ValueError("Extend a prepared run without changing its endpoint or cores")
        argv.append("--add-annotator")
    elif args.manifest:
        rows, cfg = inputs(args)
        argv.extend(["--input_config", str(folder / "inputs.yaml")])
    elif args.reads and args.reads.expanduser().is_dir():
        argv.extend(["--input_dir", str(args.reads.expanduser().resolve())])
    else:
        raise ValueError("Choose an existing --reads directory, --manifest or --add-annotator")
    names = set()
    for name, spec in args.annotator:
        if not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_-]*-test|dummy", name) or name in names:
            raise ValueError(f"Use a unique NAME-test or dummy: {name}")
        if not spec.strip() or spec.startswith("-") or any(c in spec for c in "\n\r\0"):
            raise ValueError(f"Invalid tool specification for {name}")
        names.add(name)
        argv.extend(["--" + name, spec])
    if args.add_annotator:
        from samovar.add_annotator import merge_add_annotator_namespace
        flags = {("dummy" if key == "dummy" else "cmd_" + key): [[spec]] for key, spec in args.annotator}
        merge_add_annotator_namespace(SimpleNamespace(output_dir=str(run), **flags))
    else:
        if not args.through:
            raise ValueError("Select the last checkpoint with --through")
        start, end = resolve_window(CHECKPOINT_STEPS[0], args.through)
        if not step_in_window("annotate_initial", start, end):
            raise ValueError("Include at least annotate_initial")
        argv.extend(["--startpoint", start, "--endpoint", end])
    script = "#!/bin/sh\nset -eu\n" + shlex.join(argv) + "\n"
    script += shlex.join(["samovar", "exec", "--output_dir", str(run)]) + "\n"
    folder.mkdir()
    if cfg:
        from samovar.config import write_reads_manifest
        write_reads_manifest(str(folder / "reads.tsv"), rows)
        (folder / "inputs.yaml").write_text(yaml.safe_dump(cfg), encoding="utf-8")
    (folder / "run.sh").write_text(script, encoding="utf-8")
    return script


def main(argv=None):
    args = parser().parse_args(argv)
    try:
        if args.web or args.interactive:
            if any((args.run, args.save, args.reads, args.manifest, args.add_annotator, args.through,
                    args.annotator, args.hybrid, args.link, args.cores is not None)):
                raise ValueError("Run --web or --interactive separately from scripted options")
        if args.web:
            page = Path(__file__).with_name("wizard.html").read_text(encoding="utf-8")
            with args.web.open("x", encoding="utf-8") as out:
                out.write(page.replace("@STEPS@", json.dumps(CHECKPOINT_STEPS)))
            return 0
        if args.interactive:
            args = prompt()
        print(build(args), end="")
        return 0
    except (ValueError, OSError, EOFError) as exc:
        print(f"wizard: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
