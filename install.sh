#!/bin/bash
# Conda-friendly installer for the Python SamovaR pipeline.
# Optional R package lives on the GitHub ``r-package`` branch (not in this tree).
#
# Usage:
#   ./install.sh                 Python pipeline only
#   ./install.sh full            core + every optional extra (reuse if already installed)
#   ./install.sh ask             core, then ask how to import Kraken2 and Kaiju.
#                                At the end, optionally run examples/smoketest
#                                and ask for a thread count (default 3/4 of the CPUs)
#   ./install.sh full ask        core, then ask about every supported program
#   ./install.sh full ask --no-check   same, without launching each imported program
#   ./skills_install.sh --ide auto    install portable SAMOVAR skills in this project
#   ./install.sh R-package       install samovaR from GitHub branch r-package
#   ./install.sh Kraken2        Kraken2 + build helpers in a separate conda env
#   ./install.sh Kaiju          Kaiju + build helpers in a separate conda env
#   ./install.sh OPAL            optional CAMI OPAL (https://github.com/CAMI-challenge/OPAL)
#   ./install.sh MultiQC         optional MultiQC HTML reports
#   ./install.sh CAMISIM         optional CAMISIM community/read simulator
#   ./install.sh NanoSim         optional NanoSim in a separate conda env (ONT / hybrid)
#   ./install.sh ART             optional ART Illumina simulator in a separate conda env
#   ./install.sh seqtk           optional seqtk (FASTQ subsample / rarefaction)
#   ./install.sh nextflow        optional Nextflow >=25.04.2,<26 (CAMISIM read modes)
#   ./install.sh MegaHIT         optional MegaHIT assembler (sidecar)
#   ./install.sh SPAdes          optional SPAdes / metaSPAdes assembler (sidecar; included in full)
#   ./install.sh metaFlye        optional Flye meta assembler (sidecar)
#   ./install.sh Metax          optional Metax profiler (sidecar; custom.sh -p metax)
#   ./install.sh mOTUs3         optional mOTUs3 sample-level profiler (reference DB separate)
#   ./install.sh KMCP           optional native per-read annotator and index builder
#   ./install.sh Bracken        optional Kraken2 + Bracken profiler and distribution builder
#   ./install.sh Phanta         optional Phanta native profiler (reference DB separate)
#   ./install.sh Sylph          optional sample-level profiler and sketch builder (sidecar)
#   ./install.sh Prodigal        optional Prodigal gene caller (sidecar)
#   ./install.sh minimap2        optional minimap2 + samtools (sidecar)
#   ./install.sh CoverM          optional CoverM MAG quantifier (sidecar)
#   ./install.sh DAS_Tool        optional DAS Tool (sidecar)
#   ./install.sh anvio           optional anvi'o binner (sidecar)
#   ./install.sh CheckM2         optional CheckM2 (sidecar)
#   ./install.sh GTDB-Tk         optional GTDB-Tk (sidecar; set GTDBTK_DATA_PATH)
#   ./install.sh SparseDOSSA2    SparseDOSSA2 (also included in ./install.sh full)
#   ./install.sh cuml            optional cuML (RandomForest --gpu, this env)
#   ./install.sh CAMISIM NanoSim ART   several optionals without reinstalling the core
#   ./install.sh --rebuild-citations 1 refresh cite/*.bib after install (default)
#   ./install.sh --rebuild-citations 0 skip doi.org / R citation() / CLI harvest
#
# Environment:
#   SAMOVAR_OFFLINE=1          pip --offline (air-gapped; optional SAMOVAR_WHEELHOUSE)
#   SAMOVAR_INSTALL_DEV=1      also install pytest/flake8 extras
#   SAMOVAR_INSTALL_FULL=1     same as ./install.sh full
#   SAMOVAR_INSTALL_ASK=1      same as ./install.sh ask
#   SAMOVAR_INSTALL_HARNESS=0  skip IDE skills (full detects IDE; ask prompts)
#   SAMOVAR_IDE=codex          override harness detection: codex / cursor / claude / generic
#   SAMOVAR_HARNESS_PROJECT=/path  target project (default: caller's working directory)
#   SAMOVAR_INSTALL_R=1        also install optional R package (same as ./install.sh R-package)
#   SAMOVAR_INSTALL_OPAL=1     also install optional CAMI OPAL (same as ./install.sh OPAL)
#   SAMOVAR_INSTALL_MULTIQC=1  also install optional MultiQC (same as ./install.sh MultiQC)
#   SAMOVAR_INSTALL_CAMISIM=1  also clone optional CAMISIM (same as ./install.sh CAMISIM)
#   SAMOVAR_INSTALL_PHANTA=1   also install Phanta source (included in full; database separate)
#   SAMOVAR_INSTALL_NANOSIM=1  also sidecar-conda NanoSim (same as ./install.sh NanoSim)
#   SAMOVAR_INSTALL_KRAKEN2=1  also install Kraken2 (included in full)
#   SAMOVAR_INSTALL_KAIJU=1    also install Kaiju (included in full)
#   SAMOVAR_INSTALL_ART=1      also sidecar-conda ART (same as ./install.sh ART)
#   SAMOVAR_INSTALL_SEQTK=1    also seqtk (same as ./install.sh seqtk)
#   SAMOVAR_INSTALL_SPARSEDOSSA2=1 also install SparseDOSSA2 (same as ./install.sh SparseDOSSA2)
#   SAMOVAR_INSTALL_SPADES=1   also sidecar-conda SPAdes (included in full; same as ./install.sh SPAdes)
#   SAMOVAR_INSTALL_MOTUS=1    also sidecar-conda mOTUs3 (included in full)
#   SAMOVAR_INSTALL_KMCP=1     also sidecar-conda KMCP (included in full)
#   SAMOVAR_INSTALL_BRACKEN=1  also sidecar-conda Bracken (included in full)
#   SAMOVAR_INSTALL_SYLPH=1    also sidecar-conda Sylph (included in full)
#   SAMOVAR_INSTALL_CUML=1     also install cuML (same as ./install.sh cuml)
#   SAMOVAR_CONDA              conda/mamba/micromamba executable for sidecar envs
#   SAMOVAR_R_REPO             default ctlab/samovar
#   SAMOVAR_R_BRANCH           default r-package
#   SAMOVAR_R_VERSION          declared samovaR release; default 1.0.1
#                              (1.0.0 is installed but breaks Kaiju generation)
#   SAMOVAR_UPDATE_SHELL=1     default: add bin/ to PATH this session and ~/.bashrc
#   SAMOVAR_UPDATE_SHELL=0     shared/read-only: skip PATH and ~/.bashrc edits
#   SAMOVAR_REBUILD_CITATIONS=0 same as --rebuild-citations 0
#   SAMOVAR_CONFIG=/path/to/config.json
#                              write main config to this file (dir holds env/)
#   SAMOVAR_CONFIG_DIR=/dir    write $dir/config.json instead of ~/.config/samovar
#   SAMOVAR_DATABASE=/path     genome library (default: next to the install config,
#                              <config dir>/genomes). full / update / --auto
#                              keep genomes.samovar_database already in config.
#   SAMOVAR_TAXDUMP=/path      NCBI taxdump dir (default: $SAMOVAR_DATABASE/taxdump)
#   NCBI_EMAIL / ENTREZ_EMAIL / SAMOVAR_EMAIL
#   CI=true                    non-interactive; NCBI_EMAIL defaults to test@samovar.com
#                              and shell/PATH edits are skipped
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
INSTALL_CALLER_DIR="$PWD"
export SAMOVAR_ROOT="${SAMOVAR_ROOT:-$ROOT}"
cd "$ROOT"

SAMOVAR_VERSION="$(
    grep -E '^version[[:space:]]*=' "$ROOT/pyproject.toml" 2>/dev/null \
        | head -n1 \
        | sed -E 's/^version[[:space:]]*=[[:space:]]*["'\'']([^"'\'']+)["'\''].*/\1/'
)"
SAMOVAR_VERSION="${SAMOVAR_VERSION:-unknown}"

echo ""
echo "Hello from SAMOVAR ${SAMOVAR_VERSION}"
echo "Warning: this tool may be unstable and is under active development."
echo ""
echo "Installing the Python pipeline..."
mkdir -p bin
if ! mkdir -p build 2>/dev/null; then
    echo "Warning: cannot write $ROOT/build (read-only checkout); config pointer may be skipped"
fi

# Main config location (default: $XDG_CONFIG_HOME/samovar/config.json).
XDG_CONFIG_HOME="${XDG_CONFIG_HOME:-$HOME/.config}"
if [ -n "${SAMOVAR_CONFIG:-}" ]; then
    # Absolute file path for config.json
    case "${SAMOVAR_CONFIG}" in
        /*) ;;
        ~*) SAMOVAR_CONFIG="${SAMOVAR_CONFIG/#\~/$HOME}" ;;
        *) SAMOVAR_CONFIG="$(pwd)/${SAMOVAR_CONFIG}" ;;
    esac
    USER_CFG_DIR="$(dirname "$SAMOVAR_CONFIG")"
elif [ -n "${SAMOVAR_CONFIG_DIR:-}" ]; then
    case "${SAMOVAR_CONFIG_DIR}" in
        /*) USER_CFG_DIR="${SAMOVAR_CONFIG_DIR}" ;;
        ~*) USER_CFG_DIR="${SAMOVAR_CONFIG_DIR/#\~/$HOME}" ;;
        *) USER_CFG_DIR="$(pwd)/${SAMOVAR_CONFIG_DIR}" ;;
    esac
    SAMOVAR_CONFIG="${USER_CFG_DIR}/config.json"
else
    USER_CFG_DIR="${XDG_CONFIG_HOME}/samovar"
    SAMOVAR_CONFIG="${USER_CFG_DIR}/config.json"
fi
export SAMOVAR_CONFIG
export USER_CFG_DIR
mkdir -p "$USER_CFG_DIR"

if [ -n "${CONDA_PREFIX:-}" ] && [ -x "${CONDA_PREFIX}/bin/python" ]; then
    PYTHON_PATH="${PYTHON_PATH:-${CONDA_PREFIX}/bin/python}"
elif command -v python3 >/dev/null 2>&1; then
    PYTHON_PATH="${PYTHON_PATH:-python3}"
else
    PYTHON_PATH="${PYTHON_PATH:-python}"
fi

if ! command -v "$PYTHON_PATH" >/dev/null 2>&1; then
    echo "Python 3 is not installed. Create a conda env first, e.g.:"
    echo "  conda env create -f environment.yml && conda activate samovar"
    exit 1
fi
PYTHON_PATH="$(command -v "$PYTHON_PATH" || true)"
PYTHON_PATH="${PYTHON_PATH:-python3}"
PY_BIN="$(cd "$(dirname "$PYTHON_PATH")" && pwd)"
case ":$PATH:" in
    *":$PY_BIN:"*) ;;
    *) export PATH="$PY_BIN:$PATH" ;;
esac

# remotes::install_github talks to api.github.com and will use a bundled GitHub
# PAT that GitHub has revoked (HTTP 401 "Bad credentials"). Public repos install
# with git clone + remotes::install_local, which never hits that API.
r_install_github_local() {
    local repo="$1"
    local ref="${2:-}"
    local deps="${3:-TRUE}"
    local tmp dest dest_esc archive_ref
    tmp="$(mktemp -d)"
    dest="${tmp}/pkg"
    archive_ref="${ref:-HEAD}"
    echo "Installing ${repo}${ref:+@${ref}} via git clone (avoids remotes GitHub PAT / API 401) ..."
    if [ -n "$ref" ] && [ "$ref" != "HEAD" ]; then
        git clone --depth 1 --branch "$ref" --quiet "https://github.com/${repo}.git" "$dest" || true
    else
        git clone --depth 1 --quiet "https://github.com/${repo}.git" "$dest" || true
    fi
    if [ ! -f "${dest}/DESCRIPTION" ]; then
        echo "git clone failed; trying GitHub source tarball ..."
        rm -rf "$dest"
        mkdir -p "$tmp"
        if curl -fsSL "https://codeload.github.com/${repo}/tar.gz/${archive_ref}" | tar -xz -C "$tmp"; then
            dest="$(find "$tmp" -mindepth 1 -maxdepth 1 -type d | head -n 1)"
        fi
    fi
    if [ -z "${dest:-}" ] || [ ! -f "${dest}/DESCRIPTION" ]; then
        echo "Could not fetch ${repo} source (need git or curl + a public GitHub tarball)."
        rm -rf "$tmp"
        return 1
    fi
    dest_esc="$(printf '%s' "$dest" | sed "s/'/'\\\\''/g")"
    if ! R --vanilla -e "library(remotes); remotes::install_local('${dest_esc}', upgrade='never', dependencies=${deps})"; then
        rm -rf "$tmp"
        return 1
    fi
    rm -rf "$tmp"
    return 0
}

# $1 installed version, $2 declared version. True when installed >= declared.
samovar_r_version_at_least() {
    local found="$1"
    local required="$2"
    case "$found" in
        ""|MISSING) return 1 ;;
    esac
    [ "$(printf '%s\n%s\n' "$required" "$found" | sort -V | head -n1)" = "$required" ]
}

samovar_r_installed_version() {
    local reported
    reported="$(R --vanilla -s -e 'if (requireNamespace("samovaR", quietly=TRUE)) cat(as.character(packageVersion("samovaR"))) else cat("MISSING")' 2>/dev/null || true)"
    printf '%s' "$reported" | tr -d '[:space:]'
}

install_samovar_r_package() {
    local repo="${SAMOVAR_R_REPO:-ctlab/samovar}"
    local branch="${SAMOVAR_R_BRANCH:-r-package}"
    local required="${SAMOVAR_R_VERSION:-1.0.1}"
    local script_dest="$USER_CFG_DIR/annotation_regenerate.R"

    if ! command -v R >/dev/null 2>&1; then
        echo "R is not on PATH; cannot install the optional samovaR package."
        echo "Activate the environment from environment.yml, or update it with conda env update -f environment.yml."
        return 1
    fi

    local ver
    ver="$(samovar_r_installed_version)"
    if samovar_r_version_at_least "$ver" "$required"; then
        echo "samovaR ${ver} satisfies declared version ${required}."
    else
        if [ "$ver" = "MISSING" ] || [ -z "$ver" ]; then
            echo "samovaR ${required} is required but the package is not installed; installing from $repo@$branch."
        else
            echo "samovaR ${ver} is incompatible; declared version is ${required}. Installing from $repo@$branch."
        fi
        if [ "${SAMOVAR_OFFLINE:-0}" != "0" ]; then
            echo "Skipping samovaR install in offline mode."
            return 1
        fi
        echo "Installing samovaR from https://github.com/${repo}/tree/${branch} ..."
        R --vanilla -s -e "if (!requireNamespace('remotes', quietly=TRUE)) install.packages('remotes', repos='https://cloud.r-project.org')"
        if ! r_install_github_local "$repo" "$branch" "NA"; then
            echo "GitHub clone/tarball install failed; trying a local checkout of origin/${branch}..."
            local tmp
            tmp="$(mktemp -d)"
            if git -C "$ROOT" fetch origin "$branch" 2>/dev/null; then
                git -C "$ROOT" archive --format=tar "origin/${branch}" | tar -x -C "$tmp"
                R --vanilla -s -e "library(remotes); remotes::install_local('${tmp}', upgrade='never', dependencies=NA)"
            else
                echo "Could not install samovaR from ${repo}@${branch}"
                rm -rf "$tmp"
                return 1
            fi
            rm -rf "$tmp"
        fi
        ver="$(samovar_r_installed_version)"
        echo "samovaR: ${ver:-unavailable}"
        if ! samovar_r_version_at_least "$ver" "$required"; then
            echo "samovaR ${ver:-missing} is incompatible after installation; declared version is ${required}."
            return 1
        fi
    fi

    mkdir -p "$USER_CFG_DIR"
    export SAMOVAR_R_SCRIPT="$script_dest"
    "$PYTHON_PATH" - <<'PY'
import os, shutil, sys
from pathlib import Path

dest = Path(os.environ["SAMOVAR_R_SCRIPT"])
try:
    from samovar.table2iss import R_REGENERATE_DRIVER
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(R_REGENERATE_DRIVER, encoding="utf-8")
    print("R regenerator script:", dest)
except Exception as exc:
    print("Warning: could not write R driver:", exc)
    sys.exit(0)
try:
    from samovar.paths import load_config, write_config
except ImportError:
    print(
        "Warning: samovar Python package not importable; set SAMOVAR_R_REGENERATE="
        + str(dest)
    )
    sys.exit(0)
cfg = load_config()
cfg["annotation_regenerate_r"] = str(dest)
cfg["r_path"] = shutil.which("R") or cfg.get("r_path") or ""
write_config(cfg)
print("Updated config annotation_regenerate_r")
PY
    return 0
}

install_sparsedossa2() {
    if ! command -v R >/dev/null 2>&1 && ! command -v Rscript >/dev/null 2>&1; then
        echo "R is not on PATH; cannot install SparseDOSSA2."
        echo "Activate the environment from environment.yml, or update it with conda env update -f environment.yml."
        echo "See https://github.com/biobakery/SparseDOSSA2 and https://github.com/biobakery/biobakery/wiki/SparseDOSSA2"
        return 1
    fi
    # SparseDOSSA2 Depends (DESCRIPTION): ks, mvtnorm, huge, future.apply, magrittr,
    # truncnorm, igraph, Rmpfr. Rmpfr needs system libmpfr/libgmp (apt or conda).
    if [ "${SAMOVAR_OFFLINE:-0}" = "0" ]; then
        echo "Ensuring SparseDOSSA2 R dependencies ..."
        R --vanilla -s -e "if (!requireNamespace('remotes', quietly=TRUE)) install.packages('remotes', repos='https://cloud.r-project.org')" || true
        R --vanilla -s -e "
pkgs <- c('ks', 'mvtnorm', 'huge', 'future', 'future.apply', 'magrittr', 'truncnorm', 'igraph', 'Rmpfr')
missing <- pkgs[!vapply(pkgs, requireNamespace, quietly=TRUE, FUN.VALUE=logical(1))]
if (length(missing)) {
  message('Installing CRAN deps: ', paste(missing, collapse=', '))
  install.packages(missing, repos='https://cloud.r-project.org')
}
" || true
    fi
    local info
    info="$(R --vanilla -s -e 'if (requireNamespace("SparseDOSSA2", quietly=TRUE)) { cat("INSTALLED", as.character(packageVersion("SparseDOSSA2")), find.package("SparseDOSSA2")) } else cat("MISSING")' 2>/dev/null || true)"
    if echo "$info" | grep -q '^INSTALLED'; then
        echo "SparseDOSSA2 is already installed ($info). Recording table generators and CV scorer in the install config."
    elif [ "${SAMOVAR_OFFLINE:-0}" != "0" ]; then
        echo "Skipping SparseDOSSA2 install in offline mode."
        return 1
    else
        echo "Installing SparseDOSSA2 from https://github.com/biobakery/SparseDOSSA2 ..."
        # Do not swallow stderr: failed Rmpfr/huge builds are the usual GHA failure mode.
        # Do not use remotes::install_github: bundled PAT → HTTP 401 on GHA.
        if ! r_install_github_local "biobakery/SparseDOSSA2" "" "NA"; then
            echo "GitHub SparseDOSSA2 install failed."
            echo "On Debian/Ubuntu install build deps first:"
            echo "  sudo apt-get install -y libmpfr-dev libgmp-dev libcurl4-openssl-dev libssl-dev libxml2-dev gfortran"
            echo "Or conda: conda install -c conda-forge r-rmpfr r-igraph r-huge r-ks r-mvtnorm r-truncnorm"
            echo "Install later with: ./install.sh SparseDOSSA2"
            echo "Wiki: https://github.com/biobakery/biobakery/wiki/SparseDOSSA2"
            return 1
        fi
        info="$(R --vanilla -s -e 'if (requireNamespace("SparseDOSSA2", quietly=TRUE)) { cat("INSTALLED", as.character(packageVersion("SparseDOSSA2"))) } else cat("MISSING")' 2>/dev/null || true)"
        echo "SparseDOSSA2: $info"
        if ! echo "$info" | grep -q '^INSTALLED'; then
            echo "SparseDOSSA2 package still missing after install (often Rmpfr without libmpfr-dev)."
            return 1
        fi
    fi
    mkdir -p "$USER_CFG_DIR"
    local driver_src="$ROOT/src/samovar/sparsedossa2.R"
    local driver_dest="$USER_CFG_DIR/sparsedossa2.R"
    if [ -f "$driver_src" ]; then
        cp -f "$driver_src" "$driver_dest"
        echo "SparseDOSSA2 R driver: $driver_dest"
    fi
    export SAMOVAR_SPARSEDOSSA2_R="$driver_dest"
    "$PYTHON_PATH" - <<'PY'
try:
    from samovar.sparsedossa2 import register_sparsedossa2_tools
except ImportError as exc:
    # Optional-only early path (./install.sh SparseDOSSA2 before pip -e .) may hit this.
    print(
        "Warning: samovar is not importable yet; R package is installed. "
        "Re-run ./install.sh SparseDOSSA2 after the Python package to register tools:",
        exc,
    )
    raise SystemExit(0)

register_sparsedossa2_tools()
print("Updated config: sparsedossa2-fit / sparsedossa2-stool / sparsedossa2-vaginal / sparsedossa2-ibd (table)")
print("Updated config: sparsedossa2-cv (fitCV_SparseDOSSA2 table scorer)")
PY
    return 0
}

install_opal() {
    if "$PYTHON_PATH" -c "from samovar.paths import discover_opal; raise SystemExit(0 if discover_opal() else 1)" 2>/dev/null; then
        echo "OPAL already present; recording it in the install config."
    elif [ "${SAMOVAR_OFFLINE:-0}" != "0" ]; then
        echo "Skipping OPAL install in offline mode."
        return 1
    else
        echo "Installing optional CAMI OPAL (https://github.com/CAMI-challenge/OPAL) ..."
        # cami-opal pins exact numpy/pandas/scipy; those pins fight the SamovaR env
        # and can hang pip. Install the package only; scientific stack is already here.
        if ! "$PYTHON_PATH" -m pip install "cami-opal" --no-deps "${PIP_OPTS[@]+"${PIP_OPTS[@]}"}"; then
            echo "Warning: pip install cami-opal failed. Profiling HTML from OPAL will be skipped."
            echo "Install later with: ./install.sh OPAL"
            return 1
        fi
        "$PYTHON_PATH" -m pip install "bokeh>=3" "jinja2>=3" "${PIP_OPTS[@]+"${PIP_OPTS[@]}"}" || true
        hash -r 2>/dev/null || true
    fi
    export PY_BIN
    "$PYTHON_PATH" - <<'PY'
import os, shutil, stat, sys
from pathlib import Path

try:
    from samovar.paths import discover_opal, load_config, write_config
except ImportError:
    print("Warning: samovar is not importable yet; re-run ./install.sh to record opal_path")
    raise SystemExit(0)

found = discover_opal()
py_bin = Path(os.environ.get("PY_BIN") or Path(sys.executable).parent)
for extra in (py_bin / "opal.py", Path.home() / ".local" / "bin" / "opal.py"):
    if extra.is_file() and (not found):
        found = str(extra.resolve())
        break
if not found:
    print("Warning: cami-opal installed but opal.py was not found on PATH or next to Python.")
    print("Add it with: opal_path in ~/.config/samovar/config.json")
    raise SystemExit(1)
path = Path(found)
if not os.access(path, os.X_OK):
    try:
        path.chmod(path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    except OSError:
        pass
cfg = load_config()
cfg["opal_path"] = str(path)
tools = dict(cfg.get("tools") or {})
tools["opal.py"] = str(path)
cfg["tools"] = tools
write_config(cfg)
print("OPAL:", path)
print("Updated config opal_path:", cfg.get("opal_path"))
PY
}

ensure_kaleido() {
    # plotly 6+ refuses kaleido 0.2. MultiQC --export needs kaleido>=1 and its Chrome.
    if "$PYTHON_PATH" -c 'import importlib.metadata; raise SystemExit(0 if int(importlib.metadata.version("kaleido").split(".")[0]) >= 1 else 1)' 2>/dev/null; then
        echo "kaleido>=1 already present."
    elif [ "${SAMOVAR_OFFLINE:-0}" != "0" ]; then
        echo "Warning: kaleido>=1 is required for MultiQC PNG/SVG/PDF export."
        return 1
    else
        echo "Installing kaleido>=1 for MultiQC static plot export ..."
        if ! "$PYTHON_PATH" -m pip install "kaleido>=1" "${PIP_OPTS[@]+"${PIP_OPTS[@]}"}"; then
            echo "Warning: pip install kaleido failed. MultiQC PNG/SVG/PDF export will be skipped."
            echo "Install later with: $PYTHON_PATH -m pip install 'kaleido>=1'"
            return 1
        fi
    fi
    if ! "$PYTHON_PATH" -c 'import kaleido; kaleido.get_chrome_sync()'; then
        echo "Warning: kaleido Chrome was not fetched. Static MultiQC export may still fail."
        echo "Retry with: $PYTHON_PATH -c \"import kaleido; kaleido.get_chrome_sync()\""
    fi
}

install_multiqc() {
    if "$PYTHON_PATH" -c "from samovar.paths import discover_multiqc; import shutil; raise SystemExit(0 if (discover_multiqc() or shutil.which('multiqc')) else 1)" 2>/dev/null; then
        echo "MultiQC already present; recording it in the install config."
    elif [ "${SAMOVAR_OFFLINE:-0}" != "0" ]; then
        echo "Skipping MultiQC install in offline mode."
        return 1
    else
        echo "Installing optional MultiQC (https://seqera.io/multiqc/) ..."
        if ! "$PYTHON_PATH" -m pip install "multiqc>=1.21" "${PIP_OPTS[@]+"${PIP_OPTS[@]}"}"; then
            echo "Warning: pip install multiqc failed. HTML reports from MultiQC will be skipped."
            echo "Install later with: ./install.sh MultiQC"
            return 1
        fi
        hash -r 2>/dev/null || true
    fi
    ensure_kaleido || echo "Warning: kaleido>=1 was not installed. MultiQC static plot export needs it."
    export PY_BIN
    "$PYTHON_PATH" - <<'PY'
import os, shutil, sys
from pathlib import Path

try:
    from samovar.paths import discover_multiqc, load_config, write_config
except ImportError:
    print("Warning: samovar is not importable yet; re-run ./install.sh to record multiqc_path")
    raise SystemExit(0)

found = discover_multiqc() or shutil.which("multiqc")
py_bin = Path(os.environ.get("PY_BIN") or Path(sys.executable).parent)
for extra in (py_bin / "multiqc", Path.home() / ".local" / "bin" / "multiqc"):
    if extra.is_file() and (not found):
        found = str(extra.resolve())
        break
if not found:
    print("Warning: multiqc installed but the CLI was not found on PATH.")
    print("Add it with: multiqc_path in ~/.config/samovar/config.json")
    raise SystemExit(1)
cfg = load_config()
cfg["multiqc_path"] = str(found)
tools = dict(cfg.get("tools") or {})
tools["multiqc"] = str(found)
cfg["tools"] = tools
write_config(cfg)
print("MultiQC:", found)
print("Updated config multiqc_path:", cfg.get("multiqc_path"))
PY
}

install_camisim() {
    if [ "${SAMOVAR_OFFLINE:-0}" != "0" ]; then
        echo "Skipping CAMISIM clone in offline mode."
        return 1
    fi
    echo "Installing optional CAMISIM (https://github.com/CAMI-challenge/CAMISIM) ..."
    if ! command -v git >/dev/null 2>&1; then
        echo "Warning: git is required to clone CAMISIM."
        return 1
    fi
    export PYTHON_PATH
    export SAMOVAR_ROOT="${SAMOVAR_ROOT:-$ROOT}"
    "$PYTHON_PATH" - <<'PY'
import os, shutil, subprocess, sys
from pathlib import Path

try:
    from samovar.paths import load_config, write_config
except ImportError:
    print("Warning: samovar is not importable yet; re-run ./install.sh CAMISIM after the Python package is installed")
    raise SystemExit(0)

dest = Path(
    os.environ.get("SAMOVAR_CAMISIM")
    or (Path(os.environ.get("SAMOVAR_ROOT", ".")) / ".cache" / "CAMISIM")
)
if (dest / "main.nf").is_file() or (dest / "metagenomesimulation.py").is_file():
    print("CAMISIM already present:", dest)
else:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and not any(dest.iterdir()):
        dest.rmdir()
    print("Cloning CAMISIM into", dest)
    subprocess.check_call(
        ["git", "clone", "--depth", "1", "https://github.com/CAMI-challenge/CAMISIM", str(dest)]
    )
cfg = load_config()
cfg["camisim_path"] = str(dest)
nxt = shutil.which("nextflow") or ""
if nxt:
    cfg["nextflow_path"] = nxt
tools = dict(cfg.get("tools") or {})
tools["camisim"] = str(dest)
if nxt:
    tools["nextflow"] = nxt
cfg["tools"] = tools
write_config(cfg)
print("CAMISIM:", dest)
print("Nextflow:", nxt or "not found (install nextflow to run CAMISIM 2.0 read simulation)")
print("Updated config camisim_path")
if not nxt:
    print("Note: `samovar generate --camisim-mode table` still works (community design + ISS).")
    print("Illumina/ONT/wgsim/hybrid need Nextflow + CAMISIM simulators (ART / NanoSim / wgsim).")
    print("ONT/hybrid: ./install.sh NanoSim   (separate conda env; do not mix with SamovaR Python)")
    print("Illumina:   ./install.sh ART       (optional sidecar; Nextflow can also create ART via conda)")
PY
}

install_nanosim() {
    if [ "${SAMOVAR_OFFLINE:-0}" != "0" ]; then
        echo "Skipping NanoSim sidecar env in offline mode."
        return 1
    fi
    echo "Installing optional NanoSim in a separate conda env (Python 3.8; not the SamovaR env) ..."
    if ! "$PYTHON_PATH" -m samovar.sidecar nanosim; then
        echo "Warning: NanoSim sidecar install failed."
        echo "Install later with: ./install.sh NanoSim"
        echo "Or: conda create -p \"\$SAMOVAR_ROOT/.cache/samovar/envs/nanosim\" -c conda-forge -c bioconda python=3.8 nanosim=3.2 htseq gffutils numpy=1.23.5 scikit-learn=0.23.2"
        echo "Then set tool_envs.nanosim and nanosim_path in ~/.config/samovar/config.json"
        return 1
    fi
}

install_art() {
    if [ "${SAMOVAR_OFFLINE:-0}" != "0" ]; then
        echo "Skipping ART sidecar env in offline mode."
        return 1
    fi
    echo "Installing optional ART (art_illumina) in a separate conda env ..."
    if ! "$PYTHON_PATH" -m samovar.sidecar art; then
        echo "Warning: ART sidecar install failed."
        echo "Install later with: ./install.sh ART"
        echo "Or: conda create -p \"\$SAMOVAR_ROOT/.cache/samovar/envs/art\" -c bioconda -c conda-forge art samtools"
        echo "Then set tool_envs.art and art_path in ~/.config/samovar/config.json"
        return 1
    fi
}

install_seqtk() {
    if command -v seqtk >/dev/null 2>&1; then
        echo "seqtk: $(command -v seqtk)"
        return 0
    fi
    if [ "${SAMOVAR_OFFLINE:-0}" != "0" ]; then
        echo "Skipping seqtk install in offline mode. conda install -c bioconda seqtk"
        return 1
    fi
    local conda_bin="${SAMOVAR_CONDA:-}"
    if [ -z "$conda_bin" ]; then
        conda_bin="$(command -v mamba || command -v conda || true)"
    fi
    if [ -z "$conda_bin" ]; then
        echo "seqtk is not on PATH and conda/mamba was not found."
        echo "Install with: conda install -c bioconda seqtk"
        return 1
    fi
    echo "Installing optional seqtk (https://github.com/lh3/seqtk) via bioconda ..."
    if ! "$conda_bin" install -y -c bioconda -c conda-forge seqtk; then
        echo "Warning: seqtk install failed. Rarefaction with seqtk sample will be unavailable."
        return 1
    fi
    hash -r 2>/dev/null || true
    if command -v seqtk >/dev/null 2>&1; then
        echo "seqtk: $(command -v seqtk)"
        return 0
    fi
    echo "seqtk installed but not on PATH in this shell."
    return 1
}

nextflow_compatible() {
    # 25.04.2 removed `conda create --mkdir`, rejected by conda >=25.3.
    # Nextflow 26 rejects CAMISIM configs that mix if statements with includeConfig.
    local version major minor patch
    version="$(nextflow -version 2>&1)" || return 1
    [[ "$version" =~ version[[:space:]]+([0-9]+)\.([0-9]+)\.([0-9]+) ]] || return 1
    major=$((10#${BASH_REMATCH[1]}))
    minor=$((10#${BASH_REMATCH[2]}))
    patch=$((10#${BASH_REMATCH[3]}))
    (( major == 25 && (minor > 4 || (minor == 4 && patch >= 2)) ))
}

install_nextflow() {
    if ! nextflow_compatible; then
        if [ "${SAMOVAR_OFFLINE:-0}" != "0" ]; then
            echo "Nextflow >=25.04.2,<26 is required. Offline mode: install it before running CAMISIM."
            return 1
        fi
        local conda_bin="${SAMOVAR_CONDA:-}"
        if [ -z "$conda_bin" ]; then
            conda_bin="$(command -v mamba || command -v conda || true)"
        fi
        if [ -z "$conda_bin" ]; then
            echo "Nextflow >=25.04.2,<26 is missing and conda/mamba was not found."
            echo "Install with: conda install -c conda-forge -c bioconda 'nextflow>=25.04.2,<26'"
            echo "or https://www.nextflow.io/docs/latest/install.html"
            return 1
        fi
        echo "Installing/upgrading optional Nextflow >=25.04.2,<26 (CAMISIM 2 read simulation) ..."
        if ! "$conda_bin" install -y -c conda-forge -c bioconda 'nextflow>=25.04.2,<26'; then
            echo "Warning: nextflow install failed. CAMISIM table+ISS mode still works without it."
            return 1
        fi
        hash -r 2>/dev/null || true
        if ! nextflow_compatible; then
            echo "Nextflow on PATH is still outside >=25.04.2,<26. Check PATH and NXF_VER."
            return 1
        fi
    fi
    local nextflow_bin
    nextflow_bin="$(command -v nextflow)"
    echo "nextflow: $nextflow_bin"
    "$PYTHON_PATH" - "$nextflow_bin" <<'PYCONFIG'
import sys
from samovar.main_config import set_tool
from samovar.paths import load_config, write_config

cfg = load_config()
cfg["nextflow_path"] = sys.argv[1]
set_tool(cfg, "nextflow", path=sys.argv[1], group="workflow")
write_config(cfg)
PYCONFIG
}

print_install_status() {
    "$PYTHON_PATH" - <<'PY' || true
try:
    from samovar.paths import format_install_status
    print("")
    print(format_install_status())
except Exception as exc:
    print("Could not print tool status:", exc)
PY
}

# RandomForest --gpu imports cuml.ensemble in this env, not a sidecar.
install_cuml() {
    local py prefix conda wrapper
    py="${PYTHON_PATH:-python3}"
    prefix="${CONDA_PREFIX:-}"
    if [ -z "$prefix" ]; then
        prefix="$("$py" -c 'import sys; print(sys.prefix)')"
    fi
    if "$py" -c 'import cuml.ensemble' >/dev/null 2>&1; then
        echo "cuML already importable by $py"
    else
        conda="$(command -v conda || true)"
        if [ -z "$conda" ]; then
            echo "conda was not found; cannot install cuML into $prefix" >&2
            return 1
        fi
        echo "Installing cuML into $prefix"
        "$conda" install -y -p "$prefix" \
            -c rapidsai -c conda-forge -c nvidia \
            'cuml>=26.02' 'cuda-version>=12.0,<13'
        "$py" -c 'import cuml.ensemble'
    fi
    mkdir -p "$prefix/bin"
    wrapper="$prefix/bin/cuml"
    cat > "$wrapper" <<EOF
#!/bin/sh
exec $(printf '%q' "$py") -c 'import cuml.ensemble'
EOF
    chmod +x "$wrapper"
}

normalize_optional_arg() {
    local raw="${1:-}"
    local lower
    lower="$(printf '%s' "$raw" | tr '[:upper:]' '[:lower:]')"
    case "$lower" in
        r-package|rpackage|r) echo "r-package" ;;
        kraken2|kaiju) echo "$lower" ;;
        opal) echo "opal" ;;
        multiqc) echo "multiqc" ;;
        camisim) echo "camisim" ;;
        nanosim|nanosim3) echo "nanosim" ;;
        art|art_illumina) echo "art" ;;
        nextflow) echo "nextflow" ;;
        seqtk) echo "seqtk" ;;
        spades|spades.py|metaspades|meta-spades|metaspades.py) echo "spades" ;;
        megahit|mega-hit) echo "megahit" ;;
        metaflye|meta-flye|flye) echo "flye" ;;
        prodigal) echo "prodigal" ;;
        minimap2) echo "minimap2" ;;
        coverm|cover-m) echo "coverm" ;;
        dastool|das_tool|das-tool) echo "dastool" ;;
        anvio|anvi) echo "anvio" ;;
        checkm2|checkm) echo "checkm2" ;;
        gtdbtk|gtdb-tk|gtdb_tk) echo "gtdbtk" ;;
        sparsedossa2|sparsedossa|sd2) echo "sparsedossa2" ;;
        metax) echo "metax" ;;
        sylph) echo "sylph" ;;
        bracken) echo "bracken" ;;
        phanta) echo "phanta" ;;
        motus|motus3) echo "motus" ;;
        kmcp) echo "kmcp" ;;
        cuml) echo "cuml" ;;
        full|all|everything) echo "full" ;;
        ask) echo "ask" ;;
        *) echo "" ;;
    esac
}

run_optional_named() {
    local name="$1"
    case "$name" in
        r-package) install_samovar_r_package ;;
        opal)
            PIP_OPTS=()
            if [ "${SAMOVAR_OFFLINE:-0}" != "0" ]; then
                PIP_OPTS+=(--offline --no-build-isolation)
                if [ -n "${SAMOVAR_WHEELHOUSE:-}" ]; then
                    PIP_OPTS+=(--no-index --find-links "$SAMOVAR_WHEELHOUSE")
                fi
            fi
            install_opal
            ;;
        multiqc)
            PIP_OPTS=()
            if [ "${SAMOVAR_OFFLINE:-0}" != "0" ]; then
                PIP_OPTS+=(--offline --no-build-isolation)
                if [ -n "${SAMOVAR_WHEELHOUSE:-}" ]; then
                    PIP_OPTS+=(--no-index --find-links "$SAMOVAR_WHEELHOUSE")
                fi
            fi
            install_multiqc
            ;;
        camisim) install_camisim ;;
        nanosim) install_nanosim ;;
        art) install_art ;;
        seqtk) install_seqtk ;;
        nextflow) install_nextflow ;;
        kraken2|kaiju) "$PYTHON_PATH" -m samovar.sidecar "$1" ;;
        spades) "$PYTHON_PATH" -m samovar.sidecar spades ;;
        megahit) "$PYTHON_PATH" -m samovar.sidecar megahit ;;
        flye) "$PYTHON_PATH" -m samovar.sidecar flye ;;
        prodigal) "$PYTHON_PATH" -m samovar.sidecar prodigal ;;
        minimap2) "$PYTHON_PATH" -m samovar.sidecar minimap2 ;;
        coverm) "$PYTHON_PATH" -m samovar.sidecar coverm ;;
        dastool) "$PYTHON_PATH" -m samovar.sidecar dastool ;;
        anvio) "$PYTHON_PATH" -m samovar.sidecar anvio ;;
        checkm2) "$PYTHON_PATH" -m samovar.sidecar checkm2 ;;
        gtdbtk) "$PYTHON_PATH" -m samovar.sidecar gtdbtk ;;
        sparsedossa2) install_sparsedossa2 ;;
        cuml) install_cuml ;;
        metax) "$PYTHON_PATH" -m samovar.sidecar metax ;;
        sylph) "$PYTHON_PATH" -m samovar.sidecar sylph ;;
        bracken) "$PYTHON_PATH" -m samovar.sidecar bracken ;;
        phanta) "$PYTHON_PATH" -m samovar.sidecar phanta ;;
        motus) "$PYTHON_PATH" -m samovar.sidecar motus ;;
        kmcp) "$PYTHON_PATH" -m samovar.sidecar kmcp ;;
        *) return 1 ;;
    esac
}

rebuild_citations() {
    if [ "$REBUILD_CITATIONS" = "0" ]; then
        echo "Skipping cite/*.bib refresh (--rebuild-citations 0)."
        return 0
    fi
    echo "Refreshing cite/*.bib (doi.org, R citation(), CLI --citation)..."
    local extra=()
    if [ "${SAMOVAR_OFFLINE:-0}" != "0" ]; then
        extra+=(--offline)
    fi
    if ! "$PYTHON_PATH" -m samovar.citations rebuild --root "$ROOT" "${extra[@]+"${extra[@]}"}"; then
        echo "Warning: citation rebuild failed; bundled cite/ files were left as-is."
        return 0
    fi
}

enable_full_install_flags() {
    export SAMOVAR_INSTALL_KRAKEN2=1
    export SAMOVAR_INSTALL_KAIJU=1
    export SAMOVAR_INSTALL_R=1
    export SAMOVAR_INSTALL_OPAL=1
    export SAMOVAR_INSTALL_MULTIQC=1
    export SAMOVAR_INSTALL_CAMISIM=1
    export SAMOVAR_INSTALL_PHANTA=1
    export SAMOVAR_INSTALL_NANOSIM=1
    export SAMOVAR_INSTALL_ART=1
    export SAMOVAR_INSTALL_SEQTK=1
    export SAMOVAR_INSTALL_NEXTFLOW=1
    export SAMOVAR_INSTALL_SPARSEDOSSA2=1
    export SAMOVAR_INSTALL_METAX=1
    export SAMOVAR_INSTALL_SYLPH=1
    export SAMOVAR_INSTALL_BRACKEN=1
    export SAMOVAR_INSTALL_MOTUS=1
    export SAMOVAR_INSTALL_KMCP=1
    export SAMOVAR_INSTALL_SPADES=1
}

install_agent_harness() {
    [ "${SAMOVAR_INSTALL_HARNESS:-auto}" != "0" ] || return 0
    local mode
    if [ "$INSTALL_ASK" = "1" ]; then
        mode=ask
    elif [ "$INSTALL_FULL" = "1" ]; then
        mode=full
    else
        return 0
    fi
    SAMOVAR_HARNESS_PYTHON="$PYTHON_PATH" bash "$ROOT/skills_install.sh" \
        --mode "$mode" --project "${SAMOVAR_HARNESS_PROJECT:-$INSTALL_CALLER_DIR}"
}

INSTALL_FULL=0
INSTALL_ASK=0
if [ "${SAMOVAR_INSTALL_FULL:-0}" != "0" ]; then
    INSTALL_FULL=1
fi
if [ "${SAMOVAR_INSTALL_ASK:-0}" != "0" ]; then
    INSTALL_ASK=1
fi
REBUILD_CITATIONS="${SAMOVAR_REBUILD_CITATIONS:-1}"
ASK_NO_CHECK=0
FILTERED_ARGS=()
SKIP_NEXT=0
for arg in "$@"; do
    if [ "$SKIP_NEXT" = "1" ]; then
        SKIP_NEXT=0
        case "$arg" in
            0|false|FALSE|no|NO|off|OFF) REBUILD_CITATIONS=0 ;;
            *) REBUILD_CITATIONS=1 ;;
        esac
        continue
    fi
    case "$arg" in
        --rebuild-citations)
            SKIP_NEXT=1
            continue
            ;;
        --rebuild-citations=*)
            case "${arg#--rebuild-citations=}" in
                0|false|FALSE|no|NO|off|OFF) REBUILD_CITATIONS=0 ;;
                *) REBUILD_CITATIONS=1 ;;
            esac
            continue
            ;;
        --no-rebuild-citations)
            REBUILD_CITATIONS=0
            continue
            ;;
        --no-check)
            ASK_NO_CHECK=1
            continue
            ;;
    esac
    mapped="$(normalize_optional_arg "$arg")"
    if [ "$mapped" = "full" ]; then
        INSTALL_FULL=1
        continue
    fi
    if [ "$mapped" = "ask" ]; then
        INSTALL_ASK=1
        continue
    fi
    FILTERED_ARGS+=("$arg")
done
if [ "$SKIP_NEXT" = "1" ]; then
    REBUILD_CITATIONS=1
fi
if [ "${#FILTERED_ARGS[@]}" -gt 0 ]; then
    set -- "${FILTERED_ARGS[@]}"
else
    set --
fi
if [ "$INSTALL_ASK" = "1" ] && [ "$INSTALL_FULL" = "1" ]; then
    echo "Full ask: Python pipeline, then a prompt for every supported program."
    export SAMOVAR_INSTALL_ASK_FULL=1
elif [ "$INSTALL_ASK" = "1" ]; then
    echo "Ask install: Python pipeline, then a prompt for Kraken2 and Kaiju."
elif [ "$INSTALL_FULL" = "1" ]; then
    echo "Full install: Python pipeline plus every optional extra (reuse if already present, then record in config)."
    enable_full_install_flags
fi

OPTIONAL_ONLY_ARGS=()
if [ "$INSTALL_FULL" != "1" ] && [ "$INSTALL_ASK" != "1" ] && [ "$#" -gt 0 ]; then
    ALL_OPTIONAL=1
    for arg in "$@"; do
        mapped="$(normalize_optional_arg "$arg")"
        if [ -z "$mapped" ]; then
            ALL_OPTIONAL=0
            break
        fi
        OPTIONAL_ONLY_ARGS+=("$mapped")
    done
    if [ "$ALL_OPTIONAL" = "1" ] && [ "${#OPTIONAL_ONLY_ARGS[@]}" -gt 0 ]; then
        FAIL=0
        for name in "${OPTIONAL_ONLY_ARGS[@]}"; do
            echo "Optional install: $name"
            run_optional_named "$name" || FAIL=1
        done
        rebuild_citations
        print_install_status
        exit "$FAIL"
    fi
fi

PYTHON_VERSION=$("$PYTHON_PATH" --version)
echo "Using $PYTHON_VERSION ($PYTHON_PATH)"
if [ -n "${CONDA_PREFIX:-}" ]; then
    echo "Conda prefix: $CONDA_PREFIX"
fi

# NCBI Entrez email (genome fetch)
if [ -n "${CI:-}" ]; then
    NCBI_EMAIL="${NCBI_EMAIL:-test@samovar.com}"
fi
NCBI_EMAIL="${NCBI_EMAIL:-${ENTREZ_EMAIL:-${SAMOVAR_EMAIL:-}}}"
if [ -z "$NCBI_EMAIL" ]; then
    if [ -t 0 ] && [ -z "${CI:-}" ]; then
        printf "NCBI Entrez email (required for genome downloads): "
        read -r NCBI_EMAIL
    fi
fi
if [ -z "$NCBI_EMAIL" ]; then
    NCBI_EMAIL="anonymous@example.com"
    echo "Warning: no NCBI email set; using $NCBI_EMAIL. Re-run with NCBI_EMAIL=you@institution.edu"
fi
export NCBI_EMAIL
echo "NCBI email: $NCBI_EMAIL"

PIP_OPTS=()
if [ "${SAMOVAR_OFFLINE:-0}" != "0" ]; then
    echo "Offline mode (SAMOVAR_OFFLINE=1): skipping pip upgrade / PyPI"
    PIP_OPTS+=(--offline --no-build-isolation)
    if [ -n "${SAMOVAR_WHEELHOUSE:-}" ]; then
        PIP_OPTS+=(--no-index --find-links "$SAMOVAR_WHEELHOUSE")
    else
        echo "Warning: SAMOVAR_WHEELHOUSE is unset; offline pip needs local wheels."
    fi
else
    echo "Installing Python package (editable)..."
    "$PYTHON_PATH" -m pip install --upgrade pip
fi

if [ "${SAMOVAR_INSTALL_DEV:-0}" != "0" ] || [ -n "${CI:-}" ]; then
    echo "Installing package + dev extras..."
    "$PYTHON_PATH" -m pip install -e ".[dev]" "${PIP_OPTS[@]+"${PIP_OPTS[@]}"}"
else
    echo "Installing package (no dev extras; set SAMOVAR_INSTALL_DEV=1 for pytest/flake8)..."
    "$PYTHON_PATH" -m pip install -e . "${PIP_OPTS[@]+"${PIP_OPTS[@]}"}"
fi

# ISS / snakemake: try pip, then hard-exit if still missing
ensure_cli() {
    local name="$1"
    local pip_spec="$2"
    local hint="$3"
    if command -v "$name" >/dev/null 2>&1; then
        echo "$name: $(command -v "$name")"
        return 0
    fi
    if [ -x "$PY_BIN/$name" ]; then
        echo "$name: $PY_BIN/$name"
        return 0
    fi
    echo "$name not on PATH; installing ${pip_spec}..."
    "$PYTHON_PATH" -m pip install "$pip_spec" "${PIP_OPTS[@]+"${PIP_OPTS[@]}"}" || true
    hash -r 2>/dev/null || true
    if command -v "$name" >/dev/null 2>&1; then
        echo "$name: $(command -v "$name")"
        return 0
    fi
    if [ -x "$PY_BIN/$name" ]; then
        echo "$name: $PY_BIN/$name"
        return 0
    fi
    echo "ERROR: $name is required but was not found after install attempt."
    echo "$hint"
    return 1
}

ensure_cli iss "insilicoseq>2.0.0" \
    "Install with: $PYTHON_PATH -m pip install 'insilicoseq>2.0.0' (conda: insilicoseq)" || exit 1
ensure_cli snakemake "snakemake>=7.0" \
    "Install with: $PYTHON_PATH -m pip install 'snakemake>=7.0' or conda install -c bioconda snakemake-minimal" || exit 1

chmod +x bin/* workflow/database_prep/samovar_build_database.sh workflow/database_prep/samovar_build_database.py workflow/compare_annotations.py workflow/annotation_regenerate.py workflow/combine_annotation_tables.py workflow/remap_taxids.py workflow/ML.py 2>/dev/null || true

echo "Building C++ annotation combiner..."
CXX_BIN="${CXX:-}"
if [ -z "$CXX_BIN" ] || ! command -v "$CXX_BIN" >/dev/null 2>&1; then
    for cand in g++ c++ clang++; do
        if command -v "$cand" >/dev/null 2>&1; then
            CXX_BIN="$(command -v "$cand")"
            break
        fi
    done
fi
if [ -n "${CXX_BIN:-}" ]; then
    echo "C++ compiler: $CXX_BIN"
    # samovar_kmer includes zlib.h. Conda's g++ does not search the system
    # include tree, so the header has to come from this environment.
    if ! echo '#include <zlib.h>' | "$CXX_BIN" -E -x c++ - -o /dev/null >/dev/null 2>&1; then
        echo "zlib headers are not visible to $CXX_BIN"
        if command -v conda >/dev/null 2>&1; then
            conda install -y -c conda-forge zlib
        elif command -v apt-get >/dev/null 2>&1; then
            sudo apt-get update
            sudo apt-get install -y --no-install-recommends zlib1g-dev
        else
            echo "ERROR: install zlib development headers (conda: zlib, Debian: zlib1g-dev)."
            exit 1
        fi
    fi
    # A binary copied from a newer machine (glibc 2.32+) is newer than the
    # source, so make would keep it. Drop it and compile on this host.
    for built in bin/samovar_combine_annotations bin/samovar_kmer bin/samovar_spearman; do
        if [ ! -e "$built" ]; then
            continue
        fi
        probe="$("$built" --help 2>&1 || true)"
        if printf '%s\n' "$probe" | grep -Eq 'GLIBC_.*not found|error while loading shared libraries|Exec format error'; then
            echo "Removing $built (linked against a different glibc); recompiling here."
            rm -f "$built"
        fi
    done
    make -C src/cpp CXX="$CXX_BIN"
    chmod +x bin/samovar_combine_annotations 2>/dev/null || true
else
    echo "No C++ compiler (g++/c++/clang++); checking the prebuilt annotation combiner."
fi
"$PYTHON_PATH" -m samovar.combine_tables preflight

if [ "$INSTALL_ASK" = "1" ]; then
    echo "Ask mode: optional extras are imported from your answers after the core install."
else
for tool in kraken2 kaiju; do
    flag="SAMOVAR_INSTALL_${tool^^}"
    if [ "${!flag:-0}" != "0" ]; then
        "$PYTHON_PATH" -m samovar.sidecar "$tool" || {
            echo "ERROR: required full-install annotator $tool failed to install."
            exit 1
        }
    fi
done
if [ "${SAMOVAR_INSTALL_R:-0}" != "0" ]; then
    if ! install_samovar_r_package; then
        echo "ERROR: samovaR package install did not complete."
        [ "$INSTALL_FULL" = "1" ] && exit 1
    fi
else
    echo "Skipping R package (not required). Use ./install.sh R-package to install samovaR from GitHub branch r-package."
fi

if [ "${SAMOVAR_INSTALL_OPAL:-0}" != "0" ]; then
    install_opal || echo "Warning: optional OPAL install did not complete."
else
    echo "Skipping OPAL (not required). Use ./install.sh OPAL to install CAMI OPAL (cami-opal)."
fi

if [ "${SAMOVAR_INSTALL_MULTIQC:-0}" != "0" ]; then
    install_multiqc || echo "Warning: optional MultiQC install did not complete."
else
    echo "Skipping MultiQC (not required). Use ./install.sh MultiQC to install MultiQC."
fi

if [ "${SAMOVAR_INSTALL_CAMISIM:-0}" != "0" ]; then
    install_camisim || echo "Warning: optional CAMISIM install did not complete."
else
    echo "Skipping CAMISIM (not required). Use ./install.sh CAMISIM to clone https://github.com/CAMI-challenge/CAMISIM"
fi

if [ "${SAMOVAR_INSTALL_NANOSIM:-0}" != "0" ]; then
    install_nanosim || echo "Warning: optional NanoSim sidecar install did not complete."
else
    echo "Skipping NanoSim (not required). Use ./install.sh NanoSim for a separate conda env (CAMISIM ONT/hybrid)."
fi

if [ "${SAMOVAR_INSTALL_ART:-0}" != "0" ]; then
    install_art || echo "Warning: optional ART sidecar install did not complete."
else
    echo "Skipping ART (not required). Use ./install.sh ART for a separate conda env (CAMISIM Illumina)."
fi

if [ "${SAMOVAR_INSTALL_SEQTK:-0}" != "0" ]; then
    install_seqtk || echo "Warning: optional seqtk install did not complete."
else
    echo "Skipping seqtk (not required). Use ./install.sh seqtk for FASTQ subsample / rarefaction."
fi

if [ "${SAMOVAR_INSTALL_NEXTFLOW:-0}" != "0" ]; then
    install_nextflow || echo "Warning: optional nextflow install did not complete."
else
    echo "Skipping nextflow (not required). Use ./install.sh nextflow or ./install.sh full."
fi

if [ "${SAMOVAR_INSTALL_SPARSEDOSSA2:-0}" != "0" ]; then
    if ! install_sparsedossa2; then
        echo "ERROR: SparseDOSSA2 install failed (required by ./install.sh full / SAMOVAR_INSTALL_SPARSEDOSSA2=1)."
        echo "Wiki: https://github.com/biobakery/biobakery/wiki/SparseDOSSA2"
        exit 1
    fi
    if ! "$PYTHON_PATH" -c "from samovar.sparsedossa2 import sparsedossa2_available; raise SystemExit(0 if sparsedossa2_available() else 1)"; then
        echo "ERROR: SparseDOSSA2 R package is not importable after install."
        exit 1
    fi
else
    echo "Skipping SparseDOSSA2 (not required). Use ./install.sh SparseDOSSA2 for table generators + CV scoring."
fi

if [ "${SAMOVAR_INSTALL_SPADES:-0}" != "0" ]; then
    "$PYTHON_PATH" -m samovar.sidecar spades || echo "Warning: optional SPAdes install did not complete."
else
    echo "Skipping SPAdes (not required). Use ./install.sh SPAdes or ./install.sh full for hybrid assembly."
fi

if [ "${SAMOVAR_INSTALL_METAX:-0}" != "0" ]; then
    "$PYTHON_PATH" -m samovar.sidecar metax || echo "Warning: optional Metax sidecar install did not complete."
else
    echo "Skipping Metax (not required). Use ./install.sh Metax for the custom.sh annotator."
fi

if [ "${SAMOVAR_INSTALL_MOTUS:-0}" != "0" ]; then
    "$PYTHON_PATH" -m samovar.sidecar motus || echo "Warning: optional mOTUs3 install did not complete."
else
    echo "Skipping mOTUs3 (not required). Use ./install.sh mOTUs3 for profiling."
fi

if [ "${SAMOVAR_INSTALL_KMCP:-0}" != "0" ]; then
    "$PYTHON_PATH" -m samovar.sidecar kmcp || echo "Warning: optional KMCP install did not complete."
else
    echo "Skipping KMCP (not required). Use ./install.sh KMCP for read annotation."
fi

if [ "${SAMOVAR_INSTALL_BRACKEN:-0}" != "0" ]; then
    "$PYTHON_PATH" -m samovar.sidecar bracken || echo "Warning: optional Bracken install did not complete."
else
    echo "Skipping Bracken (not required). Use ./install.sh Bracken for Kraken2 abundance profiles."
fi

if [ "${SAMOVAR_INSTALL_PHANTA:-0}" != "0" ]; then
    "$PYTHON_PATH" -m samovar.sidecar phanta || echo "Warning: optional Phanta install did not complete."
else
    echo "Skipping Phanta (not required). Use ./install.sh Phanta for native sample profiling."
fi

if [ "${SAMOVAR_INSTALL_SYLPH:-0}" != "0" ]; then
    "$PYTHON_PATH" -m samovar.sidecar sylph || echo "Warning: optional Sylph install did not complete."
else
    echo "Skipping Sylph (not required). Use ./install.sh Sylph for sample-level profiling."
fi

if [ "${SAMOVAR_INSTALL_CUML:-0}" != "0" ]; then
    install_cuml || echo "Warning: optional cuML install did not complete."
else
    echo "Skipping cuML (not required). Use ./install.sh cuml for RandomForest on GPU."
fi
fi

# Write main config.json (location: $SAMOVAR_CONFIG) and build/config_path
export USER_CFG_DIR
export SAMOVAR_CONFIG
export SAMOVAR_ROOT="$ROOT"
export PYTHON_PATH
"$PYTHON_PATH" - <<'PY'
import json, os, shutil
from pathlib import Path
from samovar.main_config import build_install_config, format_install_report
from samovar.paths import (
    PACKAGE_VERSION,
    discover_multiqc,
    discover_opal,
    discover_tools,
    load_config,
    write_config,
)
try:
    from samovar.camisim import discover_camisim
except Exception:
    def discover_camisim():
        return None
try:
    from samovar.paths import discover_art, discover_nanosim, cxx_compiler
except Exception:
    def discover_art():
        return None
    def discover_nanosim():
        return None
    def cxx_compiler():
        return None

root = os.environ["SAMOVAR_ROOT"]
python_path = os.environ["PYTHON_PATH"]
cfg_file = Path(os.environ.get("SAMOVAR_CONFIG") or "").expanduser()
previous_raw = None
if cfg_file.is_file():
    try:
        loaded = json.loads(cfg_file.read_text(encoding="utf-8"))
        if isinstance(loaded, dict) and loaded:
            previous_raw = loaded
    except (OSError, json.JSONDecodeError, TypeError, UnicodeError):
        previous_raw = None
existing = load_config()
tools = dict(discover_tools())
# Preserve previously configured tool paths (any schema).
from samovar.main_config import iter_tools, tool_path as _tool_path
for name, spec in iter_tools(existing).items():
    path = _tool_path(spec, name)
    if path:
        tools.setdefault(name, path)
for name, path in (existing.get("tools") or {}).items():
    if isinstance(path, str) and path.strip():
        tools.setdefault(name, path)

_home = Path.home().resolve()

def _not_under_home(path: Path) -> bool:
    try:
        return not path.expanduser().resolve().is_relative_to(_home)
    except (OSError, ValueError):
        return True

default_genomes = ""
if os.environ.get("SAMOVAR_GENOMES", "").strip():
    default_genomes = os.environ["SAMOVAR_GENOMES"].strip()
elif os.environ.get("XDG_CACHE_HOME", "").strip():
    default_genomes = str(Path(os.environ["XDG_CACHE_HOME"]) / "samovar" / "genomes")

def _usable_dir(raw, *, allow_home: bool = False):
    text = str(raw or "").strip()
    if not text:
        return ""
    path = Path(text).expanduser()
    if not allow_home and not _not_under_home(path):
        return ""
    try:
        path.mkdir(parents=True, exist_ok=True)
    except OSError:
        return ""
    return str(path)

from samovar.main_config import resolve_install_database
samovar_database = resolve_install_database(
    previous_raw,
    env=os.environ.get("SAMOVAR_DATABASE", ""),
)
samovar_database = _usable_dir(samovar_database, allow_home=True) or samovar_database
_store_processed = _usable_dir(str(Path(samovar_database) / "processed")) or str(Path(samovar_database) / "processed")

from samovar.main_config import genomes_block as _gb_existing
_existing_dump = str((_gb_existing(existing) or {}).get("taxdump") or "").strip()
_env_dump = os.environ.get("SAMOVAR_TAXDUMP", "").strip()
if _env_dump:
    _dump_path = Path(_env_dump).expanduser()
    taxdump = _usable_dir(_env_dump) or (str(_dump_path) if _dump_path.is_dir() else "")
else:
    taxdump = _existing_dump
if not taxdump:
    taxdump = _usable_dir(str(Path(samovar_database) / "taxdump")) or str(Path(samovar_database) / "taxdump")

from samovar.main_config import first_dir, processed_genome_dirs, raw_genome_dirs
genomes = _usable_dir(first_dir(raw_genome_dirs(existing))) or _usable_dir(default_genomes) or ""
processed = (
    _usable_dir(first_dir(processed_genome_dirs(existing)))
    or _usable_dir(first_dir(raw_genome_dirs(existing)))
    or genomes
)
kept_libs = []
from samovar.main_config import extra_genome_dirs as _extra_dirs
for item in _extra_dirs(existing) or existing.get("genome_dirs") or []:
    text = str(item or "").strip()
    if not text:
        continue
    path = Path(text).expanduser()
    try:
        ok = path.is_dir()
    except OSError:
        ok = False
    if ok and _not_under_home(path):
        kept_libs.append(str(path))

path_extra = existing.get("path") or existing.get("extra_path") or []
from samovar.main_config import compiler_python_libs
path_extra = path_extra or compiler_python_libs(existing)

sidecars = []
from samovar.main_config import tool_env_prefix as _tep
for name in ("nanosim", "art"):
    if _tep((iter_tools(existing) or {}).get(name), name):
        sidecars.append(name)
if discover_nanosim():
    sidecars.append("nanosim")
if discover_art():
    sidecars.append("art")
sidecars = list(dict.fromkeys(sidecars))

discovered = dict(tools)
if discover_opal():
    discovered.setdefault("opal.py", discover_opal())
if discover_multiqc():
    discovered.setdefault("multiqc", discover_multiqc())
cam = discover_camisim()
if cam:
    discovered.setdefault("camisim", cam)
nano = discover_nanosim()
if nano:
    discovered.setdefault("nanosim", nano)
    discovered.setdefault("simulator.py", nano)
art = discover_art()
if art:
    discovered.setdefault("art_illumina", art)

payload = build_install_config(
    root=root,
    python_path=python_path,
    version=PACKAGE_VERSION,
    existing=existing,
    discovered_tools=discovered,
    ncbi_email=os.environ.get("NCBI_EMAIL", ""),
    genomes_default=genomes,
    processed_default=_store_processed or processed or samovar_database,
    extra_genome_dirs=kept_libs,
    extra_path=path_extra if isinstance(path_extra, list) else [path_extra] if path_extra else [],
    samovar_database=samovar_database,
    taxdump=taxdump,
    bash=shutil.which("bash") or "",
    cxx=(cxx_compiler() or shutil.which("g++") or ""),
    r_path=shutil.which("R") or "",
    conda_prefix=os.environ.get("CONDA_PREFIX") or "",
    conda_sidecars=sidecars,
)
write_config(payload)
try:
    from samovar.tool_spec import TESTED_TOOL_VERSIONS, version_mismatch_rows
    ci = os.environ.get("CI", "").strip().lower() in {"1", "true", "yes"}
    noninteractive = os.environ.get("SAMOVAR_UPDATE_SHELL", "1") == "0" or ci
    rows = version_mismatch_rows(payload)
    for name, found, tested, lazy in rows:
        print(
            f"WARNING: {name} version {found} != tested/previous {tested}."
        )
        if lazy:
            print(f"  lazy-install: {lazy}")
        if noninteractive:
            print("  Continuing without reinstall (CI / non-interactive).")
            continue
        try:
            ans = input(
                f"Install exact {name} {tested}? [y/N] (n = keep {found}): "
            ).strip().lower()
        except EOFError:
            ans = "n"
        if ans in {"y", "yes"} and lazy:
            print(f"  run: {lazy}")
            import subprocess
            subprocess.call(lazy, shell=True)
except Exception as exc:
    print("Tool version check skip:", exc)
try:
    from samovar.sparsedossa2 import register_sparsedossa2_tools, sparsedossa2_available
    if sparsedossa2_available():
        register_sparsedossa2_tools()
except Exception as exc:
    print("SparseDOSSA2 config skip:", exc)
from samovar.paths import user_config_path, write_install_config_pointer
cfg_path = user_config_path()
pointer = write_install_config_pointer(cfg_path, root=Path(root))
user_cfg = Path(os.environ["USER_CFG_DIR"])
user_cfg.mkdir(parents=True, exist_ok=True)
email = os.environ.get("NCBI_EMAIL", "")
dirs = [str(Path(root) / "bin"), str(Path(python_path).parent)]
path_export = ":".join(dirs + ["$PATH"])
conda_lib = ""
prefix = os.environ.get("CONDA_PREFIX") or ""
if prefix and Path(prefix, "lib").is_dir():
    conda_lib = f'export LD_LIBRARY_PATH="{prefix}/lib${{LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}}"\n'
env_path = user_cfg / "env"
# Do not clobber a runtime NCBI_EMAIL; the saved install value is only the default.
env_path.write_text(
    f'export NCBI_EMAIL="${{NCBI_EMAIL:-{email}}}"\n'
    f'export SAMOVAR_ROOT="{root}"\n'
    f'export SAMOVAR_CONFIG="{cfg_path}"\n'
    f'export SAMOVAR_TAXDUMP="{payload.get("genomes", {}).get("taxdump") or taxdump}"\n'
    f'export PYTHON_PATH="{python_path}"\n'
    f'export PATH="{path_export}"\n'
    f"{conda_lib}",
    encoding="utf-8",
)
print("")
print(f"Wrote config: {cfg_path}")
if pointer:
    print(f"Wrote pointer: {pointer}")
print(f"Wrote {env_path} PATH with {len(dirs)} tool bin dir(s)")
print("")
print(
    format_install_report(
        payload=payload,
        previous=previous_raw,
        previous_path=str(cfg_path),
    )
)
PY

ASK_STATUS=0
if [ "$INSTALL_ASK" = "1" ]; then
    if [ "$ASK_NO_CHECK" = "1" ]; then
        export SAMOVAR_INSTALL_ASK_NO_CHECK=1
    fi
    "$PYTHON_PATH" -m samovar.install_ask || ASK_STATUS=$?
fi

echo ""
echo "Note: bulky genome caches should not live under \$HOME (quota)."
echo "  Genome downloads use genomes.samovar_database (default: the config directory /genomes)."
echo "  Override with SAMOVAR_DATABASE, SAMOVAR_GENOMES, or SAMOVAR_PROCESSED_GENOMES."
echo "  Each \`samovar exec\` pins XDG_CACHE_HOME to \$out_dir/.cache for non-genome caches."
echo "  Shared library: SAMOVAR_DATABASE=/scratch/... ./install.sh"
echo "  data/test_genomes is truncated (ISS/CI only), never an NCBI substitute."

BIN_DIR="$ROOT/bin"
UPDATE_SHELL="${SAMOVAR_UPDATE_SHELL:-1}"
if [ -n "${CI:-}" ] || [ "${SAMOVAR_UPDATE_SHELL:-}" = "0" ]; then
    UPDATE_SHELL=0
fi

EXISTING_SAMOVAR="$(command -v samovar 2>/dev/null || true)"
if [ -n "$EXISTING_SAMOVAR" ]; then
    EXISTING_DIR="$(cd "$(dirname "$EXISTING_SAMOVAR")" && pwd)"
    if [ "$EXISTING_DIR" != "$BIN_DIR" ]; then
        echo "Warning: another samovar is already on PATH: $EXISTING_SAMOVAR"
        echo "This install is $BIN_DIR/samovar."
        if [ "$UPDATE_SHELL" != "0" ]; then
            echo "Switching to SAMOVAR_UPDATE_SHELL=0 (no ~/.bashrc or PATH edits)."
            UPDATE_SHELL=0
        fi
    fi
fi

if [ "$UPDATE_SHELL" != "0" ]; then
    case ":$PATH:" in
        *":$BIN_DIR:"*) ;;
        *)
            export PATH="$BIN_DIR:$PATH"
            echo "Added $BIN_DIR to PATH for this session"
            ;;
    esac
    if [ -f "${HOME}/.bashrc" ]; then
        if ! grep -Fq "$BIN_DIR" "${HOME}/.bashrc"; then
            echo "export PATH=\$PATH:${BIN_DIR}" >> "${HOME}/.bashrc"
            echo "Added ${BIN_DIR} to PATH in ~/.bashrc"
        fi
    fi
else
    echo "Shell/PATH edits skipped (SAMOVAR_UPDATE_SHELL=0 or another samovar on PATH)."
    echo "Load this install with: source $USER_CFG_DIR/env"
fi

if [ -n "${CONDA_PREFIX:-}" ] && [ -d "${CONDA_PREFIX}/lib" ]; then
    export LD_LIBRARY_PATH="${CONDA_PREFIX}/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
fi

echo "Running install smoke test..."
SMOKE_FAIL=0
"$PYTHON_PATH" -c "from samovar.paths import smoke_test; p=smoke_test();
print('\\n'.join('  WARN: '+x for x in p) or '  samovar.paths.smoke_test: ok');
raise SystemExit(1 if p else 0)" || SMOKE_FAIL=1
"$PYTHON_PATH" -c "import samovar; print('  import samovar: ok')" || SMOKE_FAIL=1
"$PYTHON_PATH" -c "from samovar.viz_annotation import require_viz_backend; print('  viz backend:', require_viz_backend())" || {
    echo "ERROR: cnsplots (preferred) or altair is required for pipeline plots."
    echo "Re-run ./install.sh or: $PYTHON_PATH -m pip install 'cnsplots>=0.6.0' altair"
    exit 1
}
if command -v iss >/dev/null 2>&1 || [ -x "$PY_BIN/iss" ]; then
    echo "  iss: $(command -v iss 2>/dev/null || echo "$PY_BIN/iss")"
else
    echo "ERROR: iss CLI is required (tried pip install insilicoseq)."
    exit 1
fi
if command -v snakemake >/dev/null 2>&1 || [ -x "$PY_BIN/snakemake" ]; then
    echo "  snakemake: $(snakemake --version 2>/dev/null | head -1 || echo found)"
else
    echo "ERROR: snakemake is required (tried pip install snakemake)."
    echo "Or: conda install -c bioconda snakemake-minimal"
    exit 1
fi
if [ ! -f "$ROOT/workflow/annotators/Snakefile" ]; then
    echo "  workflow: MISSING"; SMOKE_FAIL=1
fi
if [ "$SMOKE_FAIL" != "0" ]; then
    echo "Smoke test reported missing pieces (see above). Core Python package may still work."
else
    echo "Smoke test passed."
fi

rebuild_citations

print_install_status

if ! install_agent_harness; then
    echo "Warning: IDE harness was not installed. Preserve any local edits, then retry ./skills_install.sh --ide NAME."
fi

if [ "$INSTALL_ASK" = "1" ] && [ "$ASK_STATUS" != "0" ]; then
    echo "Ask smoketest did not pass. See the examples/smoketest report above."
fi
echo "Installation completed successfully!"
echo "Config: $SAMOVAR_CONFIG"
if [ -f "$ROOT/build/config_path" ]; then
    echo "Pointer: $ROOT/build/config_path -> $(tr -d '[:space:]' < "$ROOT/build/config_path")"
fi
if [ -f "$ROOT/build/config.json" ] && [ "$(realpath -m "$ROOT/build/config.json" 2>/dev/null || echo "$ROOT/build/config.json")" != "$(realpath -m "$SAMOVAR_CONFIG" 2>/dev/null || echo "$SAMOVAR_CONFIG")" ]; then
    echo "Mirror:  $ROOT/build/config.json"
fi
echo "Use NCBI_EMAIL=$NCBI_EMAIL (export it in new shells, or: source $USER_CFG_DIR/env)"
echo "Custom config location: SAMOVAR_CONFIG=/path/config.json ./install.sh"
echo "Shared/HPC install without PATH edits: SAMOVAR_UPDATE_SHELL=0 ./install.sh"
