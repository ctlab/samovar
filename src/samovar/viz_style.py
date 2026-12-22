"""Select renderers for an already computed plot, independently of scoring."""

from importlib import import_module
from pathlib import Path
from typing import Callable

# OPAL-style figures use Matplotlib, not the optional external OPAL scorer.
_BACKENDS = {"altair": "altair", "opal": "matplotlib", "cnsplots": "cnsplots"}


def add_viz_style_argument(parser):
    parser.add_argument(
        "--viz-style", nargs="+", action="extend", choices=list(_BACKENDS),
        help="Render one or more styles (default: first available). The opal style does not run OPAL.",
    )


def normalize_styles(value):
    if value is None:
        return None
    if isinstance(value, str):
        value = [value]
    if not isinstance(value, (list, tuple)) or not value or any(
        not isinstance(item, str) or item not in _BACKENDS for item in value
    ):
        raise ValueError(f"viz.style must contain one or more of: {', '.join(_BACKENDS)}")
    return list(dict.fromkeys(value))


def resolve_styles(value=None) -> list[str]:
    """Auto-select only on the rendering host; never silently drop an explicit style."""
    styles = normalize_styles(value)
    for style in styles or _BACKENDS:
        try:
            import_module(_BACKENDS[style])
        except ImportError as exc:
            if styles:
                raise RuntimeError(f"viz.style {style} requires {_BACKENDS[style]}") from exc
            continue
        if not styles:
            return [style]
    if not styles:
        raise RuntimeError("Visualization requires altair, matplotlib or cnsplots")
    return styles


def render_plot(stem: Path, styles: list[str], *, html: Callable, png: Callable) -> list[Path]:
    """Keep the original HTML and publication PNG names; isolate static themes."""
    written = []
    for style in styles:
        if style == "altair":
            path = Path(f"{stem}.html")
            html(path)
        else:
            import matplotlib as mpl

            mpl.use("Agg")
            with mpl.rc_context():
                if style == "cnsplots":
                    import cnsplots as cns

                    cns.setup_matplotlib()
                    path = Path(f"{stem}.png")
                else:
                    mpl.rcdefaults()
                    mpl.rcParams.update({"axes.spines.top": False, "axes.spines.right": False,
                                         "axes.titleweight": "bold", "axes.titlepad": 12})
                    path = Path(f"{stem}.opal.png")
                png(path)
        if path.is_file():
            written.append(path)
    return written
