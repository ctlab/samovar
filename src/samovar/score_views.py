"""Render the three saved score families without invoking any scorers."""
import json
import logging
from contextvars import ContextVar
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from samovar.scores import LEGACY_READ_R2, OPAL_DISPLAY, SCORE_COLUMNS, SCORE_DISPLAY, _RATE_COLUMNS
from samovar.stage_report import _SCORE_TABLES, current_score_table

# Commands report incomplete explicit exports after publishing all numeric tables.
_render_errors = ContextVar('score_render_errors', default=None)
STYLES = ('altair', 'opal', 'cnsplots')
_METRICS = {
    'quality_scores': (*SCORE_COLUMNS[4:], *SCORE_DISPLAY, *OPAL_DISPLAY, *_RATE_COLUMNS, LEGACY_READ_R2),
    'profile_quality_scores': ('precision', 'recall', 'f1', 'jaccard', 'r2', 'l1_norm', 'bray_curtis'),
    'binning_scores': ('ppv', 'sensitivity', 'f1', 'coverage', 'classified_at_rank'),
}


def selected_styles(style=None):
    """OPAL heatmaps use Altair too, not the external OPAL executable."""
    if style is None:
        from importlib.util import find_spec

        if find_spec('altair') is not None:
            return ['altair']
        if find_spec('cnsplots') is not None:
            return ['cnsplots']
        raise RuntimeError('Visualization requires altair or cnsplots. Reinstall with ./install.sh')
    names = style if isinstance(style, list) else [style]
    if not names or any(name not in STYLES for name in names):
        raise ValueError(f"viz.style must select from {', '.join(STYLES)}")
    return list(dict.fromkeys(names))


def _matrix(path, family):
    # In particular, samples '01', '1' and 'NA' must remain distinct strings.
    try:
        saved = pd.read_csv(path, dtype=str, keep_default_na=False)
    except pd.errors.EmptyDataError:
        return pd.DataFrame()
    table = _SCORE_TABLES[family][1](saved)
    metrics = [key for key in dict.fromkeys(_METRICS[family]) if key in table]
    ids = [key for key in ('stage', 'phase', 'annotator', 'tool', 'run_name', 'method', 'method_id',
                           'sample', 'sample_id', 'repeat_id', 'truth',
                           'read_type', 'ground_truth', 'truth_source', 'scorer', 'rank', 'unit',
                           'kind', 'taxonomy', 'taxonomy_version', 'basis', 'normalization',
                           'schema', 'reason', 'warning') if key in table]
    matrix = table[metrics].apply(pd.to_numeric, errors='coerce').replace([np.inf, -np.inf], np.nan)
    matrix.index = [f'{i + 1}. ' + ' | '.join(f'{key}={row[key]}' for key in ids if row[key])
                    for i, row in table.iterrows()]
    if not metrics and not table.empty and 'reason' in table:
        matrix['unavailable'] = np.nan
    return matrix


def _interactive(matrix, title, path, opal):
    import altair as alt

    data = matrix.rename_axis('identity').reset_index().melt('identity', var_name='metric', value_name='score')
    data['value'] = data.score.map(lambda x: 'NA' if pd.isna(x) else f'{x:.4g}')
    base = alt.Chart(data).encode(
        y=alt.Y('identity:N', sort=list(matrix.index), axis=alt.Axis(title=None, labelLimit=450)),
        tooltip=['identity:N', 'metric:N', 'value:N'],
    )
    if opal:
        marks = base.mark_rect().encode(color=alt.Color('score:Q', scale=alt.Scale(scheme='blues'), legend=None))
        text = base.mark_text(stroke='white', strokeWidth=2).encode(text='value:N') + base.mark_text().encode(text='value:N')
    else:
        marks = base.mark_circle(size=75).encode(x=alt.X('score:Q', title=None, scale=alt.Scale(zero=True)))
        text = base.transform_filter('!isValid(datum.score)').mark_text(text='NA')
    chart = (marks + text).properties(width=124, height=alt.Step(23)).facet(
        column=alt.Column('metric:N', sort=list(matrix.columns), title=None), title=title,
    ).resolve_scale(x='independent', color='independent')

    class ScriptJSON(json.JSONEncoder):
        def encode(self, obj):
            # Labels are arbitrary CSV data inside a script tag, not HTML.
            return super().encode(obj).replace('<', r'\u003c')

    path.write_text(chart.to_html(json_kwds={'cls': ScriptJSON}), encoding='utf-8')


def _static(matrix, title, path):
    from samovar.viz_annotation import _use_agg_backend
    _use_agg_backend()
    import cnsplots as cns
    import matplotlib.pyplot as plt

    with plt.rc_context():
        cns.setup_matplotlib()
        fig, axes = plt.subplots(1, len(matrix.columns), sharey=True, squeeze=False,
                                 figsize=(2.1 * len(matrix.columns), max(6, 1.2 + .32 * len(matrix))))
        try:
            for ax, metric in zip(axes[0], matrix):
                ax.set_title(metric, fontsize=8)
                ax.scatter(matrix[metric], np.arange(len(matrix)), s=15)
                for i in np.flatnonzero(matrix[metric].isna()):
                    ax.text(.5, i, 'NA', transform=ax.get_yaxis_transform(), ha='center', va='center')
            axes[0, 0].set_yticks(range(len(matrix)), matrix.index, parse_math=False)
            axes[0, 0].set_ylim(len(matrix) - .5, -.5)
            fig.suptitle(title, parse_math=False)
            fig.savefig(path, bbox_inches='tight', dpi=150)
        finally:
            plt.close(fig)


def clear_views(plots, style, *families):
    for page in _view_files(plots, style, *families):
        page.unlink()


def _view_files(plots, style, *families):
    """Invalidate only numbered pages belonging to these families and style."""
    for name in selected_styles(style):
        suffix = 'png' if name == 'cnsplots' else 'html'
        for family in families:
            for old in (Path(plots) / 'views' / name).glob(f'{family}-*.{suffix}'):
                if old.stem.removeprefix(f'{family}-').isdigit():
                    if old.is_file():
                        yield old


def invalidate_scores(plots, style, *families):
    """Keep previous CSVs for inspection, but don't redraw them as current."""
    failure = None
    unisolated = []
    for family in families:
        try:
            reset_views(plots, family)
        except OSError as exc:
            logging.getLogger(__name__).warning('Could not invalidate %s: %s', family, exc)
        source = Path(plots) / _SCORE_TABLES[family][0]
        assets = []
        if family == 'quality_scores':
            assets.extend(source.parent.glob('F1_*_mqc.json'))
            assets.extend(source.parent.glob('spearman_correlation*_mqc.json'))
        if source.is_file():
            assets.append(source)
        if not assets:
            continue
        marker = source.with_suffix('.csv.stale')
        try:
            if not marker.is_symlink():
                marker.write_text('No current scores\n')
        except OSError as exc:
            # No marker: preserve the old files outside the readers' glob.
            # The command must still fail, including on a read-only filesystem.
            failure = exc
            if not marker.exists():
                from tempfile import mkdtemp

                try:
                    archive = Path(mkdtemp(dir=source.parent, prefix='.stale-'))
                except OSError:
                    archive = None
                remaining = []
                for asset in assets:
                    if archive is not None:
                        try:
                            asset.rename(archive / asset.name)
                            continue
                        except OSError:
                            pass
                    remaining.append(str(asset))
                if remaining:
                    # Finish other families even if this directory is read-only.
                    failed = source.with_suffix('.csv.failed')
                    try:
                        if not failed.exists() and not failed.is_symlink():
                            failed.touch(exist_ok=False)
                    except OSError:
                        unisolated.extend(remaining)
    if unisolated:
        raise OSError('Could not isolate stale score files: ' + ', '.join(unisolated)) from failure
    if failure is not None:
        raise failure


def export_panel(path, draw, *, strict=False):
    """Never replace a panel with an incomplete or silently skipped export."""
    try:
        with TemporaryDirectory(dir=path.parent) as tmp:
            staged = Path(tmp) / path.name
            draw(staged)
            if not staged.is_file() or not staged.stat().st_size:
                raise RuntimeError(f'Missing export: {path.name}')
            staged.replace(path)
        return True
    except Exception as exc:
        if strict:
            raise
        logging.getLogger(__name__).warning('Could not render %s: %s', path.name, exc)
        errors = _render_errors.get()
        if errors is not None:
            errors.append(f'{path.name}: {exc}')
        return False


def _publish(page, staging, plots):
    target = plots / page.relative_to(staging)
    target.parent.mkdir(parents=True, exist_ok=True)
    return page.replace(target)


def _install_pages(staging, plots, pages, obsolete=()):
    """Commit a completed export; restore the old set on a partial rename."""
    targets = [plots / p.relative_to(staging) for p in pages]
    with TemporaryDirectory(dir=plots) as backup:
        saved, installed = {}, []
        try:
            for path in dict.fromkeys([*targets, *obsolete]):
                if path.is_file():
                    saved[path] = path.rename(Path(backup) / str(len(saved)))
            for page in pages:
                installed.append(_publish(page, staging, plots))
        except Exception:
            for page in installed:
                page.unlink(missing_ok=True)
            for path, previous in saved.items():
                previous.rename(path)
            raise
    return installed


def _draw_pages(plots, name, family, matrix):
    dest = plots / 'views' / name
    dest.mkdir(parents=True, exist_ok=True)
    suffix = 'png' if name == 'cnsplots' else 'html'
    stage = plots.name.removesuffix('_annotations_plots')
    title = f'{stage} · {family} · {name}'
    pages = []
    for first in range(0, len(matrix), 24):
        page = matrix.iloc[first:first + 24]
        path = dest / f'{family}-{first // 24 + 1}.{suffix}'
        if name == 'cnsplots':
            _static(page, title, path)
        else:
            _interactive(page, title, path, name == 'opal')
        pages.append(path)
    return pages


def render_scores(plots, style, families=_SCORE_TABLES):
    """Try every explicit export, or the first working default, on the same data."""
    plots = Path(plots)
    styles = STYLES if style is None else selected_styles(style)
    matrices = {}
    for family in families:
        source = plots / _SCORE_TABLES[family][0]
        if current_score_table(source):
            matrix = _matrix(source, family)
            if not matrix.empty:
                matrices[family] = matrix
        elif source.is_file():
            logging.getLogger(__name__).warning('Skipping stale scores: %s', source)
    errors, written = [], []
    for name in styles:
        try:
            if not matrices:
                clear_views(plots, name, *families)
                continue
            with TemporaryDirectory(dir=plots) as tmp:
                staging = Path(tmp) / plots.name
                pages = []
                for family, matrix in matrices.items():
                    pages.extend(_draw_pages(staging, name, family, matrix))
                pages = _install_pages(staging, plots, pages, _view_files(plots, name, *families))
        except Exception as exc:
            errors.append(f'{name}: {exc}')
            logging.getLogger(__name__).warning('Could not render %s (%s): %s', ', '.join(families), name, exc)
            continue
        if style is None:
            return pages
        written.extend(pages)
    if errors:
        raise RuntimeError('Incomplete score views: ' + '; '.join(errors))
    return written


def reset_views(plots, *families):
    """A new scoring pass supersedes generated pages in every format."""
    for page in _stage_files(plots, *families):
        page.unlink()


def _stage_files(plots, *families):
    yield from _view_files(plots, list(STYLES), *families)
    legacy = []
    if 'quality_scores' in families:
        legacy.extend(['scores.png', 'scores.html', 'F1_*.png', 'F1_*.html',
                       'spearman_correlation*.png', 'spearman_correlation*.html', 'spearman_correlation*.svg'])
    if 'profile_quality_scores' in families:
        legacy.append('profile_scores.png')
    for pattern in legacy:
        for page in Path(plots).glob(pattern):
            if page.is_file():
                yield page


def publish_view(plots, style, family, *, defer=False):
    """Optional decoration must not prevent publishing the numerical report."""
    source = Path(plots) / _SCORE_TABLES[family][0]
    source.with_suffix('.csv.failed').unlink(missing_ok=True)
    stale = source.with_suffix('.csv.stale')
    if stale.is_dir() and not stale.is_symlink():
        stale.rmdir()  # Only an empty, malformed marker can be cleared safely.
    else:
        stale.unlink(missing_ok=True)
    # A new numerical result invalidates its old pictures even if every
    # renderer fails. A style-only redraw does not pass through this path.
    reset_views(plots, family)
    try:
        if style is None:
            # The read table is followed by F1 and correlation matrices.
            if not defer:
                redraw_stage(Path(plots), None)
        else:
            render_scores(plots, style, (family,))
    except Exception as exc:
        logging.getLogger(__name__).warning('Could not render %s (%s): %s', family, style, exc)
        errors = _render_errors.get()
        if errors is not None:
            errors.append(f'{family}: {exc}')


def _saved_panels(plots, dest, styles, *, automatic=False):
    """Export full-mode matrices and table selection without running scorers."""
    from samovar.annotation_correlation import _save_altair_heatmap, _save_cns_heatmap
    from samovar.stage_report import table_selection_paths
    from samovar.viz_annotation import _altair_heatmap, _save_altair, _save_heatmap_png

    for pattern in ('F1_*_mqc.json', 'spearman_correlation*_mqc.json'):
        for source in plots.glob(pattern):
            stem = source.name.removesuffix('_mqc.json')
            from samovar.stage_report import _stale_score_table

            if _stale_score_table(plots / 'quality_scores.csv'):
                continue
            payload = json.loads(source.read_text())
            # The per-platform suffix appears only on the file, not the section name.
            if stem.startswith('F1_') and '.' in stem:
                base, platform = stem.rsplit('.', 1)
                if payload['section_name'].endswith(' — ' + base[3:]):
                    continue
            matrix = pd.DataFrame(payload['data'], columns=payload['xcats'], index=payload['ycats'])
            title = payload['section_name']
            axes = payload['pconfig']
            for ext in {'.png' if name == 'cnsplots' else '.html' for name in styles}:
                page = dest / (stem + ext)
                if stem.startswith('spearman'):
                    draw = _save_cns_heatmap if ext == '.png' else _save_altair_heatmap
                    draw(matrix, page, title)
                elif ext == '.png':
                    _save_heatmap_png(matrix, page, title, axes['xlab'], axes['ylab'], '', {}, False)
                elif matrix.size <= 2500:
                    _save_altair(_altair_heatmap(matrix, title, axes['xlab'], axes['ylab']), page)
                else:
                    raise ValueError(f'{stem} exceeds the 2500-cell HTML heatmap limit')
                if not page.is_file():
                    raise RuntimeError(f'Missing export: {page.name}')
    if plots.name == 'regenerated_annotations_plots':
        from samovar.table_scorers import current_table_views, write_table_score_plots

        for selection in table_selection_paths(plots.parent):
            if selection.is_file():
                payload = json.loads(selection.read_text())
                mirror = selection.parent / 'table_score_plots'
                if automatic and current_table_views(payload, mirror, plots, styles[0]):
                    return None
                write_table_score_plots(payload, dest, {'viz': {'style': styles}}, strict=True)
                return mirror


def redraw_stage(plots, style):
    """Prepare all replacements before removing current stage figures."""
    from shutil import copyfile

    from samovar.stage_report import table_selection_paths

    plots = Path(plots)
    if not plots.is_dir():
        if plots.name != 'regenerated_annotations_plots' or not any(
                p.is_file() for p in table_selection_paths(plots.parent)):
            return
        plots.mkdir(parents=True, exist_ok=True)
    failures = []
    candidates = STYLES if style is None else selected_styles(style)
    installed, formats = set(), set()
    old = set(_stage_files(plots, *_SCORE_TABLES))
    for candidate in candidates:
        ext = 'png' if candidate == 'cnsplots' else 'html'
        try:
            with TemporaryDirectory(dir=plots) as tmp:
                root = Path(tmp)
                dest = root / plots.name
                dest.mkdir()
                for filename, _ in _SCORE_TABLES.values():
                    if current_score_table(plots / filename):
                        copyfile(plots / filename, dest / filename)
                render_scores(dest, candidate)
                # Altair and OPAL share full-mode and TableScore HTML panels.
                mirror = None if ext in formats else _saved_panels(
                    plots, dest, [candidate], automatic=style is None)
                if mirror is not None:
                    # Both copies belong to the same run. Publish them together.
                    target = root / mirror.relative_to(plots.parent)
                    target.mkdir(parents=True, exist_ok=True)
                    for folder in (plots, mirror):
                        for suffix in ('png', 'html'):
                            old.update(folder.glob(f'TableScore_*.{suffix}'))
                    for page in dest.glob(f'TableScore_*.{ext}'):
                        copyfile(page, target / page.name)
                pages = [p for p in root.rglob('*') if p.suffix in {'.png', '.html', '.svg'} and p.is_file()]
                # Commit each requested style independently. Retire unrelated
                # old pages only once every requested export has succeeded.
                final = style is None or (candidate == candidates[-1] and not failures)
                obsolete = old - installed if final else _view_files(plots, candidate, *_SCORE_TABLES)
                installed.update(_install_pages(root, plots.parent, pages, obsolete))
                formats.add(ext)
                if final:
                    return
        except Exception as exc:
            if len(candidates) == 1:
                raise
            logging.getLogger(__name__).warning('Could not render %s (%s): %s', ', '.join(_SCORE_TABLES), candidate, exc)
            failures.append(f'{candidate}: {exc}')
    raise RuntimeError('Incomplete stage export: ' + '; '.join(failures))
