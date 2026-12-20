"""Render the three saved score families without invoking any scorers."""
import json
import logging
from pathlib import Path

import numpy as np
import pandas as pd

from samovar.scores import LEGACY_READ_R2, OPAL_DISPLAY, SCORE_COLUMNS, SCORE_DISPLAY, _RATE_COLUMNS
from samovar.stage_report import _SCORE_TABLES, current_score_table

STYLES = ('altair', 'opal', 'cnsplots')
_METRICS = {
    'quality_scores': (*SCORE_COLUMNS[4:], *SCORE_DISPLAY, *OPAL_DISPLAY, *_RATE_COLUMNS, LEGACY_READ_R2),
    'profile_quality_scores': ('precision', 'recall', 'f1', 'jaccard', 'r2', 'l1_norm', 'bray_curtis'),
    'binning_scores': ('ppv', 'sensitivity', 'f1', 'coverage', 'classified_at_rank'),
}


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
                                 figsize=(2.1 * len(matrix.columns), 1.2 + .32 * len(matrix)))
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
    """Invalidate only numbered pages belonging to these families and style."""
    if style not in STYLES:
        raise ValueError(f'Unknown viz.style: {style}')
    suffix = 'png' if style == 'cnsplots' else 'html'
    for family in families:
        for old in (Path(plots) / 'views' / style).glob(f'{family}-*.{suffix}'):
            if old.stem.removeprefix(f'{family}-').isdigit():
                old.unlink()


def invalidate_scores(plots, style, *families):
    """Keep previous CSVs for inspection, but don't redraw them as current."""
    failure = None
    unisolated = []
    for family in families:
        try:
            clear_views(plots, style, family)
        except OSError as exc:
            logging.getLogger(__name__).warning('Could not invalidate %s: %s', family, exc)
        source = Path(plots) / _SCORE_TABLES[family][0]
        assets = list(source.parent.glob('F1_*_mqc.json')) if family == 'quality_scores' else []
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


def render_scores(plots, style, families=_SCORE_TABLES):
    """Render by family, with separate scales for metrics such as R² and recall."""
    clear_views(plots, style, *families)
    plots = Path(plots)
    stage = plots.name.removesuffix('_annotations_plots')
    dest = plots / 'views' / style
    written = []
    for family in families:
        source = plots / _SCORE_TABLES[family][0]
        if not current_score_table(source):
            if source.is_file():
                logging.getLogger(__name__).warning('Skipping stale scores: %s', source)
            continue
        matrix = _matrix(source, family)
        suffix = 'png' if style == 'cnsplots' else 'html'
        if not matrix.empty:
            dest.mkdir(parents=True, exist_ok=True)
        for first in range(0, len(matrix), 24):
            page = matrix.iloc[first:first + 24]
            if page.empty:
                continue
            path = dest / f'{family}-{first // 24 + 1}.{suffix}'
            title = f'{stage} · {family} · {style}'
            if style == 'cnsplots':
                _static(page, title, path)
            else:
                _interactive(page, title, path, style == 'opal')
            written.append(path)
    return written


def publish_view(plots, style, family):
    """Optional decoration must not prevent publishing the numerical report."""
    source = Path(plots) / _SCORE_TABLES[family][0]
    source.with_suffix('.csv.failed').unlink(missing_ok=True)
    stale = source.with_suffix('.csv.stale')
    if stale.is_dir() and not stale.is_symlink():
        stale.rmdir()  # Only an empty, malformed marker can be cleared safely.
    else:
        stale.unlink(missing_ok=True)
    try:
        render_scores(plots, style, (family,))
    except Exception as exc:
        logging.getLogger(__name__).warning('Could not render %s (%s): %s', family, style, exc)
