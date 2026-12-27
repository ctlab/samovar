"""Measure one saved read-quality export in a fresh Linux process (see score_views.md)."""

import argparse
from pathlib import Path
import resource
from tempfile import TemporaryDirectory
from time import perf_counter


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=('legacy', 'default', 'double', 'all'))
    parser.add_argument('scores', type=Path, help='Small quality_scores.csv (up to 24 rows)')
    args = parser.parse_args()
    data = args.scores.read_bytes()
    with TemporaryDirectory() as work:
        plots = Path(work) / 'initial_annotations_plots'
        plots.mkdir()
        source = plots / 'quality_scores.csv'
        source.write_bytes(data)
        start = perf_counter()
        if args.case == 'legacy':
            import pandas as pd
            from samovar.scores import save_scores_altair, save_scores_barplot

            table = pd.read_csv(source)
            save_scores_barplot(table, plots / 'scores.png', title='Annotation quality')
            save_scores_altair(table, plots / 'scores.html')
            expected = {'scores.png', 'scores.html'}
        else:
            from samovar.score_views import render_scores

            styles = {'default': None, 'double': ['altair', 'opal', 'altair'],
                      'all': ['altair', 'opal', 'cnsplots']}[args.case]
            render_scores(plots, styles)
            expected = {f"views/{style}/quality_scores-1.{'png' if style == 'cnsplots' else 'html'}"
                        for style in styles or ['altair']}
        seconds = perf_counter() - start
        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
        pages = {str(p.relative_to(plots)): p for p in plots.rglob('*') if p.is_file() and p != source}
        if pages.keys() != expected or any(not p.stat().st_size for p in pages.values()):
            raise RuntimeError(f'Expected {expected}, found {list(pages)}')
        if source.read_bytes() != data:
            raise RuntimeError('Renderer modified the saved scores')
        print(f'{args.case},{len(pages)},{seconds:.3f},{peak:.1f}')


if __name__ == '__main__':
    main()
