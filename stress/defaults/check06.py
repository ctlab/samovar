"""Small decision checks independent of the panel outcomes."""
from itertools import product
import pandas as pd

from compare06 import compare


def test_limits():
    rows = []
    for block, arm in product([1, 2], [(200, 1000000), (200, 100000), (100, 1000000)]):
        k, d = arm
        rows.append(dict(index=block, block=block, cap=k, depth=d, input_pairs=20000,
                         accuracy=0.8 - (.008 if d < 1000000 else 0), l1=.2,
                         rare=.9 - (.08 if k == 100 else 0), seconds=d, cpu=d, represented=k))
    df = pd.DataFrame(rows)
    by, score, _ = compare(df, [.01, .02, .05])
    assert len(by) == 6 and len(score) == 3
    assert set(zip(score.cap[score.eligible], score.depth[score.eligible])) == {
        (200, 1000000), (200, 100000)}
    _, strict, _ = compare(df, [0, 0, 0])
    assert strict.eligible.sum() == 1
    _, relaxed, _ = compare(df, [.01, .02, .10])
    assert relaxed.eligible.all()


if __name__ == "__main__":
    test_limits()
