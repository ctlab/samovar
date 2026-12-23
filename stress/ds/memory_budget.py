"""Linux CPU benchmark for predict_taxid; use PYTHONPATH to select a checkout."""

import csv
import hashlib
import json
import os
import resource
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path


# 512 MiB is a fixed sizing reference, not a limit on the process.
# A separate process for each measurement avoids sharing the RSS high-water mark.
CLASS_COUNTS = (32, 256)
ROUNDS = 3
CASES = {"full": (1024, None), "85%": (435, None), "70%": (358, None), "85%+cap": (435, 2048)}


def measure(classes, case):
    import numpy as np
    import pandas as pd
    from sklearn.ensemble import RandomForestClassifier
    from samovar import memory
    from samovar.reprofiling import predict_taxid

    limit, cap = CASES[case]
    if memory.memory_limit_mb() != limit:
        raise RuntimeError(f"Expected {limit} MiB; check Slurm/cgroup limits")
    rng = np.random.default_rng(42)
    labels = np.tile(np.arange(1, classes + 1), 8)
    train = pd.DataFrame({"length": labels + rng.integers(1, 10, len(labels))})
    model = RandomForestClassifier(n_estimators=5, max_depth=6, n_jobs=1, random_state=42)
    model.fit(train, labels)
    n = 65536
    frame = pd.DataFrame({
        "seq": np.arange(n).astype(str), "sample": np.arange(n) % 4,
        "length": rng.integers(1, classes + 10, n),
    }, index=pd.RangeIndex(10000, 10000 + n))
    blocks = []
    predict = model.predict

    def record(block):
        blocks.append(len(block))
        return predict(block)

    model.predict = record
    start = time.perf_counter()
    result = predict_taxid(frame, model_path=model)
    elapsed = time.perf_counter() - start
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
    pd.testing.assert_frame_equal(result[frame.columns], frame)
    if list(result.columns) != [*frame.columns, "taxid_SAMOVAR", "taxid_SAMOVAR_confidence"]:
        raise ValueError("Unexpected output schema")
    if sum(blocks) != n or max(blocks) != min(n, memory.proba_chunk_rows(classes, 1)):
        raise ValueError(f"Unexpected prediction batches: {blocks}")
    # Include the index, column names, data types, labels and exact float values.
    digest = hashlib.sha256(str(list(result.dtypes.items())).encode())
    digest.update(pd.util.hash_pandas_object(result, index=True).values.tobytes())
    return dict(classes=classes, case=case, budget_mib=limit, cap=cap, blocks=len(blocks),
                max_rows=max(blocks), seconds=round(elapsed, 4), peak_mib=round(peak, 1),
                digest=digest.hexdigest())


def benchmark():
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    env.pop("SAMOVAR_RFC_CORRECTION", None)
    writer = None
    for classes in CLASS_COUNTS:
        expected = None
        for _ in range(ROUNDS):
            for case, (limit, cap) in CASES.items():
                env["SAMOVAR_MEM_MB"] = str(limit)
                env["SAMOVAR_PREDICT_CHUNK"] = str(cap or "")
                cmd = [sys.executable, str(Path(__file__).resolve()), str(classes), case]
                row = json.loads(subprocess.check_output(cmd, env=env, text=True))
                if expected is not None and row["digest"] != expected:
                    raise ValueError(f"Prediction results changed: {classes} classes, {case}")
                expected = row["digest"]
                if writer is None:
                    writer = csv.DictWriter(sys.stdout, fieldnames=row.keys())
                    writer.writeheader()
                writer.writerow(row)
                sys.stdout.flush()


def compare_revisions(baseline, candidate):
    """Check all rounds and budgets, ignoring host-specific timings and RSS."""
    expected = {}
    for path in (baseline, candidate):
        counts = Counter()
        with open(path, newline="") as stream:
            for row in csv.DictReader(stream):
                classes, case = int(row["classes"]), row["case"]
                counts[classes, case] += 1
                digest = row["digest"]
                if not digest or digest != expected.setdefault(classes, digest):
                    raise ValueError(f"{path}: prediction mismatch for {classes} classes, {case}")
        if counts != {(n, case): ROUNDS for n in CLASS_COUNTS for case in CASES}:
            raise ValueError(f"{path}: incomplete or unexpected benchmark cases")


if __name__ == "__main__":
    if len(sys.argv) == 1:
        benchmark()
    elif sys.argv[1] == "--compare":
        compare_revisions(*sys.argv[2:])
    else:
        print(json.dumps(measure(int(sys.argv[1]), sys.argv[2])))
