"""Exercise the raw file size gate using loopback and disposable, opaque files."""
import csv
import gzip
from http.server import BaseHTTPRequestHandler, HTTPServer
from pathlib import Path
import sys
import time
import resource
import hashlib
import tempfile
from threading import Thread
from unittest.mock import patch

from samovar import genome_fetcher as gf


class Fixture(BaseHTTPRequestHandler):
    def do_HEAD(self):
        self.send_response(200)
        if self.server.known:
            self.send_header("Content-Length", str(len(self.server.payload)))
        self.end_headers()

    def do_GET(self):
        self.server.requests += 1
        self.do_HEAD()
        self.wfile.write(self.server.payload)


def run(root, server, out):
    url = f"http://127.0.0.1:{server.server_port}/fixture"
    writer = csv.writer(out)
    writer.writerow(["source", "bytes", "known", "cap_mib", "gets", "available", "requested", "actual", "reason", "sha256", "elapsed", "peak_kib"])
    for known, offset in [(True, -1), (True, 0), (True, 1), (False, 1)]:
        server.known = known
        n = 2**20 + offset
        server.payload = gzip.compress(b">fixture\nNNNN\n", mtime=0)
        server.payload += bytes(n - len(server.payload))
        for mode in ["new", "cache", "local"]:
            dest = root / str(known) / str(offset) / mode
            raw = dest / "raw"
            raw.mkdir(parents=True)
            start = time.perf_counter()
            server.requests = 0
            if mode != "new":
                ((raw if mode == "cache" else dest) / "562.fna.gz").write_bytes(server.payload)
            with patch.object(gf, "_assembly_ftp_path", return_value=url), \
                    patch.object(gf, "_assembly_doc_for_taxid", return_value=None), \
                    patch.object(gf, "_ncbi_raw_cache_dir", return_value=(raw, raw)), \
                    patch.object(gf, "_warn_existing_ncbi_gzip"), patch.object(gf, "ensure_genome_config"), \
                    patch.object(gf, "register_genome_dir"), patch.object(gf, "allow_test_genomes", return_value=False):
                found = gf.fetch_genome_raw("562", str(dest), "test@example.invalid", reuse=False,
                                            max_genome_mb=1, genome_skip_list=[], silent=True)
            reason = ("local" if mode == "local" else "raw_cache" if mode == "cache" else
                      "over_limit" if not found else "within_limit" if known else "unknown_size")
            writer.writerow([mode, n, known, 1, server.requests, bool(found), "562",
                             "562" if found else "", reason, hashlib.sha256(server.payload).hexdigest(),
                             time.perf_counter()-start, resource.getrusage(resource.RUSAGE_SELF).ru_maxrss])
            assert bool(found) == (mode != "new" or not known or offset <= 0)
            assert server.requests == int(mode == "new" and bool(found))
            if found:
                assert Path(found).read_bytes() == server.payload


if __name__ == "__main__":
    with HTTPServer(("127.0.0.1", 0), Fixture) as server, tempfile.TemporaryDirectory() as tmp:
        Thread(target=server.serve_forever, daemon=True).start()
        try:
            run(Path(tmp), server, sys.stdout)
        finally:
            server.shutdown()
