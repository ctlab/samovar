#!/bin/bash
set -eu
for code in "$p"/src "$PWD"/src; do
 PYTHONPATH=$code python -u - <<'PY'
from samovar.table2iss import generate_reads_genome
from samovar.seqio import iter_fastq_records
import samovar
import tempfile
with tempfile.TemporaryDirectory() as loc:
 for length in (100,150):
  a,b=generate_reads_genome("data/test_genomes/meta/2886930.fna",loc+"/"+str(length),250,read_length=length,model="hiseq",cpus=1,seed=42)
  for f in (a,b):
   x=[len(s.strip()) for _,s,_,_ in iter_fastq_records(f)]
   print("OUT",samovar.__file__,length,len(x),min(x),max(x))
PY
done
