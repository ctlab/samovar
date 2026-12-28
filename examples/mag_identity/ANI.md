# MAG identity by average nucleotide identity

Use the assembly homology mode with skani 0.4.0 available through the SAMOVAR
tool configuration or PATH. Supply both thresholds in percent. For example,
these are test settings for an existing input directory and assembly database.

```bash
samovar prepare -i READS -o RUN --assembly-test "assembly GTDB" \
  --mag-mode homology --mag-homology skani --mag-min-ani 97 --mag-min-af 70
samovar exec --directory RUN
```

The example values have no default or recommended status. The existing
tetranucleotide method remains the default. Mapping to a frozen catalog
(`map-initial`) does not use this selector.

## Matching rule

Process bins in stable filename order under the catalog lock. Compare a query
with the stored representative of each catalog ID and check the self hit.
Both aligned fractions must reach the requested minimum. A unique maximum
ANI among eligible hits reuses that ID. Multiple query bins may map to the
same ID, but never replace the representative. Equal best ANI across IDs,
a missing self hit, or high ANI with insufficient aligned fraction leaves
the assignment unresolved (empty ID). A supported query with no hit reaching
the ANI threshold gets a new ID. This is novelty relative to reported
skani hits in this catalog only. Short or fragmented bins can remain unresolved.
Reusing an ID across different catalogs has no biological meaning.

The assignment TSV leaves rms_z empty. Its .ani.tsv companion records the
method, thresholds, strongest eligible hit or rejected evidence, both aligned
fractions and the decision. For example, with the settings above, 99% ANI
over 90% and 10% is insufficient. Two 98% hits with 80% in both directions
are ambiguous. A unique 98% hit with 80% in both directions matches.

Use a fresh run when changing the matching method or thresholds. The run
catalog lives in `MAG/<assembly run name>/catalog.tsv`. IDs are stable
within that catalog. Parallel first-time builds can choose different
representatives because the first admitted bin becomes the representative.
For a custom TSV filename the adjacent directory is `<filename>.fastas`.
Rebuild older custom catalogs from the original bins. A shared legacy
`fastas/` directory cannot safely identify which TSV owns a representative.

To check the dependency before preparing a run, use
`samovar tools import -n skani --type mag_homology --exec-path /path/to/skani --pytest`.
The built-in MAG adapter calls this binary via its native distance command.
