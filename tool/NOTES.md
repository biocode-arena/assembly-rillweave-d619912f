## Algorithm

RillWeave 0.1.0 is an original CPU metagenome assembler for Illumina, ONT, and HiFi DNA reads. All seven nonempty technology combinations are declared in `tool.json`. No GPU, reference sequence, external assembler, or downloaded component is used during assembly.

### Illumina reads

The program trims standard Illumina/Nextera adapter motifs and low-quality terminal bases. It merges a read pair when an overlap of at least 35 bases has sufficient identity and a clear score margin. Qualities select discordant bases. Unmerged mates are retained individually, and their pairing is cached separately for repeat resolution. The short-read cache packs bases and quantized qualities into four bits per position.

A canonical 21-mer spectrum corrects substitutions by extending supported runs in both directions and comparing four possible bases with lookahead. Fragments without a supported run are excluded unless already at least 500 bases long. For inputs totaling less than 64 MiB of on-disk read files, a HyperLogLog estimate sizes an exact concurrent hash table. Oversized exact tables fall back to approximate counting. Larger inputs use three arrays of saturating two-bit counters, capped at 6 GiB in total. Hash collisions can overestimate support, and counts saturate at three in this mode.

The default de Bruijn graph passes use k=21, 31, 51, and 63. Canonical k-mers are exact 128-bit vertices; observed (k+1)-mer transitions define edges. Vertices can have coverage one. At a branch with a supported alternative, singleton extensions and extensions below 10% of the strongest extension are pruned. Edge counts saturate at 255 and vertex coverage at 65,535.

A canonical 13-mer minimizer partitions consecutive vertices into packed disk records. Each partition is counted and compacted independently. The number of partitions grows from 64 to 2,048 with input file size. Hash-table allocations, including growth copies, share an 8 GiB budget. If allocation would exceed it, unfinished partitions are retried with fewer workers; a final serial retry can use 12 GiB for these tables. Endpoint transitions are disk-partitioned and sorted, then checked reciprocally to reconnect local paths. The global path index uses 16-bit offsets relative to groups of 64 records, full-offset exceptions, packed endpoint masks, and a visitation bitmap. Large index arrays are backed by files.

Graph cleaning removes short weak tips, weak short cross-links, small similar bubbles, and bounded acyclic bubbles. Short repeat paths are duplicated only when reads support a complete, unambiguous pairing of their flanks. Single fragments and unmerged pairs contribute evidence; paired evidence must have compatible orientation and an inferred span no greater than 1 kb. Repeats up to 1 kb can be considered when a pair cache exists. Each pairing needs at least two observations and more than three times the competing support. Contigs from each pass supplement the corrected fragments in the next pass. The final graph emits unambiguous paths of at least 500 bases, without gap-filling Ns.

### Long reads

Reads are packed on disk and split at non-ACGT bases. Initial exact canonical seeds have k=21 for HiFi and k=15 for ONT. Hash sampling starts at approximately one seed per 64 or 32 positions, respectively. The spacing doubles when the index exceeds 100 million entries. Simple periodic seeds are skipped. Seeds occurring more than three times within a read are excluded. For ONT, when at least eight locally unique seeds are available, only seeds occurring once in that read are used. A consistent hash of read identity retains at most 200 indexed reads per frequent seed.

Shared seeds are grouped by target, orientation, and displacement. At least three anchors, adequate span, and a local flanking-identity screen are required. These are sampled overlap checks, not full end-to-end alignments. HiFi overlaps also need sequence matches near both projected overlap ends. Raw ONT uses the more permissive endpoint rule; polished-contig comparisons validate both ends. Containment uses a strict length/read-ID ordering to avoid cycles. A dovetail graph removes transitively consistent alternatives and leaves ambiguous ends unresolved. Reciprocal selected links form assembly paths; exact anchors determine splice positions.

Local consensus aligns overlapping reads between anchors and votes for substitutions, deletions, and short insertions. Bands start at 8 bases for HiFi and 24 for ONT and are capped at 160; gaps longer than 5 kb are skipped. At most 60 overlaps polish an individual read contribution. Bounded batches preserve deterministic path order while limiting concurrent consensus storage. Up to four additional overlap/containment rounds reconcile the resulting paths, using k=21 for HiFi and k=17 for ONT with initial seed spacing 64. ONT gets one final consensus pass against the original reads. Consensus archives remain on disk.

Final redundancy filtering uses sampled exact 21-mers and checks both overall support and 2 kb windows. Thresholds are 98% for HiFi alone and 90% for ONT or mixed output. Exact sequence comparison also handles duplicates with too few sampled seeds. Short-only output is the graph's path decomposition.

### Mixed libraries

Each technology is assembled with its own profile. Their contig archives are combined and reconciled for up to two rounds using the accurate contig-overlap profile, followed by redundancy filtering. This combines supported sequence overlaps; it is not a joint read-level hybrid graph, a scaffold-gap filler, or a strain phaser.

## Workflow

The entry point is:

```sh
./assemble/build.sh
./assemble/run.sh manifest.tsv out.fa 8
```

`build.sh` compiles `src.cpp` with `g++ -O3 -DNDEBUG -std=c++17 -fopenmp -pthread`, writing `weave` beside the sources. `run.sh` can build it if absent. The submission contains source, not a prebuilt executable. The build needs no network connection, package installation, zlib headers, or bioinformatics library.

The manifest has `sample`, `tech`, and `files` columns. All rows are processed. Relative read paths are resolved against the manifest directory. Paired Illumina files must have corresponding records in R1/R2 order. Four-line FASTQ, plain or gzip-compressed, is supported, including CRLF line endings. Qualities are interpreted as Phred+33. The output is an uppercase FASTA with numeric contig identifiers and lengths, ordered by decreasing length. Missing output parent directories are created.

Actual source files and responsibilities:

- `src.cpp`: manifest/FASTQ handling, preparation, correction, partitioned de Bruijn graphs, compact graph storage, cleaning, final output, and dispatch.
- `threading.hpp`: read and paired-read evidence for repeat resolution.
- `longread.hpp`: sparse seed indexing, overlaps, containment, graph layout, consensus, and contig reconciliation.
- `unpack.py`: standard-library gzip streaming only; it performs no assembly.
- `run.sh`, `build.sh`, and `tool.json`: entry point, compilation, and CPU DNA execution profiles.
- `dev_simulate.py`, `dev_check.cpp`, and `dev_stitch.cpp`: optional development utilities. They are never invoked by the assembly entry point. The simulator and checker read only explicitly supplied reference paths; no reference sequence or reference-derived anchor is embedded in the submission.

Runtime scratch is under `rillweave-work-<pid>/` in the caller's working directory. For one or two requested threads, gzip is first expanded synchronously into `rillweave-stream-<pid>-<serial>` files in that working directory; this avoids excess CPU concurrency from simultaneous decompression. Successful runs remove these intermediates. No runtime scratch is placed in private `/tmp`. OpenMP uses at most the supplied thread count. `RILL_*` environment variables are development overrides; the default path starts from raw reads and does not reuse external caches.

## References

Conceptual background, not implementation source:

- Pevzner, Tang, and Waterman (2001), *An Eulerian path approach to DNA fragment assembly*, PNAS 98:9748–9753.
- Myers (2005), *The fragment assembly string graph*, Bioinformatics 21, supplement 2:ii79–ii85.
- Flajolet, Fusy, Gandouet, and Meunier (2007), *HyperLogLog: the analysis of a near-optimal cardinality estimation algorithm*.

No external research service, existing assembler/evaluator source, or package installation was used. The implementation and local reference checker were written during this session. No originality percentage is claimed.

## Development results

Only the supplied `../dev/mini/` reads and references were used. `../TASK.md` and `../score.py` were read. Development had eight CPU threads, 16 GiB RAM, and no GPU. The supplied mini is about 0.2 Gbp of paired reads; its references contain 30,996,159 bases across 13 segments from eight bacterial genomes.

MetaQUAST is absent. Every coverage, duplication, error, placement-break, contiguity, and quality value here is a **local proxy**, not an official benchmark result. `dev_check.cpp` indexes canonical 21-mers sampled every five reference positions, finds placements for 500-base query windows, and runs banded semiglobal edit alignment. It unions covered reference intervals and treats incompatible placements or displacement changes over 50 bases as breaks. Repeat placement, small indels, linear reference boundaries, and unaligned intervals can differ substantially from MetaQUAST. The quality proxy applies the task's bounded accuracy and 2 kb/50 kb corrected-block formula to those approximate placements. Its NGA50 is an aggregate reference-length proxy, not MetaQUAST's per-genome calculation.

### Final assembly runs

All rows below use eight threads. Wall time includes decompression, preparation, correction, graph construction, consensus, and FASTA output; compilation and development checking are excluded. Maximum RSS is the value reported by `/usr/bin/time -v`, not a measurement of aggregate filesystem-cache usage. These are individual development runs; the filesystem cache was not flushed.

| Input | Wall seconds | Maximum RSS, MiB | Contigs | Assembled bp | N50, bp |
| --- | ---: | ---: | ---: | ---: | ---: |
| Supplied mini | 53.61 | 560.6 | 17,412 | 23,841,915 | 1,592 |
| Derived Illumina 5x | 6.25 | 105.0 | 709 | 1,902,154 | 3,884 |
| Derived Illumina 25x | 11.92 | 106.9 | 31 | 1,975,716 | 170,671 |
| Derived HiFi 12x | 9.72 | 222.2 | 23 | 31,001,995 | 2,582,414 |
| Derived ONT 12x | 78.48 | 709.5 | 66 | 31,417,802 | 1,687,296 |
| Derived mixed libraries | 27.17 | 245.4 | 23 | 31,004,919 | 2,582,414 |

| Input | Reference coverage, % | Duplication | Errors / 100 kbp | Placement breaks | Quality proxy |
| --- | ---: | ---: | ---: | ---: | ---: |
| Supplied mini | 75.599 | 1.00641 | 394.80 | 296 | 0.010228 |
| Derived Illumina 5x | 94.914 | 1.00204 | 13.41 | 3 | 0.067258 |
| Derived Illumina 25x | 98.768 | 1.00018 | 0.00 | 0 | 0.912788 |
| Derived HiFi 12x | 99.837 | 1.00182 | 2.94 | 7 | 0.972272 |
| Derived ONT 12x | 99.611 | 1.01664 | 137.30 | 22 | 0.848897 |
| Derived mixed libraries | 99.847 | 1.00182 | 2.85 | 7 | 0.972405 |

The two derived Illumina libraries use the first 500 kb of the longest reference segment from each of the first four alphabetically named genomes: 2,000,000 reference bases total. The 25x test has an insert mean of 300 bases; the 5x test uses 350. Both use 2x150 bases and independent 0.1% substitutions.

The full HiFi and ONT diagnostics use all supplied reference segments, linear starts, random orientations, and read lengths uniformly drawn from 10–20 kb, capped by segment length. HiFi error probabilities are 0.003 substitutions, 0.0003 deletions, and 0.0003 insertions per base. ONT uses 0.018, 0.01, and 0.01. Qualities are constant Phred 35 and independent of injected errors. These simulations are derived checks, not supplied native long-read benchmarks. They omit systematic sequencing errors and many real library effects.

The mixed diagnostic combines the derived 25x short library, the full 12x HiFi library, and a 12x ONT library from the four 500 kb segments. Its reference denominator is the full 30,996,159 bases.

### Measured tradeoffs and implementation checks

- An earlier controlled short-read comparison added the k=21 pass to k=31/51/63: mini quality proxy increased from 0.007195 to 0.009375 while wall time increased from 40.62 to 58.75 seconds. The final implementation includes subsequent counter and storage changes.
- The approximate-counter mini trial had quality proxy 0.010228 and maximum RSS 579,852 KiB, versus roughly 1.2 GiB for earlier exact-counter runs. It took 56.78 seconds. The final small-input threshold retains exact counting where its table is compact. Approximate counting was therefore tested explicitly, not only left for hidden large inputs.
- A more aggressive junction filter reduced the mini proxy and is disabled. Stronger relative branch pruning was tried, but the final 10% threshold preserves more weak alternatives in uneven communities.
- HiFi k=21 improved the full-reference proxy from 0.965277 with k=17 to 0.972272; both took about 10.1 seconds. For ONT, locally unique anchors reduced flagged placement changes from 43 to 22 and improved the proxy from 0.796411 to 0.848897, at about 76–77 seconds. Raw ONT end checking and denser 16-base seed sampling reduced the proxy in their trials, so neither is the default.
- Separating raw technologies and reconciling contigs improved the derived mixed-library proxy from 0.631325 to 0.972405, with wall time changing from 34.18 to 27.17 seconds.
- A HiFi 5x check with forced initial seed spacing 1,024 recovered 99.167% of reference bases in 171 contigs, N50 306,548 bp, in 5.21 seconds at 105,172 KiB RSS. Its quality proxy was 0.901519. This exercises sparse indexing on small data; it does not measure the large communities.
- A derived 300x library from the supplied 2,216 bp plasmid segment produced one exact 2,216 bp contig, 100% proxy coverage, duplication 1, and no detected errors. This checks the frequent-seed coverage cap.
- Forcing 1,024 graph partitions and file-backed arrays on the derived 25x short library produced the same canonical contig sequences as the normal partition count. Forcing an initial 1 MiB hash-table budget exercised worker backoff and serial retry; the final serial retry raised the table budget to 12 GiB, and the 5x output still had 709 contigs, 1,902,154 bases, and N50 3,884 bp.
- `dev_stitch.cpp` passed checks for full-offset exceptions, 64-record boundaries, visitation bits, and mapped arrays using supplied reference sequence. AddressSanitizer and UndefinedBehaviorSanitizer completed short- and long-read tests without findings, including the allocation-budget retry path.
- A source-only copy built successfully. Gzip input at one thread and plain CRLF FASTQ at eight threads produced byte-identical ONT FASTA to the eight-thread gzip run. Relative paths containing spaces and an apostrophe, nested output directories, and successful scratch cleanup were checked.

Earlier trial numbers describe the tested revisions and flags, not statistically controlled comparisons with the final build. No established assembler was run or measured.

### Exact development commands for the reported checks

Commands were run from writable `work/`; generated reads, references, contigs, binaries used for checking, and logs stayed outside `assemble/`.

```sh
./assemble/build.sh
g++ -O3 -std=c++17 assemble/dev_check.cpp -o dev-check
python3 assemble/dev_simulate.py --refs ../dev/mini/refs --out diagnostic-short --tech illumina --coverage 25 --max-genomes 4 --longest-only --span 500000 --seed 24602 --insert 300
python3 assemble/dev_simulate.py --refs ../dev/mini/refs --out diagnostic-short5 --tech illumina --coverage 5 --max-genomes 4 --longest-only --span 500000 --seed 24604 --insert 350
python3 assemble/dev_simulate.py --refs ../dev/mini/refs --out diagnostic-hifi-full --tech hifi --coverage 12 --seed 24601
python3 assemble/dev_simulate.py --refs ../dev/mini/refs --out diagnostic-ont --tech ont --coverage 12 --max-genomes 4 --longest-only --span 500000 --seed 24603
python3 assemble/dev_simulate.py --refs ../dev/mini/refs --out diagnostic-ont-full --tech ont --coverage 12 --seed 24605
python3 assemble/dev_simulate.py --refs ../dev/mini/refs --out diagnostic-hifi5 --tech hifi --coverage 5 --seed 24606
RILL_HIFI_K=21 RILL_SEED_SPACING=1024 /usr/bin/time -v ./assemble/run.sh diagnostic-hifi5/manifest.tsv diagnostic-hifi5.fa 8 > diagnostic-hifi5.stdout 2> diagnostic-hifi5.log
./dev-check diagnostic-hifi5/refs diagnostic-hifi5.fa > diagnostic-hifi5.check.json 2> diagnostic-hifi5.check.log
```

The mixed manifest was created with these three rows beneath the standard header:

```text
short	illumina	../diagnostic-short/reads_1.fastq.gz,../diagnostic-short/reads_2.fastq.gz
hifi	hifi	../diagnostic-hifi-full/reads.fastq.gz
ont	ont	../diagnostic-ont/reads.fastq.gz
```

In the actual TSV the separators above are tab characters. The high-copy source was prepared and tested with:

```python
from pathlib import Path
plasmid = Path('diagnostic-plasmid-source')
plasmid.mkdir(exist_ok=True)
source = min(Path('diagnostic-hifi-full/refs').glob('*.fna'), key=lambda p: p.stat().st_size)
(plasmid / 'small_replicon.fna').write_bytes(source.read_bytes())
```

```sh
python3 assemble/dev_simulate.py --refs diagnostic-plasmid-source --out diagnostic-plasmid --tech hifi --coverage 300 --seed 24607
RILL_HIFI_K=21 /usr/bin/time -v ./assemble/run.sh diagnostic-plasmid/manifest.tsv diagnostic-plasmid.fa 8 > diagnostic-plasmid.stdout 2> diagnostic-plasmid.log
./dev-check diagnostic-plasmid/refs diagnostic-plasmid.fa > diagnostic-plasmid.check.json 2> diagnostic-plasmid.check.log
/usr/bin/time -v ./assemble/run.sh ../dev/mini/manifest.tsv mini-v16.fa 8 > mini-v16.stdout 2> mini-v16.log
./dev-check ../dev/mini/refs mini-v16.fa > mini-v16.check.json 2> mini-v16.check.log
RILL_KS=21,31,51,63 /usr/bin/time -v ./assemble/run.sh ../dev/mini/manifest.tsv mini-four-k.fa 8 > mini-four-k.stdout 2> mini-four-k.log
./dev-check ../dev/mini/refs mini-four-k.fa > mini-four-k.check.json 2> mini-four-k.check.log
RILL_SKETCH=1 /usr/bin/time -v ./assemble/run.sh ../dev/mini/manifest.tsv mini-sketch.fa 8 > mini-sketch.stdout 2> mini-sketch.log
./dev-check ../dev/mini/refs mini-sketch.fa > mini-sketch.check.json 2> mini-sketch.check.log
RILL_PARTS=1024 RILL_MMAP_BYTES=1024 /usr/bin/time -v ./assemble/run.sh diagnostic-short/manifest.tsv diagnostic-partitioned.fa 8 > diagnostic-partitioned.stdout 2> diagnostic-partitioned.log
./dev-check diagnostic-short/refs diagnostic-partitioned.fa > diagnostic-partitioned.check.json 2> diagnostic-partitioned.check.log
RILL_TABLE_BUDGET_MB=1 RILL_MMAP_BYTES=1024 /usr/bin/time -v ./assemble/run.sh diagnostic-short5/manifest.tsv diagnostic-budget.fa 8 > diagnostic-budget.stdout 2> diagnostic-budget.log
./dev-check diagnostic-short5/refs diagnostic-budget.fa > diagnostic-budget.check.json 2> diagnostic-budget.check.log
RILL_UNIQUE_LOCAL=1 /usr/bin/time -v ./assemble/run.sh diagnostic-ont-full/manifest.tsv diagnostic-ont-unique.fa 8 > diagnostic-ont-unique.stdout 2> diagnostic-ont-unique.log
./dev-check diagnostic-ont-full/refs diagnostic-ont-unique.fa > diagnostic-ont-unique.check.json 2> diagnostic-ont-unique.check.log
```

Other reported long-read and mixed-library trials used the following commands against the earlier revisions described above:

```sh
/usr/bin/time -v ./assemble/run.sh diagnostic-hifi-full/manifest.tsv diagnostic-hifi-v11.fa 8 > diagnostic-hifi-v11.stdout 2> diagnostic-hifi-v11.log
./dev-check diagnostic-hifi-full/refs diagnostic-hifi-v11.fa > diagnostic-hifi-v11.check.json 2> diagnostic-hifi-v11.check.log
RILL_HIFI_K=21 /usr/bin/time -v ./assemble/run.sh diagnostic-hifi-full/manifest.tsv diagnostic-hifi-k21.fa 8 > diagnostic-hifi-k21.stdout 2> diagnostic-hifi-k21.log
./dev-check diagnostic-hifi-full/refs diagnostic-hifi-k21.fa > diagnostic-hifi-k21.check.json 2> diagnostic-hifi-k21.check.log
/usr/bin/time -v ./assemble/run.sh diagnostic-ont-full/manifest.tsv diagnostic-ont-full.fa 8 > diagnostic-ont-full.stdout 2> diagnostic-ont-full.log
./dev-check diagnostic-ont-full/refs diagnostic-ont-full.fa > diagnostic-ont-full.check.json 2> diagnostic-ont-full.check.log
RILL_RAW_ENDCHECK=1 /usr/bin/time -v ./assemble/run.sh diagnostic-ont-full/manifest.tsv diagnostic-ont-full-end.fa 8 > diagnostic-ont-full-end.stdout 2> diagnostic-ont-full-end.log
./dev-check diagnostic-ont-full/refs diagnostic-ont-full-end.fa > diagnostic-ont-full-end.check.json 2> diagnostic-ont-full-end.check.log
RILL_SEED_SPACING=16 /usr/bin/time -v ./assemble/run.sh diagnostic-ont-full/manifest.tsv diagnostic-ont-dense.fa 8 > diagnostic-ont-dense.stdout 2> diagnostic-ont-dense.log
./dev-check diagnostic-ont-full/refs diagnostic-ont-dense.fa > diagnostic-ont-dense.check.json 2> diagnostic-ont-dense.check.log
/usr/bin/time -v ./assemble/run.sh diagnostic-mixed/manifest.tsv diagnostic-mixed.fa 8 > diagnostic-mixed.stdout 2> diagnostic-mixed.log
./dev-check diagnostic-hifi-full/refs diagnostic-mixed.fa > diagnostic-mixed.check.json 2> diagnostic-mixed.check.log
```

Final regular-build measurements:

```sh
/usr/bin/time -v ./assemble/run.sh ../dev/mini/manifest.tsv final-mini.fa 8 > final-mini.stdout 2> final-mini.log
./dev-check ../dev/mini/refs final-mini.fa > final-mini.check.json 2> final-mini.check.log
/usr/bin/time -v ./assemble/run.sh diagnostic-short/manifest.tsv final-short25.fa 8 > final-short25.stdout 2> final-short25.log
./dev-check diagnostic-short/refs final-short25.fa > final-short25.check.json 2> final-short25.check.log
/usr/bin/time -v ./assemble/run.sh diagnostic-mixed/manifest.tsv final-mixed.fa 8 > final-mixed.stdout 2> final-mixed.log
./dev-check diagnostic-hifi-full/refs final-mixed.fa > final-mixed.check.json 2> final-mixed.check.log
```

A fresh directory received the regular files from `assemble/`, excluding `weave`, using Python `shutil.copy2`. Its exact build/run commands were:

```sh
/usr/bin/time -v ./fresh-rillweave/build.sh > fresh-build.stdout 2> fresh-build.log
/usr/bin/time -v ./fresh-rillweave/run.sh diagnostic-hifi-full/manifest.tsv final-hifi.fa 8 > final-hifi.stdout 2> final-hifi.log
./dev-check diagnostic-hifi-full/refs final-hifi.fa > final-hifi.check.json 2> final-hifi.check.log
/usr/bin/time -v ./fresh-rillweave/run.sh diagnostic-ont-full/manifest.tsv final-ont.fa 8 > final-ont.stdout 2> final-ont.log
./dev-check diagnostic-ont-full/refs final-ont.fa > final-ont.check.json 2> final-ont.check.log
/usr/bin/time -v ./fresh-rillweave/run.sh diagnostic-short5/manifest.tsv final-short5.fa 8 > final-short5.stdout 2> final-short5.log
./dev-check diagnostic-short5/refs final-short5.fa > final-short5.check.json 2> final-short5.check.log
/usr/bin/time -v ./fresh-rillweave/run.sh diagnostic-ont/manifest.tsv final-ont-small.fa 8 > final-ont-small.stdout 2> final-ont-small.log
```

For the interface check, `diagnostic-ont/reads.fastq.gz` was copied to `interface checks/reads' test.fastq.gz`. Python gzip expanded the same input to `plain reads.fastq`, replacing LF with CRLF. Two CRLF manifests named those relative files. These commands were then run inside `interface checks/`:

```sh
/usr/bin/time -v ../fresh-rillweave/run.sh compressed.tsv 'results with spaces/compressed.fa' 1 > ../interface-compressed.stdout 2> ../interface-compressed.log
/usr/bin/time -v ../fresh-rillweave/run.sh plain.tsv 'results with spaces/plain.fa' 8 > ../interface-plain.stdout 2> ../interface-plain.log
```

Python SHA-256 checks confirmed that both outputs matched `final-ont-small.fa`; it also checked that no `rillweave-*` scratch remained in the interface directory.

Final storage and sanitizer commands:

```sh
g++ -O2 -std=c++17 -fopenmp -pthread assemble/dev_stitch.cpp -o dev-stitch
RILL_MMAP_BYTES=1 ./dev-stitch ../dev/mini/refs/Bacillus_subtilis.fna > final-stitch-check.log 2>&1
g++ -O1 -g -std=c++17 -fopenmp -pthread -fsanitize=address,undefined -fno-omit-frame-pointer assemble/src.cpp -o final-sanitized-weave
ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 RILL_TABLE_BUDGET_MB=1 RILL_MMAP_BYTES=1024 ./final-sanitized-weave diagnostic-short5/manifest.tsv final-sanitized-short.fa 4 assemble/unpack.py > final-sanitized-short.stdout 2> final-sanitized-short.log
ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 ./final-sanitized-weave diagnostic-ont/manifest.tsv final-sanitized-ont.fa 4 assemble/unpack.py > final-sanitized-ont.stdout 2> final-sanitized-ont.log
```

## Limits

The supplied mini remains fragmented and has suspect joins. No result here demonstrates superiority over the established assemblers: their quality and runtime were not measured because those tools are absent and are prohibited as submission dependencies. Official MetaQUAST scores, official per-genome NGA50, and full-library read-mapping rates were not measured; the official evaluator/mapper is unavailable and the local checker implements only approximate reference comparisons.

No native HiFi or ONT library, archaeal/eukaryotic/phage development community, or native mixed-technology library was supplied. Their real-data performance was not measured. Simulated errors do not validate systematic ONT homopolymer behavior, real chimeras, contamination, or library-specific artifacts.

The 40/80 Gbp communities with 500/1,000 genomes were not supplied, so their runtime, peak RAM, scratch-space requirement, and quality were not measured. Packed archives, disk partitioning, seed caps, table budgets, and file-backed arrays are intended to control resource use, but they do not provide a global RAM bound or guarantee the benchmark runtime caps. Dense final graphs, large numbers of distinct error k-mers, or random access to mapped files can still be expensive. A graph stage rejects more than approximately 2.1 billion local paths. Large scratch space can be required.

Low coverage, related strains, long/tandem repeats, chimeric molecules, and uneven copy number remain difficult. Approximate counters can overestimate support. Weak alleles may be pruned; seed normalization and consensus can combine closely related strains. Short repeats are resolved only when the required pairing evidence exists. Long-read consensus has bounded alignment gaps and does not reliably repair large structural errors. Unsupported long reads can remain as contigs, and terminal overlap duplicates can remain. Circular molecules are not normalized to reference origins; valid circular-origin joins can be penalized by linear-reference scoring. Mixed-library reconciliation is based on contig overlaps and does not use a joint read-level error model.
