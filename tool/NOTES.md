# CodonTide — prokaryotic gene finder

CodonTide predicts protein-coding genes (CDS) from genomic DNA alone. It is a
self-trained, ORF-window gene finder written in C++17 (single source file,
OpenMP), with an interpolated codon Markov coding model, an
orientation-balanced nucleotide background, a structural genetic-code
detector, and GC-binned models for mixed/fragmented inputs.

## Algorithm

### Coding model
Sequences are encoded as 2-bit bases; codons are 6-bit symbols
(`b0<<4|b1<<2|b2`). The coding model is an interpolated context model (ICM)
over sense codons with Markov orders 0..3 (contexts = 0, 1, 2 or 3 preceding
codons in the same window). Per-parent interpolation probabilities mix
counts: `P_k = (1-lam_k) P_emp_k + lam_k P_{k-1}` with Witten-Bell-style
`lam_k = beta_k/(N_parent+beta_k)` (defaults beta = 1, 4, 16, add-alpha
smoothing alpha = 0.03). Model order is capped for small corpora (order 1
below 400 codons, order 2 below 3000). Order 3 parents are stored in a hash
map with dense fallback tables.

The background (null) model is by default the reverse-complement-balanced
mononucleotide composition (each base merged with its complement), evaluated
per codon as a sum over its three bases. RC-balancing is what keeps long
same-strand shadow ORFs on one-strand-packed phage genomes from being called.
Alternative backgrounds (nucleotide Markov orders 1/2, codon order-0/1 RC)
are selectable at runtime (`nul=0|10|20|1|2`) and were measured during
development (see Development results).

Score of a codon = log2 P_codon(coding ICM) - log2 P_background(codon), in
bits. Scores accumulate per ORF window.

### ORF windows, start choice, gene calls
For each strand, the sequence between consecutive in-frame stop codons forms
maximal ORF windows. Each window yields at most one gene: its stop codon,
with the start chosen as the in-frame ATG/GTG/TTG maximizing the suffix sum
of per-codon scores (computed by one backward scan per window). A
winner's-curse correction subtracts `scorr*sqrt(K)` bits from the region sum
for a region of K codons, since the best start is selected post hoc; a gene
is called when its length (>= 90 nt, stop included) and its corrected sum
and mean pass thresholds. Windows that touch a contig 5' edge and contain no
start codon are considered as partial (truncated) genes, trimmed to whole
codons; predictions always end at a real stop codon, so no row ever runs off
a contig end.

Candidate calls are then resolved greedily by descending mean score: a call
is dropped when more than 90% of its length is already covered by kept calls
on the contig (both strands, any frame). Exactly one row is emitted per
(contig, strand, stop).

### Self-training
Per model group (see below), training iterates four rounds: (1) bootstrap:
order-1 ICM trained on the longest ORF windows (>= 390 nt; at typical stop
density such windows are essentially never random), (2) order-2 ICM trained
on the calls of the previous round, (3) order-3 ICM on refreshed calls,
(4) final model + calls. Training corpora are capped (5 Mb per model, taken
strongest-first). The final call threshold on the mean score is
auto-calibrated: `tmean = max(0.55, rho * corpus mean)` with rho = 0.72, and
a sum threshold ftsum = 20; stage thresholds are looser. This iteration is a
hard-expectation EM: it converged well on the dev items and is the reason
absolute thresholds could be kept genome-independent.

### Genetic code (TGA=Trp/Gly, TAG=Gln in some phages)
The code is inferred, never given. First everything is scored under the
standard stops {TAA, TAG, TGA}. For every confident, overlap-resolved call
that ends at codon X in {TGA, TAG} (X-terminated calls >= 25, length >= 150),
CodonTide measures a stop-dip: mean per-codon score of the 12 codons before
X's position minus mean of the 12 codons 4-15 after it (stop codons and cold
context skipped; for this statistic only, the detection model trains its
corpora on full ORF windows so gene stretches cut by a false stop are still
trained, and uses the richer nucleotide-Markov-2 background to sharpen the
contrast). If X is a true stop, its following window starts in intergenic
sequence and the dip resembles that at TAA stops; if X is reassigned sense,
the following codons continue the same gene and the dip collapses. X is
declared sense when `dip(X) <= 0.55 * dip(TAA)` (TAA is the within-genome
control). The test is decided per contig for contigs >= 20 kb, else pooled
per GC bin (5% bins, >= 30 kb), else pooled over the file. Windows are then
re-enumerated under the chosen stop set and the full pipeline re-run.
TAA-as-only-stop variants {TAA, TAG}, {TAA, TGA}, {TAA} are supported by the
same two binary flags (covers codes 1/4/11/25 and TAG-reassigned viruses).

### Mixed and short contigs
Files above 6.2 Mb split contigs into GC bins of 5 percentage points; each
(binance, code flags) group trains its own null + ICM with its own bootstrap
windows, so metagenome-like files mixing several genomes get per-genome-ish
models without any external data. Groups whose bootstrap corpus is tiny
(< 3000 codons) fall back to a file-pooled model. Small files (complete
genomes, phages) use one model. Contigs shorter than any trainable signal
are still scored by their bin model; short contigs at bin boundaries mostly
land with their genome of origin because GC separates the source genomes.

## Workflow
Inputs: `genome.fna` FASTA (opaque contig names), thread count. Files:
- `genecaller/run.sh <genome.fna> <out.gff3> <threads>` — entry point;
  builds on demand if `bin/genecaller` is missing, then executes it.
- `genecaller/build.sh` — `g++ -O3 -march=x86-64 -std=c++17 -fopenmp
  -o bin/genecaller src/genecaller.cpp` (writes into its own directory).
- `genecaller/src/genecaller.cpp` — the whole tool (FASTA reader, code
  detection, window enumeration, ICM fit, scoring, overlap resolution,
  GFF3 writer).
Stages inside the binary: read FASTA -> reverse complements + GC -> windows
under standard code -> global bootstrap/EM rounds -> stop-dip code detection
(per contig / GC bin / file) -> re-enumerate windows -> GC-bin model groups
-> 4 EM rounds per group (parallel over contigs) -> final scoring ->
greedy overlap resolution -> tab-separated GFF3 rows `contig source CDS
start end score strand phase attributes` with the stop codon inside every
interval and lengths multiple of 3. Output: `out.gff3`. Intermediate scratch
files used only during development live outside `genecaller/` (in
`scratch/`).

## References
No published gene finder was called, linked, vendored or copied; the program
is original code implementing standard published concepts: interpolated
context Markov models for coding potential (Salzberg SL: Microbial gene
finders. Nucleic Acids Res. 2019; the ICM idea of Borodovsky/Minx, as used
by GeneMark/Glimmer), ORF scoring with start selection, and the notion of
alternative genetic codes (NCBI translation tables 4, 11, 25). Witten-Bell
backoff smoothing is used for interpolation. Besides these generic
publications no external references were consulted during development; no
database, no external genome and no hidden truth were used; all numeric
parameters are dev-set or self-trained only.

## Development results
Commands (from `work/`): `sh genecaller/build.sh`; evaluation with the
provided scorer on `dev/mini`: `python3 scratch/grid.py nul=0` (runs
`genecaller/run.sh dev/mini/<item>/genome.fna scratch/out/<item>/out.gff3 8`
per item and `score.score_one`). Measured with the 4-round EM, nul=0 (mean
over 5 dev items F1 = 0.766):

item  | F1    | P     | R     | note
------|-------|-------|-------|---------------------
i01   | 0.917 | 0.965 | 0.873 | bacterium GC 24.6%
i02   | 0.936 | 0.944 | 0.929 | bacterium+plasmids GC 26%
i03   | 0.873 | 0.821 | 0.931 | genetic code 4, detected
i04   | 0.641 | 0.702 | 0.589 | phage 40 kb, dense, one strand
i05   | 0.462 | 0.600 | 0.375 | phage 5.4 kb, 8 genes

Wall time (run.sh per item, 8 threads): 0.3-0.9 s per dev item (~0.65 Mb);
the whole 5-item evaluation takes ~4 s. Peak RAM measured indirectly: the
process is dominated by ~6 bytes/base plus per-model tables (order-2 dense
table ~1 MB, order-3 hash ~tens of MB per model); not separately profiled.
Background variants measured (mean dev F1): RC-mononucleotide 0.766,
nucleotide-Markov1 0.742, nucleotide-Markov2 0.737, codon-Markov backgrounds
0.45 (rejected; the sparse codon background inflated scores). These numbers
are on the 5 dev items only. The phage items show the remaining weakness
(shadow calls on one-strand-packed genomes and small-genome model noise).
Timing/accuracy on the hidden benchmark sets was not measured (no access to
their sequences or truth during development, by design).

## Limits
- The F1 metric matches exact stops; CodonTide never emits a stop-less
  prediction, so genes truncated at contig 3' ends are not predicted (per
  the scorer they are not countable), and 5'-truncated genes are predicted
  only when the remaining window scores above threshold.
- Code detection needs >= 25 confident calls terminated by the tested codon
  and >= 25 TAA-terminated controls; genomes below ~10-20 kb with heavy stop
  reassignment can be misdetected and then lose the genes cut by the false
  stop. Both-flag reassignments (e.g. TGA and TAG sense in one genome) are
  detected independently and supported.
- The bootstrap assumes long ORFs exist: extremely fragmented inputs
  (< ~1 kb contigs) train pooled bin models; if a bin mixes several genetic
  codes or codon usages, the group model is a compromise and start/stop
  calls degrade.
- Overlapping genes are limited by design: one call per window; a second
  gene that stops inside another gene's window on the same frame cannot be
  reported, and >90%-covered calls are dropped, which can delete genuinely
  nested same-strand short genes.
- Programmed frameshifts, multi-segment CDSs and pseudogenes are not modeled
  (not scored either).
- AT-rich intergenic sequence can still produce false positives above the
  auto-calibrated threshold (dev shadow rates 2-4% on bacteria, much higher
  on the small phage dev item i05).
- 20% invalid-row item failure: rows are always valid by construction
  (in-bounds, multiple of 3), but this relies on the FASTA names; contigs
  with identical first header words are merged by coordinate (scorer-side
  behavior), which the tool does not special-case.
- Runtime: linear in sequence length with a small constant; a 20 Mb contig
  file at 8 threads is expected to stay far below the 1 h cap. Worst-case
  O(n^2) overlap term is per contig and bounded by gene count, not file size.
- GPU: not used (CPU-only profile declared).
