# NanoHIV-DR: Nanopore HIV-1 Drug Resistance Analysis Pipeline

NanoHIV-DR is a [Nextflow](https://www.nextflow.io/) pipeline for profiling HIV-1
drug resistance from Oxford Nanopore sequencing of the *pol* gene. It takes raw
POD5 signal (or basecalled FASTQ), performs quality control, host-read removal,
reference-guided alignment and depth-aware consensus calling, interprets
resistance with the [Stanford HIVdb](https://hivdb.stanford.edu/) algorithm at
both the consensus and read level, and generates per-sample clinical reports and
a run-level summary. Every process runs inside a pinned container for
reproducibility.

The pipeline reports the protease (PR), reverse transcriptase (RT) and integrase
(IN) regions of *pol*. **Integrase (INSTI) interpretation has not yet been
analytically validated and is flagged as experimental in the reports; it should
not be used for clinical decision-making until validated.**

> **Resistance interpretation runs online.** Stages 1 is fully offline, but the
> Stanford HIVdb interpretation in Stage 2 queries the Stanford HIVdb web service
> through SierraPy and therefore **requires an internet connection**.

---

## Workflow overview

The pipeline runs in two stages, separated by a user checkpoint at which sample
metadata are added. It accepts **either** raw POD5 signal (which it basecalls and
demultiplexes with Dorado) **or** already-basecalled FASTQ (which skips Dorado).

```mermaid
flowchart TB
    A["1 · Input: POD5 (raw) or FASTQ (basecalled)"]

    subgraph S1["STAGE 1 — Sequence processing (offline)"]
        direction TB
        B["2 · Basecalling — Dorado (POD5 only)"]
        C["3 · Demultiplexing — Dorado (POD5 only)"]
        D["4 · Host-read removal — SanitizeMe<br/>optional: --skip_sanitize<br/>vs human_g1k_v37 (GRCh37)"]
        E["5 · Quality & length filtering — NanoQ"]
        F["6a · Alignment — minimap2 to HXB2 pol<br/>primary alignments, MAPQ >= 20"]
        G["7a · Consensus — iVar<br/>depth-aware majority consensus"]
        H["6b · Codon frequencies — CodFreq"]
        B --> C --> D --> E
        E --> F --> G
        E --> H
    end

    CP(["CHECKPOINT · add sample metadata<br/>metadata_template.tsv to metadata.tsv"])

    subgraph S2["STAGE 2 — Clinical reporting (requires internet)"]
        direction TB
        V["8 · Metadata validation<br/>consensus IDs match metadata"]
        I["9a · Stanford HIVdb, consensus<br/>SierraPy (online service)"]
        J["9b · Stanford HIVdb, By-Reads<br/>SierraPy (online service)"]
        R["Reports: per-sample .docx<br/>+ run-level summary (TSV / HTML)"]
        V --> I --> R
        V --> J --> R
    end

    A --> B
    A -. "FASTQ skips steps 2-3" .-> E
    G --> CP
    CP --> V
    H -. "codon-frequency files" .-> J
```

**Stage 1 — `consensus`** turns raw signal into consensus sequences and
codon-frequency files: basecalling and demultiplexing (Dorado), optional
host-read removal (SanitizeMe), quality/length filtering (NanoQ), then two
parallel arms — reference-guided alignment to HXB2 *pol* (minimap2, primary
alignments with MAPQ ≥ 20) with depth-aware majority consensus calling (iVar),
and codon-frequency analysis (CodFreq). It ends at a **checkpoint**, writing a
combined `consensus.fasta` and a `metadata_template.tsv` for you to complete.

**Stage 2 — `report`** turns consensus sequences + completed metadata into
interpreted outputs: metadata/consensus identifier validation, Stanford HIVdb
interpretation of the consensus sequences and of the CodFreq files (By-Reads),
subtype assignment, per-sample clinical reports (`.docx`), and a run-level
summary (a multi-sample resistance matrix as TSV and an HTML overview linking to
each report).

---

## Requirements

You need just two things on the host; every bioinformatics tool (Dorado,
minimap2, samtools, iVar, NanoQ, CodFreq, SierraPy, …) is inside the container.

1. **A container engine** — [Docker](https://www.docker.com/products/docker-desktop/)
   on a workstation, or **Singularity/Apptainer** on an HPC. Select it at run time
   with a profile (see below).
2. **Nextflow** (≥ 23.04):
   ```bash
   curl -s https://get.nextflow.io | bash
   sudo mv nextflow /usr/local/bin/
   ```

A container engine **must** be selected with a profile — the pipeline aborts with
a clear message if none is given.

---

## Quick start

The simplest path uses the **pre-built, version-pinned images** published to the
GitHub Container Registry (no local build needed) and the **bundled example
data**. This quick test skips host removal, so it needs no human reference and no
Dorado model:

```bash
nextflow run Tully-Lab/NanoHIV-DR -r v1.0.0 -profile test,docker
```

On an HPC, swap the engine profile:

```bash
nextflow run Tully-Lab/NanoHIV-DR -r v1.0.0 -profile test,singularity
```

That runs Stage 1 on two public amplicon samples and writes
`results_test/05_consensus/consensus.fasta`. To then generate the reports and the
run-level summary (this step needs internet for Stanford HIVdb):

```bash
nextflow run Tully-Lab/NanoHIV-DR -r v1.0.0 -profile docker \
    --stage report \
    --consensus results_test/05_consensus/consensus.fasta \
    --metadata results_test/05_consensus/metadata_template.tsv \
    --outdir results_test
```

### Container images

The defaults in `nextflow.config` point at the public GHCR images, so
`-profile docker` pulls them automatically:

- `ghcr.io/tully-lab/nanohiv-dr:1.0.0` — main pipeline image
- `ghcr.io/tully-lab/nanohiv-dr:report-1.0.0` — reporting image

These are built for `linux/amd64` (several dependencies, including the Dorado
binary, are x86_64-only). On Apple Silicon they run under emulation; `-profile
docker` sets `--platform linux/amd64` automatically.

To build locally instead of pulling (e.g. to change the Dorado version), see
[Building the images locally](#building-the-images-locally).

---

## Running on your own data

### Stage 1 — consensus (from POD5)

```bash
nextflow run Tully-Lab/NanoHIV-DR -r v1.0.0 -profile docker \
    --stage consensus \
    --pod5 data/pod5 \
    --outdir results \
    --dorado_model "$PWD/dna_r10.4.1_e8.2_400bps_sup@v5.2.0"
```

Host removal is **on by default** and needs the human reference (see
[Reference data](#reference-data)). For targeted *pol* amplicons, which are
typically >95% viral, you can skip it and avoid the multi-GB genome:

```bash
nextflow run Tully-Lab/NanoHIV-DR -r v1.0.0 -profile docker \
    --stage consensus --pod5 data/pod5 --outdir results --skip_sanitize \
    --dorado_model "$PWD/dna_r10.4.1_e8.2_400bps_sup@v5.2.0"
```

If your reads are **already basecalled**, supply FASTQ instead of POD5 (exactly
one of `--pod5` / `--fastq` is required); this skips Dorado and needs no model:

```bash
nextflow run Tully-Lab/NanoHIV-DR -r v1.0.0 -profile docker \
    --stage consensus --fastq 'data/*.fastq' --outdir results
```

Stage 1 writes, in `results/05_consensus/`: `consensus.fasta`,
`consensus_manifest.tsv`, and `metadata_template.tsv` (one row per sample).

### Complete the metadata

Open `results/05_consensus/metadata_template.tsv` and fill it in. **Do not change
the `sample_id` column** — it must match the consensus FASTA headers, and Stage 2
stops if they do not match. The other columns (`patient_id`, `age`, `sex`,
`date`) are free text. The file can keep any name; pass it to `--metadata`.

### Stage 2 — report

```bash
nextflow run Tully-Lab/NanoHIV-DR -r v1.0.0 -profile docker \
    --stage report \
    --consensus results/05_consensus/consensus.fasta \
    --metadata metadata.tsv \
    --outdir results
```

Stage 2 writes the per-sample clinical reports (`.docx`), the subtype table, the
run-level summary (`run_summary.tsv`, `run_summary.html`) and the HIVdb JSON
results under `results/`.

> **Confidentiality.** Clinical reports may contain several fields that, in
> combination, could identify an individual. Handle them accordingly.

---

## Reference data

The small HIV references (`HXB2-pol` and its index, `HIV1.json`) are included
under `references/HIV/`. Two large inputs are **not** shipped and are only needed
for specific paths:

**Human reference genome** — only when host removal is enabled (the default; not
needed with `--skip_sanitize`). Place it at `references/Human/human_g1k_v37.fasta`:

```bash
mkdir -p references/Human
wget -O references/Human/human_g1k_v37.fasta.gz \
  'ftp://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/reference/human_g1k_v37.fasta.gz'
gunzip references/Human/human_g1k_v37.fasta.gz
```

(See also the [SanitizeMe](https://github.com/jiangweiyao/SanitizeMe) project.)

**Dorado basecalling model** — only for POD5 input. Download the model and point
`--dorado_model` at the resulting directory (not a bare model name):

```bash
dorado download --model dna_r10.4.1_e8.2_400bps_sup@v5.2.0
```

### GPU basecalling

Dorado basecalling is much faster on a GPU. On a CUDA host, pass GPU device
selection through to Dorado with `--device` (e.g. `--device 'cuda:0'`); the
default `auto` uses a GPU when one is available and falls back to CPU otherwise.
GPU use requires the host to expose its NVIDIA runtime to the container
(`nvidia-container-toolkit`); CPU basecalling works everywhere but is slower.

---

## Key parameters

| Parameter | Default | Description |
| --- | --- | --- |
| `--stage` | *(required)* | `consensus` (Stage 1) or `report` (Stage 2) |
| `--pod5` | – | Directory of POD5 files (Stage 1) |
| `--fastq` | – | Basecalled FASTQ input, alternative to `--pod5` |
| `--consensus` | – | Consensus FASTA (Stage 2) |
| `--metadata` | – | Completed metadata TSV (Stage 2) |
| `--outdir` | `results` | Output directory |
| `--dorado_model` | `dna_r10.4.1_e8.2_400bps_sup@v5.2.0` | Path to the downloaded Dorado model directory |
| `--kit_name` | `SQK-NBD114-96` | Nanopore barcoding kit |
| `--skip_sanitize` | `false` | Skip SanitizeMe host-read removal (no human reference needed) |
| `--min_quality` / `--min_length` / `--max_length` | 15 / 800 / 1200 | NanoQ read filtering. The 800–1200 nt window suits ~1 kb *pol* amplicons; **near-full-length (~3 kb) amplicons are discarded unless you widen it** (e.g. `--max_length 12000`, as in the `test` profile) |
| `--min_mapq` / `--sam_exclude_flags` | 20 / 2308 | minimap2/samtools alignment filtering (primary alignments, MAPQ ≥ 20) |
| `--ivar_min_quality` / `--ivar_threshold` / `--ivar_min_depth` | 15 / 0.5 / 20 | iVar consensus settings |
| `--reads_min_prevalence` / `--reads_mixture_rate` / `--reads_min_codon_reads` / `--reads_min_position_reads` | 0.10 / 0.02 / 1 / 50 | Stanford HIVdb By-Reads (read-level) interpretation thresholds |
| `--device` | `auto` | Dorado compute device (`auto`, `cpu`, `cuda:0`, …) |
| `--logo` | `null` | Optional laboratory logo image for report headers; omit for an unbranded header (no Docker rebuild needed) |
| `--threads` | 8 | Default CPU allocation for threaded processes |
| `--image` / `--report_image` | GHCR `:1.0.0` / `:report-1.0.0` | Container images (override to use locally built tags) |

Profiles: `-profile docker`, `-profile singularity` (engine, required) and
`-profile test` (bundled quick test). For help: `nextflow run main.nf --help`.

---

## Output layout

```
results/
├── 01_basecalled/     Dorado basecalled reads
├── 02_demultiplexed/  Dorado demultiplexed reads
├── 03_removehost/     SanitizeMe host-removed reads (if enabled)
├── 04_nanoq/          NanoQ quality/length-filtered reads
├── 05_consensus/      iVar consensus, consensus.fasta, metadata_template.tsv
├── 06_minimap2/       minimap2 alignments (BAM/BAI)
├── 07_codfreq/        CodFreq codon-frequency files
└── results_report/    Clinical reports (.docx), run_summary.tsv/html, HIVdb JSON, subtypes.tsv
```

Stage 1 processes use a retry-then-skip policy (retried up to `--max_retries`,
default 2; a sample that still fails is skipped so the batch completes). Skipped
samples are listed in `results/05_consensus/failed_samples.txt` and flagged with
a prominent `WARNING` at the checkpoint — **always check that file and the
execution report before treating a run as complete.** Add `-resume` to continue
an interrupted run without repeating finished work.

---

## Building the images locally

The images are built for `linux/amd64`. The Dorado binary is downloaded during
the build (pinned via the `DORADO_VERSION` build argument). From the repository:

```bash
docker buildx build --platform linux/amd64 -t nanohiv-dr-cpu:latest --load .
docker buildx build --platform linux/amd64 -f Dockerfile.report \
  -t nanohiv-dr-cpu:reportformatted --load .
```

Then run with your local tags:

```bash
nextflow run main.nf -profile docker \
    --image nanohiv-dr-cpu:latest \
    --report_image nanohiv-dr-cpu:reportformatted \
    ...
```

To pin a particular Dorado version, add `--build-arg DORADO_VERSION=1.3.0` to the
first build. The report image is versioned separately so that rebuilding the
reporting code and re-tagging it forces only the `REPORT` step to re-run under
`-resume`.

---

## Dependencies and citations

Pipeline and container dependencies (all pinned in the `Dockerfile` /
`requirements.txt`). Please cite the underlying tools alongside NanoHIV-DR.

| Tool | Version | Role | Reference |
| --- | --- | --- | --- |
| Nextflow | ≥ 23.04 | Workflow engine | Di Tommaso *et al.* 2017, *Nat Biotechnol* |
| Dorado | pinned (`DORADO_VERSION`) | Basecalling / demultiplexing | Oxford Nanopore Technologies — https://github.com/nanoporetech/dorado |
| SanitizeMe | pinned clone | Host-read removal | https://github.com/jiangweiyao/SanitizeMe |
| NanoQ | 0.10.0 | Read quality/length filtering | Steinig & Coin 2022, *J Open Source Softw* |
| minimap2 | 2.31 | Alignment | Li 2018, *Bioinformatics* |
| samtools | 1.24 | BAM handling | Danecek *et al.* 2021, *GigaScience* |
| iVar | 1.4.4 | Depth-aware consensus | Grubaugh *et al.* 2019, *Genome Biol* |
| CodFreq | pinned commit | Codon-frequency analysis | https://github.com/hivdb/codfreq |
| SierraPy / sierra-client | pinned commit | Stanford HIVdb interpretation | Liu & Shafer 2006, *Clin Infect Dis*; https://github.com/hivdb/sierra-client |
| seqtk, bcftools, pysam, fastp | pinned | Sequence utilities | respective projects |

Interpretation uses the online **Stanford HIV Drug Resistance Database (HIVdb)**
web service.

---

## License

Released under the [MIT License](LICENSE).

## Acknowledgement

We appreciate the contribution of Samantha Campbell, whose
[reporting workflow](https://github.com/centre-for-virus-research/UVRI-HIV-diagnostic-report)
was adapted with minor modifications for the clinical report generation. The
pipeline was developed in collaboration with the Medical Research Council (MRC)
Centre for Virus Research (CVR), Glasgow, to suit the needs of the Uganda Virus
Research Institute (UVRI).

## Citation

If you use NanoHIV-DR, please cite the software (Zenodo) and the preprint:

- Bugembe DL, Ssemwanga D, Kaleebu P, Tully DC. *NanoHIV-DR: a Nextflow pipeline
  for consensus- and read-level HIV-1 pol drug-resistance genotyping from Oxford
  Nanopore sequencing.* 2026. Zenodo. doi: [ADD ZENODO DOI]
- Software release: NanoHIV-DR v1.0.0, https://github.com/Tully-Lab/NanoHIV-DR

## Contact

Before opening a new issue, please check the existing issues first.

- 🐛 [Report a bug](https://github.com/Tully-Lab/NanoHIV-DR/issues/new?template=bug_report.md)
- 💡 [Request a feature](https://github.com/Tully-Lab/NanoHIV-DR/issues/new?template=feature_request.md)
- 🔎 [View existing issues](https://github.com/Tully-Lab/NanoHIV-DR/issues)
