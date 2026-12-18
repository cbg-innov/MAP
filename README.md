# MAP — Metabarcoding Analysis Pipeline

MAP is a fully containerized metabarcoding pipeline that supports both **paired‑end** and **long‑read single‑end** data from the Illumina, Oxford Nanopore, and PacBio sequencing platforms. All tools (incl. R and Python packages) and reference databases are included in the container or are downloaded and set up automatically the first time MAP runs. MAP is customizable using command line flags and a parameters file designed to accommodate different barcode markers, UMIs, and primers, if desired. 

---

## Contents
- [What MAP does](#what-map-does)
- [How MAP works](#how-map-works)
- [Requirements](#requirements)
- [Quick start (run the included demo after Docker setup)](#to-install-map-quick-start-run-the-included-demo-after-docker-setup)
  - [Updating MAP](#updating-map)
  - [Demo data](#demo-data)
- [Run on your own data](#run-on-your-own-data)
- [Running paired-end reads?](#running-paired-end-reads)
- [Run with your own reference library](#run-with-your-own-reference-library)
- [Interactive container](#interactive-container)
- [Parameters](#parameters)
- [Outputs](#outputs)
- [Build the image yourself](#build-the-image-yourself)
- [Offline use & reusing the reference library](#offline-use--reusing-the-reference-library)
- [Running MAP on Galaxy](#running-map-on-galaxy)
- [Troubleshooting](#troubleshooting)
- [Citation](#citation)

---

## What MAP does
- MAP designates OTUs, taxonomy and BIN classifications for use with BOLD (Barcode of Life Data System) from one to several non-demultiplexed fastq.gz files. MAP handles demultiplexing, primer/UMI trimming, denoising/clustering, reference‑frame sequence correction (COI), chimera screening, contaminant removal, taxonomic assignment (SINTAX), and BOLD BIN matching.

- MAP was specifically developed for use with COI barcodes and for BIN assignment for direct output to BOLD.
---

## How MAP works

1. **Demultiplex & trim** — assign reads to samples; remove primers/UMIs (`cutadapt`, `seqkit`). Illumina reads are merged (`vsearch`).
2. **Per‑sample clustering** — denoise/cluster each sample into OTUs (`vsearch`); filter by *Min Reads per OTU*.
3. **Run‑wide clustering** — cluster per‑sample OTUs across the run into run‑wide OTUs.
4. **Chimera screening** — `vsearch --uchime_denovo`: on the run-wide OTUs for long reads (amplicons ≥ 200 bp). For paired-end reads it is done per sample, before the per-sample clustering in step 2.
5. **Sequence correction** (marker `COI-5P`, target length ≥ 500 bp) — reference‑frame indel/homopolymer correction to clean coding sequences. Since 1.2.1 the corrected sequences are used for every later step (taxonomy, contaminant removal, final tables, BIN matching).
6. **Taxonomy** — SINTAX assignment against the reference library.
7. **Contaminant removal** — negative‑control‑aware filtering + replicate‑support checks.
8. **BIN matching** (marker `COI-5P`, target length ≥ 300 bp) — match OTUs to BOLD BINs; a hit of 97.7% identity or more is a `BIN_MATCH`.
9. **Report** — Quarto renders the interactive HTML report; final tables written to Excel/TSV.
---


## Requirements
- Supported architectures: **linux/amd64** and **linux/arm64** (Apple Silicon).
- Disk space and memory. Large intermediate files may be created during runtime.
- [Docker](https://docs.docker.com/get-docker/) (Desktop or Engine). 

### Instructions for easy Docker setup
- There are many ways to get Docker up and running, including:

**Easiest Docker setup (Linux):**

``` bash
curl -fsSL https://get.docker.com | sh      # installs Docker Engine + compose plugin
sudo usermod -aG docker "$USER"             # so you don't need sudo
newgrp docker                               # apply group now (or just log out/in)
docker run hello-world                      # verify, no sudo
```

**Easiest Docker setup (Mac/Windows with WSL):**

- Download Docker Desktop from their website and follow their guidelines.
https://www.docker.com/products/docker-desktop/
---

## To install MAP: Quick start (run the included demo after Docker setup)
- **Runs the demo out of the box. Highly recommended.** With no arguments, MAP runs the bundled `PHAUS_1K` test dataset, so you can confirm the whole pipeline works before touching your own data.

**Note:** The instructions are meant to be run from the `<PATH>/workdir` directory, but can be run from any directory set up with the same structure: `compose.yaml`, with your fastq.gz and parameters.xlsx files in a `data` folder next to it. The demo itself needs only `compose.yaml`; its reads and parameters file are inside the image.

**Pull the image:** This installs MAP.
```bash
docker pull ghcr.io/cbg-innov/map:latest
```

### Updating MAP

MAP prints its version at the start of every run, writes it to `output/pipeline.log`, and tells you when a newer
release exists (`docker compose run --rm map bash /MAP/SCRIPTS/MAP.sh --version` prints it alone). To update, run once,
from any folder with a `compose.yaml`:
```bash
docker compose pull
```
Every `compose.yaml` on your machine uses the same image, so one pull updates all of them.

**To stay on one version** (e.g. to repeat an analysis exactly), set `MAP_VERSION` in a file named `.env` next to
`compose.yaml`; the next run fetches that version if needed. Remove the line to go back to the latest release.
```
MAP_VERSION=1.2.1
```
### Demo data

Bundled inside the image (under `/MAP/Metabarcoding/`) and easily viewable in the `workdir` directory of the GitHub repo:
- `data/PHAUS_1K_RawReads.fastq.gz` — small COI test read set.
- `data/parameters.xlsx` — matching parameters spreadsheet (use as your template).
- `compose.yaml` — Compose file that sets up the container (image, reference library volume, and the `data` folder mount).

#### All working directory files can be downloaded using git:

```bash
git clone --no-checkout --depth 1 --filter=blob:none https://github.com/cbg-innov/MAP.git
cd MAP
git sparse-checkout set workdir
git checkout main
```
These provide a template for running MAP on your own data. The compose.yaml file may be copied and re-used. 

Running MAP with no `--fastq`/`--params` runs this demo end‑to‑end.

**Run the bundled demo and write results to the directory** — this single command runs the entire pipeline on the included `PHAUS_1K` test data.
**Note:** `/data` is the directory name used inside the Docker container; on your device it is `workdir/data`.

```bash
cd <PATH>/workdir # or your own copy of this folder
docker compose -f compose.yaml run --rm map \
  bash /MAP/SCRIPTS/MAP.sh \
  --wd /data/run
```
Here, the fastq.gz and parameters files are inside the image and do not need to be named.

When it finishes, your results are in `./data/run/output/` (Excel + TSV tables, an interactive HTML report, and demultiplexing summaries). See [Outputs](#outputs).

---

## Run on your own data

Put your reads (`*.fastq.gz`) and a filled‑in parameters spreadsheet into the `data` directory, and point MAP at them. Use `--wd` so all outputs land in your mounted folder:

```bash
# host folder containing: reads.fastq.gz,  parameters.xlsx, and compose.yaml
cd <PATH>/workdir
cp <DATA_FASTQ.GZ> <PATH>/workdir/data/
cp <PARAMETERS.XLSX> <PATH>/workdir/data/
docker compose -f compose.yaml run --rm map \
  bash /MAP/SCRIPTS/MAP.sh \
  --fastq /data/<DATA_FASTQ.GZ> \
  --params /data/<PARAMETERS.XLSX> \
  --wd /data/run
```

**Note:** `workdir/data/` already contains the demo reads (`PHAUS_1K_RawReads.fastq.gz`). Name your own file(s) in `--fastq`, or use a wildcard that matches only them: for long-read data every matching file is combined into one run, so `--fastq /data/*.fastq.gz` would add the demo reads to yours.

- **ONT / long-read:** Do not include the `--pe_reads` flag on the command line. MAP's default is single-end reads.
- **Illumina paired-end:** Include the `--pe_reads` flag (see [Running paired-end reads?](#running-paired-end-reads) below).
- Start from the bundled spreadsheet as a template (in the `workdir/data/` directory of the GitHub repo; see [Demo data](#demo-data)).

## Running paired-end reads?

Use the same command as for "Run on your own data" (above), with the `--pe_reads` flag added. For the `--fastq` input, use a name with a wildcard (`*`) that matches both files. Make sure only two files match the `--fastq` input (one R1 and one R2); otherwise only the first R1 file and the first R2 file are used.

```bash
# host folder containing: Illumina_R1_001.fastq.gz,  Illumina_R2_001.fastq.gz, parameters.xlsx, and compose.yaml
cd <PATH>/workdir
cp <DATA_FASTQ.GZ> <PATH>/workdir/data/
cp <PARAMETERS.XLSX> <PATH>/workdir/data/
docker compose -f compose.yaml run --rm map \
  bash /MAP/SCRIPTS/MAP.sh \
  --fastq /data/Illumina_R*_001.fastq.gz \
  --params /data/<PARAMETERS.XLSX> \
  --wd /data/run \
  --pe_reads
```

## Run with your own reference library

The SINTAX reference library is named in the `Reference Library` column of the parameters file. If that name starts with `BOLDistilled` and no matching file is in the reference directory, the latest **BOLDistilled** COI SINTAX reference set is downloaded and unpacked into it (`/MAP/REFS` by default) **at first run time**. This needs an internet connection and may prolong the MAP demo runtime slightly. The COI correction reference set is included in the image — no manual download needed. `REFS` is mounted as a named volume (`reflib`) so it persists across runs and can be shared between containers (see [Offline use & reusing the reference library](#offline-use--reusing-the-reference-library) for details on how that persistence works).

To use a different reference library, put your SINTAX-formatted `.fasta` file in a folder, point `--refs` at that folder, and give the file name, or its start, as the `Reference Library` in the parameters file. MAP stops if no file, or more than one file, in that folder starts with that name.

`--refs` points at the folder containing your custom reference library (e.g. `refs`), which must be separate from the `run` directory. We recommend `<PATH>/workdir/data/refs`. The files should be SINTAX-formatted .fasta files (e.g., 'ITS_eukaryotes_ref_sintax.fasta'):

```bash
# host folder containing: reads.fastq.gz,  parameters.xlsx, and compose.yaml
mkdir <PATH>/workdir/data/refs
cp <REF_FILES_FASTA> <PATH>/workdir/data/refs/
cd <PATH>/workdir
docker compose -f compose.yaml run --rm map \
  bash /MAP/SCRIPTS/MAP.sh \
  --fastq /data/<DATA_FASTQ.GZ> \
  --params /data/<PARAMETERS.XLSX> \
  --refs /data/refs \
  --wd /data/run
```

Results appear in `./data/run/output/`.

---

## Interactive container

For exploring intermediate files or running repeatedly, keep a container alive. `compose.yaml` also persists the reference library in a named volume so it survives container recreation.

```bash
docker compose up -d            # start a long‑running 'map' container
docker compose exec map bash    # drop into a shell (the 'map' env auto‑activates)

# inside the container:
bash SCRIPTS/MAP.sh        # runs the demo, or add --fastq/--params/--wd

# copy results out to your Desktop:
docker compose cp map:/MAP/Metabarcoding/output ~/Desktop/MAP_results

docker compose down             # stop & remove the container (volume persists)
```

`compose.yaml` already mounts the `data` folder next to it at `/data`, so anything you put in `workdir/data/` is visible inside the interactive container (e.g., `--fastq /data/<DATA_FASTQ.GZ> --params /data/<PARAMETERS.XLSX> --wd /data/run`). To use a data folder elsewhere on your machine instead, set `MAP_DATA` in a file named `.env` next to `compose.yaml`, e.g.:
```
MAP_DATA=/path/to/my_run
```
---

## Parameters
**Note:** The UMI map and primers are provided by the user in an Excel (.xlsx) file, using the template provided. 
The 'UMIs and Primers', 'Bulk Sample Metadata', and 'Dictionary Update' tabs must be filled out.

### The parameters spreadsheet
Important parameters are set in the `.xlsx` parameters file. Start from the bundled `parameters.xlsx` in the 'workdir/data' directory on GitHub to understand formatting. Key fields:

| Tab | Field | Meaning |
|---|---|---|
| *UMIs and Primers* | *Many* | *Primer and UMI information* |
| | **Run Name** | Name used for outputs |
| | **Plate** | Indicate plate name or number (e.g., Plate06) |
| | **Well** | Indicate well number (e.g., B09) |
| | **Sample** | Indicate sample name corresponding to well (e.g., GMP-58226_Rep1). Any replicate should be denoted with '_Rep#', but the first does not require this suffix. |
| | **Forward / Reverse UMI** | UMI sequences corresponding to sample (e.g., ACAGATTTTTA) |
| | **Forward / Reverse Primer Name** | Use the names that match the sequences as defined in the Dictionary Update tab (see below) (e.g., PHAUS_F2, PHAUS_R3) |
| | **Negative Control** | Indicate whether it is a *Negative* control (e.g., yes). Otherwise, leave blank. |
| | |
| *Bulk Sample Metadata* | *Sample collection information* | *Per‑sample metadata for the report* |
| | **Sample** | Should match Sample in 'UMIs and Primers' tab, without the replicate suffix (e.g., should be GMP-58226, not GMP-58226_Rep2)|
| | **Collection Site** | Any name (e.g., Australia) |
| | **Latitude/Longitude** | Please enter separately in respective fields in decimal format (e.g., -33.5992 and 151.1643) |
| | **Collection Start Date/Collection End Date** | Please enter separately in respective fields in this format: DD-Mon-YY (e.g., 20-Dec-24) |
| | |
| *Dictionary Update* | *Many* | *Parameter information to be used with each primer combination* |
| | **Forward / Reverse Primer Name** | This is where you indicate the name you will use for the corresponding Forward / Reverse Primer Sequences that are used in the 'UMIs and Primers' tab (e.g., PHAUS_F2, PHAUS_R3) |
| | **Forward / Reverse Primer Sequence** | This is where you indicate the sequence that corresponds with the primer name you provided  (e.g., AYATRGCHTTYCCHCG) |
| | **Marker** | Locus name (e.g. `COI-5P`). Sequence correction and BIN matching run only for a marker named exactly `COI-5P`. |
| | **Reference Library** | SINTAX reference file name, or its start (e.g., `BOLDistilled_COI_` for `BOLDistilled_COI_Apr2026_SEQUENCES_sintax.fasta`). Note: MAP uses the file in the reference directory whose name starts with this text, so BOLDistilled_COI_ keeps working when the library is updated. Only one `.fasta` file may match; otherwise MAP stops with an error. |
| | **Min / Max Amplicon Length** | Length limits applied to each read after UMIs and primers are removed (merged reads for paired-end data; single reads for long-read data, e.g., ONT). Set close to the target length (e.g., 387 and 430 for 418). |
| | **Target Amplicon Length** | Expected amplicon length (no primers/UMIs) |
| | **Min Reads per OTU** | OTUs below this read count are discarded (e.g., 2) |
| | **Replicates per Sample** | Number of replicates per sample (e.g., 8) |
| | **Intra-OTU Clustering Threshold** | **Long reads only.** Percent identity for clustering reads into OTUs within each well, i.e. each replicate on its own (e.g., 95). Somewhat akin to denoising ASVs. Ignored for paired-end reads, which are denoised within each well with VSEARCH `cluster_unoise` instead. |
| | **Inter-OTU Clustering Threshold** | Percent identity for final OTU clustering across samples (e.g., 97.7). |
| | **Reverse Complement** *(optional)* | Default is blank or `No`, and it is unlikely that you will need to change this. `Yes` for a primer pair whose reads come off the sequencer from the reverse-primer end — i.e. plates built with the primer/UMI layout reversed, so this row's "forward" primer is really the reverse primer (e.g. F2 = `GRTGNCCRAARAAYCA`, R2 = `AYATRGCHTTYCCHCG`). Those reads are demultiplexed exactly as sequenced, then reverse-complemented after trimming so every sample is clustered, classified and BIN-matched on the plus strand. Leave blank, or omit the column entirely, for normal pairs. Not supported with symmetrical UMIs. |

**Note:** `Min Reads per OTU`, `Replicates per Sample` and the two clustering thresholds apply to the whole run: MAP reads them from the first row of the *Dictionary Update* tab only. Before version 1.2.2 (dev) the thresholds were percent distance (e.g., 5 and 2.3); before the run starts, MAP asks before converting a value that looks like another format: a fraction (0.95 or 0.05 → 95) or percent distance (5 → 95).


### Command‑line flags
Override paths and advanced parameters at run time (defaults shown):

| Flag | Default | Description |
|---|---|---|
| `--fastq` | `/MAP/Metabarcoding/PHAUS_1K_RawReads.fastq.gz` | Input reads: one or more files. A wildcard works with or without quotes (e.g., `--fastq /data/PHAUS_Illumina_*.fastq.gz`), as does listing files explicitly; give related files a similar prefix. Paired-end R1/R2 files must follow the `_R1_`/`_R2_` or `_1.fastq`/`_2.fastq` naming convention. File paths cannot contain spaces. |
| `--params` | `/MAP/Metabarcoding/parameters.xlsx` | Parameters spreadsheet |
| `--refs` | `/MAP/REFS` | Reference library directory |
| `--wd` | `/MAP/Metabarcoding` | Working directory (outputs go to `<wd>/output`) |
| `--pe_reads` | [off] | Include flag if using paired-end reads. Older parameters files with a `Paired-End Reads` column still work if column agrees with flag | 
| `--scripts` | `/MAP/SCRIPTS` | Pipeline scripts directory |
| `--sintax_cutoff` | `0.6` | SINTAX confidence cutoff (0–1) |
| `--componentreads` | [off] | Save per‑OTU component reads. Default is off; component reads not saved. |
| `--cores_to_leave` | `2` | How many cores to leave free. MAP will use the rest. |
| `--mem_to_leave` | `2` | How many GB left free inside the container. MAP will use the rest. |
| `--mem_per_job` | `auto` | A number may be entered to manually change the memory provided during clustering per job. `auto` estimates the max GB of memory from the largest sample file. |
| `--mem_per_job_mult` | `6` | Used if 'mem_per_job' is set to 'auto', not used if mem_per_job is a number. This number is multiplied by the per-job memory estimate from the largest fasta file size. Raising this number will prevent memory spikes during clustering by running fewer jobs in parallel, lowering it will improve MAP performance speed at the risk of high memory usage. |
| `--ref_seq_corr` | `/MAP/REFS/reference_seqs_327K.fasta` | File used for sequence correction |
| `--umi_overlap_min` | `0.75` | Multiplier applied to UMI lengths during demultiplexing. We recommend 0.75 for UMIs ≥12 nucleotides, and 1.0 for UMIs <12 nucleotides. |
| `--primer_overlap_min` | `0.75` | Multiplier applied to primer lengths. We recommend 0.75. |
| `--error_umi1` | `0.125` | Max error rate (Cutadapt) for the forward UMI; could be lower for shorter UMI sequences (e.g., < 10 bp) |
| `--error_umi2` | `0.125` | Max error rate (Cutadapt) for the reverse UMI; could be lower for shorter UMI sequences (e.g., < 10 bp) |
| `--error_primer1` | `0.2` | Max error rate (Cutadapt) for the forward primer |
| `--error_primer2` | `0.2` | Max error rate (Cutadapt) for the reverse primer |
| `--maxee` | `1` | (Illumina paired‑end only) Max expected error value permitted |
| `--minqual` | `10` | Min quality score permitted with Chopper (ONT/long‑read). We recommend 10 for long‑read sequences with lower overall predicted quality for better retention; a score closer to 20 is likely more useful for higher‑quality sequences (e.g., HiFi PacBio). |
| `--min_read_and_primer_length` | `100` | Min length of sequence+primers kept by Chopper. Kept loose to allow for markers of variable length. |
| `--max_read_and_primer_length` | `1000` | Max length of sequence+primers kept by Chopper. Kept loose to allow for markers of variable length. |
| `--version` | | Print the MAP version and exit. |
| `--no_update_check` | [off] | Do not check online for a newer MAP release (MAP only prints a note; the check is skipped quietly when offline). |
| `--no_Ill_chimera_check` | [off] | (Paired‑end/Illumina only) Skips the per‑sample `uchime_denovo` chimera screen, which otherwise runs by default. Dereplication still runs either way, as `cluster_unoise` requires it. |
| `--Ill_abskew` | `2` | (Paired‑end/Illumina only) VSEARCH `uchime_denovo` abskew parameter |
| `--Ill_mindiv` | `0.8` | (Paired‑end/Illumina only) VSEARCH `uchime_denovo` mindiv parameter |
| `--LR_abskew` | `10` | (Long‑read/ONT only) VSEARCH `uchime_denovo` abskew parameter |
| `--LR_mindiv` | `0.0005` | (Long‑read/ONT only) VSEARCH `uchime_denovo` mindiv parameter |
| `--minsize_unoise` | `2` | Min cluster size (within samples) for paired‑end reads using VSEARCH `cluster_unoise` |
| `--min_rep_prop` | `0.65` | Min proportion of replicate samples an OTU must be present in to be retained |
| `--high_dens_prop` | `0.65` | Min proportion of replicates (where the OTU is present) whose sequence count falls within the high kernel‑density area, for the OTU to be retained. For Illumina, we recommend 0.15. |
| `--alpha_default` | `0.001` | Default contamination rate; only used if `alpha_quantile` is not defined. |
| `--alpha_quantile` | `0.9` | Quantile of the calculated alpha (contaminated‑reads floor estimate) to use. The default also suits Illumina data. |
| `--k_multiplier` | `1` | Contaminant‑floor multiplier (`<1` permissive, `>1` strict). Note: we do not recommend changing this unless widespread contamination occurred. Values over 1 are likely to remove a lot of good data. |
| `--BIN_percent_ID` | `0.85` | Minimum identity (0–1) for a BIN hit to be reported in the final data, regardless of 'formal' BIN assignment. We recommend 0.85 for short-read data. Hits at or above this value but under 97.7% identity are labeled `NO_MATCH`; hits of 97.7% or more are labeled `BIN_MATCH` (this cut-off is fixed). For OTUs with no hit at or above this value, no BIN hit is reported. |
| `--BIN_maxaccepts` | `32` | Parameter fed to VSEARCH's `usearch_global` command. |
| `--BIN_maxrejects` | `256` | Parameter fed to VSEARCH's `usearch_global` command. |
| `--BIN_maxhits` | `3` | Parameter fed to VSEARCH's `usearch_global` command. |
| `--top_hit` | [off] | Adds the closest reference sequence for each OTU, with % identity and overlap, as the last columns of the results tables (any marker or length). Searches every OTU consensus sequence against the marker's reference library (VSEARCH `--usearch_global`, plus strand) and appends these columns to the end of *By Sample* and *By Replicate* Excel and TSV files. Recommended for short expected amplicon lengths (e.g., eDNA studies). |
| `--top_hit_id` | `0.7` | Lowest identity (0–1) reported as a top hit with `--top_hit`. OTUs with no reference at or above it get blank Top Hit columns. |
| `--sintax_randseed` | `0` [off] | Positive whole number that seeds SINTAX's bootstrap, so taxonomy confidences are identical between runs with the same seed. When set, SINTAX runs on 1 thread in order to provide reproducible results, so this step takes longer. `0` keeps SINTAX unseeded and multithreaded. |
| `--overwrite` | [off] | Include flag if you want to replace the contents of the `output/` directory | 

> **Tip (ONT):** raising **Min Reads per OTU** is an effective lever for trimming low‑read long‑read error variants and tightening per‑sample richness.

---

## Outputs

All results are written to `<working_dir>/output/`. Each marker has its own folder, `<marker>_<len>bp/` (e.g., `COI-5P_658bp/`), containing:

- **`1-Results and Report/Metabarcoding Results - <run>_<marker>_<len>.xlsx`** — main results workbook (*By Sample*, *By Replicate*, *Sample Metadata* sheets).
- **`1-Results and Report/MAP Report - <run>_<marker>_<len>.html`** — interactive report (richness, maps, treemaps, BIN matches).
- **`2-TSV Versions of Results/`** — the same tables as plain TSV (`…_BySample.tsv`, `…_ByReplicate.tsv`).
- **`3-Negative Control OTUs/<run>_<marker>_<len>bp_NegativeControlOTUs.tsv`** — OTUs detected in negative controls.
- **OTU component reads** (zipped) when `--componentreads` is passed.

Directly in `output/`:

- **`Demultiplexing_Results_<run>.pdf`** — per-sample/plate read-count summaries.
- **`pipeline.log`** — the run log, including the MAP version.
- `<run>_readcounts.txt`, `mapping_<run>.txt`, `metadata_<run>.txt`, `runinfo.txt` and `Individual_Raw_Fastq_Files.tar.gz`.

For the `COI-5P` marker with a target length of 300 bp or more, results include **BOLD BIN** matches (BIN hit, % identity, BIN taxonomy).

For the `COI-5P` marker with a target length of 500 bp or more (sequence-corrected), **`seq_correction_status.tsv`** in the marker folder gives each run-wide OTU's `Seq_Correction_Status`: `corrected` (the corrected sequence is reported), `unchanged`, `not_corrected:no_reference_match` or `not_corrected:length_out_of_range` (the original sequence is reported), or `not_processed`, optionally followed by the correction flags (`edit_proposed_not_applied`, `unresolved_indel`, `stop_codon`, `frame_length`), separated by `;`.

---

## Build the image yourself

**Locally (single-arch, matches your own machine):**

From the `Docker/` directory (the build context):

```bash
cd Docker
docker build -t map .
```

This installs the full environment via `micromamba`, lays out `SCRIPTS/`, `Metabarcoding/`, and `REFS/`, installs Quarto and `iNEXT`, and unpacks the reference library used for sequence correction of COI.

Run a locally‑built image by replacing `ghcr.io/cbg-innov/map:latest` with `map:latest` in any command above.

**Multi‑arch (published to ghcr.io):** the published `ghcr.io/cbg-innov/map:latest` image is a single multi‑arch manifest (linux/amd64 + linux/arm64), built by the `.github/workflows/docker-publish.yml` GitHub Actions workflow. Docker automatically detects your machine's architecture and pulls the matching image (e.g., Apple Silicon or x86 Linux).

---

## Offline use & reusing the reference library

**The first run needs internet access** — MAP downloads the BOLDistilled reference library (~1GB) into `/MAP/REFS` the first time it doesn't find one already there. **Every run after that can be fully offline**, as long as two things are already in place from a prior run:
- The image itself: `docker pull ghcr.io/cbg-innov/map:latest` has already been run once (`workdir/compose.yaml` won't try to re-pull it otherwise).
- The `reflib` volume already has the reference library downloaded into it.

Note: the reference library will not update unless re-downloaded.

**Using the same reference library across multiple datasets/directories:** `workdir/compose.yaml` pins its Compose project name (`name: map`), so the `reflib` volume (with the reference library inside it) is automatically reused no matter which directory you run from. Set up each dataset the standard way:

```bash
# first, run commands specified in 'Demo data' section.

# later run, different directory, different dataset — fully offline, no re-download
cd ~/map_runs/dataset2              # contains: reads2.fastq.gz, params2.xlsx, compose.yaml
docker compose -f compose.yaml run --rm map \
  bash /MAP/SCRIPTS/MAP.sh --fastq /data/<NEW>.fastq.gz --params /data/<DIFFERENT_params>.xlsx --wd /data/run
```

Each dataset folder needs its own copy of `compose.yaml` and the customized fastq/parameters files. Note: compose.yaml file content is identical every time; it just needs to be present so `docker compose` has something to read.

**Or keep one `compose.yaml` for all your datasets:** put each dataset in its own folder under `workdir/data/` and add
the folder name to the paths. Run from `workdir/` with `-f compose.yaml` as usual, or from anywhere inside `workdir/`
without `-f` (Docker Compose looks for `compose.yaml` in the parent folders):
```bash
cd <PATH>/workdir
docker compose -f compose.yaml run --rm map \
  bash /MAP/SCRIPTS/MAP.sh \
  --fastq /data/dataset2/*.fastq.gz \
  --params /data/dataset2/my_parameters.xlsx \
  --wd /data/dataset2/run
```
To use a data folder elsewhere on your machine instead of `./data`, set `MAP_DATA=/path/to/folder` in `.env`.

**Verifying you're set up for offline use**, before disconnecting from the internet:
```bash
docker images | grep cbg-innov/map        # confirm the image is present locally
docker volume ls | grep map_reflib        # confirm the reflib volume exists
```

---

## Running MAP on Galaxy

MAP is also available as a [Galaxy](https://galaxyproject.org/) tool, so it can be run from a web browser without Docker or the command line on your own machine. The tool is publicly available on the Galaxy Tool Shed (repository `map`, owner `cbg-innov`). To use it on a server, it must be installed from the Tool Shed on the Galaxy server you work on by the server's administrator. The tool runs the same MAP Docker image as above, at the version shown as the tool's version, so the Galaxy server must be set up to run tools in containers. MAP can also be run locally in your own Galaxy (see below).

**Running your own Galaxy?** First install [planemo](https://planemo.readthedocs.io/), make sure Docker is running, and clone the MAP repository to your device. Then, from the repository folder, run `bash galaxy/local/serve_map_galaxy.sh --threads N`. This starts a local Galaxy with the MAP tool (at `http://127.0.0.1:9090` by default) and gives each MAP job N cores.

1. **Upload your files to a Galaxy history:** the reads (`fastq.gz`), your filled-in parameters spreadsheet (`.xlsx`), and the SINTAX-formatted reference library (`.fasta`) for each `Reference Library` named in the spreadsheet. MAP uses the reference dataset whose name starts with that `Reference Library` value (e.g., `BOLDistilled_COI_` matches `BOLDistilled_COI_Jul2026_SEQUENCES_sintax.fasta`), so name the dataset to match.
2. **For BIN matching** (marker `COI-5P`, target length ≥ 300 bp), MAP needs a BOLD BIN index (a VSEARCH `.udb` file). Your Galaxy may already provide one under *Shared Data*. Otherwise, add BOLDistilled's once and reuse it: choose *Upload*, then *Paste/Fetch data*, and paste `https://us-sea-1.linodeobjects.com/boldistilled/vsearch.zip` (about 2 GB; Galaxy unzips it to an index of about 6 GB). For other markers, or to skip BINs, choose *No BIN matching*.
3. **Open the MAP tool** and select the parameters spreadsheet, the read type (single-end/long reads, or paired-end with one R1 and one R2 file), the reference libraries, and the BIN matching option. The SINTAX cutoff and the *Advanced tuning parameters* are the command-line flags of the same names (see [Parameters](#parameters)).
4. **Run the tool.** The results appear in your history: the demultiplexing report (PDF), the read counts, the demultiplexed reads (`tar.gz`) and, for each marker, the Excel results workbook, the HTML report, the by-sample and by-replicate tables (TSV), and the OTUs found in negative controls. These are the same files as described in [Outputs](#outputs).

The parameters spreadsheet is filled in exactly as for the command line. Saving OTU component reads (`--componentreads`) and the memory settings are not available in the Galaxy tool. The tool's source is in the `galaxy/map/` directory of this repository.

---

## Troubleshooting

- **No output on the host?** Set working directory `--wd` to the mounted folder, e.g., `--wd /data/run`, which will write results to `./data/run/output/` on your machine. Without `--wd`, MAP writes to `/MAP/Metabarcoding` inside the container. If you ran MAP in a long-running container (`docker compose up -d`), you can copy results out using: `docker compose cp map:/MAP/Metabarcoding/output ./MAP_results`
- **Disk space.** Large/deep runs (especially ONT) can generate many intermediate files; ensure adequate free disk on the Docker host.
- **`map` environment not active.** Use `bash -lc "…"`, or run inside `micromamba run -n map bash -c "…"`.

---

## Citation 

> Sean WJ Prosser, Nicholas W Bard, Ken A Thompson, Robin M Floyd, Sameer Padhye, Emine Ozsahin, Saeideh Jafarpour, and Paul DN Hebert (2026). The Metabarcoding Analysis Pipeline (MAP): Simple, accurate, and flexible metabarcoding. <i>bioRxiv</i>. https://doi.org/10.64898/2026.07.22.740107


