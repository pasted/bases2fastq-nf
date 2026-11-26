# bases2fastq-nf

This fork combines Element Biosciences Bases2Fastq execution with a DISS guide-assignment and experimental-data integration workflow for the Teton Atlas B02 pilot. The scientific priority is reliable analysis of the real experiment, with frozen exact-match assignments retained as a reference.

## DISS workflow and current status

Updated 26 November 2026. The validated experiment is `OT_NIM_Teton_Atlas_LO_pilot_1_sgRNAs_cutsites_SNVs_v2`, covering wells A1–F2.

| Component | Status |
|---|---|
| Bases2Fastq entry point | `main.nf`, invoked by the existing quick-start commands below |
| DISS entry point | `main_diss.nf`, with resource configuration in `conf/diss.config` |
| Stage18d regression | Synthetic C03 and real B02 executions passed |
| Stage19a spatial annotations | Annotation preparation and native Zarr v3 integration passed on B02 |
| Stage19a ZIP/index packaging | Real B02 packaging checks passed |
| CytoCanvas review | Dataset opened in Desktop 1.5.3 and custom CSV cell overlays used during review |
| Remaining validation | Upstream investigation of missing DISS tiles, rescue reliability and guide-to-editing analysis |

Stage19a currently runs as separate post-processing scripts in the HPC working fork. The Stage19a.3 packager was absent from GitHub `main` when this README was updated. The reported Stage19a results therefore describe the completed HPC analysis. Reproducing that stage requires the validated scripts and experimental inputs from that working fork.

### DISS processing

```text
B02 FASTQs / existing mismatch evidence + Cells2Stats spatial points
    -> optional mismatch scanning, spatial assignment and specificity checks
    -> background-adjusted P0/P1/P2/P3 guide calling
    -> frozen P0 / primary P3 reconciliation
    -> DISS transcript and cell integration
    -> rescue evidence audit and guide-family classification
    -> final interoperability exports
    -> separate Stage19a native spatial annotation and ZIP/index packaging
```

The DISS workflow uses existing Stage05 analysis products, including exact annotated reads, frozen guide evidence, QC, the fixed cell universe and DISS interoperability tables. Recomputing mismatch, spatial and specificity stages still requires these downstream reference inputs.

### Guide policies and interpretation

| Policy | Evidence admitted | Role |
|---|---|---|
| `P0_EXACT` | Exact reads | Frozen Stage05k reference, checked against regenerated P0 |
| `P1_EXACT_D1` | Exact and one-mismatch reads | Policy comparison |
| `P2_EXACT_D1_D2` | Exact, one- and two-mismatch reads | Comparison output, excluded from the accepted primary workflow |
| `P3_SPECIFIC` | Exact reads plus rescued reads unique within two mismatches | Primary policy |

Primary calls require BH-adjusted q < 0.05. Each policy recalculates background-adjusted calls, so cell and guide call sets can differ across policies. A P1 or P2 call can be supported entirely by exact reads. A rescued assignment is a guide call gained relative to frozen P0 and can retain some exact-read support.

The panel contains 14 end-specific guide reference sequences representing seven constructs. For example, `PLCG2_B_5` and `PLCG2_B_3` contribute evidence to the `PLCG2_B` construct. Exact and mismatch support can occur at either end. End-specific read counts establish whether one or both ends were detected.

| B02 assignment category | Cell–construct calls |
|---|---:|
| Frozen P0 | 7,503 |
| Primary P3 | 11,592 |
| Consensus P0/P3 | 7,327 |
| Rescued under P3 | 4,265 |
| Frozen-only | 176 |
| Union | 11,768 |

These are assignment counts. Individual cells can have multiple assigned constructs. Frozen-only calls retain provenance while P3 defines primary assignments. Empirical rescue false-assignment rates and evidence of CRISPR editing remain to be established.

### Running the B02 DISS regression

Run from a checkout of this fork with the experimental analysis root available. The example reuses existing rescue and specificity products.

```bash
nextflow run main_diss.nf \
    -c conf/diss.config \
    --diss_analysis_root /path/to/original/B02/analysis \
    --diss_pilot_regression true \
    --diss_outdir results/stage18d4_b02_regression \
    -with-report -with-timeline -with-trace
```

Use the Python environment or site execution configuration prepared for the DISS modules. The upstream Bases2Fastq container declaration alone does not establish the DISS Python environment.

| Parameter | Purpose |
|---|---|
| `--diss_analysis_root` | Root containing the required Stage05 input directories |
| `--diss_outdir` | Final export directory, defaults to `./results/diss_nextflow` |
| `--diss_pilot_regression` | Enables frozen B02 regression checks |
| `--diss_run_manifest` | TSV with `well` and absolute `fastq` paths, required for non-pilot runs |
| `--diss_guide_manifest` | Guide design, defaults to `conf/diss_guides.tsv` |
| `--diss_recompute_mismatch` | Recompute mismatch evidence from FASTQs |
| `--diss_recompute_spatial` | Recompute rescued-read spatial assignments |
| `--diss_recompute_specificity` | Recompute cross-guide specificity |
| `--diss_exact_reads_parquet` | Explicit exact annotated reads, required for non-pilot runs |
| `--diss_spatial_points_root` | Native spatial points, required for non-pilot spatial recomputation |
| `--diss_spatial_primer_tube` | Spatial batch identifier, required for non-pilot spatial recomputation |

Mismatch recomputation requires spatial and specificity recomputation. Specificity recomputation requires spatial recomputation. See `main_diss.nf` for the complete input checks and file overrides. This experimental workflow has been validated using synthetic C03 and real B02 data.

Final exports include `DISS_guide_cells_final.parquet`, `DISS_guide_assignments_final.parquet`, `DISS_transcripts_final.parquet`, `DISS_cells_final.parquet` and associated feature, count, allele, manifest and validation tables.

### Regression evidence

- Synthetic C03 completed 12/12 processes, recovered all seven expected guide calls and conserved 17 DISS transcripts.
- Ambiguous rescued reads were excluded from P3. Malformed spatial links and duplicate identifiers were rejected.
- Real B02 completed 21/21 processes. All 32 scientific tables matched the frozen reference across 2,417,265 rows.
- B02 DISS exports contain 3,772 associated cells and 11,522 transcripts, comprising 9,405 SNV and 2,117 cut-site observations. Of these transcripts, 5,640 are cell-associated.

### Stage19a native CytoCanvas integration

The enriched Stage05k SpatialData object is the read-only reference. Stage19a preserves native images, geometry, coordinates and original measurements.

Join Stage18d `(well, cell_id)` to spatial `(well_id, cell_id_global)`. All 16,133 guide-cell records and 3,772 DISS-cell records matched. Native `cell_id_global` is globally unique. Preserve native X/Y when applying these annotations.

The three post-processing stages are:

1. `stage19a_01_prepare_p3_annotations.py` prepares annotations for all 23,795 spatial cells.
2. `stage19a_02_add_p3_annotations_zarr_v3.py` adds 34 fields to the Protein observation table, preserving its 29 existing columns and 23,795 × 48 matrix. AnnData read-back, original values and spatial linkage passed validation.
3. `stage19a_03_package_p3_spatialdata.py` packages the native ZIP and compressed `zarrita-zip-index-v1` index. The B02 run checked the 68 new Zarr files, updated observation metadata, new-field indexing and new chunk byte offsets.

The package contains the following files, with the experiment run name replacing `RUN`:

```text
RUN.zarr/
RUN.zarr.zip
RUN.zarr-index.json.gz
cyto.viz
points_global.parquet
cell_shapes_global.parquet
nuclear_shapes_global.parquet
stage19a_p3_zarr_validation.json
stage19a_p3_package_validation.json
```

The CytoCanvas manifest retains 48 proteins and 26 specialised targets. P0/P3 provenance resides in per-cell annotations such as `p0_called_guides_json`, `p3_called_guides_json` and `p3_rescued_guides_json`. Custom cell-group CSVs use `Cell ID,Label`, with IDs verified against native `Cell` and `cell_id_global`. Additional B02 overlays were generated for policy comparisons, guide families and one-end/both-end support.

Of the spatial cells, 7,662 are outside the fixed guide-cell table. Their assignment status is unknown. Evaluated cells with no guide call have their own label. Missing numeric annotations are retained for cells outside the guide table.

### B02 DISS coverage and treatment comparisons

Review identified six tiles with zero B02 point records, including unaligned, guide, SNV and cut-site records. Together they contain 974 segmented cells.

| Well | Tile(s) | Cells |
|---|---|---:|
| A1 | `L2R02C01S1` | 126 |
| B1 | `L2R05C02S1` | 166 |
| B2 | `L1R05C04S1` | 214 |
| E2 | `L1R15C04S1` | 170 |
| F1 | `L2R17C03S1`, `L2R18C04S1` | 298 |

The gaps occur in the original Stage05k spatial data. All 610 native point-file payloads agree between original and Stage19a ZIPs by CRC and size. Investigation of raw sequencing, filtering and export outputs is needed to locate the cause.

Treatment comparisons should report both all-cell detection rates and rates restricted to tiles containing B02 records. For P1, excluding cells in completely empty tiles changes the leading wells as follows.

| Well | Treatment | P1 positive, all cells | P1 positive, covered tiles |
|---|---|---:|---:|
| B1 | Transduced_MeOHAcOH5_PFA15 | 62.30% | 66.16% |
| C1 | Transduced_MeOHAcOH15_PFA15 | 64.33% | 64.33% |
| B2 | Transduced_MeOHAcOH10_PFA15 | 58.04% | 63.26% |

B1 leads the covered-tile comparison under P0, P1 and P3. This adjustment assumes covered regions represent missing regions. Guide detection, partial tile coverage, rescue reliability and experimental replication must be considered when interpreting treatment performance and biological uptake.

---

## Bases2Fastq workflow

Nextflow pipeline for running Element Biosciences [Bases2Fastq](https://docs.elembio.io/docs/bases2fastq/introduction/) — demultiplexing and FASTQ generation from AVITI sequencing data.

---

## Quick Start

```bash
# Minimal run (requires Docker)
nextflow run . --run_dir /path/to/aviti/run/directory -profile docker

# Test profile (simulated run, fast iteration)
nextflow run . -profile test,docker

# AWS Batch via Seqera Platform
nextflow run . --run_dir s3://bucket/runs/RUNID/ -profile tower
```

For the Bases2Fastq entry point, the only required parameter is `--run_dir` — the path to an AVITI run directory (local or S3).

---

## Pipeline Overview

```
AVITI Run Directory
        │
        └──► BASES2FASTQ      Demux base calls → FASTQ per sample/well
```

---

## Requirements

- **Java** >= 11 (OpenJDK recommended)
- **Nextflow** >= 21.10.3
- **Docker** or **Singularity/Apptainer**

---

## Parameters

### Required

| Parameter | Description |
|-----------|-------------|
| `--run_dir` | Path to AVITI run directory (local or S3). |

### Key Optional

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--outdir` | `./results` | Output directory. |
| `--b2f_run_manifest` | `null` | Path to a custom RunManifest.csv. |
| `--tile` | `[]` | Tile regex pattern(s) as a list. Falls back to `b2f_include_tile`. |
| `--filter_batch` | `null` | Restrict to specific batches, comma-delimited (e.g., `B01,B02`). |
| `--b2f_include_tile` | `[]` | Tile inclusion patterns. When set, auto-excludes all other tiles. |
| `--b2f_settings` | `[]` | Repeated `--settings` flags (e.g., `["R1AdapterTrim,true"]`). |
| `--b2f_no_projects` | `false` | Disable project directories (flat Samples/ layout). |
| `--b2f_args` | `null` | Additional custom arguments passed directly to bases2fastq. |

For the full parameter reference, see [docs/parameters.md](docs/parameters.md).

---

## Output Structure

```
{outdir}/bases2fastq/
├── Metrics.csv                     Run-level demux metrics
├── IndexAssignment.csv             Index assignment statistics
├── RunManifest.csv                 Run manifest (copy)
├── RunManifest.json                Run manifest (JSON)
├── RunParameters.json              Instrument parameters (copy)
├── RunStats.json                   Run statistics
├── UnassignedSequences.csv         Unassigned sequence report
├── Panel.json                      Assay panel configuration (copy)
├── *_QC.html                       QC report(s)
├── Samples/
│   └── {SampleName}/
│       ├── *.fastq.gz             Demultiplexed FASTQ files
│       ├── *_stats.json           Per-sample statistics
│       └── *_RunStats.json        Per-sample run statistics
├── info/
│   ├── Bases2Fastq.log            Bases2Fastq process log
│   └── RunManifestErrors.json     Manifest validation errors (if any)
└── run.log                        Full process stdout/stderr
```

---

## Configuration Profiles

| Profile | Description |
|---------|-------------|
| `docker` | Run with Docker containers |
| `test` | Simulated run — fast iteration |
| `local` | Local compute with reduced resources |
| `fusion` | Seqera Fusion file system |
| `tower` | Seqera Platform (Tower) |
| `notaskdir` | Flat publish directory (no task subdirs) |

---

## Container Images

| Tool | Image | Version Control |
|------|-------|-----------------|
| bases2fastq | `904220683607.dkr.ecr.us-west-2.amazonaws.com/bases2fastq-release` | `b2f_container_tag` (default: `2.4.0`) |

---

## Documentation

| Document | Description |
|----------|-------------|
| [docs/parameters.md](docs/parameters.md) | Complete parameter reference |
| [docs/usage.md](docs/usage.md) | Practical usage examples and configuration guides |
| [docs/specification.md](docs/specification.md) | Definitive pipeline specification |

External references:

- [Bases2Fastq Documentation](https://docs.elembio.io/docs/bases2fastq/introduction/) — detailed execution information
- [Run Manifest Documentation](https://docs.elembio.io/docs/run-manifest/seq-prepare-manifest/) — sample sheet configuration

---

## Development

### Developer Setup

Requires **Nextflow** (`>= 21.10.3`) on your `PATH`.

```bash
# Run with test profile
nextflow run . -profile test,docker

# Run nf-test suite
nf-test test
```

### Releasing a New Version

1. Update `CHANGELOG.md` with a new `## [x.y.z]` section describing the changes
2. Bump `version` in the `manifest` block of `nextflow.config`
3. Commit and push with tags: `git push && git push --tags`

---

## Authors

- Bryan R. Lajoie
- Rosita Bajari
- Andrew Altomare

## License

Use subject to license available at go.elembio.link/eula.
