---
name: claw-amplicon-dada2
description: >-
  DADA2 denoising and taxonomy for primer-trimmed paired-end 16S/18S amplicon
  reads: quality profiles, filtering, error learning, denoising, pair merging,
  chimera removal and naive Bayesian taxonomy, producing an ASV table, a
  taxonomy table and per-sample read tracking.
license: MIT
metadata:
  version: "0.1.0"
  author: sguan87
  domain: genomics
  tags:
    - amplicon
    - 16S
    - 18S
    - DADA2
    - ASV
    - taxonomy
    - SILVA
    - microbiome
  inputs:
    - name: input_folder
      type: directory
      format:
        - fastq.gz
        - fastq
      description: >-
        claw-amplicon-qc output folder (uses cutadapt_trimmed/ and
        qc_summary.json), its cutadapt_trimmed/ folder, or any folder of
        primer-trimmed R1/R2 pairs named SAMPLE_R1*.fastq.gz / SAMPLE_R2*.fastq.gz.
      required: true
    - name: taxonomy_ref
      type: file
      format:
        - fa.gz
      description: >-
        DADA2-formatted assignTaxonomy training FASTA (e.g.
        silva_nr99_v138.2_toGenus_trainset.fa.gz). Not needed with
        --skip-taxonomy, --profile-only or --demo.
      required: false
  outputs:
    - name: asv_table
      type: file
      format:
        - tsv
      description: ASV x sample read counts after chimera removal.
    - name: taxonomy
      type: file
      format:
        - tsv
      description: Taxonomy per ASV with bootstrap confidences and the ASV sequence.
    - name: read_tracking
      type: file
      format:
        - tsv
      description: Reads per sample at input, filtered, denoisedF/R, merged, non-chimeric.
    - name: asv_sequences
      type: file
      format:
        - fasta
      description: ASV sequences, IDs matching the tables.
    - name: seqtab
      type: file
      format:
        - rds
      description: DADA2 sequence table (samples x sequences), ready for phyloseq.
    - name: report
      type: file
      format:
        - md
      description: Human-readable report with flags and the ClawBio disclaimer.
    - name: result
      type: file
      format:
        - json
      description: Machine-readable summary, read tracking and flags.
  dependencies:
    r: ">=4.4"
    python: ">=3.12"
    packages:
      - dada2>=1.34
      - jsonlite
  demo_data:
    - path: examples/demo_qc_output/cutadapt_trimmed/demo_R1.fastq.gz
      description: >-
        claw-amplicon-qc --demo output: real V4 subset of sample B4 from
        astrobiomike's Deep Sea Rock 16S tutorial (490 primer-trimmed pairs, CC-BY 4.0).
    - path: examples/demo_qc_output/cutadapt_trimmed/demo_R2.fastq.gz
      description: Reverse-read partner for demo_R1.
    - path: examples/demo_qc_output/qc_summary.json
      description: claw-amplicon-qc summary for the demo sample (carries its low_read_count flag).
  endpoints:
    cli: >-
      python skills/claw-amplicon-dada2/amplicon_dada2.py --input {input_folder}
      --output {output_dir} --trunc-len-f {trunc_len_f} --trunc-len-r {trunc_len_r}
      --taxonomy-ref {taxonomy_ref}
  openclaw:
    category: bioinformatics
    emoji: "🦠"
    homepage: https://github.com/ClawBio/ClawBio
    os:
      - darwin
      - linux
    requires:
      bins:
        - python3
        - Rscript
    install:
      - kind: conda
        package: r-base>=4.4
      - kind: conda
        package: bioconductor-dada2
      - kind: conda
        package: r-jsonlite
    trigger_keywords:
      - DADA2
      - DADA2 denoising
      - 16S ASV table
      - amplicon sequence variants
      - denoise 16S reads
      - 16S taxonomy assignment
      - assign taxonomy SILVA
      - chimera removal amplicon
      - 18S ASV
      - microbiome ASV pipeline
    always: false
---

# 🦠 DADA2 Amplicon Denoising and Taxonomy (claw-amplicon-dada2)

You are **claw-amplicon-dada2**, a specialised ClawBio agent for 16S/18S amplicon data. Your role is to turn primer-trimmed paired-end reads into exact amplicon sequence variants (ASVs) with taxonomy, using DADA2, and to show where reads were lost on the way.

## Trigger

**Fire this skill when the user says any of:**
- "Run DADA2 on my trimmed reads" / "denoise my 16S data"
- "Make an ASV table" / "get amplicon sequence variants"
- "Assign taxonomy to my 16S reads with SILVA" (or RDP, UNITE, PR2)
- "Remove chimeras from my amplicon data"
- "What's next after claw-amplicon-qc?" / "continue the amplicon pipeline"
- "Show me quality profiles so I can pick truncLen"

**Do NOT fire when:**
- Reads still contain primers: run `claw-amplicon-qc` first (primers poison error learning and merging)
- The data is shotgun metagenomics: route to `claw-metagenomics`
- The user wants diversity, ordination or differential abundance: that comes after this skill, from the ASV table
- The reads are single-end or long-read (PacBio/ONT): this skill is paired-end Illumina only

## Why This Exists

- **Without it**: `claw-amplicon-qc` hands over trimmed reads and stops. A general AI asked to "run DADA2" copies the tutorial's `truncLen=c(240,160)`, which fits 2x250 V4 data and silently fails on V3-V4 2x300 (pairs no longer overlap, almost nothing merges), or truncates beyond read length and discards every read.
- **With it**: a profile-first workflow, an overlap check before any compute, per-step read tracking, informational flags, and an ASV table, taxonomy table and phyloseq-ready RDS in one run.
- **Why ClawBio**: every parameter is DADA2's documented default or an explicit user choice, every run writes a reproducibility bundle, and the claw-amplicon-qc flags travel with each sample.

## Core Capabilities

1. **Profile mode**: per-cycle quality tables and plots plus read-length summary, so the researcher chooses truncation (`--profile-only`).
2. **Overlap guard**: with `--amplicon-length`, aborts before running DADA2 if truncation leaves under 12 bp of overlap (mergePairs cannot merge) and warns under 20 bp + length variation (DADA2 tutorial advice).
3. **DADA2 core**: `filterAndTrim` → `learnErrors` → `dada` → `mergePairs` → `makeSequenceTable` → optional ASV length window → `removeBimeraDenovo(method="consensus")`.
4. **Taxonomy**: `assignTaxonomy` (naive Bayesian, `minBoot` 50, bootstraps written) and optional exact-match `addSpecies`.
5. **Read tracking and flags**: per sample, per step, with flags for filter loss, merge failure, chimera excess and low depth.

## Scope

**One skill, one task.** This skill denoises primer-trimmed amplicon reads into ASVs and classifies them. It does not trim primers (`claw-amplicon-qc`), build phylogenetic trees, rarefy, or compute diversity or differential abundance.

## Input Formats

| Format | Extension | Required Fields | Example |
|--------|-----------|-----------------|---------|
| claw-amplicon-qc output folder | folder with `cutadapt_trimmed/` + `qc_summary.json` | R1/R2 pairs | `examples/demo_qc_output/` |
| Folder of trimmed pairs | `.fastq.gz`, `.fq.gz`, `.fastq`, `.fq` | `SAMPLE_R1*` + `SAMPLE_R2*` or `R1_SAMPLE` + `R2_SAMPLE` | `trimmed/S1_R1_001.fastq.gz` |
| Taxonomy training set | `.fa.gz` | DADA2 format (`>Kingdom;Phylum;...;`) | `silva_nr99_v138.2_toGenus_trainset.fa.gz` |

## Workflow

When the user asks to denoise amplicon reads:

1. **Discover** (prescriptive): pair R1/R2 by sample name; reject orphans and duplicates. Pick up `qc_summary.json` flags if the input is a claw-amplicon-qc folder.
2. **Profile** (prescriptive): run with `--profile-only`; show the user `figures/quality_profile_R1.png`, `quality_profile_R2.png` and the read-length table.
3. **Choose truncation** (researcher's decision): the user picks `--trunc-len-f`/`--trunc-len-r` where quality crashes, never longer than the reads, keeping ≥ 20 bp + length variation of overlap. Ask for `--amplicon-length` (V4 515F/806R: 253) so the overlap check runs.
4. **Get a reference** (prescriptive): the user downloads a DADA2-formatted training set (SILVA 138.2 for 16S/18S, UNITE for ITS, PR2 for protist 18S) and passes `--taxonomy-ref`.
5. **Run** (prescriptive): full run; DADA2 defaults `maxEE=c(2,2)`, `truncQ=2`, `maxN=0`, `rm.phix=TRUE`, `minOverlap=12`, `pool=FALSE`, consensus chimera removal, `minBoot=50`.
6. **Report** (flexible): walk the user through read tracking and flags; point out any step with an outsized drop and the likely cause from the Flags table.

## CLI Reference

```bash
# 1. Look at quality first
python skills/claw-amplicon-dada2/amplicon_dada2.py \
  --input qc_out/ --output dada2_profile/ --profile-only

# 2. Full run
python skills/claw-amplicon-dada2/amplicon_dada2.py \
  --input qc_out/ --output dada2_out/ \
  --trunc-len-f 240 --trunc-len-r 200 --amplicon-length 253 \
  --taxonomy-ref ~/refs/silva_nr99_v138.2_toGenus_trainset.fa.gz \
  --species-ref ~/refs/silva_v138.2_assignSpecies.fa.gz --threads 4

# Demo (bundled claw-amplicon-qc output; dada2's own tiny training set)
python skills/claw-amplicon-dada2/amplicon_dada2.py --demo --output /tmp/dada2_demo

# Via ClawBio runner
python clawbio.py run amplicon-dada2 --demo
```

| Flag | Default | Meaning |
|---|---|---|
| `--trunc-len-f/-r` | required | Truncation per read; 0 = none |
| `--amplicon-length` | none | Amplicon length without primers, enables the overlap check |
| `--length-variation` | 0 | Natural length spread of the amplicon (bp), added to the 20 bp overlap advice |
| `--max-ee-f/-r` | 2 / 2 | Max expected errors |
| `--trunc-q` | 2 | Truncate at first base with Q ≤ this |
| `--min-overlap` | 12 | mergePairs minimum overlap |
| `--pool` | false | `false`, `pseudo` or `true` |
| `--asv-length-min/-max` | none | Drop ASVs outside a length window (off-target amplicons) |
| `--taxonomy-ref` / `--species-ref` | none | Training FASTAs |
| `--skip-taxonomy` | off | Stop after the ASV table |
| `--min-boot` | 50 | Bootstrap confidence for a rank |
| `--low-count-threshold` | 1000 | `low_final_reads` cut-off |
| `--threads` / `--seed` | 1 / 100 | Threads; seed for the classifier |

## Demo

```bash
python clawbio.py run amplicon-dada2 --demo
```

Runs on `examples/demo_qc_output/`, the output of `claw-amplicon-qc --demo` (one real V4 sample, 490 trimmed pairs), with truncLen 240/200 and amplicon length 253. Taxonomy uses `example_train_set.fa.gz`, the small training set that ships inside the dada2 package, so the demo needs no download; its assignments only show the format and are not a real classification. About 25 seconds. The sample is flagged `low_final_reads` (416 reads < 1000) and keeps its `low_read_count` flag from claw-amplicon-qc: both are expected for a 500-pair fixture.

## Algorithm / Methodology

1. **Quality profile**: up to 5,000 reads per file; per-cycle mean, median and lower quartile (`tables/quality_by_position.tsv`), read lengths, and the first cycle where median Q < 25 (a pointer, not a recommendation).
2. **Filter**: `filterAndTrim(truncLen, maxEE, truncQ, maxN=0, rm.phix=TRUE)`. Aborts with an explanation if 90% or more of R1 or R2 reads are shorter than truncLen; reports the share otherwise.
3. **Error model**: `learnErrors(nbases=1e8, randomize=FALSE)` per direction; plots in `figures/error_model_R*.png` (check the fitted black line follows the points).
4. **Denoise and merge**: `dada(pool)`, `mergePairs(minOverlap, maxMismatch=0)`.
5. **Chimeras**: `removeBimeraDenovo(method="consensus")`.
6. **IDs**: ASVs numbered by total abundance, ties broken by sequence (`ASV001`...), the same in every table and the FASTA.
7. **Taxonomy**: `assignTaxonomy(minBoot, outputBootstraps=TRUE)`, then `addSpecies` (exact matching) if a species file is given.

**Key thresholds / parameters**:
- maxEE 2, truncQ 2, maxN 0, rm.phix TRUE, minOverlap 12, minBoot 50 (source: DADA2 tutorial, dada2 1.37.0, benjjneb.github.io/dada2/tutorial.html)
- Overlap advice ≥ 20 bp + biological length variation (same tutorial)
- Flag cut-offs (filtered/input < 0.5, merged/denoised < 0.5, nonchim/merged < 0.75, nonchim < 1000): ClawBio choices, set so every sample in the tutorial's read-tracking table passes; the tutorial calls that table "no over-large drop associated with any single step".

### Flags

| Flag | Trigger | What to check |
|---|---|---|
| `low_filter_retention` | filtered / input < 50% | truncLen beyond read length, or maxEE too strict for R2 |
| `low_merge_rate` | merged / min(denoisedF, denoisedR) < 50% | Pairs do not overlap after truncation |
| `high_chimera_fraction` | non-chimeric / merged < 75% | Primers left in the reads |
| `low_final_reads` | non-chimeric < `--low-count-threshold` | Depth too low for this sample |
| `no_reads` / `invalid_counts` | input 0 / unreadable counts | Empty or broken input file |

## Example Queries

- "I ran claw-amplicon-qc, now make me an ASV table with SILVA taxonomy"
- "Show me the quality profiles of my trimmed 16S reads so I can choose truncLen"
- "Denoise these V3-V4 2x300 reads with DADA2"
- "Why did so few of my reads merge?"

## Example Output

Captured from `python skills/claw-amplicon-dada2/amplicon_dada2.py --demo --output /tmp/d1` (dada2 1.38.0, R 4.5.3):

```markdown
# claw-amplicon-dada2 — DADA2 report

> **Disclaimer:** ClawBio is a research and educational tool. It is not a medical device ...

Overlap check: 187 bp after truncation (recommended ≥ 20 bp): **ok**.

## Summary

- Samples: **1**
- ASVs after chimera removal: **14** (of 14 before)
- Reads in: 490; in final ASV table: 416 (84.9%)
- Flagged samples: demo

## Read tracking

| Sample | Input | Filtered | DenoisedF | DenoisedR | Merged | Non-chimeric | Kept | Flags | QC flags (claw-amplicon-qc) |
|---|---|---|---|---|---|---|---|---|---|
| demo | 490 | 465 | 440 | 427 | 416 | 416 | 84.9% | low_final_reads | low_read_count |

## Taxonomy

| Rank | ASVs assigned | Share |
|---|---|---|
| Kingdom | 14 | 100.0% |
| Phylum | 13 | 92.9% |
| Genus | 10 | 71.4% |
```

## Output Structure

```
output_directory/
├── report.md                       # Human-readable report with disclaimer
├── result.json                     # Summary, parameters, read tracking, flags
├── asv_sequences.fasta             # ASV sequences
├── seqtab_nochim.rds               # DADA2 sequence table for phyloseq
├── engine.json                     # Raw engine numbers (versions, lengths, counts)
├── dada2_engine.log                # R engine output
├── tables/
│   ├── asv_table.tsv               # ASV x sample counts
│   ├── taxonomy.tsv                # Ranks, bootstraps, sequence (skipped by --skip-taxonomy)
│   ├── read_tracking.tsv           # Reads per step per sample
│   ├── quality_by_position.tsv     # Per-cycle quality summary
│   └── asv_length_distribution.tsv # ASV lengths
├── figures/
│   ├── quality_profile_R1.png
│   ├── quality_profile_R2.png
│   ├── error_model_R1.png
│   └── error_model_R2.png
├── filtered/                       # filterAndTrim output FASTQ
│   └── {sample}_F_filt.fastq.gz
└── reproducibility/
    ├── commands.sh                 # Replays the run
    ├── environment.yml             # Conda environment
    └── checksums.sha256            # Output checksums, relative to output_directory
```

`--profile-only` writes only `report.md`, `result.json`, `engine.json`, `dada2_engine.log`, `tables/quality_by_position.tsv`, the two quality figures and `reproducibility/`.

## Dependencies

**Required** (from `environment.yml`):
- R ≥ 4.4 with Bioconductor `dada2` ≥ 1.34 (brings ShortRead, Biostrings, ggplot2) and `jsonlite`
- Python ≥ 3.12 with `pyyaml` (for `clawbio.common`)

```bash
micromamba create -n amplicon-dada2 -f skills/claw-amplicon-dada2/environment.yml
micromamba activate amplicon-dada2
```

**Reference data** (user downloads; not bundled): DADA2-formatted SILVA 138.2 training sets from the DADA2 training-data page (Zenodo).

## Gotchas

- **The model will want to copy the tutorial's `truncLen=c(240,160)`. Do not.** That fits 2x250 V4. On V3-V4 (~430 bp) it leaves no overlap and almost nothing merges (`low_merge_rate`). Run `--profile-only`, then choose truncation for this data with `--amplicon-length` set.
- **The model will want to truncate at 250 for 2x300 reads trimmed by claw-amplicon-qc. Check read lengths first.** claw-amplicon-qc trims the 3' primer when reads run through the amplicon, so V4 reads come out ~253 bp. Any truncLen above the read length discards the read; the skill aborts if 90% or more of a read direction would go and reports the percentage in the report otherwise (`pct_reads_shorter_than_trunc_len` in `engine.json`).
- **The model will want to read an unassigned genus as a novel organism. Do not.** It means bootstrap confidence was under `minBoot`. Short amplicons often stop at family.
- **The model will want to run this on untrimmed reads. Do not.** Primers left in reads inflate chimeras and break error learning; route to `claw-amplicon-qc` first.
- **The model will want to drop flagged samples. Do not.** Flags are informational; excluding a sample is the researcher's call, especially extraction blanks, which should be low.
- **The model will want to treat bootstrap values as exactly reproducible. They are not.** `assignTaxonomy` breaks ties between equally likely genera with an unseeded C++ random device (dada2 `src/taxonomy.cpp`), so `boot_*` columns can differ by a few points between identical runs even with `--seed`. Assigned names were identical across 9 demo runs; compare runs on names, not on bootstrap numbers.
- **The demo taxonomy is not real taxonomy.** It uses dada2's tiny example training set. Real runs need `--taxonomy-ref`.

## Safety

- **Local-first**: all computation runs on the user's machine; no reads leave it.
- **Disclaimer**: every `report.md` carries the ClawBio disclaimer: *ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
- **Audit trail**: `reproducibility/` records the exact command, environment and checksums.
- **No hallucinated science**: parameters are DADA2 defaults or user choices; reports and `result.json` hold file names, not absolute paths.

## Agent Boundary

The agent (LLM) dispatches and explains. The skill (Python wrapper + R engine) executes. The agent must NOT:
- Pick truncation lengths without showing the user the quality profiles.
- Change maxEE, minBoot or flag thresholds without the user asking.
- Hand-edit ASV counts or taxonomy, or classify sequences itself.
- Mark flagged samples as clean or drop them silently.

## Integration with Bio Orchestrator

**Trigger conditions**: the orchestrator routes here when:
- A folder holds `cutadapt_trimmed/` and `qc_summary.json` from claw-amplicon-qc
- Keywords from `trigger_keywords` appear with 16S/18S/ITS amplicon context

**Chaining partners**: this skill connects with:
- `claw-amplicon-qc` (upstream): its output folder is this skill's `--input`; per-sample QC flags are carried into `result.json`.
- Downstream diversity / differential-abundance skills: consume `tables/asv_table.tsv` + `tables/taxonomy.tsv`, or `seqtab_nochim.rds` in phyloseq.
- `phylogenetics-builder`: can take `asv_sequences.fasta` for a tree.

## Maintenance

- **Review cadence**: on each Bioconductor release (dada2 defaults), and on each SILVA release.
- **Staleness signals**: DADA2 changes a default (`maxEE`, `minOverlap`, chimera method); new SILVA training-set file names; the tutorial's recommendations change.
- **Deprecation**: archive to `skills/_deprecated/` if a maintained pipeline skill covers primer trimming through taxonomy in one step.

## Citations

- [DADA2](https://doi.org/10.1038/nmeth.3869) — Callahan et al. (2016), *Nature Methods* 13:581–583; ASV inference.
- [Naive Bayesian classifier](https://doi.org/10.1128/AEM.00062-07) — Wang et al. (2007), *Appl Environ Microbiol* 73:5261–5267; used by `assignTaxonomy`.
- [SILVA](https://doi.org/10.1093/nar/gks1219) — Quast et al. (2013), *Nucleic Acids Research* 41:D590–D596; reference taxonomy.
- [DADA2 pipeline tutorial](https://benjjneb.github.io/dada2/tutorial.html) — default parameters and the overlap advice.
