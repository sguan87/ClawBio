# Demo input

The output of `Rscript skills/claw-amplicon-qc/amplicon_qc.R --demo`
(claw-amplicon-qc 0.2.2): `cutadapt_trimmed/` plus `qc_summary.json`, with
the absolute paths in `qc_summary.json` replaced by repository-relative ones.

The reads are a 500-pair subset of sample B4 from astrobiomike's Deep Sea Rock
16S tutorial (https://astrobiomike.github.io/amplicon/dada2_workflow_ex),
Illumina MiSeq 2x300, V4, 515F/806R. Original data CC-BY 4.0 (Michael D. Lee).
After N removal and primer trimming 490 pairs remain, mostly 253 bp long
because the 3' primer read-through was trimmed.
