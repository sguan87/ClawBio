#!/usr/bin/env python3
"""claw-amplicon-dada2: DADA2 denoising and taxonomy for primer-trimmed 16S/18S reads.

One task: take primer-trimmed paired-end amplicon reads (the `cutadapt_trimmed/`
folder of claw-amplicon-qc, or any folder of trimmed pairs) through DADA2
quality filtering, error learning, denoising, pair merging and chimera removal,
then assign taxonomy with the naive Bayesian classifier against a reference the
user supplies (SILVA, RDP, UNITE...). Writes an ASV table, a taxonomy table
and per-sample read tracking.

This file owns the CLI, input checks, flags, report and reproducibility
bundle. DADA2 itself runs in the sibling R script `amplicon_dada2.R`.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import shutil
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Any

_PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(_PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(_PROJECT_ROOT))

from clawbio.common.checksums import sha256_file
from clawbio.common.report import (
    Dataset,
    skill_version,
    write_result_json,
)
from clawbio.common.reproducibility import (
    ReproCommand,
    ReproPath,
    write_checksums,
    write_environment_yml,
    write_portable_commands_sh,
)

SKILL_NAME = "claw-amplicon-dada2"
SKILL_DIR = Path(__file__).resolve().parent
R_ENGINE = SKILL_DIR / "amplicon_dada2.R"
DEMO_INPUT = SKILL_DIR / "examples" / "demo_qc_output"

# Demo settings. Reads in the demo are mostly 253 bp after claw-amplicon-qc
# trimmed the 3' primer read-through; 240/200 keeps >=187 bp of overlap on
# the 253 bp V4 amplicon (515F/806R, primers removed).
DEMO_ARGS = {"trunc_len_f": 240, "trunc_len_r": 200, "amplicon_length": 253}

# mergePairs default (DADA2 tutorial: "overlap by at least 12 bases").
MIN_MERGE_OVERLAP = 12
# DADA2 tutorial: keep "20 + biological.length.variation nucleotides of overlap".
RECOMMENDED_OVERLAP_BASE = 20

FASTQ_EXT = r"(?:fastq|fq)(?:\.gz)?"
PATTERN_SUFFIX = re.compile(rf"^(?P<sample>.+?)_R(?P<read>[12])(?:[_.].*)?\.{FASTQ_EXT}$")
PATTERN_PREFIX = re.compile(rf"^R(?P<read>[12])_(?P<sample>.+?)\.{FASTQ_EXT}$")

DISCLAIMER = (
    "ClawBio is a research and educational tool. It is not a medical device "
    "and does not provide clinical diagnoses. Consult a healthcare "
    "professional before making any medical decisions."
)

TRACK_FIELDS = ("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")


class Dada2SkillError(Exception):
    """A user-facing failure: bad input, impossible parameters, DADA2 found nothing."""


# ──────────────────────────────────────────────
# Inputs
# ──────────────────────────────────────────────

@dataclass(frozen=True)
class ReadPair:
    sample: str
    r1: Path
    r2: Path


def discover_pairs(folder: Path) -> list[ReadPair]:
    """Pair R1/R2 FASTQ files by sample name, sorted by sample.

    Accepts `SAMPLE_R1[_.]*.fastq.gz` (Illumina) and `R1_SAMPLE.fastq.gz`
    (prefix), the same two patterns claw-amplicon-qc accepts.
    """
    found: dict[str, dict[str, Path]] = {}
    for path in sorted(Path(folder).iterdir()):
        if not path.is_file():
            continue
        m = PATTERN_SUFFIX.match(path.name) or PATTERN_PREFIX.match(path.name)
        if not m:
            continue
        slot = found.setdefault(m.group("sample"), {})
        read = m.group("read")
        if read in slot:
            raise Dada2SkillError(
                f"Sample {m.group('sample')} has two R{read} files: "
                f"{slot[read].name} and {path.name}")
        slot[read] = path
    if not found:
        raise Dada2SkillError(
            f"No paired-end FASTQ files in {Path(folder).name}/ "
            "(expected SAMPLE_R1*.fastq.gz + SAMPLE_R2*.fastq.gz)")
    orphans = sorted(s for s, v in found.items() if set(v) != {"1", "2"})
    if orphans:
        raise Dada2SkillError(
            "Missing mate file for sample(s): " + ", ".join(orphans))
    return [ReadPair(s, v["1"], v["2"]) for s, v in sorted(found.items())]


def resolve_input(path: Path) -> tuple[Path, Path | None]:
    """Return (folder of trimmed FASTQ pairs, claw-amplicon-qc summary or None).

    `path` may be a claw-amplicon-qc output folder (holding cutadapt_trimmed/
    and qc_summary.json), its cutadapt_trimmed/ folder, or any folder of pairs.
    """
    path = Path(path)
    if not path.is_dir():
        raise Dada2SkillError(f"--input {path.name} is not a folder")
    if (path / "cutadapt_trimmed").is_dir():
        qc = path / "qc_summary.json"
        return path / "cutadapt_trimmed", qc if qc.is_file() else None
    sibling = path.parent / "qc_summary.json"
    if path.name == "cutadapt_trimmed" and sibling.is_file():
        return path, sibling
    return path, None


def load_qc_flags(qc_summary: Path | None) -> dict[str, list[str]]:
    """Per-sample flags from claw-amplicon-qc's qc_summary.json.

    jsonlite writes a lone flag as a string and none as [] or absent.
    """
    if qc_summary is None:
        return {}
    data = json.loads(Path(qc_summary).read_text())
    out: dict[str, list[str]] = {}
    for s in data.get("samples", []):
        flags = s.get("flags") or []
        if isinstance(flags, str):
            flags = [flags]
        out[str(s["sample"])] = [str(f) for f in flags]
    return out


# ──────────────────────────────────────────────
# Overlap and flags
# ──────────────────────────────────────────────

def check_overlap(trunc_f: int, trunc_r: int, amplicon_length: int | None,
                  length_variation: int = 0) -> dict[str, Any]:
    """Overlap left after truncation, against mergePairs' minimum.

    status: "fatal" (< 12 bp: mergePairs cannot merge), "warn" (< 20 bp +
    biological length variation, the DADA2 tutorial's advice), "ok", or
    "unchecked" (amplicon length unknown, or a read is not truncated).
    """
    required = RECOMMENDED_OVERLAP_BASE + max(0, length_variation)
    if amplicon_length is None or trunc_f <= 0 or trunc_r <= 0:
        return {"overlap": None, "required": required, "status": "unchecked"}
    overlap = trunc_f + trunc_r - amplicon_length
    if overlap < MIN_MERGE_OVERLAP:
        status = "fatal"
    elif overlap < required:
        status = "warn"
    else:
        status = "ok"
    return {"overlap": overlap, "required": required, "status": status}


@dataclass(frozen=True)
class Thresholds:
    """Per-sample flag thresholds (fractions are of the previous step)."""

    filter_retention: float = 0.5   # filtered / input
    merge_rate: float = 0.5         # merged / min(denoisedF, denoisedR)
    nonchim_fraction: float = 0.75  # nonchim / merged
    low_count: int = 1000           # nonchim reads


def _valid_count(v: Any) -> bool:
    return (isinstance(v, (int, float)) and not isinstance(v, bool)
            and math.isfinite(v) and v >= 0)


DEFAULT_THRESHOLDS = Thresholds()


def sample_flags(row: dict[str, Any], t: Thresholds = DEFAULT_THRESHOLDS) -> list[str]:
    """Informational flags for one sample's read-tracking row.

    Never returns [] for counts it cannot read: NaN, inf, negative or missing
    counts give ["invalid_counts"].
    """
    if not all(_valid_count(row.get(k)) for k in TRACK_FIELDS):
        return ["invalid_counts"]
    if row["input"] == 0:
        return ["no_reads"]
    flags = []
    if row["filtered"] / row["input"] < t.filter_retention:
        flags.append("low_filter_retention")
    denoised = min(row["denoisedF"], row["denoisedR"])
    if denoised > 0 and row["merged"] / denoised < t.merge_rate:
        flags.append("low_merge_rate")
    if row["merged"] > 0 and row["nonchim"] / row["merged"] < t.nonchim_fraction:
        flags.append("high_chimera_fraction")
    if row["nonchim"] < t.low_count:
        flags.append("low_final_reads")
    return flags


# ──────────────────────────────────────────────
# R engine
# ──────────────────────────────────────────────

def find_rscript() -> str:
    found = shutil.which("Rscript")
    if not found:
        raise Dada2SkillError(
            "Rscript not found on PATH. Create the skill's environment with: "
            "micromamba create -n amplicon-dada2 -f skills/claw-amplicon-dada2/environment.yml "
            "(or conda env create -f ...), then activate it.")
    return found


def demo_taxonomy_ref(rscript: str) -> Path:
    """The tiny training set that ships inside the dada2 package (inst/extdata)."""
    proc = subprocess.run(
        [rscript, "-e", "cat(system.file('extdata', 'example_train_set.fa.gz', package = 'dada2'))"],
        capture_output=True, text=True, check=False)
    path = proc.stdout.strip()
    if proc.returncode != 0 or not path:
        raise Dada2SkillError(
            "The dada2 R package is not installed (needed for the demo reference). "
            "Build the environment from skills/claw-amplicon-dada2/environment.yml.")
    return Path(path)


def run_engine(rscript: str, config: dict[str, Any]) -> dict[str, Any]:
    out = Path(config["output_dir"])
    with tempfile.TemporaryDirectory() as tmp:
        cfg_path = Path(tmp) / "config.json"
        cfg_path.write_text(json.dumps(config))
        proc = subprocess.run([rscript, "--vanilla", str(R_ENGINE), str(cfg_path)],
                              capture_output=True, text=True, check=False)
    log = out / "dada2_engine.log"
    log.write_text(proc.stdout + proc.stderr)
    if proc.returncode != 0:
        m = re.search(r"DADA2_SKILL_ERROR: (.*)", proc.stderr, re.DOTALL)
        if m:
            raise Dada2SkillError(m.group(1).strip())
        raise Dada2SkillError(
            f"the DADA2 R engine failed (exit {proc.returncode}). Last lines:\n"
            + "\n".join(proc.stderr.strip().splitlines()[-8:]))
    return json.loads((out / "engine.json").read_text())


def read_tracking(path: Path) -> list[dict[str, Any]]:
    with path.open() as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    return [{"sample": r["sample"], **{k: int(r[k]) for k in TRACK_FIELDS}} for r in rows]


# ──────────────────────────────────────────────
# Report
# ──────────────────────────────────────────────

def _pct(a: float, b: float) -> str:
    return f"{100 * a / b:.1f}%" if b else "n/a"


def render_report(summary: dict[str, Any], track: list[dict[str, Any]],
                  params: dict[str, Any], input_label: str,
                  engine: dict[str, Any]) -> str:
    lines = [
        "# claw-amplicon-dada2 — DADA2 report",
        "",
        f"> **Disclaimer:** {DISCLAIMER}",
        "",
        f"- **Input:** `{input_label}`",
        f"- **Mode:** {summary['mode']}",
        f"- **Engine:** DADA2 {engine.get('dada2', '?')} on R {engine.get('R', '?')}",
        "",
    ]
    rl = engine.get("read_lengths")
    if rl:
        lines += ["## Read lengths and quality", "",
                  "| Read | Reads sampled | Min | Median | Max | Median Q < 25 from cycle |",
                  "|---|---|---|---|---|---|"]
        crash = engine.get("median_q_below_25_at", {})
        for d in ("R1", "R2"):
            r = rl[d]
            c = crash.get(d)
            lines.append(f"| {d} | {r['n']} | {r['min']} | {r['median']} | {r['max']} | "
                         f"{c if c is not None else 'never'} |")
        lines += ["", ("See `figures/quality_profile_R1.png`, `figures/quality_profile_R2.png` "
                       "and `tables/quality_by_position.tsv`."), ""]

    if summary["mode"] == "profile":
        lines += [
            "## Next step: choose where to truncate",
            "",
            ("Look at the quality profiles and pick `--trunc-len-f` / `--trunc-len-r`: "
             "truncate each read where its quality crashes, but keep enough length that "
             "the pairs still overlap (at least 20 bp plus the natural length variation "
             "of your amplicon). Reads shorter than the truncation length are discarded, "
             "so never truncate beyond the read length. Then re-run without `--profile-only`."),
            "",
            "The \"median Q < 25\" column is a pointer for your review, not a recommendation.",
            "",
            f"*{DISCLAIMER}*",
            "",
        ]
        return "\n".join(lines)

    ov = summary.get("overlap_check", {})
    lines += [
        "## Parameters", "",
        "| Parameter | Value |", "|---|---|",
        *[f"| {k} | {v} |" for k, v in params.items()],
        "",
    ]
    if ov:
        if ov["status"] == "unchecked":
            lines.append("Overlap check: not run (give `--amplicon-length` to check it).")
        else:
            lines.append(f"Overlap check: {ov['overlap']} bp after truncation "
                         f"(recommended ≥ {ov['required']} bp): **{ov['status']}**.")
        lines.append("")
    short = {d: v for d, v in (engine.get("pct_reads_shorter_than_trunc_len") or {}).items() if v}
    if short:
        lines += ["**Reads shorter than the truncation length are discarded:** "
                  + ", ".join(f"{d} {v}%" for d, v in short.items()) + ".", ""]

    lines += [
        "## Summary", "",
        f"- Samples: **{summary['samples']}**",
        (f"- ASVs after chimera removal: **{summary['asvs']}** "
         f"(of {summary['asvs_before_chimera_removal']} before)"),
        (f"- Reads in: {summary['reads_in']:,}; in final ASV table: {summary['reads_final']:,} "
         f"({summary['pct_final']}%)"),
        f"- Flagged samples: {', '.join(summary['flagged_samples']) or 'none'}",
        "",
        "## Read tracking", "",
        "| Sample | Input | Filtered | DenoisedF | DenoisedR | Merged | Non-chimeric | Kept | Flags | QC flags (claw-amplicon-qc) |",
        "|---|---|---|---|---|---|---|---|---|---|",
    ]
    for r in track:
        lines.append(
            f"| {r['sample']} | {r['input']} | {r['filtered']} | {r['denoisedF']} | "
            f"{r['denoisedR']} | {r['merged']} | {r['nonchim']} | {_pct(r['nonchim'], r['input'])} | "
            f"{', '.join(r['flags']) or '—'} | {', '.join(r['qc_flags']) or '—'} |")
    lines.append("")

    tax = summary.get("taxonomy")
    if tax:
        lines += ["## Taxonomy", "",
                  (f"Reference: `{tax['reference']}` (naive Bayesian classifier, "
                   f"minBoot {params.get('min_boot', 50)})."), "",
                  "| Rank | ASVs assigned | Share |", "|---|---|---|"]
        for rank, n in tax["assigned"].items():
            lines.append(f"| {rank} | {n} | {_pct(n, summary['asvs'])} |")
        lines += ["", ("An unassigned rank means the bootstrap confidence was below minBoot, "
                       "not that the organism is novel."), ""]
    else:
        lines += ["## Taxonomy", "", "Skipped (`--skip-taxonomy`).", ""]

    lines += [
        "## Flags", "",
        "| Flag | Meaning |", "|---|---|",
        "| low_filter_retention | under half the reads passed filterAndTrim: check truncLen / maxEE against the quality profile |",
        "| low_merge_rate | under half the denoised reads merged: reads probably do not overlap after truncation |",
        "| high_chimera_fraction | over a quarter of merged reads were chimeric: check primers were removed |",
        "| low_final_reads | fewer final reads than the low-count threshold |",
        "",
        "Flags are informational. Excluding a sample is the researcher's decision.",
        "",
        f"*{DISCLAIMER}*",
        "",
    ]
    return "\n".join(lines)


# ──────────────────────────────────────────────
# CLI
# ──────────────────────────────────────────────

def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="DADA2 denoising, chimera removal and taxonomy for primer-trimmed "
        "paired-end 16S/18S amplicon reads.")
    p.add_argument("--input", type=Path,
                   help="claw-amplicon-qc output folder, its cutadapt_trimmed/ folder, "
                   "or any folder of primer-trimmed R1/R2 FASTQ pairs")
    p.add_argument("--output", type=Path, help="Output folder")
    p.add_argument("--demo", action="store_true",
                   help="Run on the bundled claw-amplicon-qc demo output (1 V4 sample)")
    p.add_argument("--profile-only", action="store_true",
                   help="Write quality profiles and stop, so truncation can be chosen")
    p.add_argument("--trunc-len-f", type=int, help="Truncate R1 to this length (0 = no truncation)")
    p.add_argument("--trunc-len-r", type=int, help="Truncate R2 to this length (0 = no truncation)")
    p.add_argument("--amplicon-length", type=int,
                   help="Expected amplicon length without primers, for the overlap check "
                   "(e.g. 253 for V4 515F/806R)")
    p.add_argument("--length-variation", type=int, default=0,
                   help="Biological length variation of the amplicon in bp (default 0)")
    p.add_argument("--max-ee-f", type=float, default=2.0, help="maxEE for R1 (default 2)")
    p.add_argument("--max-ee-r", type=float, default=2.0, help="maxEE for R2 (default 2)")
    p.add_argument("--trunc-q", type=int, default=2, help="truncQ (default 2)")
    p.add_argument("--min-overlap", type=int, default=MIN_MERGE_OVERLAP,
                   help="mergePairs minOverlap (default 12)")
    p.add_argument("--pool", choices=["false", "pseudo", "true"], default="false",
                   help="dada() sample pooling (default false: samples independently)")
    p.add_argument("--asv-length-min", type=int, help="Drop ASVs shorter than this")
    p.add_argument("--asv-length-max", type=int, help="Drop ASVs longer than this")
    p.add_argument("--taxonomy-ref", type=Path,
                   help="assignTaxonomy training FASTA, e.g. silva_nr99_v138.2_toGenus_trainset.fa.gz")
    p.add_argument("--species-ref", type=Path,
                   help="Optional addSpecies FASTA, e.g. silva_v138.2_assignSpecies.fa.gz")
    p.add_argument("--skip-taxonomy", action="store_true", help="Stop after the ASV table")
    p.add_argument("--min-boot", type=int, default=50, help="assignTaxonomy minBoot (default 50)")
    p.add_argument("--low-count-threshold", type=int, default=1000,
                   help="Final reads below which low_final_reads fires (default 1000)")
    p.add_argument("--threads", type=int, default=1, help="Threads for DADA2 (default 1)")
    p.add_argument("--seed", type=int, default=100, help="Random seed (default 100)")
    return p


def _validate(parser: argparse.ArgumentParser, args: argparse.Namespace) -> None:
    if args.output is None:
        parser.error("--output is required")
    if args.demo:
        for k, v in DEMO_ARGS.items():
            if getattr(args, k) is None:
                setattr(args, k, v)
        args.input = DEMO_INPUT
        return
    if args.input is None:
        parser.error("--input is required (or use --demo)")
    if args.profile_only:
        return
    if args.trunc_len_f is None or args.trunc_len_r is None:
        parser.error("--trunc-len-f and --trunc-len-r are required for a full run. "
                     "Run with --profile-only first and choose them from the quality profiles.")
    if min(args.trunc_len_f, args.trunc_len_r) < 0:
        parser.error("truncation lengths must be >= 0")
    if args.taxonomy_ref is None and not args.skip_taxonomy:
        parser.error("--taxonomy-ref is required (or pass --skip-taxonomy)")
    for ref in (args.taxonomy_ref, args.species_ref):
        if ref is not None and not ref.is_file():
            parser.error(f"reference file not found: {ref}")


def _input_label(path: Path) -> str:
    try:
        return path.resolve().relative_to(SKILL_DIR).as_posix()
    except ValueError:
        return path.name


def _ref_dataset(ref: Path, demo: bool, dada2_version: str) -> Dataset:
    if demo:
        return Dataset("https://bioconductor.org", "dada2/extdata/example_train_set.fa.gz",
                       dada2_version)
    return Dataset("file", ref.name, f"sha256:{sha256_file(ref)[:16]}")


def run(args: argparse.Namespace) -> dict[str, Any]:
    out: Path = args.output
    fastq_dir, qc_summary = resolve_input(args.input)
    pairs = discover_pairs(fastq_dir)
    qc_flags = load_qc_flags(qc_summary)

    overlap = None
    if not args.profile_only:
        overlap = check_overlap(args.trunc_len_f, args.trunc_len_r,
                                args.amplicon_length, args.length_variation)
        if overlap["status"] == "fatal":
            raise Dada2SkillError(
                f"truncation leaves {overlap['overlap']} bp of overlap on a "
                f"{args.amplicon_length} bp amplicon; mergePairs needs at least "
                f"{MIN_MERGE_OVERLAP}. Lengthen --trunc-len-f/--trunc-len-r.")
        if overlap["status"] == "warn":
            print(f"warning: only {overlap['overlap']} bp of overlap after truncation "
                  f"(DADA2 recommends >= {overlap['required']}).", file=sys.stderr)

    rscript = find_rscript()
    tax_ref = species_ref = None
    if not args.profile_only and not args.skip_taxonomy:
        tax_ref = demo_taxonomy_ref(rscript) if args.demo else args.taxonomy_ref
        species_ref = args.species_ref

    out.mkdir(parents=True, exist_ok=True)
    config = {
        "output_dir": str(out.resolve()),
        "samples": [p.sample for p in pairs],
        "r1": [str(p.r1.resolve()) for p in pairs],
        "r2": [str(p.r2.resolve()) for p in pairs],
        "profile_only": bool(args.profile_only),
        "n_profile_reads": 5000,
        "trunc_len_f": args.trunc_len_f or 0,
        "trunc_len_r": args.trunc_len_r or 0,
        "max_ee_f": args.max_ee_f,
        "max_ee_r": args.max_ee_r,
        "trunc_q": args.trunc_q,
        "min_overlap": args.min_overlap,
        "pool": args.pool,
        "asv_length_min": args.asv_length_min,
        "asv_length_max": args.asv_length_max,
        "taxonomy_ref": str(Path(tax_ref).resolve()) if tax_ref else None,
        "species_ref": str(Path(species_ref).resolve()) if species_ref else None,
        "min_boot": args.min_boot,
        "threads": args.threads,
        "seed": args.seed,
        "learn_nbases": int(1e8),
    }
    engine = run_engine(rscript, config)
    input_label = "demo_qc_output (bundled)" if args.demo else _input_label(args.input)

    if args.profile_only:
        summary = {"mode": "profile", "samples": len(pairs),
                   "read_lengths": engine["read_lengths"],
                   "median_q_below_25_at": engine["median_q_below_25_at"]}
        report = render_report(summary, [], {}, input_label, engine)
        return {"summary": summary, "data": {"engine": engine, "samples": [p.sample for p in pairs]},
                "report": report, "datasets": [], "files": []}

    thresholds = Thresholds(low_count=args.low_count_threshold)
    track = read_tracking(out / "tables" / "read_tracking.tsv")
    for row in track:
        row["flags"] = sample_flags(row, thresholds)
        row["qc_flags"] = qc_flags.get(row["sample"], [])

    reads_in = sum(r["input"] for r in track)
    reads_final = sum(r["nonchim"] for r in track)
    summary: dict[str, Any] = {
        "mode": "full",
        "samples": len(track),
        "asvs": engine["asvs"],
        "asvs_before_chimera_removal": engine["asvs_before_chimera_removal"],
        "reads_in": reads_in,
        "reads_final": reads_final,
        "pct_final": round(100 * reads_final / reads_in, 2) if reads_in else 0.0,
        "flagged_samples": [r["sample"] for r in track if r["flags"]],
        "overlap_check": overlap,
    }
    datasets = []
    if tax_ref:
        ref_name = ("example_train_set.fa.gz (dada2 package demo set)" if args.demo
                    else Path(tax_ref).name)
        summary["taxonomy"] = {"reference": ref_name, **engine.get("taxonomy", {})}
        datasets.append(_ref_dataset(Path(tax_ref), args.demo, engine["dada2"]))
        if species_ref:
            summary["taxonomy"]["species_reference"] = Path(species_ref).name
            datasets.append(_ref_dataset(Path(species_ref), False, engine["dada2"]))

    params = {
        "trunc_len_f": args.trunc_len_f, "trunc_len_r": args.trunc_len_r,
        "max_ee": f"{args.max_ee_f:g}, {args.max_ee_r:g}", "trunc_q": args.trunc_q,
        "maxN": 0, "rm.phix": "TRUE", "min_overlap": args.min_overlap, "pool": args.pool,
        "chimera_method": "consensus", "min_boot": args.min_boot, "seed": args.seed,
    }
    if args.asv_length_min or args.asv_length_max:
        params["asv_length_window"] = f"{args.asv_length_min or '-'}..{args.asv_length_max or '-'}"
    report = render_report(summary, track, params, input_label, engine)
    data = {"parameters": params, "read_tracking": track, "engine": engine}
    return {"summary": summary, "data": data, "report": report, "datasets": datasets}


def repro_args(args: argparse.Namespace) -> list[str | ReproPath]:
    out: list[str | ReproPath] = []
    if args.demo:
        out.append("--demo")
    else:
        out += ["--input", ReproPath(args.input.resolve())]
    out += ["--output", ReproPath(args.output, anchor="output_dir")]
    skip = {"input", "output", "demo"}
    for key, value in sorted(vars(args).items()):
        if key in skip or value is None or value is False:
            continue
        flag = "--" + key.replace("_", "-")
        if value is True:
            out.append(flag)
        elif isinstance(value, Path):
            out += [flag, ReproPath(value.resolve())]
        else:
            out += [flag, str(value)]
    return out


def write_bundle(args: argparse.Namespace, out: Path) -> None:
    write_portable_commands_sh(
        out,
        ReproCommand(script_path=Path("skills") / SKILL_DIR.name / "amplicon_dada2.py",
                     args=repro_args(args),
                     comment="Re-run claw-amplicon-dada2 (needs the skill's conda environment)"),
        repo_root=_PROJECT_ROOT,
    )
    write_environment_yml(
        out, "clawbio-amplicon-dada2", pip_deps=[],
        conda_deps=["r-base>=4.4", "bioconductor-dada2>=1.34", "r-jsonlite"],
        channels=["conda-forge", "bioconda"],
    )
    files = sorted(p for p in out.rglob("*")
                   if p.is_file() and "reproducibility" not in p.relative_to(out).parts)
    write_checksums(files, out, anchor=out)


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    _validate(parser, args)
    out: Path = args.output
    try:
        res = run(args)
    except Dada2SkillError as exc:
        print(f"claw-amplicon-dada2: error: {exc}", file=sys.stderr)
        return 1
    (out / "report.md").write_text(res["report"])
    write_result_json(out, SKILL_NAME, skill_version(__file__), res["summary"], res["data"],
                      datasets=res["datasets"], status="ok", ok=True)
    write_bundle(args, out)
    s = res["summary"]
    if s["mode"] == "profile":
        print(f"Quality profiles written for {s['samples']} sample(s). "
              f"Choose --trunc-len-f/--trunc-len-r from {out / 'figures'}.")
    else:
        print(f"{s['asvs']} ASVs across {s['samples']} sample(s); "
              f"{s['pct_final']}% of reads kept. Flagged: {', '.join(s['flagged_samples']) or 'none'}")
    print(f"Report: {out / 'report.md'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
