"""Tests for claw-amplicon-dada2 (red/green TDD).

Two layers:

* Pure-Python logic (pair discovery, input resolution, overlap arithmetic,
  per-sample flags, report rendering) runs everywhere, including the main
  Python CI job, which has no R.
* End-to-end runs need ``Rscript`` with the Bioconductor ``dada2`` package.
  They skip when it is missing. CI's shell-harness job builds
  ``environment.yml`` with micromamba and runs ``tests/run_test.sh``, which
  calls these same end-to-end tests, so they do run in CI.
"""

from __future__ import annotations

import gzip
import importlib.util
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
from hypothesis import example, given, settings
from hypothesis import strategies as st

SKILL_DIR = Path(__file__).resolve().parent.parent
SCRIPT = SKILL_DIR / "amplicon_dada2.py"
DEMO_DIR = SKILL_DIR / "examples" / "demo_qc_output"


def _load_module():
    spec = importlib.util.spec_from_file_location("amplicon_dada2", SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    sys.modules["amplicon_dada2"] = mod
    spec.loader.exec_module(mod)
    return mod


ad = _load_module()


def _has_dada2() -> bool:
    rscript = shutil.which("Rscript")
    if rscript is None:
        return False
    proc = subprocess.run(
        [rscript, "-e", "quit(status = !requireNamespace('dada2', quietly = TRUE))"],
        capture_output=True, check=False,
    )
    return proc.returncode == 0


HAS_DADA2 = _has_dada2()
needs_dada2 = pytest.mark.skipif(
    not HAS_DADA2,
    reason="needs Rscript + Bioconductor dada2 (micromamba create -f skills/claw-amplicon-dada2/environment.yml)",
)


def touch_fastq(path: Path, n: int = 1) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as fh:
        for i in range(n):
            fh.write(f"@r{i}\nACGT\n+\nIIII\n")
    return path


def run_cli(args, expect_code=0):
    result = subprocess.run(
        [sys.executable, str(SCRIPT), *map(str, args)],
        capture_output=True, text=True, check=False,
    )
    if expect_code is not None:
        assert result.returncode == expect_code, (
            f"expected exit {expect_code}, got {result.returncode}\n"
            f"stdout: {result.stdout}\nstderr: {result.stderr}"
        )
    return result


# ──────────────────────────────────────────────
# Pair discovery
# ──────────────────────────────────────────────

class TestDiscoverPairs:
    def test_illumina_names(self, tmp_path):
        touch_fastq(tmp_path / "S1_R1_001.fastq.gz")
        touch_fastq(tmp_path / "S1_R2_001.fastq.gz")
        touch_fastq(tmp_path / "S2_R1.fastq.gz")
        touch_fastq(tmp_path / "S2_R2.fastq.gz")
        pairs = ad.discover_pairs(tmp_path)
        assert [p.sample for p in pairs] == ["S1", "S2"]
        assert pairs[0].r1.name == "S1_R1_001.fastq.gz"
        assert pairs[0].r2.name == "S1_R2_001.fastq.gz"

    def test_prefix_names(self, tmp_path):
        touch_fastq(tmp_path / "R1_soilA.fq.gz")
        touch_fastq(tmp_path / "R2_soilA.fq.gz")
        pairs = ad.discover_pairs(tmp_path)
        assert [(p.sample, p.r1.name, p.r2.name) for p in pairs] == [
            ("soilA", "R1_soilA.fq.gz", "R2_soilA.fq.gz")
        ]

    def test_orphan_r1_is_rejected(self, tmp_path):
        touch_fastq(tmp_path / "S1_R1.fastq.gz")
        with pytest.raises(ad.Dada2SkillError, match="S1"):
            ad.discover_pairs(tmp_path)

    def test_empty_folder_is_rejected(self, tmp_path):
        with pytest.raises(ad.Dada2SkillError, match="No paired-end FASTQ"):
            ad.discover_pairs(tmp_path)

    def test_non_fastq_files_ignored(self, tmp_path):
        touch_fastq(tmp_path / "S1_R1.fastq.gz")
        touch_fastq(tmp_path / "S1_R2.fastq.gz")
        (tmp_path / "S1_R1.txt").write_text("x")
        assert len(ad.discover_pairs(tmp_path)) == 1


@settings(deadline=None, max_examples=30)
@given(names=st.lists(
    st.text(alphabet="abcdefXYZ0123456789-", min_size=1, max_size=8),
    min_size=1, max_size=6, unique=True),
    data=st.data())
def test_property_discovery_does_not_depend_on_creation_order(tmp_path_factory, names, data):
    """Output does not depend on input order (AGENTS.md property table)."""
    order = data.draw(st.permutations(names))
    a = tmp_path_factory.mktemp("a")
    b = tmp_path_factory.mktemp("b")
    for n in names:
        touch_fastq(a / f"{n}_R1.fastq.gz")
        touch_fastq(a / f"{n}_R2.fastq.gz")
    for n in order:
        touch_fastq(b / f"{n}_R2.fastq.gz")
        touch_fastq(b / f"{n}_R1.fastq.gz")
    da = [(p.sample, p.r1.name, p.r2.name) for p in ad.discover_pairs(a)]
    db = [(p.sample, p.r1.name, p.r2.name) for p in ad.discover_pairs(b)]
    assert da == db
    assert sorted(s for s, _, _ in da) == sorted(names)


# ──────────────────────────────────────────────
# Input resolution (chaining from claw-amplicon-qc)
# ──────────────────────────────────────────────

class TestResolveInput:
    def test_qc_output_folder(self):
        fastq_dir, qc = ad.resolve_input(DEMO_DIR)
        assert fastq_dir == DEMO_DIR / "cutadapt_trimmed"
        assert qc == DEMO_DIR / "qc_summary.json"

    def test_plain_fastq_folder(self, tmp_path):
        touch_fastq(tmp_path / "S1_R1.fastq.gz")
        fastq_dir, qc = ad.resolve_input(tmp_path)
        assert fastq_dir == tmp_path and qc is None

    def test_trimmed_folder_finds_sibling_summary(self):
        _, qc = ad.resolve_input(DEMO_DIR / "cutadapt_trimmed")
        assert qc == DEMO_DIR / "qc_summary.json"

    def test_missing_folder(self, tmp_path):
        with pytest.raises(ad.Dada2SkillError, match="not a folder"):
            ad.resolve_input(tmp_path / "nope")


class TestQcFlags:
    def test_single_flag_string_is_a_list(self):
        """claw-amplicon-qc writes a lone flag as a JSON string (jsonlite auto_unbox)."""
        flags = ad.load_qc_flags(DEMO_DIR / "qc_summary.json")
        assert flags == {"demo": ["low_read_count"]}

    def test_list_and_empty(self, tmp_path):
        p = tmp_path / "qc_summary.json"
        p.write_text(json.dumps({"samples": [
            {"sample": "a", "flags": ["extreme_drop", "low_read_count"]},
            {"sample": "b", "flags": []},
            {"sample": "c"},
        ]}))
        assert ad.load_qc_flags(p) == {
            "a": ["extreme_drop", "low_read_count"], "b": [], "c": []}

    def test_none_path(self):
        assert ad.load_qc_flags(None) == {}


# ──────────────────────────────────────────────
# Overlap arithmetic
# ──────────────────────────────────────────────

class TestOverlap:
    def test_known_answer_v4_tutorial(self):
        """DADA2 tutorial (2x250 V4, truncLen=c(240,160)), dada2 1.37.0 tutorial,
        raw.githubusercontent.com/benjjneb/dada2/gh-pages/tutorial.html, fetched
        2026-12-05: forward and reverse reads "almost completely overlap".
        V4 515F/806R amplicon without primers is 253 bp, so 240+160-253 = 147."""
        res = ad.check_overlap(240, 160, 253)
        assert res["overlap"] == 147
        assert res["status"] == "ok"

    def test_below_merge_minimum_is_fatal(self):
        """mergePairs needs at least 12 overlapping bases (DADA2 tutorial)."""
        res = ad.check_overlap(150, 100, 253)
        assert res["status"] == "fatal"

    def test_between_12_and_20_plus_variation_warns(self):
        """Tutorial: keep "20 + biological.length.variation nucleotides of overlap"."""
        res = ad.check_overlap(140, 130, 253)  # overlap 17
        assert res["overlap"] == 17
        assert res["status"] == "warn"
        res = ad.check_overlap(150, 130, 253, length_variation=10)  # 27 < 30
        assert res["status"] == "warn"

    def test_unknown_amplicon_length(self):
        assert ad.check_overlap(240, 160, None)["status"] == "unchecked"

    def test_no_truncation(self):
        assert ad.check_overlap(0, 160, 253)["status"] == "unchecked"


@given(f=st.integers(1, 400), r=st.integers(1, 400), amp=st.integers(50, 600),
       extra=st.integers(1, 50))
def test_property_longer_truncation_never_worsens_overlap(f, r, amp, extra):
    rank = {"fatal": 0, "warn": 1, "ok": 2}
    a = ad.check_overlap(f, r, amp)
    b = ad.check_overlap(f + extra, r, amp)
    assert b["overlap"] == a["overlap"] + extra
    assert rank[b["status"]] >= rank[a["status"]]


# ──────────────────────────────────────────────
# Per-sample flags
# ──────────────────────────────────────────────

TUTORIAL_TRACK = [
    # DADA2 tutorial read-tracking table (dada2 1.37.0 tutorial,
    # raw.githubusercontent.com/benjjneb/dada2/gh-pages/tutorial.html,
    # fetched 2026-12-05). The tutorial calls this "Looks good! ... there is
    # no over-large drop associated with any single step."
    ("F3D0", 7793, 7113, 6976, 6979, 6540, 6528),
    ("F3D1", 5869, 5299, 5227, 5239, 5028, 5017),
    ("F3D141", 5958, 5463, 5331, 5357, 4986, 4863),
    ("F3D142", 3183, 2914, 2799, 2830, 2595, 2521),
    ("F3D143", 3178, 2941, 2822, 2868, 2553, 2519),
    ("F3D144", 4827, 4312, 4151, 4228, 3646, 3507),
]


def _row(input_, filtered, dF, dR, merged, nonchim):
    return {"input": input_, "filtered": filtered, "denoisedF": dF,
            "denoisedR": dR, "merged": merged, "nonchim": nonchim}


class TestSampleFlags:
    @pytest.mark.parametrize("row", TUTORIAL_TRACK, ids=[r[0] for r in TUTORIAL_TRACK])
    def test_known_answer_tutorial_rows_raise_no_flags(self, row):
        assert ad.sample_flags(_row(*row[1:])) == []

    def test_merge_failure(self):
        # reads that do not overlap: denoise fine, almost nothing merges
        assert "low_merge_rate" in ad.sample_flags(_row(5000, 4500, 4400, 4400, 300, 290))

    def test_chimera_heavy(self):
        assert "high_chimera_fraction" in ad.sample_flags(_row(5000, 4500, 4400, 4400, 4000, 2000))

    def test_filter_loss(self):
        assert "low_filter_retention" in ad.sample_flags(_row(5000, 1000, 990, 990, 950, 940))

    def test_low_final(self):
        assert "low_final_reads" in ad.sample_flags(_row(600, 550, 540, 540, 520, 510))

    def test_threshold_is_configurable(self):
        row = _row(600, 550, 540, 540, 520, 510)
        assert "low_final_reads" not in ad.sample_flags(row, ad.Thresholds(low_count=100))

    def test_zero_input(self):
        assert ad.sample_flags(_row(0, 0, 0, 0, 0, 0)) == ["no_reads"]

    def test_nothing_survived_filter(self):
        flags = ad.sample_flags(_row(500, 0, 0, 0, 0, 0))
        assert "low_filter_retention" in flags and "low_final_reads" in flags


counts = st.integers(0, 20000)


@given(c=st.lists(counts, min_size=6, max_size=6), drop=st.integers(1, 5000))
def test_property_fewer_final_reads_never_clears_a_flag(c, drop):
    """More evidence of loss never moves the result towards 'clean'."""
    c = sorted(c, reverse=True)  # read counts can only fall along the pipeline
    row = _row(c[0], c[1], c[2], c[3], c[4], c[5])
    worse = dict(row, nonchim=max(0, row["nonchim"] - drop))
    before = set(ad.sample_flags(row))
    after = set(ad.sample_flags(worse))
    assert {"low_final_reads", "high_chimera_fraction"} & before <= after


@given(field=st.sampled_from(["input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim"]),
       bad=st.sampled_from([float("nan"), float("inf"), -1, None]))
@example(field="input", bad=float("nan"))
def test_property_bad_counts_never_look_clean(field, bad):
    """NaN, infinity, negative or missing counts never produce a clean sample."""
    row = dict(_row(*TUTORIAL_TRACK[0][1:]), **{field: bad})
    assert ad.sample_flags(row) == ["invalid_counts"]


# ──────────────────────────────────────────────
# CLI validation (no R needed: these fail before R is called)
# ──────────────────────────────────────────────

class TestCliValidation:
    def test_requires_output(self):
        r = run_cli(["--demo"], expect_code=2)
        assert "--output" in r.stderr

    def test_full_run_requires_trunc_len(self, tmp_path):
        r = run_cli(["--input", DEMO_DIR, "--output", tmp_path / "o",
                     "--taxonomy-ref", DEMO_DIR / "qc_summary.json"], expect_code=2)
        assert "--trunc-len-f" in r.stderr

    def test_full_run_requires_reference_or_skip(self, tmp_path):
        r = run_cli(["--input", DEMO_DIR, "--output", tmp_path / "o",
                     "--trunc-len-f", "240", "--trunc-len-r", "200"], expect_code=2)
        assert "--taxonomy-ref" in r.stderr

    def test_fatal_overlap_aborts_before_r(self, tmp_path):
        r = run_cli(["--input", DEMO_DIR, "--output", tmp_path / "o",
                     "--trunc-len-f", "120", "--trunc-len-r", "120",
                     "--amplicon-length", "253", "--skip-taxonomy"], expect_code=1)
        assert "overlap" in r.stderr.lower()
        assert not (tmp_path / "o" / "result.json").exists()

    def test_bad_pool_value(self, tmp_path):
        run_cli(["--demo", "--output", tmp_path, "--pool", "maybe"], expect_code=2)


# ──────────────────────────────────────────────
# Report rendering (no R needed)
# ──────────────────────────────────────────────

def test_report_has_disclaimer_and_no_absolute_paths(tmp_path):
    summary = {
        "mode": "full", "samples": 1, "asvs": 3, "asvs_before_chimera_removal": 4,
        "reads_in": 100, "reads_final": 80, "pct_final": 80.0, "flagged_samples": [],
        "taxonomy": {"reference": "ref.fa.gz", "assigned": {"Kingdom": 3, "Phylum": 2}},
    }
    track = [dict(sample="s1", **_row(100, 90, 88, 88, 85, 80), flags=[], qc_flags=[])]
    text = ad.render_report(summary, track, params={"trunc_len_f": 240, "trunc_len_r": 200},
                            input_label="demo_qc_output", engine={"dada2": "1.38.0", "R": "4.4.1"})
    assert ad.DISCLAIMER in text
    assert str(tmp_path) not in text and "/home/" not in text
    assert "| s1 |" in text


# ──────────────────────────────────────────────
# End to end (needs R + dada2)
# ──────────────────────────────────────────────

def _parse_output_contract(skill_md: Path) -> list[str]:
    text = skill_md.read_text()
    m = re.search(r"## Output Structure\s+```[^\n]*\n(.*?)```", text, re.DOTALL)
    if not m:
        return []
    files, stack = [], []
    for line in m.group(1).splitlines()[1:]:
        if not line.strip() or "(optional)" in line:
            continue
        depth = (len(line) - len(line.lstrip("│├└─ "))) // 4 - 1
        name = re.split(r"\s+#", line.lstrip("│├└─ "))[0].strip()
        stack = stack[:depth] + [name.rstrip("/")]
        if not name.endswith("/") and "{" not in name:
            files.append("/".join(stack))
    return files


@pytest.fixture(scope="module")
def demo_run(tmp_path_factory):
    if not HAS_DADA2:
        pytest.skip("needs Rscript + dada2")
    out = tmp_path_factory.mktemp("demo")
    run_cli(["--demo", "--output", out])
    return out


@needs_dada2
@pytest.mark.slow
class TestDemoEndToEnd:
    def test_output_contract(self, demo_run):
        promised = _parse_output_contract(SKILL_DIR / "SKILL.md")
        assert promised, "SKILL.md has no parseable Output Structure"
        missing = [p for p in promised if not (demo_run / p).exists()]
        assert not missing, f"promised but not produced: {missing}"

    def test_read_tracking_is_monotone(self, demo_run):
        result = json.loads((demo_run / "result.json").read_text())
        for row in result["data"]["read_tracking"]:
            assert row["input"] >= row["filtered"] >= row["merged"] >= row["nonchim"] > 0
            assert row["filtered"] >= row["denoisedF"]
            assert row["filtered"] >= row["denoisedR"]

    def test_asv_table_matches_fasta_and_taxonomy(self, demo_run):
        table = (demo_run / "tables" / "asv_table.tsv").read_text().splitlines()
        ids = [ln.split("\t")[0] for ln in table[1:]]
        fasta_ids = [ln[1:] for ln in (demo_run / "asv_sequences.fasta").read_text().splitlines()
                     if ln.startswith(">")]
        tax = (demo_run / "tables" / "taxonomy.tsv").read_text().splitlines()
        tax_ids = [ln.split("\t")[0] for ln in tax[1:]]
        assert ids == fasta_ids == tax_ids
        assert len(ids) == json.loads((demo_run / "result.json").read_text())["summary"]["asvs"]
        # column sums equal the non-chimeric read counts
        header = table[0].split("\t")
        result = json.loads((demo_run / "result.json").read_text())
        nonchim = {r["sample"]: r["nonchim"] for r in result["data"]["read_tracking"]}
        for j, sample in enumerate(header[1:], start=1):
            assert sum(int(ln.split("\t")[j]) for ln in table[1:]) == nonchim[sample]

    def test_qc_flags_carried_through(self, demo_run):
        result = json.loads((demo_run / "result.json").read_text())
        row = result["data"]["read_tracking"][0]
        assert row["qc_flags"] == ["low_read_count"]

    def test_no_absolute_paths_in_shared_outputs(self, demo_run):
        for name in ("report.md", "result.json"):
            text = (demo_run / name).read_text()
            assert str(demo_run) not in text
            assert str(SKILL_DIR) not in text

    def test_checksums_verify(self, demo_run):
        proc = subprocess.run(["sha256sum", "-c", "reproducibility/checksums.sha256"],
                              cwd=demo_run, capture_output=True, text=True, check=False)
        assert proc.returncode == 0, proc.stdout + proc.stderr

    def test_writes_nothing_outside_output(self, demo_run):
        assert not (SKILL_DIR / "filtered").exists()
        assert not list(SKILL_DIR.glob("*.rds"))


@needs_dada2
@pytest.mark.slow
def test_profile_only_mode_stops_before_filtering(tmp_path):
    run_cli(["--input", DEMO_DIR, "--output", tmp_path, "--profile-only"])
    assert (tmp_path / "tables" / "quality_by_position.tsv").exists()
    assert (tmp_path / "figures" / "quality_profile_R1.png").exists()
    assert not (tmp_path / "tables" / "asv_table.tsv").exists()
    result = json.loads((tmp_path / "result.json").read_text())
    assert result["summary"]["mode"] == "profile"
    assert "truncate" in (tmp_path / "report.md").read_text().lower()


@needs_dada2
@pytest.mark.slow
def test_reads_shorter_than_trunc_len_are_reported(tmp_path):
    """The demo reads are mostly 253 bp after 3' primer read-through trimming
    (a few are 281). truncLen 260 discards ~95% of R1: the skill must name
    the read length as the cause, not blame overlap after the merge fails."""
    r = run_cli(["--input", DEMO_DIR, "--output", tmp_path, "--trunc-len-f", "260",
                 "--trunc-len-r", "200", "--skip-taxonomy"], expect_code=1)
    assert "shorter than truncLen 260" in r.stderr


def _taxonomy_without_bootstraps(text: str) -> str:
    """Drop the boot_* columns. assignTaxonomy breaks ties between equally
    likely genera with std::random_device (dada2 src/taxonomy.cpp), which
    set.seed cannot fix, so bootstrap values move between identical runs.
    Assigned ranks were identical across 9 demo runs on 2026-12-05."""
    rows = [ln.split("\t") for ln in text.splitlines()]
    keep = [j for j, h in enumerate(rows[0]) if not h.startswith("boot_")]
    return "\n".join("\t".join(r[j] for j in keep) for r in rows) + "\n"


@needs_dada2
@pytest.mark.slow
@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    from inline_snapshot import snapshot

    from clawbio.common import demo_runner
    outputs = demo_runner.demo_outputs("claw-amplicon-dada2", tmp_path)
    outputs["tables/taxonomy.tsv"] = _taxonomy_without_bootstraps(outputs["tables/taxonomy.tsv"])
    assert outputs == snapshot({'asv_sequences.fasta': """\
>ASV001
TACGGAGGGTGCAAACGTTGTTCGGAATTATTGGGCGTAAAGAGCATGTAGGCGGCTCGCCAAGTCTGATGTGAAAGCCCTGGGCTCAACCCAGGAAGTGCATTGGAAACTGGCGAACTTGAGTACGGGAGAGGAAAGTGGAATTTCGAGTGTAGGGGTGAAATCCGTAGATATTCGAAGGAACACCAGTGGCGAAGGCGGCTTTCTGGACCGATACTGACGCTGAGATGCGAAAGCGTGGGGAGCAAACAGG
>ASV002
TACGTAGGGTGCAAGCGTTAATCGGAATTACTGGGCGTAAAGCGTGTGTAGGCGGTTCGGAAAGAAAGATGTGAAATCCCAGGGCTCAACCTTGGAACTGCATTTTTAACTGCCGAGCTAGAGTATGTCAGAGGGGGGTAGAATTCCACGTGTAGCAGTGAAATGCGTAGATATGTGGAGGAATACCGATGGCGAAGGCAGCCCCCTGGGATAATACTGACGCTCAGACACGAAAGCGTGGGGAGCAAACAGG
>ASV003
TACGGAGGGTGCAAGCGTTATCCGGAATCACTGGGTTTAAAGGGTGCGTAGGCGGAATTATAAGTCAGAAGTGAAAGCTTAGAGCATAACTGTAAAATTGCTTTTGATACTGTAGTTCTTGAATAAGGTTGAGGTTAGCGGAATGTGACATGTAGCGGTGAAATGCATAGATATGTCATAGAACACCAATTGCGAAGGCAGCTAGCTAGACCTATATTGACGCTGAGGCACGAAAGCGTGGGGAGCGAACAGG
>ASV004
TACGGAGGGTGCGAGCGTTGTCCGGATTTATTGGGTTTAAAGGGTGCGTAGGCGGCCTGTTAAGTCAGTGGTGAAAGGTATCAGCTTAACTGATGAAGTGCCATTGAAACTGGCAGGCTTGAGTACAGACGAGGTAGGCGGAATTTATGGTGTAGCGGTGAAATGCATAGATACCATAAAGAACACCGATAGCGAAGGCAGCTTACTAGGCTGAGACTGACGCTAATGCACGAAAGCGTGGGGAGCGAACAGG
>ASV005
TACAGAGGGTGCAAGCGTTAATCGGAATTACTGGGCGTAAAGCGCGCGTAGGTGGTTGGTTAAGTTGGATGTGAAATCCCCGGGCTCAACCTGGGAACTGCATCCAAAACTGGCCAGCTAGAGTAGGGTAGAGGGTGGTGGAATTTCCTGTGTAGCGGTGAAATGCGTAGATATAGGAAGGAACACCAGTGGCGAAGGCGACCACCTGGACTCATACTGACACTGAGGTGCGAAAGCGTGGGGAGCAAACAGG
>ASV006
TACGTAGGGTGCGAGCGTTGTCCGGAATTACTGGGCGTAAAGAGCTCGTAGGTGGTTTGTCGCGTCGTCTGTGAAATTCCGGGGCTTAACTTCGGGCGTGCAGGCGATACGGGCATAACTTGAGTGCTGTAGGGGAGACTGGAATTCCTGGTGTAGCGGTGGAATGCGCAGATATCAGGAGGAACACCGATGGCGAAGGCAGGTCTCTGGGCAGTAACTGACGCTGAGGAGCGAAAGCATGGGGAGCGAACAGG
>ASV007
TACGGAGGGGGTTAGCGTTGTTCGGAATGACTGGGCGTAAAGCGCGCGTAGGCGGATCATCAAGTCGGGGGTGAAATCCCGGGGCTCAACCCCGGAATGGCCTTCGAGACTGGTGGTCTTGAGTTCGAGAGAGGTGAGTGGAATTCCGAGTGTAGAGGTGAAATTCGTAGATATTCGGAGGAACACCAGTGGCGAAGGCGGCTCACTGGCTCGACACTGACGCTGAGGTGCGAAAGCGTGGGGAGCAAACAGG
>ASV008
TACGGGGGGGGCAAGCGTTGTTCGGAATTACTGGGCGTAAAGGGCGTGTAGGCGGTCCTGCAAGTCTTTCGTGAAATCCCACAGCTCAACTGTGGAACTGCGAGGGAAACTGCAGGACTTGAGTCCGGGAGAGGAGAGTGGAATTCCCAGTGTAGCGGTGAAATGCGTAGATATTGGGAGGAACACCGGTGGCGAAGGCGGCTCTCTGGACCGGAACTGACGCTGAGGCGCGAAAGCTAGGGGAGCAAACGGG
>ASV009
TACGAAGGGGGCTAGCGTTGCTCGGAATCACTGGGCGTAAAGGGTGCGTAGGCGGGTCTTTAAGTCAGGGGTGAAATCCTGGAGCTCAACTCCAGAACTGCCTTTGATACTGAGGATCTTGAGTCCGGAAGAGGTGAGTGGAACTGCGAGTGTAGAGGTGAAATTCGTAGATATTCGCAAGAACACCAGTGGCGAAGGCGGCTCACTGGTCCGGTACTGACGCTGAGGCACGAAAGCGTGGGGAGCAAACAGG
>ASV010
TACGTAGGGTGCGAGCGTTAATCGGAATTACTGGGCGTAAAGCGTGCGCAGGCGGTTTGCTAAGACCGATGTGAAATCCCCGGGCTCAACCTGGGAACTGCATTGGTGACTGGCAGGCTAGAGTATGGCAGAGGGGGGTAGAATTCCACGTGTAGCAGTGAAATGCGTAGAGATGTGGAGGAATACCGATGGCGAAGGCAGCCCCCTGGGCCAATACTGACGCTCATGCACGAAAGCGTGGGGAGCAAACAGG
>ASV011
TACGGAGGGAGCTAGCGTTGTTCGGAATTACTGGGCGTAAAGCGCACGTAGGCGGCTTTGTAAGTTAGAGGTGAAAGCCTGGAGCTCAACTCCAGAATTGCCTTTAAGACTGCATCGCTTGAATCCAGGAGAGGTGAGTGGAATTCCGAGTGTAGAGGTGAAATTCGTAGATATTCGGAAGAACACCAGTGGCGAAGGCGGCTCACTGGACTGGTATTGACGCTGAGGTGCGAAAGCGTGGGGAGCAAACAGG
>ASV012
TACGTAGGGTGCGAGCGTTAATCGGAATTACTGGGCGTAAAGCGTGCGCAGGCGGTCTTGTAAGACAGAGGTGAAATCCCTGGGCTCAACCTAGGAATGGCCTTTGTGACTGCAAGGCTGGAGTGCGGCAGAGGGGGATGGAATTCCGCGTGTAGCAGTGAAATGCGTAGATATGCGGAGGAACACCGATGGCGAAGGCAGTCCCCTGGGCCTGCACTGACGCTCATGCACGAAAGCGTGGGGAGCAAACAGG
>ASV013
TACGAAGGGGGCTAGCGTTGTTCGGATTTACTGGGCGTAAAGCGCACGTAGGCGGATCATTAAGTCAGGGGTGAAATCCCGAGGCTCAACCTCGGAACTGCCTTTGATACTGGTGATCTTGAGTCCGGGAGAGGTGAGTGGAACTGCGAGTGTAGAGGTGAAATTCGTAGATATTCGCAAGAACACCAGTGGCGAAGGCGGCTCACTGGCCCGGAACTGACGCTGAGGTGCGAAAGCGTGGGGAGCAAACAGG
>ASV014
TACGGAGGATCCAAGCGTTATCCGGATTTATTGGGTTTAAAGGGTGCGTAGGCGGCCTGTTAAGTCAGAGGTGAAAGGCGGTAGCTTAACTATCGGAGTGCCTTTGATACTGACGGGCTTGAATACAGCTGAGGTAGGCGGAATGTGACAAGTAGCGGTGAAATGCATAGATATGTCACAGAACACCGATTGCGAAGGCAGCTTACTAAAGTGTAATTGACGCTGAGGCACGAAAGCGTGGGGATCAAACAGG
""", 'engine.json': """\
{
  "R": "4.5.3",
  "dada2": "1.38.0",
  "read_lengths": {
    "R1": {
      "n": 490,
      "min": 252,
      "median": 253,
      "max": 274
    },
    "R2": {
      "n": 490,
      "min": 252,
      "median": 253,
      "max": 281
    }
  },
  "median_q_below_25_at": {
    "R1": null,
    "R2": null
  },
  "pct_reads_shorter_than_trunc_len": {
    "R1": 0,
    "R2": 0
  },
  "asv_length_distribution_before_filter": {
    "253": 13,
    "254": 1
  },
  "asvs_before_chimera_removal": 14,
  "asvs": 14,
  "taxonomy": {
    "ranks": ["Kingdom", "Phylum", "Class", "Order", "Family", "Genus"],
    "assigned": {
      "Kingdom": 14,
      "Phylum": 13,
      "Class": 13,
      "Order": 13,
      "Family": 12,
      "Genus": 10
    }
  }
}
""", 'report.md': """\
# claw-amplicon-dada2 — DADA2 report

> **Disclaimer:** ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.

- **Input:** `demo_qc_output (bundled)`
- **Mode:** full
- **Engine:** DADA2 1.38.0 on R 4.5.3

## Read lengths and quality

| Read | Reads sampled | Min | Median | Max | Median Q < 25 from cycle |
|---|---|---|---|---|---|
| R1 | 490 | 252 | 253 | 274 | never |
| R2 | 490 | 252 | 253 | 281 | never |

See `figures/quality_profile_R1.png`, `figures/quality_profile_R2.png` and `tables/quality_by_position.tsv`.

## Parameters

| Parameter | Value |
|---|---|
| trunc_len_f | 240 |
| trunc_len_r | 200 |
| max_ee | 2, 2 |
| trunc_q | 2 |
| maxN | 0 |
| rm.phix | TRUE |
| min_overlap | 12 |
| pool | false |
| chimera_method | consensus |
| min_boot | 50 |
| seed | 100 |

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

Reference: `example_train_set.fa.gz (dada2 package demo set)` (naive Bayesian classifier, minBoot 50).

| Rank | ASVs assigned | Share |
|---|---|---|
| Kingdom | 14 | 100.0% |
| Phylum | 13 | 92.9% |
| Class | 13 | 92.9% |
| Order | 13 | 92.9% |
| Family | 12 | 85.7% |
| Genus | 10 | 71.4% |

An unassigned rank means the bootstrap confidence was below minBoot, not that the organism is novel.

## Flags

| Flag | Meaning |
|---|---|
| low_filter_retention | under half the reads passed filterAndTrim: check truncLen / maxEE against the quality profile |
| low_merge_rate | under half the denoised reads merged: reads probably do not overlap after truncation |
| high_chimera_fraction | over a quarter of merged reads were chimeric: check primers were removed |
| low_final_reads | fewer final reads than the low-count threshold |

Flags are informational. Excluding a sample is the researcher's decision.

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
""", 'result.json': """\
{
  "status": "ok",
  "ok": true,
  "skill": "claw-amplicon-dada2",
  "version": "0.1.0",
  "completed_at": "<TIMESTAMP>",
  "input_checksum": "",
  "datasets": [
    {
      "namespace": "https://bioconductor.org",
      "name": "dada2/extdata/example_train_set.fa.gz",
      "version": "1.38.0"
    }
  ],
  "summary": {
    "mode": "full",
    "samples": 1,
    "asvs": 14,
    "asvs_before_chimera_removal": 14,
    "reads_in": 490,
    "reads_final": 416,
    "pct_final": 84.9,
    "flagged_samples": [
      "demo"
    ],
    "overlap_check": {
      "overlap": 187,
      "required": 20,
      "status": "ok"
    },
    "taxonomy": {
      "reference": "example_train_set.fa.gz (dada2 package demo set)",
      "ranks": [
        "Kingdom",
        "Phylum",
        "Class",
        "Order",
        "Family",
        "Genus"
      ],
      "assigned": {
        "Kingdom": 14,
        "Phylum": 13,
        "Class": 13,
        "Order": 13,
        "Family": 12,
        "Genus": 10
      }
    }
  },
  "data": {
    "parameters": {
      "trunc_len_f": 240,
      "trunc_len_r": 200,
      "max_ee": "2, 2",
      "trunc_q": 2,
      "maxN": 0,
      "rm.phix": "TRUE",
      "min_overlap": 12,
      "pool": "false",
      "chimera_method": "consensus",
      "min_boot": 50,
      "seed": 100
    },
    "read_tracking": [
      {
        "sample": "demo",
        "input": 490,
        "filtered": 465,
        "denoisedF": 440,
        "denoisedR": 427,
        "merged": 416,
        "nonchim": 416,
        "flags": [
          "low_final_reads"
        ],
        "qc_flags": [
          "low_read_count"
        ]
      }
    ],
    "engine": {
      "R": "4.5.3",
      "dada2": "1.38.0",
      "read_lengths": {
        "R1": {
          "n": 490,
          "min": 252,
          "median": 253,
          "max": 274
        },
        "R2": {
          "n": 490,
          "min": 252,
          "median": 253,
          "max": 281
        }
      },
      "median_q_below_25_at": {
        "R1": null,
        "R2": null
      },
      "pct_reads_shorter_than_trunc_len": {
        "R1": 0,
        "R2": 0
      },
      "asv_length_distribution_before_filter": {
        "253": 13,
        "254": 1
      },
      "asvs_before_chimera_removal": 14,
      "asvs": 14,
      "taxonomy": {
        "ranks": [
          "Kingdom",
          "Phylum",
          "Class",
          "Order",
          "Family",
          "Genus"
        ],
        "assigned": {
          "Kingdom": 14,
          "Phylum": 13,
          "Class": 13,
          "Order": 13,
          "Family": 12,
          "Genus": 10
        }
      }
    }
  }
}\
""", 'tables/asv_length_distribution.tsv': """\
length_bp	n_asvs
253	13
254	1
""", 'tables/asv_table.tsv': """\
asv_id	demo
ASV001	101
ASV002	54
ASV003	42
ASV004	34
ASV005	33
ASV006	33
ASV007	27
ASV008	27
ASV009	26
ASV010	12
ASV011	9
ASV012	9
ASV013	6
ASV014	3
""", 'tables/quality_by_position.tsv': """\
direction	cycle	n_reads	mean_q	median_q	q25
R1	1	490	37.76	38	38
R1	2	490	37.72	38	38
R1	3	490	37.47	38	38
R1	4	490	37.5	38	38
R1	5	490	37.46	38	38
R1	6	490	37.28	38	38
R1	7	490	37.45	38	38
R1	8	490	37.4	38	38
R1	9	490	37.7	38	38
R1	10	490	37.31	38	38
R1	11	490	37.29	38	38
R1	12	490	37.28	38	38
R1	13	490	37.41	38	38
R1	14	490	37.3	38	38
R1	15	490	37.51	38	38
R1	16	490	37.71	38	38
R1	17	490	37.6	38	38
R1	18	490	37.31	38	38
R1	19	490	37.29	38	38
R1	20	490	37.51	38	38
R1	21	490	37.09	38	38
R1	22	490	37.46	38	38
R1	23	490	37.47	38	38
R1	24	490	37.27	38	38
R1	25	490	37.39	38	38
R1	26	490	37.04	38	38
R1	27	490	37.08	38	38
R1	28	490	37.59	38	38
R1	29	490	37.3	38	38
R1	30	490	37.62	38	38
R1	31	490	37.27	38	38
R1	32	490	37.42	38	38
R1	33	490	37.37	38	38
R1	34	490	37.59	38	38
R1	35	490	37.66	38	38
R1	36	490	37.44	38	38
R1	37	490	37.26	38	38
R1	38	490	36.96	38	38
R1	39	490	37.52	38	38
R1	40	490	37.53	38	38
R1	41	490	37.39	38	38
R1	42	490	37.74	38	38
R1	43	490	37.68	38	38
R1	44	490	37.5	38	38
R1	45	490	37.51	38	38
R1	46	490	37.57	38	38
R1	47	490	37.31	38	38
R1	48	490	37.43	38	38
R1	49	490	37.45	38	38
R1	50	490	37.43	38	38
R1	51	490	37.62	38	38
R1	52	490	36.91	38	38
R1	53	490	37.29	38	38
R1	54	490	37.52	38	38
R1	55	490	37.44	38	38
R1	56	490	37.23	38	38
R1	57	490	37.09	38	38
R1	58	490	37.36	38	38
R1	59	490	37.41	38	38
R1	60	490	37.49	38	38
R1	61	490	37.42	38	38
R1	62	490	37.41	38	38
R1	63	490	37.22	38	38
R1	64	490	37.45	38	38
R1	65	490	37.18	38	38
R1	66	490	37.38	38	38
R1	67	490	37.29	38	38
R1	68	490	37.44	38	38
R1	69	490	37.14	38	38
R1	70	490	37.31	38	38
R1	71	490	37.41	38	38
R1	72	490	37.25	38	38
R1	73	490	37.17	38	38
R1	74	490	37.59	38	38
R1	75	490	37.29	38	38
R1	76	490	37.47	38	38
R1	77	490	37.46	38	38
R1	78	490	37.41	38	38
R1	79	490	37.2	38	38
R1	80	490	37.29	38	38
R1	81	490	37.2	38	38
R1	82	490	37.41	38	38
R1	83	490	37.21	38	38
R1	84	490	37.42	38	38
R1	85	490	37.44	38	38
R1	86	490	37.01	38	38
R1	87	490	37.24	38	38
R1	88	490	37.12	38	38
R1	89	490	37.54	38	38
R1	90	490	37.33	38	38
R1	91	490	37.35	38	38
R1	92	490	37.36	38	38
R1	93	490	37.08	38	38
R1	94	490	37.24	38	38
R1	95	490	37.23	38	38
R1	96	490	37.06	38	37
R1	97	490	37.06	38	38
R1	98	490	37.31	38	38
R1	99	490	37.43	38	38
R1	100	490	37.31	38	38
R1	101	490	37.54	38	38
R1	102	490	37.14	38	38
R1	103	490	37.28	38	38
R1	104	490	37.19	38	38
R1	105	490	36.89	38	38
R1	106	490	37	38	38
R1	107	490	37.02	38	38
R1	108	490	37.09	38	38
R1	109	490	35.83	38	37
R1	110	490	36.95	38	38
R1	111	490	37.29	38	38
R1	112	490	37.26	38	38
R1	113	490	37.19	38	38
R1	114	490	37	38	38
R1	115	490	37.21	38	38
R1	116	490	37.23	38	38
R1	117	490	37	38	38
R1	118	490	37.23	38	38
R1	119	490	37.18	38	38
R1	120	490	37.18	38	38
R1	121	490	37.19	38	38
R1	122	490	36.81	38	38
R1	123	490	36.89	38	38
R1	124	490	37.06	38	38
R1	125	490	37.12	38	38
R1	126	490	37.18	38	38
R1	127	490	37.17	38	38
R1	128	490	36.83	38	38
R1	129	490	36.85	38	38
R1	130	490	36.82	38	38
R1	131	490	37.35	38	38
R1	132	490	36.6	38	38
R1	133	490	37.3	38	38
R1	134	490	37.34	38	38
R1	135	490	36.93	38	38
R1	136	490	36.76	38	38
R1	137	490	36.9	38	38
R1	138	490	37.17	38	38
R1	139	490	37.07	38	38
R1	140	490	36.91	38	38
R1	141	490	36.96	38	38
R1	142	490	37.3	38	38
R1	143	490	37.3	38	38
R1	144	490	36.98	38	38
R1	145	490	36.86	38	38
R1	146	490	37.01	38	38
R1	147	490	36.71	38	38
R1	148	490	36.41	38	38
R1	149	490	36.47	38	38
R1	150	490	37.12	38	38
R1	151	490	36.44	38	37
R1	152	490	36.75	38	37
R1	153	490	36.9	38	38
R1	154	490	37.16	38	38
R1	155	490	36.87	38	38
R1	156	490	36.99	38	38
R1	157	490	36.92	38	38
R1	158	490	37.24	38	38
R1	159	490	36.85	38	38
R1	160	490	36.9	38	38
R1	161	490	36.76	38	38
R1	162	490	36.97	38	38
R1	163	490	37.23	38	38
R1	164	490	37.09	38	38
R1	165	490	37	38	38
R1	166	490	36.93	38	38
R1	167	490	37.11	38	38
R1	168	490	36.87	38	38
R1	169	490	37.02	38	38
R1	170	490	36.9	38	38
R1	171	490	36.48	38	37.25
R1	172	490	36.83	38	38
R1	173	490	36.77	38	38
R1	174	490	37.01	38	38
R1	175	490	36.95	38	38
R1	176	490	36.82	38	38
R1	177	490	36.85	38	38
R1	178	490	36.9	38	38
R1	179	490	36.65	38	38
R1	180	490	37.1	38	38
R1	181	490	36.87	38	38
R1	182	490	36.51	38	38
R1	183	490	36.84	38	38
R1	184	490	37.31	38	38
R1	185	490	36.97	38	38
R1	186	490	37.02	38	38
R1	187	490	36.62	38	38
R1	188	490	36.72	38	38
R1	189	490	36.59	38	37
R1	190	490	36.88	38	38
R1	191	490	36.77	38	38
R1	192	490	37.07	38	38
R1	193	490	36.82	38	38
R1	194	490	37.14	38	38
R1	195	490	36.53	38	38
R1	196	490	36.13	38	36
R1	197	490	36.62	38	38
R1	198	490	36.83	38	38
R1	199	490	36.71	38	38
R1	200	490	36.65	38	38
R1	201	490	36.76	38	38
R1	202	490	36.64	38	38
R1	203	490	36.1	38	37
R1	204	490	36.05	38	37
R1	205	490	36.3	38	37
R1	206	490	36.6	38	37
R1	207	490	36.72	38	38
R1	208	490	36.94	38	38
R1	209	490	36.73	38	38
R1	210	490	36.89	38	38
R1	211	490	36.43	38	37
R1	212	490	36.39	38	37
R1	213	490	36.61	38	37
R1	214	490	36.42	38	38
R1	215	490	36.02	38	37
R1	216	490	35.83	38	36
R1	217	490	36.57	38	37
R1	218	490	36.54	38	37
R1	219	490	36.24	38	37
R1	220	490	35.91	38	37
R1	221	490	36.6	38	37
R1	222	490	36.71	38	38
R1	223	490	35.79	38	36
R1	224	490	35.7	38	36
R1	225	490	35.96	38	36
R1	226	490	35.55	38	36
R1	227	490	35.87	38	37
R1	228	490	35.91	38	37
R1	229	490	36.14	38	37
R1	230	490	35.94	38	37
R1	231	490	36.04	38	37
R1	232	490	35.85	38	36
R1	233	490	35.46	38	35.25
R1	234	490	35.36	38	36
R1	235	490	34.8	38	35
R1	236	490	35.42	38	36
R1	237	490	35.69	38	37
R1	238	490	36.31	38	36
R1	239	490	35.04	38	36
R1	240	490	35.37	38	35
R1	241	490	34.43	37	34
R1	242	490	35.21	38	36
R1	243	490	35.32	38	35.25
R1	244	490	33.38	37	33
R1	245	490	34.66	38	35
R1	246	490	33.47	37	33
R1	247	490	35.2	38	36
R1	248	490	34.81	37	35
R1	249	490	33.39	37	31
R1	250	490	34.2	37	34
R1	251	490	34	37	34
R1	252	490	33.95	37	34.25
R1	253	483	33.23	37	30
R1	254	46	29.89	35	22.25
R1	255	11	26.64	34	18
R1	256	11	28.27	28	24.5
R1	257	11	27.55	30	20
R1	258	11	25.64	30	15
R1	259	11	24.91	27	10.5
R1	260	11	22.73	21	13
R1	261	11	27.82	25	23
R1	262	11	26.55	30	17
R1	263	11	25.91	27	17.5
R1	264	11	22.82	18	13
R1	265	11	26.91	27	21.5
R1	266	11	24.91	24	18.5
R1	267	11	24.82	22	19
R1	268	11	22.18	19	17
R1	269	11	26.55	34	17
R1	270	10	25.4	28	20
R1	271	9	19.89	20	9
R1	272	9	17.56	13	8
R1	273	9	22.22	20	14
R1	274	3	14.33	15	13
R2	1	490	36.94	38	38
R2	2	490	37.58	38	38
R2	3	490	37.33	38	38
R2	4	490	37.4	38	38
R2	5	490	37.47	38	38
R2	6	490	37.28	38	38
R2	7	490	37.37	38	38
R2	8	490	37.36	38	38
R2	9	490	36.77	38	38
R2	10	490	37.18	38	38
R2	11	490	37.37	38	38
R2	12	490	36.97	38	38
R2	13	490	37.15	38	38
R2	14	490	37.08	38	38
R2	15	490	37.19	38	38
R2	16	490	37	38	38
R2	17	490	37.09	38	38
R2	18	490	37.26	38	38
R2	19	490	37.01	38	38
R2	20	490	36.88	38	38
R2	21	490	37.31	38	38
R2	22	490	37.08	38	38
R2	23	490	37.29	38	38
R2	24	490	37.23	38	38
R2	25	490	37.33	38	38
R2	26	490	37.42	38	38
R2	27	490	37.1	38	38
R2	28	490	37.06	38	38
R2	29	490	37.4	38	38
R2	30	490	37.19	38	38
R2	31	490	37	38	38
R2	32	490	37.09	38	38
R2	33	490	36.98	38	38
R2	34	490	36.75	38	38
R2	35	490	37.13	38	38
R2	36	490	36.82	38	38
R2	37	490	36.79	38	38
R2	38	490	37.32	38	38
R2	39	490	36.83	38	38
R2	40	490	36.63	38	38
R2	41	490	36.92	38	38
R2	42	490	37.07	38	38
R2	43	490	36.57	38	37
R2	44	490	36.76	38	38
R2	45	490	36.42	38	37
R2	46	490	36.62	38	38
R2	47	490	37.08	38	38
R2	48	490	37.11	38	38
R2	49	490	37.02	38	38
R2	50	490	37.04	38	38
R2	51	490	36.53	38	37
R2	52	490	36.91	38	38
R2	53	490	37.14	38	38
R2	54	490	37.32	38	38
R2	55	490	36.98	38	38
R2	56	490	36.94	38	38
R2	57	490	37.13	38	38
R2	58	490	37.27	38	38
R2	59	490	37.08	38	38
R2	60	490	37.09	38	38
R2	61	490	37.06	38	38
R2	62	490	37.13	38	38
R2	63	490	36.78	38	38
R2	64	490	36.69	38	38
R2	65	490	37.13	38	38
R2	66	490	37.25	38	38
R2	67	490	37.01	38	38
R2	68	490	36.61	38	38
R2	69	490	37.11	38	38
R2	70	490	36.66	38	38
R2	71	490	37.09	38	38
R2	72	490	37.23	38	38
R2	73	490	37.39	38	38
R2	74	490	37.33	38	38
R2	75	490	37.16	38	38
R2	76	490	37.1	38	38
R2	77	490	36.87	38	38
R2	78	490	36.93	38	38
R2	79	490	36.96	38	38
R2	80	490	36.91	38	38
R2	81	490	36.96	38	38
R2	82	490	37.05	38	38
R2	83	490	36.57	38	37
R2	84	490	37.13	38	38
R2	85	490	37.28	38	38
R2	86	490	36.84	38	38
R2	87	490	37.18	38	38
R2	88	490	37.07	38	38
R2	89	490	36.75	38	38
R2	90	490	36.86	38	38
R2	91	490	36.71	38	38
R2	92	490	36.76	38	38
R2	93	490	37.1	38	38
R2	94	490	37.19	38	38
R2	95	490	37.22	38	38
R2	96	490	37.12	38	38
R2	97	490	36.85	38	38
R2	98	490	36.73	38	37
R2	99	490	36.98	38	38
R2	100	490	36.95	38	38
R2	101	490	36.83	38	38
R2	102	490	37.14	38	38
R2	103	490	36.99	38	38
R2	104	490	36.97	38	38
R2	105	490	36.26	38	37
R2	106	490	36.75	38	37
R2	107	490	36.83	38	38
R2	108	490	36.86	38	38
R2	109	490	36.81	38	38
R2	110	490	36.4	38	37
R2	111	490	37.14	38	38
R2	112	490	36.73	38	38
R2	113	490	36.98	38	38
R2	114	490	37.04	38	38
R2	115	490	36.56	38	37
R2	116	490	36.56	38	38
R2	117	490	36.37	38	37
R2	118	490	36.68	38	37
R2	119	490	36.4	38	37
R2	120	490	36.81	38	37
R2	121	490	36.75	38	37
R2	122	490	36.43	38	37
R2	123	490	36.82	38	38
R2	124	490	36.84	38	38
R2	125	490	36.85	38	38
R2	126	490	36.73	38	38
R2	127	490	36.85	38	38
R2	128	490	36.38	38	37
R2	129	490	36.7	38	37
R2	130	490	36.39	38	37
R2	131	490	36.6	38	38
R2	132	490	36.36	38	37
R2	133	490	36.72	38	38
R2	134	490	36.47	38	37
R2	135	490	36.28	38	37
R2	136	490	35.56	38	37
R2	137	490	36.14	38	37
R2	138	490	36.15	38	37
R2	139	490	36.35	38	37
R2	140	490	36.21	38	37
R2	141	490	36.45	38	37
R2	142	490	36.52	38	37
R2	143	490	36.3	38	37
R2	144	490	36.16	38	37
R2	145	490	36.14	38	37
R2	146	490	36.44	38	37
R2	147	490	35.95	38	37
R2	148	490	36.36	38	37
R2	149	490	36.2	38	37
R2	150	490	36.06	38	37
R2	151	490	35.95	38	37
R2	152	490	35.83	38	37
R2	153	490	36.04	38	36
R2	154	490	36.3	38	37
R2	155	490	36.19	38	37
R2	156	490	35.93	38	37
R2	157	490	36.38	38	37
R2	158	490	36.46	38	37
R2	159	490	36.29	38	37
R2	160	490	36.6	38	37
R2	161	490	36.23	38	37
R2	162	490	36.02	38	37
R2	163	490	34.94	38	35
R2	164	490	34.7	38	35
R2	165	490	35.97	38	37
R2	166	490	35.94	38	36
R2	167	490	35.46	38	36
R2	168	490	35.18	38	35
R2	169	490	34.96	38	35
R2	170	490	35.92	38	37
R2	171	490	35.51	38	36
R2	172	490	35.4	38	36
R2	173	490	35.48	38	36
R2	174	490	35.2	38	36
R2	175	490	35.62	38	36
R2	176	490	35.3	38	36
R2	177	490	34.93	38	36
R2	178	490	35.29	38	36
R2	179	490	36.22	38	37
R2	180	490	35.79	38	37
R2	181	490	35.62	38	37
R2	182	490	35.15	38	37
R2	183	490	36.11	38	37
R2	184	490	35.77	38	37
R2	185	490	35.27	38	37
R2	186	490	35.35	38	36
R2	187	490	34.91	38	35.25
R2	188	490	35.14	38	35
R2	189	490	34.24	37	34
R2	190	490	35.1	38	36
R2	191	490	35.8	38	36
R2	192	490	35.13	38	36
R2	193	490	35.06	38	35
R2	194	490	34.56	38	34
R2	195	490	34.84	38	35
R2	196	490	33.66	37	34
R2	197	490	33.88	37	34
R2	198	490	33.47	37	34
R2	199	490	34.88	38	34.25
R2	200	490	34.63	38	34
R2	201	490	34.36	37	34
R2	202	490	34.29	38	34.25
R2	203	490	34.1	37	34
R2	204	490	34.14	37	34
R2	205	490	33.16	37	33.25
R2	206	490	34.72	37	34
R2	207	490	33.19	37	33.25
R2	208	490	33.67	37	34
R2	209	490	31.93	36	29
R2	210	490	33.54	37	34
R2	211	490	32.55	36	29
R2	212	490	33.8	37	34
R2	213	490	34.37	38	34
R2	214	490	34.67	37	34
R2	215	490	34.87	38	35
R2	216	490	33.76	37	34
R2	217	490	33.5	37	34
R2	218	490	31.18	35	27
R2	219	490	33.72	37	34
R2	220	490	34.68	38	35
R2	221	490	33.74	38	34
R2	222	490	33.26	36	34
R2	223	490	32.71	37	29
R2	224	490	32.44	37	29
R2	225	490	32.6	37	30
R2	226	490	31.39	36	27
R2	227	490	32.26	37	29
R2	228	490	31.69	35	29
R2	229	490	33.16	37	32
R2	230	490	33.39	37	32
R2	231	490	31.21	37	27
R2	232	490	30.91	35	26
R2	233	490	29.78	33.5	25
R2	234	490	30.66	35	25.25
R2	235	490	31.36	35	27
R2	236	490	30.79	37	25
R2	237	490	32.09	37	29
R2	238	490	28.38	30	24
R2	239	490	29.6	33	24
R2	240	490	29.1	33	24
R2	241	490	29.91	34.5	23
R2	242	490	27.21	29	21
R2	243	490	29.11	31	24
R2	244	490	28.45	31	22
R2	245	490	31.7	36	29
R2	246	490	31.86	36	29
R2	247	490	31.08	35	27
R2	248	490	27.9	30	22
R2	249	490	29.68	33	23
R2	250	490	30.6	35	26
R2	251	490	25.9	29	18
R2	252	490	27.52	29	22
R2	253	483	24.77	27	17
R2	254	87	23.33	24	17
R2	255	60	22.3	21.5	14
R2	256	60	20.22	19.5	9
R2	257	60	23.93	24	18
R2	258	60	23.67	24	17.75
R2	259	60	18.63	18	12.5
R2	260	60	20.23	18.5	9
R2	261	60	16.78	12.5	7
R2	262	60	16.75	15.5	8
R2	263	59	16.59	16	8
R2	264	58	16.64	14.5	8
R2	265	58	15.31	13.5	7.25
R2	266	57	15.37	12	8
R2	267	57	15.14	12	8
R2	268	57	17.39	16	8
R2	269	57	17.58	15	9
R2	270	57	20.58	21	13
R2	271	55	13.69	11	7
R2	272	53	17.13	15	9
R2	273	52	17.1	17.5	11
R2	274	51	14.82	11	7
R2	275	51	15.59	13	8
R2	276	51	17.9	19	8
R2	277	51	15.43	16	8
R2	278	51	16.49	15	8.5
R2	279	50	15.46	12.5	8
R2	280	50	16.56	16.5	10
R2	281	27	13.07	11	9
""", 'tables/read_tracking.tsv': """\
sample	input	filtered	denoisedF	denoisedR	merged	nonchim
demo	490	465	440	427	416	416
""", 'tables/taxonomy.tsv': """\
asv_id	Kingdom	Phylum	Class	Order	Family	Genus	sequence
ASV001	Bacteria						TACGGAGGGTGCAAACGTTGTTCGGAATTATTGGGCGTAAAGAGCATGTAGGCGGCTCGCCAAGTCTGATGTGAAAGCCCTGGGCTCAACCCAGGAAGTGCATTGGAAACTGGCGAACTTGAGTACGGGAGAGGAAAGTGGAATTTCGAGTGTAGGGGTGAAATCCGTAGATATTCGAAGGAACACCAGTGGCGAAGGCGGCTTTCTGGACCGATACTGACGCTGAGATGCGAAAGCGTGGGGAGCAAACAGG
ASV002	Bacteria	Proteobacteria	Betaproteobacteria	Burkholderiales	Oxalobacteraceae	Collimonas	TACGTAGGGTGCAAGCGTTAATCGGAATTACTGGGCGTAAAGCGTGTGTAGGCGGTTCGGAAAGAAAGATGTGAAATCCCAGGGCTCAACCTTGGAACTGCATTTTTAACTGCCGAGCTAGAGTATGTCAGAGGGGGGTAGAATTCCACGTGTAGCAGTGAAATGCGTAGATATGTGGAGGAATACCGATGGCGAAGGCAGCCCCCTGGGATAATACTGACGCTCAGACACGAAAGCGTGGGGAGCAAACAGG
ASV003	Bacteria	Bacteroidetes	Sphingobacteriia	Sphingobacteriales	Sphingobacteriaceae	Sphingobacterium	TACGGAGGGTGCAAGCGTTATCCGGAATCACTGGGTTTAAAGGGTGCGTAGGCGGAATTATAAGTCAGAAGTGAAAGCTTAGAGCATAACTGTAAAATTGCTTTTGATACTGTAGTTCTTGAATAAGGTTGAGGTTAGCGGAATGTGACATGTAGCGGTGAAATGCATAGATATGTCATAGAACACCAATTGCGAAGGCAGCTAGCTAGACCTATATTGACGCTGAGGCACGAAAGCGTGGGGAGCGAACAGG
ASV004	Bacteria	Bacteroidetes	Sphingobacteriia	Sphingobacteriales	Sphingobacteriaceae	Sphingobacterium	TACGGAGGGTGCGAGCGTTGTCCGGATTTATTGGGTTTAAAGGGTGCGTAGGCGGCCTGTTAAGTCAGTGGTGAAAGGTATCAGCTTAACTGATGAAGTGCCATTGAAACTGGCAGGCTTGAGTACAGACGAGGTAGGCGGAATTTATGGTGTAGCGGTGAAATGCATAGATACCATAAAGAACACCGATAGCGAAGGCAGCTTACTAGGCTGAGACTGACGCTAATGCACGAAAGCGTGGGGAGCGAACAGG
ASV005	Bacteria	Proteobacteria	Gammaproteobacteria	Pseudomonadales	Pseudomonadaceae	Pseudomonas	TACAGAGGGTGCAAGCGTTAATCGGAATTACTGGGCGTAAAGCGCGCGTAGGTGGTTGGTTAAGTTGGATGTGAAATCCCCGGGCTCAACCTGGGAACTGCATCCAAAACTGGCCAGCTAGAGTAGGGTAGAGGGTGGTGGAATTTCCTGTGTAGCGGTGAAATGCGTAGATATAGGAAGGAACACCAGTGGCGAAGGCGACCACCTGGACTCATACTGACACTGAGGTGCGAAAGCGTGGGGAGCAAACAGG
ASV006	Bacteria	Actinobacteria	Actinobacteria	Actinomycetales	Corynebacteriaceae	Corynebacterium	TACGTAGGGTGCGAGCGTTGTCCGGAATTACTGGGCGTAAAGAGCTCGTAGGTGGTTTGTCGCGTCGTCTGTGAAATTCCGGGGCTTAACTTCGGGCGTGCAGGCGATACGGGCATAACTTGAGTGCTGTAGGGGAGACTGGAATTCCTGGTGTAGCGGTGGAATGCGCAGATATCAGGAGGAACACCGATGGCGAAGGCAGGTCTCTGGGCAGTAACTGACGCTGAGGAGCGAAAGCATGGGGAGCGAACAGG
ASV007	Bacteria	Proteobacteria	Alphaproteobacteria	Rhodobacterales	Rhodobacteraceae	Maritimibacter	TACGGAGGGGGTTAGCGTTGTTCGGAATGACTGGGCGTAAAGCGCGCGTAGGCGGATCATCAAGTCGGGGGTGAAATCCCGGGGCTCAACCCCGGAATGGCCTTCGAGACTGGTGGTCTTGAGTTCGAGAGAGGTGAGTGGAATTCCGAGTGTAGAGGTGAAATTCGTAGATATTCGGAGGAACACCAGTGGCGAAGGCGGCTCACTGGCTCGACACTGACGCTGAGGTGCGAAAGCGTGGGGAGCAAACAGG
ASV008	Bacteria	Acidobacteria	Acidobacteria_Gp15	Gp15			TACGGGGGGGGCAAGCGTTGTTCGGAATTACTGGGCGTAAAGGGCGTGTAGGCGGTCCTGCAAGTCTTTCGTGAAATCCCACAGCTCAACTGTGGAACTGCGAGGGAAACTGCAGGACTTGAGTCCGGGAGAGGAGAGTGGAATTCCCAGTGTAGCGGTGAAATGCGTAGATATTGGGAGGAACACCGGTGGCGAAGGCGGCTCTCTGGACCGGAACTGACGCTGAGGCGCGAAAGCTAGGGGAGCAAACGGG
ASV009	Bacteria	Proteobacteria	Alphaproteobacteria	Rhizobiales	Rhodobiaceae	Anderseniella	TACGAAGGGGGCTAGCGTTGCTCGGAATCACTGGGCGTAAAGGGTGCGTAGGCGGGTCTTTAAGTCAGGGGTGAAATCCTGGAGCTCAACTCCAGAACTGCCTTTGATACTGAGGATCTTGAGTCCGGAAGAGGTGAGTGGAACTGCGAGTGTAGAGGTGAAATTCGTAGATATTCGCAAGAACACCAGTGGCGAAGGCGGCTCACTGGTCCGGTACTGACGCTGAGGCACGAAAGCGTGGGGAGCAAACAGG
ASV010	Bacteria	Proteobacteria	Betaproteobacteria	Burkholderiales	Oxalobacteraceae		TACGTAGGGTGCGAGCGTTAATCGGAATTACTGGGCGTAAAGCGTGCGCAGGCGGTTTGCTAAGACCGATGTGAAATCCCCGGGCTCAACCTGGGAACTGCATTGGTGACTGGCAGGCTAGAGTATGGCAGAGGGGGGTAGAATTCCACGTGTAGCAGTGAAATGCGTAGAGATGTGGAGGAATACCGATGGCGAAGGCAGCCCCCTGGGCCAATACTGACGCTCATGCACGAAAGCGTGGGGAGCAAACAGG
ASV011	Bacteria	Proteobacteria	Alphaproteobacteria	Sphingomonadales	Sphingomonadaceae	Sphingomonas	TACGGAGGGAGCTAGCGTTGTTCGGAATTACTGGGCGTAAAGCGCACGTAGGCGGCTTTGTAAGTTAGAGGTGAAAGCCTGGAGCTCAACTCCAGAATTGCCTTTAAGACTGCATCGCTTGAATCCAGGAGAGGTGAGTGGAATTCCGAGTGTAGAGGTGAAATTCGTAGATATTCGGAAGAACACCAGTGGCGAAGGCGGCTCACTGGACTGGTATTGACGCTGAGGTGCGAAAGCGTGGGGAGCAAACAGG
ASV012	Bacteria	Proteobacteria	Betaproteobacteria	Burkholderiales	Burkholderiales_incertae_sedis	Aquincola	TACGTAGGGTGCGAGCGTTAATCGGAATTACTGGGCGTAAAGCGTGCGCAGGCGGTCTTGTAAGACAGAGGTGAAATCCCTGGGCTCAACCTAGGAATGGCCTTTGTGACTGCAAGGCTGGAGTGCGGCAGAGGGGGATGGAATTCCGCGTGTAGCAGTGAAATGCGTAGATATGCGGAGGAACACCGATGGCGAAGGCAGTCCCCTGGGCCTGCACTGACGCTCATGCACGAAAGCGTGGGGAGCAAACAGG
ASV013	Bacteria	Proteobacteria	Alphaproteobacteria	Rhodobacterales	Rhodobacteraceae		TACGAAGGGGGCTAGCGTTGTTCGGATTTACTGGGCGTAAAGCGCACGTAGGCGGATCATTAAGTCAGGGGTGAAATCCCGAGGCTCAACCTCGGAACTGCCTTTGATACTGGTGATCTTGAGTCCGGGAGAGGTGAGTGGAACTGCGAGTGTAGAGGTGAAATTCGTAGATATTCGCAAGAACACCAGTGGCGAAGGCGGCTCACTGGCCCGGAACTGACGCTGAGGTGCGAAAGCGTGGGGAGCAAACAGG
ASV014	Bacteria	Bacteroidetes	Sphingobacteriia	Sphingobacteriales	Sphingobacteriaceae	Sphingobacterium	TACGGAGGATCCAAGCGTTATCCGGATTTATTGGGTTTAAAGGGTGCGTAGGCGGCCTGTTAAGTCAGAGGTGAAAGGCGGTAGCTTAACTATCGGAGTGCCTTTGATACTGACGGGCTTGAATACAGCTGAGGTAGGCGGAATGTGACAAGTAGCGGTGAAATGCATAGATATGTCACAGAACACCGATTGCGAAGGCAGCTTACTAAAGTGTAATTGACGCTGAGGCACGAAAGCGTGGGGATCAAACAGG
"""})
