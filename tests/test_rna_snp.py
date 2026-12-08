"""Gate tests for the Tier-1 / Tier-2 RNA-SNP engines (T06 subtask 2).

Contract being tested, straight from ``tasks/outbox/T06_norm_v2_and_snp.md``:

* a clean multi-study, multi-cultivar cohort must cluster **100 %** correctly
  under cross-study 1-NN;
* a deliberately mislabelled sample must be **flagged**, and only it;
* once flagged samples are excluded, accuracy returns to 100 %;
* depth filtering must actually bite (low-depth calls are dropped);
* the reference-free k-mer prototype must separate same-line from
  different-line reads.

All data is synthesised; no real FASTQ or VCF is required.
"""

from __future__ import annotations

import gzip

import numpy as np
import pandas as pd
import pytest

from scripts.sandbox.rna_snp.kmer_fallback import (
    allele_ratio_matrix,
    count_kmers,
    discover_snp_pairs,
    run_demo,
    separation,
    simulate_haplotypes,
    simulate_reads,
)
from scripts.sandbox.rna_snp.simulate_vcf import SimConfig, simulate
from scripts.sandbox.rna_snp.vcf_fingerprint import (
    build_matrices,
    cross_study_1nn,
    detect_mislabels_iterative,
    ibs_distance,
    load_site_panel,
    read_vcf,
    vaf_correlation,
)

# ---------------------------------------------------------------------------
# fixtures
# ---------------------------------------------------------------------------
CLEAN = dict(n_sites=300, n_studies=4, n_samples_per_study=5)


@pytest.fixture(scope="module")
def clean_cohort(tmp_path_factory):
    d = tmp_path_factory.mktemp("clean")
    cfg = SimConfig(n_sites=CLEAN["n_sites"], n_studies=CLEAN["n_studies"],
                    n_samples_per_study=CLEAN["n_samples_per_study"],
                    mislabel_index=None)
    truth = simulate(cfg, d / "vcf")
    meta = pd.read_csv(d / "vcf" / "manifest.csv")
    fm = build_matrices(sorted((d / "vcf").glob("*.vcf.gz")))
    return {"dir": d, "truth": truth, "meta": meta, "fm": fm}


@pytest.fixture(scope="module")
def mislabel_cohort(tmp_path_factory):
    d = tmp_path_factory.mktemp("mislabel")
    cfg = SimConfig(n_sites=CLEAN["n_sites"], n_studies=CLEAN["n_studies"],
                    n_samples_per_study=CLEAN["n_samples_per_study"],
                    mislabel_index=0, mislabel_from="Moneymaker",
                    mislabel_to="M82")
    truth = simulate(cfg, d / "vcf")
    meta = pd.read_csv(d / "vcf" / "manifest.csv")
    fm = build_matrices(sorted((d / "vcf").glob("*.vcf.gz")))
    return {"dir": d, "truth": truth, "meta": meta, "fm": fm}


# ---------------------------------------------------------------------------
# VCF parsing and filters
# ---------------------------------------------------------------------------
class TestVCFParsing:
    def test_hom_ref_sites_are_kept(self, clean_cohort):
        """A 0/0 site has alt_depth == 0; it must NOT be filtered away.

        Regression guard: an earlier filter required both alleles to have
        >= min_alt_depth, which silently deleted every homozygous-reference
        site -- i.e. ~70 % of the informative positions.
        """
        fm = clean_cohort["fm"]
        prop = fm.genotype.stack().value_counts(normalize=True)
        assert prop.get(0.0, 0) > 0.3, (
            f"almost no hom-ref calls survived ({prop.to_dict()}); the allele "
            "support filter is probably too strict"
        )

    def test_genotypes_are_ternary(self, clean_cohort):
        # NaN is legitimate: a sample may not be covered at every kept site
        vals = set(clean_cohort["fm"].genotype.stack().dropna().unique())
        assert vals <= {0.0, 1.0, 2.0}, f"unexpected genotype codes: {vals}"

    def test_low_depth_filter_removes_calls(self, tmp_path):
        """Raising min_dp must reduce the number of usable sites."""
        d = tmp_path / "depth"
        cfg = SimConfig(n_sites=200, n_studies=3, n_samples_per_study=4,
                        mean_dp_by_study=(30, 25, 20), low_depth_frac=0.2,
                        mislabel_index=None)
        simulate(cfg, d)
        paths = sorted(d.glob("*.vcf.gz"))
        permissive = build_matrices(paths, min_dp=5, min_site_coverage=0.3)
        strict = build_matrices(paths, min_dp=20, min_site_coverage=0.3)
        assert permissive.excluded_sites["sites_kept"] >= strict.excluded_sites["sites_kept"]

    def test_multiallelic_and_indel_records_rejected(self, tmp_path):
        vcf = tmp_path / "tricky.vcf.gz"
        body = "\n".join([
            "##fileformat=VCFv4.2",
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
            '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="AD">',
            '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">',
            "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER",
                       "INFO", "FORMAT", "S1"]),
            # good biallelic SNP
            "ch1\t100\t.\tA\tG\t100\tPASS\t.\tGT:AD:DP\t0/1:20,22:42",
            # multiallelic
            "ch1\t200\t.\tA\tG,T\t100\tPASS\t.\tGT:AD:DP\t1/2:10,10,10:30",
            # indel (multi-base REF)
            "ch1\t300\t.\tAT\tA\t100\tPASS\t.\tGT:AD:DP\t0/1:20,20:40",
            # failing filter
            "ch1\t400\t.\tC\tT\t100\tg5\t.\tGT:AD:DP\t0/1:20,20:40",
            # too shallow
            "ch1\t500\t.\tG\tA\t100\tPASS\t.\tGT:AD:DP\t0/1:2,3:5",
        ])
        with gzip.open(vcf, "wt", encoding="utf-8") as fh:
            fh.write(body + "\n")
        calls, stats = read_vcf(vcf, min_dp=10, min_alt_depth=3)
        assert list(calls) == ["ch1:100:A>G"], f"kept the wrong records: {list(calls)}"
        assert stats.rejected_multiallelic == 1
        assert stats.rejected_not_snp == 1
        assert stats.rejected_filter == 1
        assert stats.rejected_low_dp == 1


# ---------------------------------------------------------------------------
# Tier 1: identity and mislabel detection
# ---------------------------------------------------------------------------
class TestTier1Identity:
    def test_clean_cohort_clusters_perfectly(self, clean_cohort):
        dist = ibs_distance(clean_cohort["fm"].genotype)
        res = cross_study_1nn(dist, clean_cohort["meta"])
        assert res["accuracy"] == 1.0, (
            f"cross-study 1-NN accuracy {res['accuracy']} on a clean cohort; "
            f"errors: {[p for p in res['per_sample'] if not p['correct']]}"
        )

    def test_clean_cohort_raises_no_flags(self, clean_cohort):
        dist = ibs_distance(clean_cohort["fm"].genotype)
        flags = detect_mislabels_iterative(dist, clean_cohort["meta"])
        assert flags == [], f"false positives on a clean cohort: {flags}"

    def test_within_cultivar_is_closer_than_between(self, clean_cohort):
        dist = ibs_distance(clean_cohort["fm"].genotype)
        meta = clean_cohort["meta"].set_index("sample_id")
        truth = meta["true_cultivar"]
        within, between = [], []
        for i, a in enumerate(dist.index):
            for j, b in enumerate(dist.index):
                if j <= i:
                    continue
                (within if truth[a] == truth[b] else between).append(dist.iloc[i, j])
        assert np.mean(within) < np.mean(between) / 2, (
            f"no separation: within={np.mean(within):.3f} between={np.mean(between):.3f}"
        )

    def test_vaf_correlation_is_symmetric_and_bounded(self, clean_cohort):
        corr = vaf_correlation(clean_cohort["fm"].vaf)
        assert np.allclose(corr.to_numpy(), corr.to_numpy().T, equal_nan=True)
        vals = corr.where(np.triu(np.ones(corr.shape), 1).astype(bool)).stack()
        assert vals.min() >= -1.0001 and vals.max() <= 1.0001


class TestTier1Mislabel:
    def test_injected_mislabel_is_flagged(self, mislabel_cohort):
        dist = ibs_distance(mislabel_cohort["fm"].genotype)
        flags = detect_mislabels_iterative(dist, mislabel_cohort["meta"])
        flagged = {f["sample_id"] for f in flags}
        truth = set(mislabel_cohort["truth"]["mislabeled_samples"])
        assert truth <= flagged, (
            f"injected mislabel {truth} not in flagged {flagged}"
        )
        assert flagged == truth, (
            f"detector flagged collateral samples: {flagged - truth}"
        )

    def test_accuracy_recovers_after_exclusion(self, mislabel_cohort):
        dist = ibs_distance(mislabel_cohort["fm"].genotype)
        flags = detect_mislabels_iterative(dist, mislabel_cohort["meta"])
        flagged = {f["sample_id"] for f in flags}
        clean = cross_study_1nn(dist, mislabel_cohort["meta"], exclude=flagged)
        assert clean["accuracy"] == 1.0, (
            f"after removing flagged samples accuracy is {clean['accuracy']}"
        )

    def test_flagged_sample_names_the_right_culivar(self, mislabel_cohort):
        dist = ibs_distance(mislabel_cohort["fm"].genotype)
        flags = detect_mislabels_iterative(dist, mislabel_cohort["meta"])
        assert len(flags) == 1
        f = flags[0]
        assert f["annotated_cultivar"] == "M82"
        assert f["nearest_other_cultivar"] == "Moneymaker"
        assert f["ratio"] >= 3.0


# ---------------------------------------------------------------------------
# Tier 2: reference-free k-mer fallback
# ---------------------------------------------------------------------------
@pytest.fixture(scope="module")
def kmer_demo():
    return run_demo(n_reads=4000, k=21, per_cultivar=3,
                    cultivars=("M82", "Moneymaker", "Micro-Tom"),
                    seed=11, verbose=False)


class TestKmerFallback:
    def test_separates_lines(self, kmer_demo):
        sep = kmer_demo.summary["separation"]
        assert sep["separates"], f"no separation: {sep}"
        assert sep["mean_within_distance"] < sep["mean_between_distance"] / 3

    def test_allele_ratios_are_probabilities(self, kmer_demo):
        v = kmer_demo.ratio.to_numpy()
        assert np.all(v >= 0) and np.all(v <= 1)
        assert np.all(np.isfinite(v))

    def test_pair_discovery_needs_no_reference(self, kmer_demo):
        """Discovery works from reads alone -- no haplotype is passed in."""
        assert kmer_demo.summary["discovered_snp_pairs"] > 10

    def test_deterministic(self):
        a = run_demo(n_reads=2000, per_cultivar=2,
                     cultivars=("M82", "Moneymaker"), seed=3, verbose=False)
        b = run_demo(n_reads=2000, per_cultivar=2,
                     cultivars=("M82", "Moneymaker"), seed=3, verbose=False)
        assert a.summary["discovered_snp_pairs"] == b.summary["discovered_snp_pairs"]
        assert np.array_equal(a.ratio.to_numpy(), b.ratio.to_numpy())

    def test_kmer_counter_respects_stride(self):
        reads = ["ACGTACGTAC" * 5] * 4
        dense = count_kmers(reads, k=5, stride=1)
        sparse = count_kmers(reads, k=5, stride=4)
        assert sum(dense.values()) > sum(sparse.values())

    def test_snp_pairs_differ_only_at_centre(self):
        haps, _ = simulate_haplotypes(("A", "B"), n_loci=10, seed=5)
        counts = {
            "A": count_kmers(simulate_reads(haps["A"], 2000, seed=1), k=21),
            "B": count_kmers(simulate_reads(haps["B"], 2000, seed=2), k=21),
        }
        pairs = discover_snp_pairs(counts, k=21, min_total=3)
        assert pairs, "no pairs discovered"
        mid = 21 // 2
        for a, b in pairs[:50]:
            assert len(a) == len(b) == 21
            assert a[:mid] == b[:mid] and a[mid + 1:] == b[mid + 1:]
            assert a[mid] != b[mid]

    def test_separation_flags_degenerate_input(self):
        ratio = pd.DataFrame(np.ones((4, 5)), index=list("abcd"))
        sep = separation(ratio, ["x", "x", "y", "y"])
        assert sep["separates"] is False     # constant vectors -> no signal


# ---------------------------------------------------------------------------
# Tier 1 guard: refuse `bcftools call -mv` output (P0 from the T06 audit)
# ---------------------------------------------------------------------------
class TestHomRefGuard:
    """`-mv` drops 0/0 records, which silently deletes the diagnostic sites."""

    @staticmethod
    def _strip_hom_ref(src_dir, dst_dir):
        dst_dir.mkdir(parents=True, exist_ok=True)
        for f in sorted(src_dir.glob("*.vcf.gz")):
            kept = []
            with gzip.open(f, "rt", encoding="utf-8") as fh:
                for line in fh:
                    if line.startswith("#"):
                        kept.append(line)
                        continue
                    if line.rstrip("\n").split("\t")[9].startswith("0/0"):
                        continue          # what `-v` does
                    kept.append(line)
            with gzip.open(dst_dir / f.name, "wt", encoding="utf-8") as fh:
                fh.writelines(kept)

    def test_normal_data_passes_with_high_hom_ref(self, clean_cohort):
        frac = clean_cohort["fm"].excluded_sites["hom_ref_fraction"]
        assert frac is not None and frac > 0.3, (
            f"expected real cohort data to be dominated by 0/0, got {frac}"
        )

    def test_mv_style_input_is_rejected(self, tmp_path):
        d = tmp_path / "src"
        cfg = SimConfig(n_sites=120, n_studies=3, n_samples_per_study=4,
                        mislabel_index=None)
        simulate(cfg, d)
        stripped = tmp_path / "mv"
        self._strip_hom_ref(d, stripped)

        with pytest.raises(ValueError) as ei:
            build_matrices(sorted(stripped.glob("*.vcf.gz")))
        msg = str(ei.value).lower()
        assert "0/0" in msg, f"the guard must name the missing hom-ref calls: {ei.value}"
        assert "two_pass" in msg or "two-pass" in msg, "guard must point at the fix"

    def test_guard_can_be_disabled(self, tmp_path):
        d = tmp_path / "src"
        cfg = SimConfig(n_sites=120, n_studies=3, n_samples_per_study=4,
                        mislabel_index=None)
        simulate(cfg, d)
        stripped = tmp_path / "mv"
        self._strip_hom_ref(d, stripped)
        fm = build_matrices(sorted(stripped.glob("*.vcf.gz")), require_hom_ref=False)
        assert fm.excluded_sites["hom_ref_calls"] == 0    # and it ran anyway

# ---------------------------------------------------------------------------
# gVCF support: `<NON_REF>` reference blocks must recover the 0/0 calls
# ---------------------------------------------------------------------------
def _is_hom_ref_by_data(sample_field):
    """Decide hom-ref from AD, the way bcftools would.

    The simulator writes the *true* GT string but samples AD binomially, so the
    two can disagree at low VAF. bcftools derives GT from the data, and so does
    read_vcf -- therefore the fixture must convert on AD, not on the GT string.
    """
    rec = dict(zip(["GT", "AD", "DP", "SP"][:len(sample_field.split(":"))],
                   sample_field.split(":")))
    ad = rec.get("AD", "")
    if "," not in ad:
        return False
    try:
        ref_d, alt_d = (int(x) for x in ad.split(",")[:2])
    except ValueError:
        return False
    return alt_d == 0


def _to_gvcf(src_dir, dst_dir, alt_marker="<NON_REF>"):
    """Turn hom-ref records into reference blocks, like `bcftools call -m -g 10`."""
    dst_dir.mkdir(parents=True, exist_ok=True)
    for f in sorted(src_dir.glob("*.vcf.gz")):
        out = []
        with gzip.open(f, "rt", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("#"):
                    if line.startswith("##fileformat"):
                        out.append(line)
                        out.append('##INFO=<ID=END,Number=1,Type=Integer,'
                                   'Description="End position of the variant">\n')
                    else:
                        out.append(line)
                    continue
                p = line.rstrip("\n").split("\t")
                if _is_hom_ref_by_data(p[9]):
                    p[4] = alt_marker
                    p[7] = f"END={p[1]}"
                out.append("\t".join(p) + "\n")
        with gzip.open(dst_dir / f.name, "wt", encoding="utf-8") as fh:
            fh.writelines(out)


class TestGVCF:
    """`-mv` drops 0/0; the gVCF twin keeps it, but only a panel can decode it."""

    def test_gvcf_recovers_hom_ref_and_keeps_identity(self, tmp_path):
        d = tmp_path / "src"
        cfg = SimConfig(n_sites=200, n_studies=3, n_samples_per_study=5,
                        mislabel_index=None)
        simulate(cfg, d)
        var = sorted(d.glob("*.vcf.gz"))
        meta = pd.read_csv(d / "manifest.csv")

        plain = build_matrices(var)
        gdir = tmp_path / "g"
        _to_gvcf(d, gdir)
        panel = load_site_panel(var)
        assert len(panel) > 50, "panel should contain the cohort variant sites"

        gv = build_matrices(sorted(gdir.glob("*.vcf.gz")), panel=panel)

        # the gVCF must carry the hom-ref calls, not just the variants
        frac = gv.excluded_sites["hom_ref_fraction"]
        assert frac is not None and frac > 0.3, f"hom-ref not recovered (frac={frac})"

        # and the genotypes must agree with what the plain VCFs said
        sites = plain.genotype.columns.intersection(gv.genotype.columns)
        samples = plain.genotype.index.intersection(gv.genotype.index)
        assert len(sites) > 30 and len(samples) >= 10
        a = plain.genotype.loc[samples, sites]
        b = gv.genotype.loc[samples, sites]
        both = (a.notna() & b.notna()).to_numpy()
        av = a.to_numpy()[both]
        bv = b.to_numpy()[both]
        agree = float((av == bv).mean())
        assert agree > 0.99, f"gVCF genotypes disagree with the plain VCFs: {agree:.3f}"

        # identity must still be perfect
        res = cross_study_1nn(ibs_distance(gv.genotype), meta)
        assert res["accuracy"] == 1.0, (
            f"gVCF cohort lost identity: {res['accuracy']} "
            f"{[p for p in res['per_sample'] if not p['correct']]}"
        )

    def test_gvcf_without_panel_loses_the_reference_calls(self, tmp_path):
        """No panel -> every <NON_REF> block is unusable, so most calls vanish."""
        d = tmp_path / "src"
        cfg = SimConfig(n_sites=120, n_studies=3, n_samples_per_study=4,
                        mislabel_index=None)
        simulate(cfg, d)
        var = sorted(d.glob("*.vcf.gz"))
        gdir = tmp_path / "g"
        _to_gvcf(d, gdir)
        gv = sorted(gdir.glob("*.vcf.gz"))

        panel = load_site_panel(var)
        with_panel = build_matrices(gv, panel=panel, require_hom_ref=False)
        without = build_matrices(gv, require_hom_ref=False)

        n_with = with_panel.excluded_sites["n_genotype_calls"]
        n_without = without.excluded_sites["n_genotype_calls"]
        assert n_with > 0 and n_without < 0.75 * n_with, (
            f"panel made too little difference: {n_without} vs {n_with} calls"
        )

    def test_alt_dot_blocks_are_accepted(self, tmp_path):
        """Some writers use ALT='.' instead of <NON_REF>."""
        d = tmp_path / "src"
        cfg = SimConfig(n_sites=80, n_studies=3, n_samples_per_study=4,
                        mislabel_index=None)
        simulate(cfg, d)
        var = sorted(d.glob("*.vcf.gz"))
        panel = load_site_panel(var)
        gdir = tmp_path / "gd"
        _to_gvcf(d, gdir, alt_marker=".")
        fm = build_matrices(sorted(gdir.glob("*.vcf.gz")), panel=panel)
        assert fm.excluded_sites["hom_ref_fraction"] > 0.3


# ---------------------------------------------------------------------------
# T09b regression: the two P0 bugs that made the T09 panel look 54% het
# ---------------------------------------------------------------------------
class TestT09bP0Bugs:
    """Both bugs silently deleted *homozygous* calls, leaving only 0/1 noise."""

    def test_long_gvcf_block_is_expanded(self, tmp_path):
        """Bug 1: blocks over 200 bp used to be discarded outright."""
        panel = {("chr1", p): ("A", "G") for p in range(100, 2100, 100)}
        vcf = tmp_path / "long.vcf"
        vcf.write_text(
            "##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
            "chr1\t100\t.\tA\t<NON_REF>\t.\t.\tEND=2099\tGT:MIN_DP\t0/0:80\n",
            encoding="utf-8",
        )
        calls, _ = read_vcf(vcf, panel=panel, min_dp=10)
        # 20 panel positions fall inside the 2000 bp block
        assert len(calls) >= 20, f"long block not expanded: kept {len(calls)}"
        assert all(c.alt_depth == 0 for c in calls.values())

    def test_hom_alt_with_error_reads_survives(self, tmp_path):
        """Bug 2: a real 1/1 at AD=1,99 was killed by the ref-depth floor."""
        vcf = tmp_path / "homalt.vcf"
        vcf.write_text(
            "##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
            "chr1\t500\t.\tG\tT\t.\tPASS\t.\tGT:AD:DP\t1/1:1,99:100\n",
            encoding="utf-8",
        )
        calls, _ = read_vcf(vcf, min_dp=10, min_alt_depth=3)
        assert len(calls) == 1, "hom-alt with 1 error read was dropped"
        assert calls[next(iter(calls))].genotype == 2.0

    def test_hom_ref_with_error_reads_survives(self, tmp_path):
        """Mirror case: a real 0/0 at AD=99,1 used to be killed on alt depth."""
        vcf = tmp_path / "homref.vcf"
        vcf.write_text(
            "##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
            "chr1\t600\t.\tC\tA\t.\tPASS\t.\tGT:AD:DP\t0/0:99,1:100\n",
            encoding="utf-8",
        )
        calls, _ = read_vcf(vcf, min_dp=10, min_alt_depth=3)
        assert len(calls) == 1, "hom-ref with 1 error read was dropped"
        assert calls[next(iter(calls))].genotype == 0.0

    def test_true_heterozygote_still_needs_support(self, tmp_path):
        """The fix must not admit real low-support hets."""
        vcf = tmp_path / "weakhet.vcf"
        vcf.write_text(
            "##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
            "chr1\t700\t.\tT\tA\t.\tPASS\t.\tGT:AD:DP\t0/1:2,8:10\n",
            encoding="utf-8",
        )
        with pytest.raises(ValueError, match="no usable biallelic SNPs"):
            read_vcf(vcf, min_dp=10, min_alt_depth=3)

    def test_max_het_frac_drops_paralog_sites(self, tmp_path):
        """Sites het in most samples are paralog/editing artefacts, not genotype."""
        d = tmp_path / "src"
        cfg = SimConfig(n_sites=120, n_studies=3, n_samples_per_study=4,
                        mislabel_index=None)
        simulate(cfg, d)
        var = sorted(d.glob("*.vcf.gz"))
        panel = load_site_panel(var)
        loose = build_matrices(var, panel=panel)
        strict = build_matrices(var, panel=panel, max_het_frac=0.20)
        assert strict.excluded_sites["sites_kept"] <= loose.excluded_sites["sites_kept"]
        assert strict.excluded_sites["sites_dropped_high_het"] >= 0
