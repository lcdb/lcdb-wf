import pytest

from . import chipseq, utils


@pytest.mark.parametrize(
    "columns, rows, expected",
    [
        ("merged_label\tlabel", ["merged\tlegacy", "\tlegacy"], ["merged", "s2"]),
        ("merged_label", ["merged", ""], ["merged", "s2"]),
        ("label", ["legacy", ""], ["legacy", "s2"]),
        (None, ["", ""], ["s1", "s2"]),
    ],
)
def test_prepare_chipseq_sampletable(tmp_path, columns, rows, expected):
    sampletable = tmp_path / "samples.tsv"
    header = "samplename" + ("\t" + columns if columns else "")
    lines = [header]
    for sample, row in zip(["s1", "s2"], rows):
        lines.append(sample + ("\t" + row if columns else ""))
    sampletable.write_text("\n".join(lines) + "\n")
    config = {"sampletable": str(sampletable), "genome": {"url": "genome.fa"}}

    result = utils.prepare_chipseq_sampletable(config)

    assert result["merged_label"].tolist() == expected
    if columns and "label" in columns.split("\t"):
        assert result.loc["s1", "label"] == "legacy"


MAPPINGS_GTF = """\
chr1\ttest\tgene\t1\t100\t.\t+\t.\tgene_id "g1"; gene_name "A";
chr1\ttest\ttranscript\t1\t100\t.\t+\t.\tgene_id "g1"; gene_name "A"; transcript_id "t1";
chr1\ttest\texon\t1\t40\t.\t+\t.\tgene_id "g1"; gene_name "A"; transcript_id "t1"; exon_number "1";
chr1\ttest\texon\t60\t100\t.\t+\t.\tgene_id "g1"; gene_name "A"; transcript_id "t1"; exon_number "2";
"""


@pytest.mark.parametrize(
    "kwargs, columns, featuretypes",
    [
        (
            {},
            ["exon_number", "gene_id", "gene_name", "transcript_id"],
            ["gene", "transcript", "exon", "exon"],
        ),
        ({"include_featuretypes": ["gene"]}, ["gene_id", "gene_name"], ["gene"]),
        (
            {"exclude_featuretypes": ["exon"]},
            ["gene_id", "gene_name", "transcript_id"],
            ["gene", "transcript"],
        ),
        # Rows that become identical after dropping attributes are collapsed
        (
            {"include_attributes": ["gene_id", "transcript_id"]},
            ["gene_id", "transcript_id"],
            ["gene", "transcript", "exon"],
        ),
        (
            {"exclude_attributes": ["exon_number"]},
            ["gene_id", "gene_name", "transcript_id"],
            ["gene", "transcript", "exon"],
        ),
        (
            {"include_featuretypes": ["exon"], "include_attributes": ["gene_id"]},
            ["gene_id"],
            ["exon"],
        ),
        # Requested attribute missing from the GTF
        (
            {"include_featuretypes": ["gene"], "include_attributes": ["absent"]},
            ["absent"],
            ["gene"],
        ),
    ],
)
def test_mappings_tsv(tmp_path, kwargs, columns, featuretypes):
    gtf = tmp_path / "test.gtf"
    tsv = tmp_path / "test.tsv"
    gtf.write_text(MAPPINGS_GTF)

    utils.mappings_tsv(str(gtf), str(tsv), **kwargs)

    header, *rows = [i.split("\t") for i in tsv.read_text().splitlines()]
    assert header == ["__featuretype__"] + columns
    assert [row[0] for row in rows] == featuretypes
    if "gene_id" in columns:
        assert {row[header.index("gene_id")] for row in rows} == {"g1"}


@pytest.mark.parametrize("kind", ["featuretypes", "attributes"])
def test_mappings_tsv_mutually_exclusive(tmp_path, kind):
    kwargs = {f"include_{kind}": ["gene"], f"exclude_{kind}": ["exon"]}
    with pytest.raises(ValueError, match=f"include_{kind} and exclude_{kind}"):
        utils.mappings_tsv("unused.gtf", str(tmp_path / "out.tsv"), **kwargs)


@pytest.mark.parametrize("value", [None, {"peak_calling": []}])
def test_chipseq_container_key_is_an_error(tmp_path, value):
    sampletable = tmp_path / "samples.tsv"
    sampletable.write_text("samplename\ns1\n")
    config = {
        "sampletable": str(sampletable),
        "genome": {"url": "genome.fa"},
        "chipseq": value,
    }
    with pytest.raises(utils.ConfigurationError, match="top level"):
        utils.prepare_chipseq_sampletable(config)


def test_peak_calling_dict():
    run = {"label": "a", "algorithm": "macs", "ip": ["ip1"], "control": ["input1"]}
    config = {"peak_calling": [run, dict(run, algorithm="epic2")]}

    assert list(chipseq.peak_calling_dict(config)) == [("a", "macs"), ("a", "epic2")]
    assert chipseq.peak_calling_dict(config, algorithm="macs") == {"a": run}
    with pytest.raises(ValueError, match="already defined"):
        chipseq.peak_calling_dict({"peak_calling": [run, run]})


@pytest.mark.parametrize("config", [{}, {"peak_calling": None}, {"peak_calling": []}])
def test_peak_calling_dict_no_peaks(config):
    assert chipseq.peak_calling_dict(config) == {}
