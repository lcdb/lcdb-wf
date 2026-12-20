import pytest

from . import utils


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
