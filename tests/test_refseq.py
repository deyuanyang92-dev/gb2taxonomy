"""RefSeq copies: refseq_source parsing (extract), pairing and --refseq modes (organize), --refseq CLI."""

import pandas as pd
import pytest

from g2t._extract.parse import parse_refseq_source
from g2t.organize import OrganizeConfig, main, organize


@pytest.mark.parametrize(
    "comment, expected",
    [
        ("REVIEWED REFSEQ: Curated. The reference sequence is identical to KT726960.1.", "KT726960"),
        ("PROVISIONAL REFSEQ: derived from AB123456.1, AB123457 and MK000123.", "AB123456;AB123457;MK000123"),
        ("PROVISIONAL REFSEQ: derived from KX1234567.", "KX1234567"),
        ("Assembled with SPAdes.", ""),
        ("", ""),
    ],
)
def test_parse_refseq_source(comment, expected):
    assert parse_refseq_source(comment) == expected


def _table():
    return pd.DataFrame(
        {
            "species_voucher_new": ["sp A | v1", "sp A | NC_voucher", "sp B | v2"],
            "organism": ["Sp A", "Sp A", "Sp B"],
            "gene_type": ["mtgenome", "mtgenome", "coi"],
            "LocusID": ["KT726960", "NC_064058", "XX000001"],
            "refseq_source": ["", "KT726960", ""],
        }
    )


def _run(tmp_path, mode="both", prefer_nc=False):
    src = tmp_path / "in.csv"
    _table().to_csv(src, index=False)
    out = tmp_path / "out.csv"
    res = organize(str(src), str(out), OrganizeConfig(refseq=mode, mtgenome_prefer_nc=prefer_nc))
    assert res.success
    return pd.read_csv(out, dtype=str).fillna("")


def test_both_keeps_one_row_with_both_ids(tmp_path):
    df = _run(tmp_path)
    assert len(df) == 2
    row = df[df["species_voucher_new"] == "sp A | v1"].iloc[0]
    assert row["mtgenome"] == "KT726960;NC_064058"  # original first
    assert row["atp6"] == "KT726960;NC_064058"  # propagated to the mitochondrial gene columns
    assert row["refseq_copies"] == "NC_064058=KT726960"
    assert df[df["species_voucher_new"] == "sp B | v2"].iloc[0]["refseq_copies"] == ""


def test_original_drops_refseq_copy(tmp_path):
    df = _run(tmp_path, "original")
    assert len(df) == 2
    assert df.iloc[0]["mtgenome"] == "KT726960"


def test_refseq_drops_source(tmp_path):
    df = _run(tmp_path, "refseq")
    assert len(df) == 2
    assert df[df["species_voucher_new"] == "sp A | v1"].iloc[0]["mtgenome"] == "NC_064058"


def test_deprecated_prefer_nc_means_refseq(tmp_path):
    df = _run(tmp_path, prefer_nc=True)
    assert df[df["species_voucher_new"] == "sp A | v1"].iloc[0]["mtgenome"] == "NC_064058"


def test_refseq_without_source_in_table_is_untouched(tmp_path):
    t = _table()
    t["refseq_source"] = ["", "ZZ999999", ""]
    src = tmp_path / "in.csv"
    t.to_csv(src, index=False)
    out = tmp_path / "out.csv"
    organize(str(src), str(out), OrganizeConfig(refseq="original"))
    df = pd.read_csv(out, dtype=str).fillna("")
    assert len(df) == 3 and "NC_064058" in set(df["mtgenome"])


def test_cli_option_and_alias(tmp_path):
    src = tmp_path / "in.csv"
    _table().to_csv(src, index=False)
    out = tmp_path / "o1.csv"
    main(["-i", str(src), "-o", str(out), "--refseq", "original"])
    assert pd.read_csv(out, dtype=str).fillna("").iloc[0]["mtgenome"] == "KT726960"
    out2 = tmp_path / "o2.csv"
    main(["-i", str(src), "-o", str(out2), "--mtgenome_prefer_nc", "yes"])
    df = pd.read_csv(out2, dtype=str).fillna("")
    assert df[df["species_voucher_new"] == "sp A | v1"].iloc[0]["mtgenome"] == "NC_064058"
