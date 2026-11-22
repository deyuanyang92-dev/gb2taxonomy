"""mitostats table from GenBank text (g2t-lookup --fetch) and download.fetch_genbank_text."""

import pandas as pd
import pytest

from g2t import download
from g2t import mitostats as ms
from tests.test_mitostats import REC

LIN = {"6346": {"phylum": "Annelida", "class": "Polychaeta", "order": "Phyllodocida",
                "family": "Nereididae", "genus": "Alitta"}}


def test_text_and_file_give_same_table(tmp_path):
    d = tmp_path / "gb"
    d.mkdir()
    (d / "a.gb").write_text(REC)
    pd.testing.assert_frame_equal(ms.build_table_from_text(REC, lineage=LIN), ms.build_table([d], lineage=LIN))


def test_text_with_two_records_and_duplicate():
    t = ms.build_table_from_text(REC + REC.replace("MN000001", "MN000002"), lineage=LIN)
    assert list(t["accession"]) == ["MN000001.1", "MN000002.1"]
    assert list(ms.build_table_from_text(REC + REC, lineage=LIN)["accession"]) == ["MN000001.1"]


def test_fetch_text_failure_names_ids(monkeypatch):
    monkeypatch.setattr(download, "_fetch_batch", lambda ids, header_only=False: (ids, None))
    with pytest.raises(RuntimeError, match="MN000001.1"):
        download.fetch_genbank_text(["MN000001.1"])


def test_fetch_text_returns_text(monkeypatch):
    monkeypatch.setattr(download, "_fetch_batch", lambda ids, header_only=False: (ids, "TEXT"))
    assert download.fetch_genbank_text(["A.1", "B.1"]) == "TEXT"
