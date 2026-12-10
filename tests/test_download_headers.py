from g2t import download


def test_mitogenome_term_matches_header_only_query():
    t = download.mitogenome_term("6340")
    assert t == download.build_query("6340", download.DownloadOptions(mitogenome=True, header_only=True))[0]
    assert "txid6340" in t


def test_iter_header_batches_reports_failed_batches(monkeypatch):
    def fake(ids, header_only=False):
        return (ids, None) if "A3" in ids else (ids, "text-" + ids[0])

    monkeypatch.setattr(download, "_fetch_batch", fake)
    got = {k: (ids, txt) for k, ids, txt in download.iter_header_batches(["A1", "A2", "A3", "A4"], 2, 0, 2)}
    assert got == {0: (["A1", "A2"], "text-A1"), 1: (["A3", "A4"], None)}  # failure is returned, not dropped


def test_fetch_mitogenome_headers_keeps_failures(monkeypatch):
    monkeypatch.setattr(download, "setup_entrez", lambda: 0)
    monkeypatch.setattr(download, "resolve_taxon", lambda t: ("6340", "Annelida", "phylum", []))
    monkeypatch.setattr(download, "count", lambda term: 3)
    monkeypatch.setattr(download, "_acc_list", lambda term, n, delay, workers: ["A1", "A2", "A3"])
    monkeypatch.setattr(
        download,
        "iter_header_batches",
        lambda accs, workers, delay: iter([(0, ["A1", "A2"], "t"), (1, ["A3"], None)]),
    )
    monkeypatch.setattr(
        download,
        "_esummary",
        lambda accs, batch, delay, workers: ([{"AccessionVersion": "A1", "Length": 5, "TaxId": 7}], 2),
    )
    hs = download.fetch_mitogenome_headers("Annelida")
    assert hs.taxid == "6340" and hs.texts == ["t"] and hs.failed == ["A3"]
    assert hs.summaries["A1"]["length"] == "5" and hs.summary_missing == 2
