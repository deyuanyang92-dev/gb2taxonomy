import pandas as pd

from g2t import dictsuggest, verify
from g2t._classify.genedict import default_gene_dict, load_path_dict, read_gene_dict_file
from g2t._classify.text import any_match
from g2t.dictsuggest import gene_phrase, suggest, write_suggestions


def test_gene_phrase():
    assert gene_phrase("Glycera sp. DC-2019 isolate GY3 small subunit ribosomal RNA gene, partial sequence",
                       "Glycera sp. DC-2019") == "small subunit ribosomal rna"
    assert gene_phrase("Hesionidae sp. isolate X sequence", "Hesionidae sp.") == ""
    assert gene_phrase("Foo bar large subunit ribosomal RNA gene, partial sequence; mitochondrial",
                       "Foo bar") == "large subunit ribosomal rna"
    assert gene_phrase("Foo bar cytochrome c oxidase subunit I (COI) gene, partial cds; mitochondrial",
                       "Foo bar") == "cytochrome c oxidase subunit i (coi)"


RECS = [  # acc, definition, status, gene_type
    ("A1", "Gl a weirdname ssu gene, partial sequence", "unmatched", ""),
    ("A2", "Gl a weirdname ssu gene, partial sequence", "unmatched", ""),
    ("B1", "Gl a foo bar thing gene", "unmatched", ""),
    ("C1", "Gl a small subunit ribosomal RNA gene, partial sequence", "unmatched", ""),
    ("D1", "Gl a clashname marker", "unmatched", ""),
    ("D2", "Gl a clashname marker", "assigned", "28s"),
    ("E1", "Gl a gene, partial sequence", "unmatched", ""),
    ("F1", "Gl a other thing gene", "unmatched", ""),
]


def _setup(tmp_path):
    pd.DataFrame([{"ACCESSION": a + ".1", "Organism": "Gl a", "Definition": d, "status": s, "gene_type": g}
                  for a, d, s, g in RECS]).to_csv(tmp_path / "record_status.csv", index=False)
    rows = [("A1", "18s", "new"), ("A2", "18s", "new"), ("B1", "18s,28s", "new"), ("C1", "18s", "new"),
            ("D1", "18s", "new"), ("E1", "18s", "new"), ("F1", "18s", "different")]
    return pd.DataFrame([{"accession": a + ".1", "organism": "Gl a", "length": 500, "g2t_status": "unmatched",
                          "g2t_type": "", "sequence_type": s, "verdict": v, "regions": "", "strand": "+"}
                         for a, s, v in rows])


def test_suggest(tmp_path):
    df = suggest(_setup(tmp_path), tmp_path)
    r = df.set_index("phrase")
    assert r.loc["weirdname ssu", "status"] == "add" and r.loc["weirdname ssu", "n_records"] == 2
    assert df.iloc[0]["phrase"] == "weirdname ssu"
    assert r.loc["foo bar thing", "reason"] == "several genes"
    assert r.loc["small subunit ribosomal rna", "reason"].startswith("already in dictionary")
    assert r.loc["clashname marker", "reason"] == "collides: 28s:1"
    assert r.loc[""].shape and "no gene name" in r.loc[""]["reason"]
    assert "other thing" not in r.index  # verdict different is not a synonym


def test_suggest_phrase_with_comma_is_not_addable(tmp_path):
    """G2-007: the .txt is split at commas, so "cytochrome oxidase, subunit 1" would become two wide synonyms."""
    pd.DataFrame([{"ACCESSION": "Z1.1", "Organism": "Gl a", "Definition": "Gl a cytochrome oxidase, subunit 1",
                   "status": "unmatched", "gene_type": ""}]).to_csv(tmp_path / "record_status.csv", index=False)
    v = pd.DataFrame([{"accession": "Z1.1", "organism": "Gl a", "length": 500, "g2t_status": "unmatched",
                       "g2t_type": "", "sequence_type": "coi", "verdict": "new", "regions": "", "strand": "+"}])
    r = suggest(v, tmp_path).iloc[0]
    assert "," in r["phrase"] and r["status"] == "check" and "comma" in r["reason"]


def test_generic():
    assert dictsuggest._generic("dna region") and dictsuggest._generic("ab")
    assert not dictsuggest._generic("weirdname ssu")


def test_write_and_reload(tmp_path):
    df = suggest(_setup(tmp_path), tmp_path)
    csv, txt = write_suggestions(df, tmp_path / "o")
    assert csv.exists() and txt is not None
    d = read_gene_dict_file(str(txt))
    assert d == {"18s": ["weirdname ssu"]}
    merged = load_path_dict(str(txt), default_gene_dict())
    assert any_match(merged["18s"], "gl a weirdname ssu gene")
    csv2, txt2 = write_suggestions(df[df["status"] != "add"], tmp_path / "p")
    assert txt2 is None and not (tmp_path / "p" / "dict_suggestions.txt").exists()


def test_cli(tmp_path, monkeypatch, capsys):
    vdf = _setup(tmp_path)
    monkeypatch.setattr(verify, "verify", lambda *a, **k: vdf)
    out = tmp_path / "out"
    assert verify.main(["-i", "x", "--g2t", str(tmp_path), "-o", str(out), "--no-protein", "--suggest-dict"]) == 0
    assert (out / "dict_suggestions.csv").exists() and (out / "dict_suggestions.txt").exists()
    assert "add 1" in capsys.readouterr().out


def test_filtered_records_are_not_dictionary_gaps(tmp_path):
    """Length-filtered records found again by verify (Glyceridae MK591645/6, 135-140 bp) are no dictionary gap."""
    from g2t import dictsuggest as ds

    d = tmp_path / "labeled_genes"
    d.mkdir()
    pd.DataFrame([{"ACCESSION": "MK591646.1", "Organism": "Glycera sp. DC-2019", "Length": "135 bp",
                   "Definition": "Glycera sp. DC-2019 isolate GY3 xyzzy marker gene, partial sequence",
                   "status": "filtered", "gene_type": "", "reason": "length 135 bp outside 150:50000"}]
                 ).to_csv(d / "record_status.csv", index=False)
    v = pd.DataFrame([{"accession": "MK591646.1", "verdict": "new", "sequence_type": "18s"}])
    r = ds.suggest(v, tmp_path, gene_dict={"18s": ["18s"]})
    assert r.loc[0, "phrase"] == "xyzzy marker"
    assert r.loc[0, "status"] == "check"
    assert r.loc[0, "reason"].startswith("filtered by g2t")
