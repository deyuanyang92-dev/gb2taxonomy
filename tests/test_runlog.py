"""Run logs: g2t download / g2t run print time-stamped steps and keep a log file (2026-12-02: users found
'g2t download' silent and did not learn that the default selection is not every record)."""

import logging

from g2t import runlog
from g2t.download import DownloadOptions, selection_notice


def test_default_selection_reminds_that_it_is_not_every_record():
    lines = selection_notice(DownloadOptions(), "Annelida", 165_046, 1_520_726)
    assert len(lines) == 1
    assert "not every record" in lines[0] and "1,520,726" in lines[0] and "--all" in lines[0]
    assert "WGS" in lines[0]
    assert selection_notice(DownloadOptions(), "X", 10, 10) == []  # nothing left out: nothing to say


def test_all_names_the_web_download_and_warns_on_size():
    lines = selection_notice(DownloadOptions(all=True), "Annelida", 1_520_726, 1_520_726)
    assert "GenBank (full)" in lines[0] and len(lines) == 2 and "df -h" in lines[1]
    assert len(selection_notice(DownloadOptions(all=True), "X", 500, 500)) == 1


def test_runlog_restores_logger_and_detaches_handlers(tmp_path):
    lg = logging.getLogger("g2t.testrunlog")
    rl = runlog.start("g2t.testrunlog", "g2t-x", tmp_path / "x.log", console=False)
    lg.info("hello")
    rl.close()
    assert lg.handlers == [] and lg.propagate
    assert "hello" in (tmp_path / "x.log").read_text(encoding="utf-8")
