"""Cache age limits: legacy ttl, permanent (g2t-lookup default), explicit max_age."""

import time

import pytest

from g2t.litmethods import Cache


def _old(c, key, age):
    c.d["_ts"][f"v2:{key}"] = time.time() - age


def _cache(tmp_path, **kw):
    c = Cache(tmp_path / "c.json", **kw)
    c.get("s:A", lambda: ["x"], ttl=100)
    return c


def test_legacy_ttl_expires(tmp_path):
    c = _cache(tmp_path)
    _old(c, "s:A", 200)
    assert c.get("s:A", lambda: ["new"], ttl=100) == ["new"]


def test_permanent_never_expires(tmp_path):
    c = _cache(tmp_path, permanent=True)
    _old(c, "s:A", 10**9)
    assert c.get("s:A", lambda: ["new"], ttl=100) == ["x"]


def test_max_age_overrides_ttl_both_ways(tmp_path):
    c = _cache(tmp_path, permanent=True, max_age=500)
    _old(c, "s:A", 200)  # older than ttl 100 but younger than max_age 500
    assert c.get("s:A", lambda: ["new"], ttl=100) == ["x"]
    _old(c, "s:A", 600)
    assert c.get("s:A", lambda: ["new"], ttl=100) == ["new"]


def test_max_age_zero_refetches(tmp_path):
    c = _cache(tmp_path, permanent=True, max_age=0)
    assert c.get("s:A", lambda: ["new"], ttl=None) == ["new"]


def test_missing_timestamp_is_stale_under_finite_limit(tmp_path):
    c = _cache(tmp_path, max_age=500)
    del c.d["_ts"]["v2:s:A"]
    assert c.stale("v2:s:A", None)
    assert not Cache(tmp_path / "c.json", permanent=True).stale("v2:s:A", 100)


def test_failed_refetch_keeps_old_entry(tmp_path):
    c = _cache(tmp_path, max_age=0)
    ts = c.d["_ts"]["v2:s:A"]

    def boom():
        raise OSError("down")

    with pytest.raises(OSError):
        c.get("s:A", boom)
    assert c.d["v2:s:A"] == ["x"] and c.d["_ts"]["v2:s:A"] == ts


def test_fulltext_keys_never_expire_unless_max_age(tmp_path):
    c = Cache(tmp_path / "c.json")
    c.get("x:PMC1", lambda: "t", ttl=1)
    c.d["_ts"]["x:PMC1"] = 0
    assert not c.stale("x:PMC1", 1)
    c.max_age = 10
    assert c.stale("x:PMC1", 1)
