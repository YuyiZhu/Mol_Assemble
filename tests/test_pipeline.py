"""pipeline.py 测试：CSV 增量导入状态机、去重、3D 入库、dry-run、覆盖。"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from molassembly.config import IngestConfig, PrepConfig
from molassembly.db import Database
from molassembly.fragments import FragmentLibrary
from molassembly.pipeline import (
    TRANSITIONS,
    IngestRow,
    IngestState,
    ingest_csv,
    read_smiles_csv,
)


def _write_csv(path: Path, rows: list[tuple[str, str]], *, with_name: bool = True) -> Path:
    with open(path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["name", "smiles"] if with_name else ["smiles"])
        for name, smiles in rows:
            writer.writerow([name, smiles] if with_name else [smiles])
    return path


def _config(**kwargs) -> IngestConfig:
    prep_kwargs = {"method": "ff", "n_workers": 1, "ff_max_iters": 200}
    prep_kwargs.update(kwargs.pop("prep", {}))
    return IngestConfig(prep=PrepConfig(**prep_kwargs), **kwargs)


@pytest.fixture()
def db(tmp_path):
    database = Database(tmp_path / "pipeline.db")
    try:
        yield database
    finally:
        database.close()


def test_ingest_csv_reads_and_handles_optional_name(tmp_path):
    path = _write_csv(tmp_path / "no_name.csv", [("", "c1ccccc1"), ("", "CCO")], with_name=False)
    rows = read_smiles_csv(path, _config())
    assert [r["smiles"] for r in rows] == ["c1ccccc1", "CCO"]
    assert all(r["name"].startswith("frag-") for r in rows)

    path2 = _write_csv(tmp_path / "with_name.csv", [("苯", "c1ccccc1")])
    rows2 = read_smiles_csv(path2, _config())
    assert rows2[0]["name"] == "苯"


def test_ingest_basic_states_and_dedupe(tmp_path, db):
    csv_path = _write_csv(
        tmp_path / "batch1.csv",
        [("苯", "c1ccccc1"), ("吡啶", "c1ccncc1"), ("重复苯", "c1ccccc1"), ("坏分子", "not-a-smiles")],
    )
    report = ingest_csv(db, csv_path, _config(), library=FragmentLibrary())
    assert report.n_rows == 4
    assert report.added == 2
    assert report.duplicates == 1
    assert report.failed == 1
    assert report.counts[IngestState.READY.value] == 2
    assert db.count_fragments() == 2

    rows = db.list_ingest_rows(report.run_id)
    assert len(rows) == 4
    assert {r["state"] for r in rows} == {"READY", "DUPLICATE", "FAILED"}
    assert all(r["history"] for r in rows)

    benzene = db.find_fragment_by_inchi_key("UHOVQNZJYSORNB-UHFFFAOYSA-N")
    assert benzene is not None
    assert benzene.props["prep"]["method"] == "ff"
    assert benzene.props["ingest_run_id"] == report.run_id
    assert "3D" in benzene.molblock.splitlines()[1] or "RDKit" in benzene.molblock.splitlines()[1]

    run = db.get_run(report.run_id)
    assert run is not None and run["status"] == "completed_with_errors"
    assert run["stats"]["added"] == 2 and run["stats"]["duplicates"] == 1


def test_incremental_import_dedupes_against_db(tmp_path, db):
    first = _write_csv(tmp_path / "b1.csv", [("苯", "c1ccccc1"), ("吡啶", "c1ccncc1")])
    r1 = ingest_csv(db, first, _config())
    assert r1.added == 2 and db.count_fragments() == 2

    second = _write_csv(
        tmp_path / "b2.csv",
        [("旧苯", "c1ccccc1"), ("噻吩", "c1ccsc1"), ("噻吩2", "c1ccsc1")],
    )
    r2 = ingest_csv(db, second, _config())
    assert r2.added == 1
    assert r2.duplicates == 2
    assert db.count_fragments() == 3
    # 第二次导入是新的 run_id（状态可追溯）
    assert r2.run_id != r1.run_id
    # 重复行标注原因
    dup_rows = db.list_ingest_rows(r2.run_id, state="DUPLICATE")
    reasons = {row["history"][-1].get("reason") for row in dup_rows}
    assert reasons == {"same_in_batch", "exists_in_db"}

    # 再导入一次完全重复的 batch2：应全部 DUPLICATE
    r3 = ingest_csv(db, second, _config())
    assert r3.added == 0 and r3.duplicates == 3
    assert db.count_fragments() == 3


def test_dry_run_does_not_write_fragments(tmp_path, db):
    csv_path = _write_csv(tmp_path / "dry.csv", [("苯", "c1ccccc1"), ("吡啶", "c1ccncc1")])
    report = ingest_csv(db, csv_path, _config(dry_run=True))
    assert report.added == 0
    assert report.skipped == 2
    assert db.count_fragments() == 0
    assert all(row["state"] == "SKIPPED" for row in db.list_ingest_rows(report.run_id))


def test_overwrite_refreshes_existing_fragment(tmp_path, db):
    csv_path = _write_csv(tmp_path / "ow.csv", [("苯", "c1ccccc1")])
    r1 = ingest_csv(db, csv_path, _config())
    assert r1.added == 1
    fragment_id = db.list_fragments()[0].fragment_id

    r2 = ingest_csv(db, csv_path, _config(overwrite=True))
    assert r2.added == 1 and db.count_fragments() == 1
    refreshed = db.get_fragment(fragment_id)
    assert refreshed is not None
    assert refreshed.props["ingest_run_id"] == r2.run_id
    ready_rows = db.list_ingest_rows(r2.run_id, state="READY")
    assert ready_rows and ready_rows[0]["history"][-1].get("overwritten") is True


def test_report_json_and_limit(tmp_path, db):
    csv_path = _write_csv(tmp_path / "lim.csv", [("苯", "c1ccccc1"), ("吡啶", "c1ccncc1")])
    out = tmp_path / "report.json"
    report = ingest_csv(db, csv_path, _config(limit=1, report_json=str(out)))
    assert report.n_rows == 1
    data = json.loads(out.read_text(encoding="utf-8"))
    assert data["run_id"] == report.run_id
    assert data["n_rows"] == 1
    assert data["added"] == 1
    assert len(data["rows"]) == 1


def test_state_machine_transitions_explicit():
    row = IngestRow(row_index=0, smiles_input="c1ccccc1")
    row.history.append({"state": "RECEIVED", "at": "t0"})
    row.transition(IngestState.VALIDATED)
    row.transition(IngestState.PREPARING)
    row.transition(IngestState.READY)
    assert row.state == "READY"
    assert not row.can_transition(IngestState.FAILED)
    with pytest.raises(ValueError):
        row.transition(IngestState.VALIDATED)
    # 非法跳转
    bad = IngestRow(row_index=1)
    with pytest.raises(ValueError):
        bad.transition(IngestState.READY)
    assert TRANSITIONS["READY"] == frozenset()


def test_ingest_requires_smiles_column(tmp_path, db):
    path = tmp_path / "bad.csv"
    path.write_text("name,not_smiles\n苯,c1ccccc1\n", encoding="utf-8")
    with pytest.raises(ValueError):
        ingest_csv(db, path, _config())


def test_ingest_defaults_carbon_only_and_no_methyl(tmp_path, db):
    """CSV 流水线默认站点规则：仅 C，排除甲基；记录 1H/2H。"""
    csv_path = _write_csv(tmp_path / "rules.csv", [("乙醇", "CCO"), ("乙胺", "CCN"), ("苯", "c1ccccc1")])
    report = ingest_csv(db, csv_path, _config())
    assert report.added == 3
    by_name = {frag.name: frag for frag in db.list_fragments(limit=None)}
    ethanol = by_name["乙醇"]
    assert all(site.element == "C" for site in ethanol.sites)
    assert len(ethanol.sites) == 1  # CH3 排除、O–H 排除，只剩 CH2(2H)
    assert ethanol.sites[0].h_count == 2
    ethylamine = by_name["乙胺"]
    assert all(site.element == "C" for site in ethylamine.sites)
    assert all(site.h_count in (1, 2) for site in ethylamine.sites)
    benzene = by_name["苯"]
    assert len(benzene.sites) == 6 and all(site.h_count == 1 for site in benzene.sites)
