"""``molassembly.db`` 单元测试（owner: db-engineer）。

覆盖范围
--------
* 建库幂等、重开持久化、``create=False`` 校验、``PRAGMA user_version``；
* WAL 生效、``foreign_keys=ON`` 外键校验、``:memory:`` 临时库；
* fragments：upsert / get / list / update（白名单）/ delete / count、sites JSON 往返；
* runs：create / finish / get / list；
* products：单条/批量插入、最终产物部分唯一索引去重、core/arm 允许同 key 重复、
  空 inchi_key 处理、过滤 / 排序 / 分页 / 计数、iter_products 分批；
* lineage：parent/children/ancestors（root-first）/descendants；
* 级联删除、非级联删除的外键行为、事务提交/回滚/嵌套 savepoint；
* stats / vacuum / JSON 可序列化；1000 条批量插入计时断言（宽松 < 2 s）；
* 模块纯净性：db.py 无 print、无 rdkit/numpy 依赖、只 import 项目内 models/config。

所有数据库都建在 pytest 的 ``tmp_path`` 临时目录，不污染项目目录。
"""

from __future__ import annotations

import ast
import inspect
import json
import sqlite3
import time
from pathlib import Path

import pytest

import molassembly.db as db_module
from molassembly.db import Database
from molassembly.models import (
    AssessmentResult,
    AtomSource,
    FragmentSpec,
    InsertStats,
    Kind,
    OpenSite,
    ProductRecord,
    SiteSpec,
    Status,
)

# --------------------------------------------------------------------------- #
# fixtures
# --------------------------------------------------------------------------- #
@pytest.fixture()
def db_path(tmp_path: Path) -> Path:
    """独立临时数据库文件路径。"""
    return tmp_path / "molassembly-test.db"


@pytest.fixture()
def db(db_path: Path):
    """已打开的 Database 实例（测试结束自动 close）。"""
    database = Database(db_path)
    try:
        yield database
    finally:
        database.close()


# --------------------------------------------------------------------------- #
# 构造辅助
# --------------------------------------------------------------------------- #
_FIXED_TS = "2026-01-01T00:00:00Z"


def make_fragment(
    fragment_id: str,
    *,
    name: str | None = None,
    sites: list[SiteSpec] | None = None,
    props: dict | None = None,
) -> FragmentSpec:
    """构造测试用 FragmentSpec（显式时间戳便于整对象比较）。"""
    return FragmentSpec(
        fragment_id=fragment_id,
        name=name if name is not None else f"片段-{fragment_id}",
        molblock=f"molblock-{fragment_id}",
        smiles="c1ccccc1",
        inchi_key=f"FRAGINCHI-{fragment_id}",
        formula="C6H6",
        n_atoms=12,
        n_heavy_atoms=6,
        sites=(
            sites
            if sites is not None
            else [
                SiteSpec(atom_idx=0, h_idx=6, element="C", heavy_degree=3, aromatic=False, symmetry_rank=1),
                SiteSpec(atom_idx=2, h_idx=7, element="C", heavy_degree=2, aromatic=True, symmetry_rank=2),
            ]
        ),
        source="test",
        created_at=_FIXED_TS,
        updated_at=_FIXED_TS,
        props=props if props is not None else {"category": "test"},
    )


def make_assessment(score: float = 0.8, *, status: str = Status.PASS.value) -> AssessmentResult:
    """构造测试用 AssessmentResult。"""
    return AssessmentResult(
        status=status,
        valid=status != Status.REJECT.value,
        hard_failures=["DISCONNECTED"] if status == Status.REJECT.value else [],
        flags=[] if status == Status.PASS.value else ["SMALL_RING"],
        scores={
            "validity": 1.0,
            "steric": score,
            "planarity": score,
            "synth": score,
            "total": score,
        },
        metrics={"n_atoms": 12.0, "mw": 78.11},
        details={"source": "test", "nested": {"flag": True}},
        relaxed_molblock=None,
    )


def make_product(
    key: str,
    *,
    product_id: int | None = None,
    run_id: str = "run-1",
    kind: str = Kind.PRODUCT.value,
    layer: int = 1,
    parent_id: int | None = None,
    fragment_id: str | None = "frag-core",
    status: str = Status.PASS.value,
    score: float = 0.8,
    formula: str = "C6H6",
) -> ProductRecord:
    """构造测试用 ProductRecord（所有字段都有确定值）。"""
    return ProductRecord(
        product_id=product_id,
        run_id=run_id,
        kind=kind,
        layer=layer,
        parent_id=parent_id,
        fragment_id=fragment_id,
        seed_fragment_ids=["frag-core", "frag-arm"],
        depth_l=layer,
        depth_r=layer,
        smiles=f"SMILES-{key}",
        inchi_key=key,
        molblock=f"molblock-{key}",
        formula=formula,
        n_atoms=12,
        n_heavy_atoms=6,
        exact_mass=78.04695,
        mw=78.11184,
        bond_type=1,
        site_parent_atom=0,
        site_parent_h=6,
        site_fragment_atom=1,
        site_fragment_h=7,
        side="L",
        atom_sources=[AtomSource("frag-core", 0), AtomSource("frag-core", 1), AtomSource("frag-arm", 0)],
        open_sites=[OpenSite(2, 8, "R")],
        seed_json='{"seeds":["frag-core"]}',
        assessment=make_assessment(score, status=status),
        status=status,
        created_at=_FIXED_TS,
        updated_at=_FIXED_TS,
    )


# --------------------------------------------------------------------------- #
# 建库 / 重开 / 生命周期
# --------------------------------------------------------------------------- #
def test_create_idempotent_and_reopen_persists(db_path: Path) -> None:
    """建库幂等、重开数据持久、user_version 正确、close 可重复调用。"""
    frag = make_fragment("f-persist")
    db1 = Database(db_path)
    try:
        assert db1.upsert_fragment(frag) == "f-persist"
        pid = db1.insert_product(make_product("PERSIST-1"))
        assert pid is not None
        assert db1.count_products() == 1
    finally:
        db1.close()
        db1.close()  # 幂等

    # 重新打开（create=True 不应清空数据，也不应重复建表报错）
    db2 = Database(db_path)
    try:
        assert db2.get_fragment("f-persist") == frag
        got = db2.get_product(pid)
        assert got is not None
        assert got.inchi_key == "PERSIST-1"
        assert db2.count_fragments() == 1
        assert db2.count_products() == 1
    finally:
        db2.close()

    # create=False 打开已有库
    db3 = Database(db_path, create=False)
    try:
        assert db3.count_products() == 1
        assert db3.count_fragments() == 1
    finally:
        db3.close()

    # schema 版本号
    conn = sqlite3.connect(db_path)
    try:
        version = conn.execute("PRAGMA user_version").fetchone()[0]
    finally:
        conn.close()
    assert int(version) == db_module.SCHEMA_VERSION


def test_create_false_requires_existing_initialized_db(tmp_path: Path) -> None:
    """create=False：文件不存在 -> FileNotFoundError 且不创建文件；空文件 -> RuntimeError。"""
    missing = tmp_path / "missing.db"
    with pytest.raises(FileNotFoundError):
        Database(missing, create=False)
    assert not missing.exists()

    empty = tmp_path / "empty.db"
    empty.touch()
    with pytest.raises(RuntimeError):
        Database(empty, create=False)


def test_close_and_context_manager(db_path: Path) -> None:
    """with 语句进入/退出、关闭后调用抛 RuntimeError。"""
    with Database(db_path) as database:
        assert database.count_products() == 0
        database.upsert_fragment(make_fragment("ctx"))
    with pytest.raises(RuntimeError):
        database.count_products()
    database.close()  # 重复 close 不抛异常


def test_memory_database() -> None:
    """:memory: 临时库可正常建表读写。"""
    with Database(":memory:") as mem:
        assert mem.count_products() == 0
        assert mem.insert_product(make_product("MEM-1")) is not None
        assert mem.count_products() == 1
        assert mem.get_product_by_inchi_key("MEM-1") is not None


def test_wal_and_foreign_keys(db_path: Path) -> None:
    """WAL 生效（跨连接可见、关闭后仍持久）、foreign_keys=ON 生效。"""
    database = Database(db_path)
    try:
        other = sqlite3.connect(db_path)
        try:
            mode = str(other.execute("PRAGMA journal_mode").fetchone()[0]).lower()
        finally:
            other.close()
        assert mode == "wal"

        # parent_id 指向不存在的节点应被外键拒绝
        with pytest.raises(sqlite3.IntegrityError):
            database.insert_product(make_product("ORPHAN", parent_id=999))
        assert database.get_product_by_inchi_key("ORPHAN") is None
    finally:
        database.close()

    # WAL 是持久化到数据库文件的设置，关闭后新连接仍是 wal
    conn = sqlite3.connect(db_path)
    try:
        mode = str(conn.execute("PRAGMA journal_mode").fetchone()[0]).lower()
    finally:
        conn.close()
    assert mode == "wal"


# --------------------------------------------------------------------------- #
# fragments
# --------------------------------------------------------------------------- #
def test_fragments_crud(db: Database) -> None:
    """fragments：upsert/get/list/update/delete/count 全流程。"""
    frag_a = make_fragment("f-a")
    frag_b = make_fragment("f-b")
    assert db.upsert_fragment(frag_a) == "f-a"
    assert db.upsert_fragment(frag_b) == "f-b"
    assert isinstance(db.count_fragments(), int)
    assert db.count_fragments() == 2

    # get 往返（全字段 + sites 还原为 SiteSpec）
    got = db.get_fragment("f-a")
    assert got == frag_a
    assert db.get_fragment("does-not-exist") is None

    # list 按 fragment_id 升序 + 分页
    assert [f.fragment_id for f in db.list_fragments()] == ["f-a", "f-b"]
    assert [f.fragment_id for f in db.list_fragments(limit=1)] == ["f-a"]
    assert [f.fragment_id for f in db.list_fragments(limit=1, offset=1)] == ["f-b"]
    assert [f.fragment_id for f in db.list_fragments(offset=1)] == ["f-b"]
    assert db.list_fragments(limit=0) == []
    with pytest.raises(ValueError):
        db.list_fragments(limit=-1)
    with pytest.raises(ValueError):
        db.list_fragments(offset=-1)

    # upsert 已存在 id：更新字段、保留首次 created_at
    replacement = FragmentSpec(fragment_id="f-a", name="改名后的片段", sites=[SiteSpec(5, 9, "N", 2, False, 0)])
    db.upsert_fragment(replacement)
    after = db.get_fragment("f-a")
    assert after is not None
    assert after.name == "改名后的片段"
    assert after.sites == [SiteSpec(5, 9, "N", 2, False, 0)]
    assert after.created_at == _FIXED_TS  # 首次 created_at 保留
    assert after.updated_at  # 已刷新
    assert db.count_fragments() == 2  # 不是新增

    # update_fragment：白名单字段 + 自动 JSON 序列化
    assert db.update_fragment("f-b", name="B-2", n_atoms=99, props={"x": 1}) is True
    updated = db.get_fragment("f-b")
    assert updated is not None
    assert updated.name == "B-2"
    assert updated.n_atoms == 99
    assert updated.props == {"x": 1}
    assert db.update_fragment("f-b", sites=[SiteSpec(7, 8, "O", 1, False, 0)]) is True
    updated = db.get_fragment("f-b")
    assert updated is not None
    assert updated.sites == [SiteSpec(7, 8, "O", 1, False, 0)]
    assert db.update_fragment("f-b", source="cli") is True
    assert db.get_fragment("f-b").source == "cli"  # type: ignore[union-attr]

    # 非法字段 / 不存在的 id
    with pytest.raises(ValueError):
        db.update_fragment("f-b", not_a_field=1)
    assert db.update_fragment("no-such-id", name="x") is False
    assert db.update_fragment("f-b") is False  # 无字段可更新

    # delete
    assert db.delete_fragment("f-a") is True
    assert db.delete_fragment("f-a") is False
    assert db.count_fragments() == 1


def test_fragment_sites_json_contract(db: Database, db_path: Path) -> None:
    """sites 以契约 §5 的 JSON 结构持久化，读回还原为 SiteSpec。"""
    sites = [
        SiteSpec(atom_idx=3, h_idx=11, element="N", heavy_degree=2, aromatic=True, symmetry_rank=5),
        SiteSpec(atom_idx=4, h_idx=12, element="O", heavy_degree=1, aromatic=False, symmetry_rank=0),
    ]
    db.upsert_fragment(make_fragment("f-json", sites=sites))

    conn = sqlite3.connect(db_path)
    try:
        raw = conn.execute("SELECT sites_json FROM fragments WHERE fragment_id = 'f-json'").fetchone()[0]
    finally:
        conn.close()
    payload = json.loads(raw)
    assert payload == [
        {
            "atom_idx": 3,
            "h_idx": 11,
            "element": "N",
            "heavy_degree": 2,
            "aromatic": True,
            "symmetry_rank": 5,
            "h_count": 0,
        },
        {
            "atom_idx": 4,
            "h_idx": 12,
            "element": "O",
            "heavy_degree": 1,
            "aromatic": False,
            "symmetry_rank": 0,
            "h_count": 0,
        },
    ]
    got = db.get_fragment("f-json")
    assert got is not None
    assert got.sites == sites


# --------------------------------------------------------------------------- #
# runs
# --------------------------------------------------------------------------- #
def test_runs_crud(db: Database) -> None:
    """runs：create / finish / get / list。"""
    assert db.get_run("run-x") is None
    assert db.list_runs() == []

    db.create_run("run-a", {"layers": 2, "core": {"units": ["c1"]}})
    run = db.get_run("run-a")
    assert run is not None
    assert set(run) == {"run_id", "config", "started_at", "finished_at", "status", "stats"}
    assert run["run_id"] == "run-a"
    assert run["config"] == {"layers": 2, "core": {"units": ["c1"]}}
    assert run["status"] == "running"
    assert run["finished_at"] is None
    assert run["stats"] == {}
    assert run["started_at"]

    with pytest.raises(sqlite3.IntegrityError):
        db.create_run("run-a", {"layers": 3})

    db.finish_run("run-a", status="finished", stats={"inserted": 5, "duplicates": 2})
    run = db.get_run("run-a")
    assert run is not None
    assert run["status"] == "finished"
    assert run["stats"] == {"inserted": 5, "duplicates": 2}
    assert run["finished_at"] is not None

    with pytest.raises(KeyError):
        db.finish_run("no-such-run", status="failed", stats={})

    # list_runs 按 started_at 倒序 + limit（显式给晚于 run-a 的时间，避免依赖系统时钟）
    db.create_run("run-b", {}, started_at="2099-01-02T00:00:00Z")
    db.create_run("run-c", {}, started_at="2099-01-03T00:00:00Z")
    assert [r["run_id"] for r in db.list_runs()] == ["run-c", "run-b", "run-a"]
    assert [r["run_id"] for r in db.list_runs(limit=2)] == ["run-c", "run-b"]
    assert db.list_runs(limit=0) == []


# --------------------------------------------------------------------------- #
# products：插入 / 往返 / 去重
# --------------------------------------------------------------------------- #
def test_insert_product_roundtrip(db: Database) -> None:
    """单条插入后所有字段（含 assessment/atom_sources/open_sites）正确往返。"""
    rec = make_product("ROUNDTRIP-1")
    pid = db.insert_product(rec)
    assert isinstance(pid, int) and pid > 0

    got = db.get_product(pid)
    assert got is not None
    assert got.product_id == pid
    assert got.run_id == rec.run_id
    assert got.kind == rec.kind
    assert got.layer == rec.layer
    assert got.parent_id is None
    assert got.fragment_id == rec.fragment_id
    assert got.seed_fragment_ids == rec.seed_fragment_ids
    assert got.smiles == rec.smiles
    assert got.inchi_key == rec.inchi_key
    assert got.molblock == rec.molblock
    assert got.formula == rec.formula
    assert got.n_atoms == rec.n_atoms
    assert got.n_heavy_atoms == rec.n_heavy_atoms
    assert got.exact_mass == pytest.approx(rec.exact_mass)
    assert got.mw == pytest.approx(rec.mw)
    assert got.bond_type == rec.bond_type
    assert got.site_parent_atom == rec.site_parent_atom
    assert got.site_parent_h == rec.site_parent_h
    assert got.site_fragment_atom == rec.site_fragment_atom
    assert got.site_fragment_h == rec.site_fragment_h
    assert got.side == rec.side
    assert got.atom_sources == rec.atom_sources
    assert got.open_sites == rec.open_sites
    assert got.seed_json == rec.seed_json
    assert got.status == rec.status
    assert got.created_at == _FIXED_TS
    assert got.updated_at == _FIXED_TS
    assert got.assessment is not None
    assert got.assessment.status == rec.assessment.status  # type: ignore[union-attr]
    assert got.assessment.scores == rec.assessment.scores  # type: ignore[union-attr]
    assert got.assessment.metrics == rec.assessment.metrics  # type: ignore[union-attr]
    assert got.assessment.details == rec.assessment.details  # type: ignore[union-attr]
    assert got.total_score == pytest.approx(0.8)
    assert got.n_fragments == 2  # frag-core + frag-arm

    assert db.get_product(99999) is None


def test_insert_product_explicit_id(db: Database) -> None:
    """显式 product_id 写入（replay/导入），后续自增 id 继续增长。"""
    explicit = db.insert_product(make_product("EXPLICIT-1", product_id=500))
    assert explicit == 500
    assert db.get_product(500) is not None
    auto_id = db.insert_product(make_product("AUTO-AFTER-EXPLICIT"))
    assert auto_id is not None and auto_id > 500


def test_empty_inchi_key_stored_as_null(db: Database) -> None:
    """空 inchi_key 不参与去重：多条可共存，读回为 ""，不出现在 key 集合里。"""
    id1 = db.insert_product(make_product(""))
    id2 = db.insert_product(make_product(""))
    assert id1 is not None and id2 is not None and id1 != id2
    rec1 = db.get_product(id1)
    assert rec1 is not None and rec1.inchi_key == ""
    assert db.get_product_by_inchi_key("") is None
    assert db.product_exists("") is False
    assert db.existing_inchi_keys(["", "SOMETHING"]) == set()
    assert db.load_inchi_keys() == set()


def test_final_product_dedup_partial_unique_index(db: Database) -> None:
    """最终产物按 inchi_key 全局去重；core/arm 允许同 key 重复入库。"""
    first = db.insert_product(make_product("SHARED-KEY", kind=Kind.PRODUCT.value))
    assert first is not None
    assert db.insert_product(make_product("SHARED-KEY", kind=Kind.PRODUCT.value)) is None

    core = db.insert_product(make_product("SHARED-KEY", kind=Kind.CORE.value, layer=0, score=0.0))
    arm = db.insert_product(make_product("SHARED-KEY", kind=Kind.ARM.value, layer=1))
    assert core is not None and arm is not None and core != first and arm != first

    assert db.count_products() == 3
    assert db.count_products(kind=Kind.PRODUCT.value) == 1
    assert db.count_products(kind=Kind.CORE.value) == 1
    assert db.count_products(kind=Kind.ARM.value) == 1

    # 默认只在最终产物中查
    assert db.product_exists("SHARED-KEY") is True
    by_key = db.get_product_by_inchi_key("SHARED-KEY")
    assert by_key is not None and by_key.kind == Kind.PRODUCT.value
    arm_rec = db.get_product_by_inchi_key("SHARED-KEY", kind=Kind.ARM.value)
    assert arm_rec is not None and arm_rec.product_id == arm
    assert db.get_product_by_inchi_key("SHARED-KEY", kind="not-a-kind") is None

    # key 集合默认只含最终产物；kind=None 时含中间态
    assert db.load_inchi_keys() == {"SHARED-KEY"}
    assert db.load_inchi_keys(kind=None) == {"SHARED-KEY"}
    assert db.existing_inchi_keys(["SHARED-KEY"]) == {"SHARED-KEY"}

    # 批量插入：重复最终产物计入 duplicates，core/arm 同 key 正常插入
    stats = db.insert_products(
        [
            make_product("SHARED-KEY"),  # 最终产物重复
            make_product("FRESH-KEY"),  # 新最终产物
            make_product("SHARED-KEY", kind=Kind.CORE.value, layer=0),  # core 允许重复
            make_product("FRESH-KEY"),  # 本批内重复最终产物
        ]
    )
    assert isinstance(stats, InsertStats)
    assert stats.inserted == 2
    assert stats.duplicates == 2
    assert db.count_products() == 5
    assert db.count_products(kind=Kind.PRODUCT.value) == 2


def test_partial_unique_index_survives_reopen(db_path: Path) -> None:
    """重开数据库后部分唯一索引依然生效。"""
    db1 = Database(db_path)
    try:
        assert db1.insert_product(make_product("REOPEN-KEY")) is not None
        assert db1.insert_product(make_product("REOPEN-KEY", kind=Kind.CORE.value)) is not None
    finally:
        db1.close()

    db2 = Database(db_path)
    try:
        assert db2.insert_product(make_product("REOPEN-KEY")) is None
        # 索引确实为部分唯一索引
        conn = sqlite3.connect(db_path)
        try:
            sql = conn.execute(
                "SELECT sql FROM sqlite_master WHERE type='index' AND name='ux_products_final_inchi'"
            ).fetchone()
            assert sql is not None
            assert "UNIQUE" in sql[0].upper()
            assert "kind" in sql[0]
        finally:
            conn.close()
    finally:
        db2.close()


# --------------------------------------------------------------------------- #
# products：批量插入 / 计时
# --------------------------------------------------------------------------- #
def test_insert_products_batch_stats(db: Database) -> None:
    """批量插入统计：空列表、批内重复、混合 kind。"""
    assert db.insert_products([]) == InsertStats(inserted=0, duplicates=0)

    stats = db.insert_products(
        [
            make_product("BATCH-A"),
            make_product("BATCH-B"),
            make_product("BATCH-A"),  # 批内重复
            make_product("BATCH-C", kind=Kind.ARM.value),
            make_product("BATCH-C", kind=Kind.ARM.value),  # arm 不去重
        ]
    )
    assert stats.inserted == 4
    assert stats.duplicates == 1
    assert db.count_products() == 4


def test_bulk_insert_1000_timing(db: Database) -> None:
    """1000 条批量插入 < 2 s（宽松断言；实际 WAL 单事务约几十毫秒）。"""
    records = [make_product(f"BULK-{index:04d}", layer=index % 4) for index in range(1000)]
    started = time.perf_counter()
    stats = db.insert_products(records)
    elapsed = time.perf_counter() - started
    assert stats.inserted == 1000
    assert stats.duplicates == 0
    assert db.count_products() == 1000
    assert elapsed < 2.0, f"1000 条批量插入过慢: {elapsed:.3f}s"

    # 再插入同一批：全部按重复计数，不新增
    started = time.perf_counter()
    stats_again = db.insert_products(records)
    elapsed_again = time.perf_counter() - started
    assert stats_again.inserted == 0
    assert stats_again.duplicates == 1000
    assert db.count_products() == 1000
    assert elapsed_again < 2.0, f"1000 条重复插入过慢: {elapsed_again:.3f}s"


# --------------------------------------------------------------------------- #
# products：过滤 / 排序 / 分页 / 计数 / 迭代
# --------------------------------------------------------------------------- #
_FILTER_FIXTURES = [
    make_product(
        "F-P1", kind=Kind.PRODUCT.value, layer=2, status=Status.PASS.value,
        score=0.9, formula="C10H8", run_id="runA", fragment_id="fa",
    ),
    make_product(
        "F-A1", kind=Kind.ARM.value, layer=1, status=Status.INTERMEDIATE.value,
        score=0.5, formula="C6H6", run_id="runA", fragment_id="fb",
    ),
    make_product(
        "F-P2", kind=Kind.PRODUCT.value, layer=3, status=Status.WARN.value,
        score=0.7, formula="C10H8", run_id="runB", fragment_id="fa",
    ),
    make_product(
        "F-C1", kind=Kind.CORE.value, layer=0, status=Status.CORE.value,
        score=0.0, formula="C5H5", run_id="runB", fragment_id="fc",
    ),
]


@pytest.fixture()
def filter_db(db: Database) -> Database:
    """插入一组多属性节点供筛选测试。"""
    stats = db.insert_products(list(_FILTER_FIXTURES))
    assert stats.inserted == len(_FILTER_FIXTURES)
    return db


def _keys(records: list[ProductRecord]) -> list[str]:
    return [rec.inchi_key for rec in records]


def test_list_products_filters(filter_db: Database) -> None:
    """list_products 全部过滤参数生效。"""
    db = filter_db
    assert _keys(db.list_products(kind=Kind.PRODUCT.value)) == ["F-P1", "F-P2"]
    assert _keys(db.list_products(kind=Kind.ARM)) == ["F-A1"]  # 支持枚举传参
    assert _keys(db.list_products(layer=2)) == ["F-P1"]
    assert _keys(db.list_products(min_layer=1, max_layer=2)) == ["F-P1", "F-A1"]
    assert _keys(db.list_products(status=Status.PASS.value)) == ["F-P1"]
    assert _keys(db.list_products(min_score=0.7)) == ["F-P1", "F-P2"]
    assert _keys(db.list_products(max_score=0.5)) == ["F-A1", "F-C1"]
    assert _keys(db.list_products(formula="C10H8")) == ["F-P1", "F-P2"]
    assert _keys(db.list_products(run_id="runA")) == ["F-P1", "F-A1"]
    assert _keys(db.list_products(fragment_id="fa")) == ["F-P1", "F-P2"]
    assert _keys(db.list_products(inchi_key="F-P1")) == ["F-P1"]
    # 多条件 AND
    assert _keys(db.list_products(kind=Kind.PRODUCT.value, run_id="runB")) == ["F-P2"]
    # 无匹配（list_products 是显式签名，未知关键字由 Python 直接抛 TypeError）
    assert db.list_products(run_id="no-such-run") == []
    with pytest.raises(TypeError):
        db.list_products(not_a_filter=1)
    # count_products / iter_products 接收 **filters，未知字段由白名单校验抛 ValueError
    with pytest.raises(ValueError):
        db.count_products(not_a_filter=1)
    with pytest.raises(ValueError):
        list(db.iter_products(not_a_filter=1))


def test_list_products_sorting_pagination(filter_db: Database) -> None:
    """排序白名单 / 升降序 / 分页 / limit=None。"""
    db = filter_db
    # 默认按 product_id 升序（即插入顺序）
    assert _keys(db.list_products()) == ["F-P1", "F-A1", "F-P2", "F-C1"]
    assert _keys(db.list_products(order_by="score_total", descending=True)) == [
        "F-P1",
        "F-P2",
        "F-A1",
        "F-C1",
    ]
    assert _keys(db.list_products(order_by="layer", descending=True)) == [
        "F-P2",
        "F-P1",
        "F-A1",
        "F-C1",
    ]
    # total_score 是 score_total 的别名
    assert _keys(db.list_products(order_by="total_score")) == ["F-C1", "F-A1", "F-P2", "F-P1"]
    assert _keys(db.list_products(order_by="product_id", descending=True)) == [
        "F-C1",
        "F-P2",
        "F-A1",
        "F-P1",
    ]

    # 分页
    page = db.list_products(limit=2, offset=1)
    assert _keys(page) == ["F-A1", "F-P2"]
    assert len(db.list_products(limit=None)) == 4
    assert db.list_products(limit=0) == []
    with pytest.raises(ValueError):
        db.list_products(limit=-1)
    with pytest.raises(ValueError):
        db.list_products(offset=-1)

    # 非法排序字段
    with pytest.raises(ValueError):
        db.list_products(order_by="score_total; DROP TABLE products")
    with pytest.raises(ValueError):
        db.list_products(order_by="random_column")


def test_count_products(filter_db: Database) -> None:
    """count_products 与 list_products 过滤语义一致。"""
    db = filter_db
    assert db.count_products() == 4
    assert db.count_products(kind=Kind.PRODUCT.value) == 2
    assert db.count_products(min_layer=1) == 3
    assert db.count_products(min_score=0.7, run_id="runA") == 1
    assert db.count_products(run_id="nope") == 0
    with pytest.raises(ValueError):
        db.count_products(limit=10)
    with pytest.raises(ValueError):
        db.count_products(order_by="layer")


def test_iter_products_batching(filter_db: Database) -> None:
    """iter_products 分批迭代：顺序固定 product_id 升序、支持过滤、参数校验。"""
    db = filter_db
    records = list(db.iter_products(batch_size=2))
    assert _keys(records) == ["F-P1", "F-A1", "F-P2", "F-C1"]
    assert all(isinstance(rec, ProductRecord) for rec in records)

    only_products = list(db.iter_products(batch_size=1, kind=Kind.PRODUCT.value))
    assert _keys(only_products) == ["F-P1", "F-P2"]
    assert list(db.iter_products(batch_size=3, run_id="nope")) == []

    with pytest.raises(ValueError):
        list(db.iter_products(batch_size=0))
    with pytest.raises(ValueError):
        list(db.iter_products(order_by="layer"))
    with pytest.raises(ValueError):
        list(db.iter_products(descending=True))


# --------------------------------------------------------------------------- #
# products：更新
# --------------------------------------------------------------------------- #
def test_update_product(db: Database) -> None:
    """update_product：白名单、assessment 同步 score_total、唯一键冲突、不存在 id。"""
    pid = db.insert_product(make_product("UPD-1", layer=1, score=0.8))
    other = db.insert_product(make_product("UPD-2"))
    assert pid is not None and other is not None

    # 标量字段
    assert db.update_product(pid, status=Status.WARN.value, layer=2, smiles="CC", mw=100.5) is True
    got = db.get_product(pid)
    assert got is not None
    assert got.status == Status.WARN.value
    assert got.layer == 2
    assert got.smiles == "CC"
    assert got.mw == pytest.approx(100.5)
    assert db.count_products(status=Status.WARN.value) == 1
    assert db.count_products(layer=2) == 1

    # JSON / 列表字段
    assert db.update_product(
        pid,
        seed_fragment_ids=["core-9"],
        atom_sources=[AtomSource("core-9", 0), AtomSource("core-9", 1)],
        open_sites=[OpenSite(3, 9, "R"), OpenSite(5, 10, "L")],
        seed_json='{"seeds":["core-9"]}',
    ) is True
    got = db.get_product(pid)
    assert got is not None
    assert got.seed_fragment_ids == ["core-9"]
    assert got.atom_sources == [AtomSource("core-9", 0), AtomSource("core-9", 1)]
    assert got.open_sites == [OpenSite(3, 9, "R"), OpenSite(5, 10, "L")]
    assert got.seed_json == '{"seeds":["core-9"]}'

    # assessment 更新会同步冗余 score_total（UPD-2 原始分 0.8，应被排除）
    assert db.update_product(pid, assessment=make_assessment(0.66, status=Status.PASS.value)) is True
    got = db.get_product(pid)
    assert got is not None and got.assessment is not None
    assert got.assessment.scores["total"] == pytest.approx(0.66)
    assert db.count_products(min_score=0.6, max_score=0.7) == 1
    assert db.count_products(min_score=0.7) == 1
    # assessment 更新不同步改写 status（status 仍为前面显式设置的 warn）
    assert db.count_products(status=Status.WARN.value) == 1

    # assessment=None 清空评估并把 score_total 归零
    assert db.update_product(pid, assessment=None) is True
    got = db.get_product(pid)
    assert got is not None and got.assessment is None
    assert db.count_products(min_score=0.0) == 2
    assert db.count_products(min_score=0.01) == 1  # 只剩 UPD-2（0.8）

    # 修改 inchi_key 与已有最终产物冲突 -> 部分唯一索引报错
    with pytest.raises(sqlite3.IntegrityError):
        db.update_product(pid, inchi_key="UPD-2")

    # 未知字段 / 不存在的 id / 无字段
    with pytest.raises(ValueError):
        db.update_product(pid, not_a_field=1)
    assert db.update_product(99999, status=Status.PASS.value) is False
    assert db.update_product(pid) is False


# --------------------------------------------------------------------------- #
# products：lineage
# --------------------------------------------------------------------------- #
def test_lineage_children_ancestors_descendants(db: Database) -> None:
    """父子 / 祖先（root-first）/ 后代 / parent_id 过滤。"""
    core_id = db.insert_product(make_product("LIN-CORE", kind=Kind.CORE.value, layer=0))
    arm1_id = db.insert_product(
        make_product("LIN-ARM1", kind=Kind.ARM.value, layer=1, parent_id=core_id)
    )
    arm2l_id = db.insert_product(
        make_product("LIN-ARM2L", kind=Kind.ARM.value, layer=2, parent_id=arm1_id)
    )
    arm2r_id = db.insert_product(
        make_product("LIN-ARM2R", kind=Kind.ARM.value, layer=2, parent_id=arm1_id)
    )
    product_id = db.insert_product(
        make_product("LIN-PROD", kind=Kind.PRODUCT.value, layer=3, parent_id=arm2l_id)
    )
    for value in (core_id, arm1_id, arm2l_id, arm2r_id, product_id):
        assert value is not None

    # children：直接子节点，按 product_id 升序
    assert [rec.product_id for rec in db.get_children(core_id)] == [arm1_id]
    assert [rec.product_id for rec in db.get_children(arm1_id)] == [arm2l_id, arm2r_id]
    assert [rec.product_id for rec in db.get_children(arm1_id, kind=Kind.ARM)] == [
        arm2l_id,
        arm2r_id,
    ]
    assert db.get_children(arm1_id, kind=Kind.PRODUCT.value) == []
    assert db.get_children(product_id) == []
    assert db.get_children(99999) == []

    # ancestors：root-first，不含自身
    assert [rec.product_id for rec in db.get_ancestors(product_id)] == [
        core_id,
        arm1_id,
        arm2l_id,
    ]
    assert db.get_ancestors(core_id) == []
    assert db.get_ancestors(99999) == []

    # descendants：不含自身，按 (layer, product_id) 升序
    assert [rec.product_id for rec in db.get_descendants(core_id)] == [
        arm1_id,
        arm2l_id,
        arm2r_id,
        product_id,
    ]
    assert db.get_descendants(product_id) == []
    assert db.get_descendants(99999) == []

    # list_products(parent_id=...)
    assert [rec.product_id for rec in db.list_products(parent_id=arm1_id)] == [
        arm2l_id,
        arm2r_id,
    ]


# --------------------------------------------------------------------------- #
# products：级联删除
# --------------------------------------------------------------------------- #
def test_delete_product_cascade(db: Database) -> None:
    """cascade=True 递归删除全部后代并返回删除节点数；cascade=False 受外键约束。"""
    root_id = db.insert_product(make_product("DEL-ROOT", kind=Kind.CORE.value, layer=0))
    a1_id = db.insert_product(
        make_product("DEL-A1", kind=Kind.ARM.value, layer=1, parent_id=root_id)
    )
    p1_id = db.insert_product(
        make_product("DEL-P1", kind=Kind.ARM.value, layer=2, parent_id=a1_id)
    )
    p2_id = db.insert_product(
        make_product("DEL-P2", kind=Kind.PRODUCT.value, layer=3, parent_id=p1_id)
    )
    a2_id = db.insert_product(
        make_product("DEL-A2", kind=Kind.ARM.value, layer=1, parent_id=root_id)
    )
    for value in (root_id, a1_id, p1_id, p2_id, a2_id):
        assert value is not None

    # 不存在的节点
    assert db.delete_product(99999) == 0

    # 删叶子：cascade 与否都只删一个
    assert db.delete_product(p2_id, cascade=True) == 1
    assert db.get_product(p2_id) is None
    assert db.count_products() == 4

    # 非级联删除有子节点的节点：外键约束报错，数据保持不变
    with pytest.raises(sqlite3.IntegrityError):
        db.delete_product(root_id, cascade=False)
    assert db.get_product(root_id) is not None
    assert db.get_product(a1_id) is not None
    assert db.count_products() == 4

    # 级联删除根节点：返回 root + a1 + a2 = 3（p2 之前已被删，p1 仍在，故实际 4）
    assert db.delete_product(root_id, cascade=True) == 4
    assert db.count_products() == 0
    for value in (root_id, a1_id, p1_id, a2_id):
        assert db.get_product(value) is None

    # 非级联删除叶子
    leaf_id = db.insert_product(make_product("DEL-LEAF"))
    assert leaf_id is not None
    assert db.delete_product(leaf_id, cascade=False) == 1
    assert db.count_products() == 0


# --------------------------------------------------------------------------- #
# 事务
# --------------------------------------------------------------------------- #
def test_transaction_commit_rollback_and_nesting(db: Database) -> None:
    """transaction：正常提交、异常回滚、嵌套 savepoint 只回滚内层。"""
    with db.transaction():
        db.upsert_fragment(make_fragment("tx-1"))
        db.insert_product(make_product("TX-KEY-1"))
    assert db.get_fragment("tx-1") is not None
    assert db.get_product_by_inchi_key("TX-KEY-1") is not None

    with pytest.raises(RuntimeError):
        with db.transaction():
            db.upsert_fragment(make_fragment("tx-rollback"))
            db.insert_product(make_product("TX-KEY-ROLLBACK"))
            raise RuntimeError("触发回滚")
    assert db.get_fragment("tx-rollback") is None
    assert db.get_product_by_inchi_key("TX-KEY-ROLLBACK") is None

    # 嵌套：内层异常被捕获后只回滚内层，外层继续提交
    with db.transaction():
        db.upsert_fragment(make_fragment("tx-outer"))
        try:
            with db.transaction():
                db.upsert_fragment(make_fragment("tx-inner"))
                raise ValueError("内层失败")
        except ValueError:
            pass
        db.insert_product(make_product("TX-OUTER-PRODUCT"))
    assert db.get_fragment("tx-outer") is not None
    assert db.get_fragment("tx-inner") is None
    assert db.get_product_by_inchi_key("TX-OUTER-PRODUCT") is not None

    # insert_products 在嵌套事务中调用也不报错（内部 savepoint）
    with db.transaction():
        stats = db.insert_products([make_product("TX-NESTED-BATCH")])
    assert stats.inserted == 1


# --------------------------------------------------------------------------- #
# 统计 / vacuum
# --------------------------------------------------------------------------- #
def test_stats_and_vacuum(db: Database) -> None:
    """stats 键/聚合值正确且 JSON 可序列化；vacuum 后数据不变。"""
    empty = db.stats()
    assert set(empty) == {
        "total",
        "by_kind",
        "by_status",
        "by_layer",
        "max_score",
        "avg_score",
        "n_runs",
        "n_fragments",
    }
    assert empty["total"] == 0
    assert empty["by_kind"] == {"core": 0, "arm": 0, "product": 0}
    assert empty["by_status"] == {
        "pass": 0,
        "warn": 0,
        "reject": 0,
        "intermediate": 0,
        "core": 0,
    }
    assert empty["by_layer"] == {}
    assert empty["max_score"] == 0.0
    assert empty["avg_score"] == 0.0
    assert empty["n_runs"] == 0
    assert empty["n_fragments"] == 0
    json.dumps(empty)  # 必须 JSON 可序列化

    db.upsert_fragment(make_fragment("stat-frag"))
    db.create_run("stat-run", {"layers": 1})
    db.insert_products(
        [
            make_product("STAT-P1", kind=Kind.PRODUCT.value, layer=2, status=Status.PASS.value, score=0.9),
            make_product("STAT-P2", kind=Kind.PRODUCT.value, layer=3, status=Status.WARN.value, score=0.6),
            make_product("STAT-A1", kind=Kind.ARM.value, layer=1, status=Status.INTERMEDIATE.value, score=0.3),
        ]
    )

    stats = db.stats()
    assert stats["total"] == 3
    assert stats["by_kind"]["product"] == 2
    assert stats["by_kind"]["arm"] == 1
    assert stats["by_kind"]["core"] == 0
    assert stats["by_status"]["pass"] == 1
    assert stats["by_status"]["warn"] == 1
    assert stats["by_status"]["intermediate"] == 1
    assert stats["by_status"]["reject"] == 0
    assert stats["by_layer"] == {1: 1, 2: 1, 3: 1}
    assert stats["max_score"] == pytest.approx(0.9)
    assert stats["avg_score"] == pytest.approx(0.6)
    assert stats["n_runs"] == 1
    assert stats["n_fragments"] == 1
    json.dumps(stats)

    db.vacuum()
    after = db.stats()
    assert after["total"] == 3
    assert after["by_kind"] == stats["by_kind"]
    assert db.get_product_by_inchi_key("STAT-P1") is not None


# --------------------------------------------------------------------------- #
# 模块纯净性
# --------------------------------------------------------------------------- #
def test_db_module_has_no_print_or_chem_dependency() -> None:
    """db.py 不含 print 调用，不依赖 rdkit/numpy，只 import 标准库与 models/config。"""
    tree = ast.parse(inspect.getsource(db_module))
    for node in ast.walk(tree):
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "print":
            pytest.fail("molassembly/db.py 不应包含 print 调用")
        if isinstance(node, ast.Import):
            for alias in node.names:
                root = alias.name.split(".")[0]
                assert root not in {"rdkit", "numpy"}, f"db.py 不应依赖 {alias.name}"
        elif isinstance(node, ast.ImportFrom):
            module = node.module or ""
            root = module.split(".")[0] if module else ""
            assert root not in {"rdkit", "numpy"}, f"db.py 不应依赖 {module}"
            if node.level:  # 包内相对 import 仅允许 models/config
                assert module in {"models", "config"}, f"db.py 不应 import 项目内其它模块: {module}"


# --------------------------------------------------------------------------- #
# InChI 失败兜底：canonical SMILES 批量查重
# --------------------------------------------------------------------------- #
def test_existing_smiles_fallback(db):
    """InChIKey 为空（InChI 失败）的结构可用 canonical SMILES 做跨 run 去重。"""
    assert db.existing_smiles(["CCO", "c1ccccc1"]) == set()

    no_inchi = make_product("", formula="C2H6O")
    no_inchi.smiles = "CCO"
    no_inchi.inchi_key = ""
    pid = db.insert_product(no_inchi)
    assert pid is not None
    # 空 inchi_key 允许多条（SQL NULL，不参与唯一索引）
    dup = make_product("", formula="C2H6O")
    dup.smiles = "CCO"
    dup.inchi_key = ""
    assert db.insert_product(dup) is not None

    assert db.existing_smiles(["CCO", "CCC"]) == {"CCO"}
    assert db.existing_smiles(["CCO"], kind=None) == {"CCO"}
    assert db.existing_smiles(["CCO"], kind=Kind.ARM.value) == set()
    assert db.existing_smiles([]) == set()
    assert db.existing_smiles(["", ""]) == set()


# --------------------------------------------------------------------------- #
# 片段 InChIKey 去重查询 + CSV 导入状态机记录
# --------------------------------------------------------------------------- #
def test_fragment_inchi_lookup_and_existing(db):
    db.upsert_fragment(make_fragment("f1"))
    db.upsert_fragment(make_fragment("f2"))
    found = db.find_fragment_by_inchi_key("FRAGINCHI-f1")
    assert found is not None and found.fragment_id == "f1"
    assert db.find_fragment_by_inchi_key("NO-SUCH") is None
    assert db.find_fragment_by_inchi_key("") is None
    assert db.existing_fragment_inchi_keys(["FRAGINCHI-f1", "FRAGINCHI-f2", "NO-SUCH", ""]) == {
        "FRAGINCHI-f1",
        "FRAGINCHI-f2",
    }
    assert db.existing_fragment_inchi_keys([]) == set()


def test_ingest_rows_state_persistence(db):
    db.create_run("ingest-test", {"kind": "fragment_ingest", "csv": "x.csv"})
    base = {
        "name": "苯",
        "smiles_input": "c1ccccc1",
        "smiles": "c1ccccc1",
        "inchi_key": "UHOVQNZJYSORNB-UHFFFAOYSA-N",
        "method": "ff",
        "energy": 1.5,
        "error": "",
    }
    db.upsert_ingest_row(
        "ingest-test",
        {**base, "row_index": 0, "state": "READY", "fragment_id": "frag-a",
         "history": [{"state": "RECEIVED", "at": "t0"}, {"state": "READY", "at": "t1"}]},
    )
    db.upsert_ingest_row(
        "ingest-test",
        {**base, "row_index": 1, "state": "FAILED", "smiles": "", "smiles_input": "bad",
         "error": "SMILES 解析失败", "history": [{"state": "RECEIVED", "at": "t0"}]},
    )
    rows = db.list_ingest_rows("ingest-test")
    assert [r["row_index"] for r in rows] == [0, 1]
    assert rows[0]["state"] == "READY" and rows[0]["fragment_id"] == "frag-a"
    assert len(rows[0]["history"]) == 2
    assert [r["row_index"] for r in db.list_ingest_rows("ingest-test", state="FAILED")] == [1]
    assert db.ingest_row_stats("ingest-test") == {"READY": 1, "FAILED": 1}

    # upsert 更新同一行
    db.upsert_ingest_row(
        "ingest-test",
        {**base, "row_index": 0, "state": "DUPLICATE",
         "history": [{"state": "RECEIVED", "at": "t0"}, {"state": "DUPLICATE", "at": "t2"}]},
    )
    assert db.list_ingest_rows("ingest-test")[0]["state"] == "DUPLICATE"
    assert db.ingest_row_stats("ingest-test") == {"DUPLICATE": 1, "FAILED": 1}

    db.finish_run("ingest-test", status="completed_with_errors", stats={"added": 0})
    run = db.get_run("ingest-test")
    assert run is not None and run["status"] == "completed_with_errors"


def test_schema_v1_upgrades_when_reopened_with_create(db_path):
    """旧 v1 库在 create=True 重新打开时应幂等补建 v2 新表并升级 user_version。"""
    first = Database(db_path)
    first.close()
    conn = sqlite3.connect(str(db_path))
    try:
        conn.execute("DROP TABLE fragment_ingest_rows")
        conn.execute("PRAGMA user_version = 1")
        conn.commit()
    finally:
        conn.close()

    upgraded = Database(db_path)  # create=True：应自动补建 v2 表
    try:
        tables = {
            str(row[0])
            for row in upgraded._c().execute("SELECT name FROM sqlite_master WHERE type='table'")
        }
        assert "fragment_ingest_rows" in tables
        version = upgraded._c().execute("PRAGMA user_version").fetchone()[0]
        assert int(version) == db_module.SCHEMA_VERSION
    finally:
        upgraded.close()
