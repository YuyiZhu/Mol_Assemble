"""SQLite 数据库层：片段库 / 运行记录 / 装配节点（含去重与 lineage，owner: db-engineer）。

职责
----
只做持久化，不做任何化学计算：本模块仅依赖标准库与 :mod:`molassembly.models`
的数据类及其序列化辅助，不引入 rdkit / numpy 等化学计算依赖，也不向标准输出
打印任何内容（需要日志请由调用方使用 ``logging``）。

线程 / 进程安全约定
-------------------
* 一个 :class:`Database` 实例内部只持有一个 ``sqlite3.Connection``，**不是线程安全的**，
  不应在多个线程之间共享；约定由单线程主进程使用。如需多线程并发访问，
  每个线程各自构造独立的 :class:`Database`。
* 多进程（组合引擎 worker）**禁止** fork 后复用父进程已打开的连接：每个进程必须各自
  ``Database(path)`` 新建连接。SQLite 侧通过 ``journal_mode=WAL`` +
  ``busy_timeout=30000`` 支持"多读单写"并发，写事务自动串行化。
* :meth:`Database.iter_products` 是惰性生成器：迭代期间不要关闭连接或复用同一实例做写操作。

去重语义（与契约 §5 + Lead 接口细化一致）
----------------------------------------
* **只有最终产物（``kind='product'``）做全局 InChIKey 去重**：``products`` 上建部分唯一索引
  ``ux_products_final_inchi ON products(inchi_key) WHERE kind='product'``。
* ``kind`` 为 ``core`` / ``arm`` 的中间态**不做去重**，允许与其它节点（含历史最终产物）同 key
  重复入库；replay / 装配树依赖每次运行都保留自己的中间节点。
* 写入空字符串 ``inchi_key`` 时存为 SQL ``NULL``（SQLite 唯一索引认为多个 NULL 互不冲突），
  因此没有 InChIKey 的节点可以重复入库，读回后 ``ProductRecord.inchi_key == ""``；
  空 key 不参与去重。正常流程应始终提供非空 InChIKey 才能获得全局去重语义。

Schema 与迁移
-------------
* 版本号存于 ``PRAGMA user_version``（当前为 :data:`SCHEMA_VERSION`，值为 2；v2 新增片段导入状态表）。
* ``create=True``（默认）幂等建表/建索引，已有数据库直接复用（不会清空数据）；
  ``create=False`` 要求文件已存在且 schema 版本匹配，否则抛异常。
* 表：``runs`` / ``fragments`` / ``products`` / ``fragment_ingest_rows``（片段 CSV 导入状态机）；``products`` 上按
  ``kind``/``layer``/``status``/``parent_id``/``fragment_id``/``score_total``/``formula``/``run_id``
  建普通索引，``inchi_key`` 建上述部分唯一索引。
* ``products.parent_id`` 外键指向 ``products.product_id``（默认 NO ACTION）；
  递归级联删除由 :meth:`Database.delete_product` 的 ``cascade`` 参数显式控制（逐层删除），
  不依赖外键的 ON DELETE CASCADE，因此 ``cascade=False`` 时删除有子节点的记录会
  抛 ``sqlite3.IntegrityError`` 而不会静默删除后代。

接口假设（与契约 §5 的补充说明）
--------------------------------
* :meth:`get_product_by_inchi_key` / :meth:`product_exists` / :meth:`existing_inchi_keys` /
  :meth:`load_inchi_keys` 均带关键字参数 ``kind``，默认 ``"product"``（只针对最终产物做跨库去重）；
  传 ``kind=None`` 表示不限制 kind。
* :meth:`get_run` / :meth:`list_runs` 返回的 dict 键为
  ``run_id / config / started_at / finished_at / status / stats``，
  其中 ``config``、``stats`` 已由 JSON 还原为 dict（坏 JSON 容错为 ``{}``）。
* :meth:`stats` 返回 ``total / by_kind / by_status / by_layer / max_score /
  avg_score / n_runs / n_fragments``；``by_kind`` 固定覆盖全部 :class:`Kind` 取值、
  ``by_status`` 固定覆盖全部 :class:`Status` 取值（无记录时为 0），``by_layer`` 的键是 int。
* :meth:`iter_products` 固定按 ``product_id`` 升序做 keyset 分页，不接受
  ``order_by`` / ``descending`` 参数（传入会抛 ``ValueError``）。
* 所有 update 方法只允许白名单字段，未知字段抛 ``ValueError``，避免拼写错误静默丢失。
* ``created_at`` / ``updated_at`` 统一使用 UTC ISO-8601 秒精度字符串（``utcnow_str()``）。
* 单条 INSERT/UPDATE/DELETE 在自动提交模式下立即落盘；批量插入用
  :meth:`Database.transaction` 包成单个事务（WAL 下 1000 条约几十毫秒）。
"""

from __future__ import annotations

import json
import sqlite3
from collections.abc import Iterable, Iterator, Mapping
from contextlib import contextmanager
from enum import Enum
from pathlib import Path
from types import TracebackType
from typing import Any, ClassVar

from .models import (
    AssessmentResult,
    FragmentSpec,
    InsertStats,
    Kind,
    ProductRecord,
    SiteSpec,
    Status,
    atom_sources_to_json,
    open_sites_to_json,
    product_from_row,
    product_to_row,
    utcnow_str,
)

# --------------------------------------------------------------------------- #
# 常量
# --------------------------------------------------------------------------- #
SCHEMA_VERSION: int = 2
"""当前数据库 schema 版本（存于 ``PRAGMA user_version``）。"""

_IN_CHUNK_SIZE: int = 500
"""``existing_inchi_keys`` 分块 IN 查询的单批 key 数（远低于 SQLite 变量数上限）。"""

_FINAL_KIND: str = Kind.PRODUCT.value
"""参与全局 InChIKey 去重的节点类型（最终产物）。"""

_PRODUCT_TABLE: str = "products"

#: products 表的全部业务列（不含自增主键 product_id），顺序与 ``product_to_row`` 一致。
_PRODUCT_COLUMNS: tuple[str, ...] = (
    "run_id",
    "kind",
    "layer",
    "depth_l",
    "depth_r",
    "parent_id",
    "fragment_id",
    "seed_fragment_ids_json",
    "smiles",
    "inchi_key",
    "molblock",
    "formula",
    "n_atoms",
    "n_heavy_atoms",
    "exact_mass",
    "mw",
    "bond_type",
    "site_parent_atom",
    "site_parent_h",
    "site_fragment_atom",
    "site_fragment_h",
    "side",
    "atom_sources_json",
    "open_sites_json",
    "seed_json",
    "status",
    "score_total",
    "assessment_json",
    "created_at",
    "updated_at",
)

#: 自动分配 product_id 的插入语句；仅当新行是最终产物且 inchi_key 冲突时忽略。
_INSERT_PRODUCT_SQL: str = (
    f"INSERT INTO {_PRODUCT_TABLE} ({', '.join(_PRODUCT_COLUMNS)}) "
    f"VALUES ({', '.join(':' + col for col in _PRODUCT_COLUMNS)}) "
    f"ON CONFLICT(inchi_key) WHERE kind = '{_FINAL_KIND}' DO NOTHING"
)

#: 显式指定 product_id 的插入语句（replay / 导入时保留原 id 用）。
_INSERT_PRODUCT_WITH_ID_SQL: str = (
    f"INSERT INTO {_PRODUCT_TABLE} (product_id, {', '.join(_PRODUCT_COLUMNS)}) "
    f"VALUES (:product_id, {', '.join(':' + col for col in _PRODUCT_COLUMNS)}) "
    f"ON CONFLICT(inchi_key) WHERE kind = '{_FINAL_KIND}' DO NOTHING"
)

#: products 过滤参数白名单（``None`` 值表示不过滤）。
_PRODUCT_FILTER_KEYS: frozenset[str] = frozenset(
    {
        "run_id",
        "kind",
        "layer",
        "min_layer",
        "max_layer",
        "status",
        "min_score",
        "max_score",
        "formula",
        "parent_id",
        "fragment_id",
        "inchi_key",
    }
)

#: ``list_products(order_by=...)`` 允许的排序字段 -> 实际列名（白名单，防 SQL 注入）。
_PRODUCT_ORDER_COLUMNS: Mapping[str, str] = {
    "product_id": "product_id",
    "run_id": "run_id",
    "kind": "kind",
    "layer": "layer",
    "depth_l": "depth_l",
    "depth_r": "depth_r",
    "parent_id": "parent_id",
    "fragment_id": "fragment_id",
    "formula": "formula",
    "status": "status",
    "score_total": "score_total",
    "total_score": "score_total",  # 便捷别名，语义同 score_total
    "n_atoms": "n_atoms",
    "n_heavy_atoms": "n_heavy_atoms",
    "exact_mass": "exact_mass",
    "mw": "mw",
    "bond_type": "bond_type",
    "created_at": "created_at",
    "updated_at": "updated_at",
}

#: ``update_product`` 允许更新的字段 -> 实际列名。
_PRODUCT_UPDATABLE_COLUMNS: ClassVar[Mapping[str, str]] = {
    "run_id": "run_id",
    "kind": "kind",
    "layer": "layer",
    "depth_l": "depth_l",
    "depth_r": "depth_r",
    "parent_id": "parent_id",
    "fragment_id": "fragment_id",
    "seed_fragment_ids": "seed_fragment_ids_json",
    "smiles": "smiles",
    "inchi_key": "inchi_key",
    "molblock": "molblock",
    "formula": "formula",
    "n_atoms": "n_atoms",
    "n_heavy_atoms": "n_heavy_atoms",
    "exact_mass": "exact_mass",
    "mw": "mw",
    "bond_type": "bond_type",
    "site_parent_atom": "site_parent_atom",
    "site_parent_h": "site_parent_h",
    "site_fragment_atom": "site_fragment_atom",
    "site_fragment_h": "site_fragment_h",
    "side": "side",
    "atom_sources": "atom_sources_json",
    "open_sites": "open_sites_json",
    "seed_json": "seed_json",
    "status": "status",
    "assessment": "assessment_json",
    "score_total": "score_total",
    "created_at": "created_at",
    "updated_at": "updated_at",
}

#: ``update_fragment`` 允许更新的字段 -> 实际列名。
_FRAGMENT_UPDATABLE_COLUMNS: ClassVar[Mapping[str, str]] = {
    "name": "name",
    "molblock": "molblock",
    "smiles": "smiles",
    "inchi_key": "inchi_key",
    "formula": "formula",
    "n_atoms": "n_atoms",
    "n_heavy_atoms": "n_heavy_atoms",
    "sites": "sites_json",
    "source": "source",
    "props": "props_json",
    "created_at": "created_at",
    "updated_at": "updated_at",
}

# --------------------------------------------------------------------------- #
# 建库 DDL（全部 IF NOT EXISTS，幂等）
# --------------------------------------------------------------------------- #
_SCHEMA_SQL: tuple[str, ...] = (
    """
    CREATE TABLE IF NOT EXISTS runs (
        run_id       TEXT PRIMARY KEY,
        config_json  TEXT NOT NULL DEFAULT '{}',
        started_at   TEXT NOT NULL DEFAULT '',
        finished_at  TEXT,
        status       TEXT NOT NULL DEFAULT 'running',
        stats_json   TEXT NOT NULL DEFAULT '{}'
    )
    """,
    """
    CREATE TABLE IF NOT EXISTS fragments (
        fragment_id   TEXT PRIMARY KEY,
        name          TEXT NOT NULL DEFAULT '',
        molblock      TEXT NOT NULL DEFAULT '',
        smiles        TEXT NOT NULL DEFAULT '',
        inchi_key     TEXT NOT NULL DEFAULT '',
        formula       TEXT NOT NULL DEFAULT '',
        n_atoms       INTEGER NOT NULL DEFAULT 0,
        n_heavy_atoms INTEGER NOT NULL DEFAULT 0,
        sites_json    TEXT NOT NULL DEFAULT '[]',
        source        TEXT NOT NULL DEFAULT '',
        props_json    TEXT NOT NULL DEFAULT '{}',
        created_at    TEXT NOT NULL DEFAULT '',
        updated_at    TEXT NOT NULL DEFAULT ''
    )
    """,
    """
    CREATE TABLE IF NOT EXISTS products (
        product_id            INTEGER PRIMARY KEY AUTOINCREMENT,
        run_id                TEXT    NOT NULL DEFAULT '',
        kind                  TEXT    NOT NULL DEFAULT 'product',
        layer                 INTEGER NOT NULL DEFAULT 0,
        depth_l               INTEGER NOT NULL DEFAULT 0,
        depth_r               INTEGER NOT NULL DEFAULT 0,
        parent_id             INTEGER,
        fragment_id           TEXT,
        seed_fragment_ids_json TEXT   NOT NULL DEFAULT '[]',
        smiles                TEXT    NOT NULL DEFAULT '',
        inchi_key             TEXT,
        molblock              TEXT    NOT NULL DEFAULT '',
        formula               TEXT    NOT NULL DEFAULT '',
        n_atoms               INTEGER NOT NULL DEFAULT 0,
        n_heavy_atoms         INTEGER NOT NULL DEFAULT 0,
        exact_mass            REAL    NOT NULL DEFAULT 0.0,
        mw                    REAL    NOT NULL DEFAULT 0.0,
        bond_type             INTEGER NOT NULL DEFAULT 1,
        site_parent_atom      INTEGER,
        site_parent_h         INTEGER,
        site_fragment_atom    INTEGER,
        site_fragment_h       INTEGER,
        side                  TEXT    NOT NULL DEFAULT '',
        atom_sources_json     TEXT    NOT NULL DEFAULT '[]',
        open_sites_json       TEXT    NOT NULL DEFAULT '[]',
        seed_json             TEXT    NOT NULL DEFAULT '',
        status                TEXT    NOT NULL DEFAULT '',
        score_total           REAL    NOT NULL DEFAULT 0.0,
        assessment_json       TEXT    NOT NULL DEFAULT '',
        created_at            TEXT    NOT NULL DEFAULT '',
        updated_at            TEXT    NOT NULL DEFAULT '',
        FOREIGN KEY (parent_id) REFERENCES products (product_id)
    )
    """,
    # 只有最终产物参与全局 InChIKey 去重（部分唯一索引）。
    """
    CREATE UNIQUE INDEX IF NOT EXISTS ux_products_final_inchi
        ON products (inchi_key) WHERE kind = 'product'
    """,
    "CREATE INDEX IF NOT EXISTS idx_products_kind ON products (kind)",
    "CREATE INDEX IF NOT EXISTS idx_products_layer ON products (layer)",
    "CREATE INDEX IF NOT EXISTS idx_products_status ON products (status)",
    "CREATE INDEX IF NOT EXISTS idx_products_parent_id ON products (parent_id)",
    "CREATE INDEX IF NOT EXISTS idx_products_fragment_id ON products (fragment_id)",
    "CREATE INDEX IF NOT EXISTS idx_products_score_total ON products (score_total)",
    "CREATE INDEX IF NOT EXISTS idx_products_formula ON products (formula)",
    "CREATE INDEX IF NOT EXISTS idx_products_run_id ON products (run_id)",
    # 极少数无法生成 InChIKey 的结构用 canonical SMILES 作为跨 run 去重兜底
    "CREATE INDEX IF NOT EXISTS idx_products_smiles ON products (smiles)",
    "CREATE INDEX IF NOT EXISTS idx_fragments_inchi_key ON fragments (inchi_key)",
    # 片段 CSV 导入流水线：逐行状态机审计（run_id 复用 runs 表记录）
    """
    CREATE TABLE IF NOT EXISTS fragment_ingest_rows (
        run_id       TEXT    NOT NULL,
        row_index    INTEGER NOT NULL,
        name         TEXT    NOT NULL DEFAULT '',
        smiles_input TEXT    NOT NULL DEFAULT '',
        smiles       TEXT    NOT NULL DEFAULT '',
        inchi_key    TEXT    NOT NULL DEFAULT '',
        fragment_id  TEXT,
        state        TEXT    NOT NULL DEFAULT 'RECEIVED',
        method       TEXT    NOT NULL DEFAULT '',
        energy       REAL,
        error        TEXT    NOT NULL DEFAULT '',
        history_json TEXT    NOT NULL DEFAULT '[]',
        created_at   TEXT    NOT NULL DEFAULT '',
        updated_at   TEXT    NOT NULL DEFAULT '',
        PRIMARY KEY (run_id, row_index)
    )
    """,
    "CREATE INDEX IF NOT EXISTS idx_ingest_rows_run ON fragment_ingest_rows (run_id, state)",
)

_TABLE_NAMES: tuple[str, ...] = ("runs", "fragments", "products", "fragment_ingest_rows")


# --------------------------------------------------------------------------- #
# 小工具函数
# --------------------------------------------------------------------------- #
def _enum_value(value: Any) -> Any:
    """把 ``str`` 枚举（Kind/Status）转成其字符串值，普通值原样返回。"""
    return value.value if isinstance(value, Enum) else value


def _json_dumps(value: Any) -> str:
    """紧凑 UTF-8 JSON 序列化（不转义中文，便于人工查看数据库）。"""
    return json.dumps(value, ensure_ascii=False, separators=(",", ":"))


def _parse_json_dict(text: str | None) -> dict[str, Any]:
    """把 TEXT 列里的 JSON object 还原成 dict；空值/坏 JSON 容错为 ``{}``。"""
    if not text:
        return {}
    try:
        data = json.loads(text)
    except (TypeError, ValueError):
        return {}
    return dict(data) if isinstance(data, dict) else {}


def _sites_to_json(sites: Iterable[SiteSpec]) -> str:
    """``list[SiteSpec]`` -> JSON 数组字符串（字段与 SiteSpec 一一对应）。"""
    payload = [
        {
            "atom_idx": int(site.atom_idx),
            "h_idx": int(site.h_idx),
            "element": str(site.element),
            "heavy_degree": int(site.heavy_degree),
            "aromatic": bool(site.aromatic),
            "symmetry_rank": int(site.symmetry_rank),
            "h_count": int(site.h_count),
        }
        for site in sites
    ]
    return _json_dumps(payload)


def _sites_from_json(text: str | None) -> list[SiteSpec]:
    """JSON 数组字符串 -> ``list[SiteSpec]``；兼容 ``[atom_idx, h_idx]`` 简写。"""
    if not text:
        return []
    raw = json.loads(text)
    if not isinstance(raw, list):
        raise ValueError(f"sites_json 必须是 JSON 数组，实际为 {type(raw).__name__}")
    sites: list[SiteSpec] = []
    for item in raw:
        if isinstance(item, Mapping):
            sites.append(
                SiteSpec(
                    atom_idx=int(item.get("atom_idx", 0)),
                    h_idx=int(item.get("h_idx", 0)),
                    element=str(item.get("element", "C")),
                    heavy_degree=int(item.get("heavy_degree", 0)),
                    aromatic=bool(item.get("aromatic", False)),
                    symmetry_rank=int(item.get("symmetry_rank", 0)),
                    h_count=int(item.get("h_count", 0)),
                )
            )
        elif isinstance(item, (list, tuple)) and len(item) >= 2:
            sites.append(SiteSpec(atom_idx=int(item[0]), h_idx=int(item[1])))
        else:
            raise ValueError(f"无法解析 sites_json 条目: {item!r}")
    return sites


def _check_limit(limit: int | None, *, name: str = "limit") -> None:
    """校验分页 limit：``None``（不限）或 >= 0 的整数。"""
    if limit is None:
        return
    value = int(limit)
    if value < 0:
        raise ValueError(f"{name} 必须 >= 0 或为 None，实际为 {limit!r}")


def _check_offset(offset: int) -> None:
    """校验分页 offset 非负。"""
    if int(offset) < 0:
        raise ValueError(f"offset 必须 >= 0，实际为 {offset!r}")


def _resolve_order_column(order_by: str) -> str:
    """把用户排序字段解析成白名单里的真实列名，非法时抛 ``ValueError``。"""
    if not isinstance(order_by, str) or order_by not in _PRODUCT_ORDER_COLUMNS:
        allowed = ", ".join(sorted(_PRODUCT_ORDER_COLUMNS))
        raise ValueError(f"不支持按 {order_by!r} 排序；可用字段: {allowed}")
    return _PRODUCT_ORDER_COLUMNS[order_by]


def _build_product_filters(filters: Mapping[str, Any]) -> tuple[list[str], list[Any]]:
    """把 ``**filters`` 编译成 WHERE 子句列表与参数列表（``None`` 值忽略）。"""
    clauses: list[str] = []
    params: list[Any] = []
    for key, value in filters.items():
        if key not in _PRODUCT_FILTER_KEYS:
            allowed = ", ".join(sorted(_PRODUCT_FILTER_KEYS))
            raise ValueError(f"不支持的过滤字段 {key!r}；可用字段: {allowed}")
        if value is None:
            continue
        if key == "run_id":
            clauses.append("run_id = ?")
            params.append(str(value))
        elif key == "kind":
            clauses.append("kind = ?")
            params.append(_enum_value(value))
        elif key == "status":
            clauses.append("status = ?")
            params.append(_enum_value(value))
        elif key == "layer":
            clauses.append("layer = ?")
            params.append(int(value))
        elif key == "min_layer":
            clauses.append("layer >= ?")
            params.append(int(value))
        elif key == "max_layer":
            clauses.append("layer <= ?")
            params.append(int(value))
        elif key == "min_score":
            clauses.append("score_total >= ?")
            params.append(float(value))
        elif key == "max_score":
            clauses.append("score_total <= ?")
            params.append(float(value))
        elif key == "formula":
            clauses.append("formula = ?")
            params.append(str(value))
        elif key == "parent_id":
            clauses.append("parent_id = ?")
            params.append(int(value))
        elif key == "fragment_id":
            clauses.append("fragment_id = ?")
            params.append(str(value))
        elif key == "inchi_key":
            clauses.append("inchi_key = ?")
            params.append(str(value))
    return clauses, params


def _fragment_to_row(frag: FragmentSpec) -> dict[str, Any]:
    """FragmentSpec -> 便于 sqlite3 绑定的 dict。"""
    return {
        "fragment_id": frag.fragment_id,
        "name": frag.name,
        "molblock": frag.molblock,
        "smiles": frag.smiles,
        "inchi_key": frag.inchi_key,
        "formula": frag.formula,
        "n_atoms": int(frag.n_atoms),
        "n_heavy_atoms": int(frag.n_heavy_atoms),
        "sites_json": _sites_to_json(frag.sites),
        "source": frag.source,
        "props_json": _json_dumps(dict(frag.props)),
        "created_at": frag.created_at,
        "updated_at": frag.updated_at,
    }


def _fragment_from_row(row: sqlite3.Row) -> FragmentSpec:
    """products/fragments 表行 -> FragmentSpec。"""
    return FragmentSpec(
        fragment_id=str(row["fragment_id"]),
        name=str(row["name"]),
        molblock=str(row["molblock"]),
        smiles=str(row["smiles"]),
        inchi_key=str(row["inchi_key"]),
        formula=str(row["formula"]),
        n_atoms=int(row["n_atoms"]),
        n_heavy_atoms=int(row["n_heavy_atoms"]),
        sites=_sites_from_json(row["sites_json"]),
        source=str(row["source"]),
        created_at=str(row["created_at"]),
        updated_at=str(row["updated_at"]),
        props=_parse_json_dict(row["props_json"]),
    )


# --------------------------------------------------------------------------- #
# Database
# --------------------------------------------------------------------------- #
class Database:
    """SQLite 持久化门面（片段、运行、装配节点）。

    用法::

        with Database("out/molassembly.db") as db:
            db.upsert_fragment(frag)
            stats = db.insert_products(records)
            rec = db.get_product(product_id)

    每个实例独占一条连接，**非线程安全**；多进程请各自新建实例。详见模块 docstring。
    """

    def __init__(self, path: str | Path, *, create: bool = True) -> None:
        """打开/创建数据库并完成 PRAGMA 设置与 schema 初始化。

        :param path: SQLite 文件路径（``":memory:"`` 表示进程内临时库）。
        :param create: True（默认）幂等建库；False 要求文件已存在且 schema 版本匹配。
        :raises FileNotFoundError: ``create=False`` 且文件不存在。
        :raises RuntimeError: schema 版本高于当前代码支持，或 ``create=False`` 打开未初始化库。
        """
        self.path: str = str(path)
        self._conn: sqlite3.Connection | None = None
        self._closed: bool = False
        self._savepoint_seq: int = 0

        is_memory = self.path == ":memory:"
        if not is_memory:
            file_path = Path(self.path)
            if create:
                parent = file_path.parent
                if str(parent) not in ("", ".") and not parent.exists():
                    parent.mkdir(parents=True, exist_ok=True)
            elif not file_path.exists():
                raise FileNotFoundError(f"数据库文件不存在: {self.path}")

        conn: sqlite3.Connection | None = None
        try:
            # isolation_level=None：关闭 Python 隐式事务，由 transaction() 显式 BEGIN/COMMIT。
            conn = sqlite3.connect(self.path, timeout=30.0, isolation_level=None)
            conn.row_factory = sqlite3.Row
            self._conn = conn
            self._apply_pragmas()
            if create:
                self._init_schema()
            else:
                self._verify_schema()
        except BaseException:
            self._closed = True
            if conn is not None:
                try:
                    conn.close()
                except sqlite3.Error:  # pragma: no cover - 关闭失败无补救手段
                    pass
            self._conn = None
            raise

    # -- 生命周期 ---------------------------------------------------------- #
    def _c(self) -> sqlite3.Connection:
        """返回内部连接；已关闭时抛 ``RuntimeError``。"""
        if self._conn is None:
            raise RuntimeError("Database 已关闭，不能再执行数据库操作")
        return self._conn

    def _apply_pragmas(self) -> None:
        """应用契约要求的 SQLite PRAGMA（WAL / NORMAL / 外键 / busy_timeout）。"""
        conn = self._c()
        conn.execute("PRAGMA journal_mode=WAL")
        conn.execute("PRAGMA synchronous=NORMAL")
        conn.execute("PRAGMA foreign_keys=ON")
        conn.execute("PRAGMA busy_timeout=30000")

    def _init_schema(self) -> None:
        """幂等建表/建索引并写入 ``user_version``（不删除任何已有数据）。"""
        conn = self._c()
        version = int(conn.execute("PRAGMA user_version").fetchone()[0])
        if version > SCHEMA_VERSION:
            raise RuntimeError(
                f"数据库 schema 版本 {version} 高于当前代码支持的 {SCHEMA_VERSION}，"
                f"请升级 molassembly: {self.path}"
            )
        with self.transaction():
            for statement in _SCHEMA_SQL:
                conn.execute(statement)
        if version < SCHEMA_VERSION:
            conn.execute(f"PRAGMA user_version = {SCHEMA_VERSION}")

    def _verify_schema(self) -> None:
        """``create=False`` 时校验数据库已初始化且表齐全。"""
        conn = self._c()
        version = int(conn.execute("PRAGMA user_version").fetchone()[0])
        if version <= 0:
            raise RuntimeError(
                f"数据库 {self.path!r} 未初始化（PRAGMA user_version=0）；"
                "请使用 Database(path, create=True) 建库"
            )
        if version > SCHEMA_VERSION:
            raise RuntimeError(
                f"数据库 schema 版本 {version} 高于当前代码支持的 {SCHEMA_VERSION}，"
                f"请升级 molassembly: {self.path}"
            )
        placeholders = ", ".join("?" for _ in _TABLE_NAMES)
        rows = conn.execute(
            f"SELECT name FROM sqlite_master WHERE type='table' AND name IN ({placeholders})",
            list(_TABLE_NAMES),
        ).fetchall()
        found = {str(row[0]) for row in rows}
        missing = set(_TABLE_NAMES) - found
        if missing:
            raise RuntimeError(f"数据库 {self.path!r} 缺少表: {sorted(missing)}")

    def close(self) -> None:
        """关闭连接（可重复调用；关闭后调用其它方法抛 ``RuntimeError``）。"""
        if self._closed:
            return
        self._closed = True
        conn = self._conn
        self._conn = None
        if conn is not None:
            try:
                conn.close()
            except sqlite3.Error:  # pragma: no cover - 关闭失败无补救手段
                pass

    def __enter__(self) -> "Database":
        if self._closed:
            raise RuntimeError("Database 已关闭")
        return self

    def __exit__(
        self,
        exc_type: type[BaseException] | None,
        exc: BaseException | None,
        tb: TracebackType | None,
    ) -> None:
        self.close()

    @contextmanager
    def transaction(self) -> Iterator["Database"]:
        """批量写事务上下文：正常退出 COMMIT，异常 ROLLBACK。

        可通过事务嵌套（如 :meth:`insert_products` 被外层 ``with db.transaction()`` 包住），
        内层使用 SAVEPOINT：内层异常只回滚内层已写内容，外层仍可继续提交。
        不要在事务内手动 ``COMMIT``/``ROLLBACK``。
        """
        conn = self._c()
        if conn.in_transaction:
            self._savepoint_seq += 1
            name = f"molassembly_sp_{self._savepoint_seq}"
            conn.execute(f"SAVEPOINT {name}")
            try:
                yield self
            except BaseException:
                conn.execute(f"ROLLBACK TO {name}")
                conn.execute(f"RELEASE {name}")
                raise
            else:
                conn.execute(f"RELEASE {name}")
            return
        conn.execute("BEGIN")
        try:
            yield self
        except BaseException:
            conn.execute("ROLLBACK")
            raise
        else:
            conn.execute("COMMIT")

    def vacuum(self) -> None:
        """整理数据库文件（WAL checkpoint + VACUUM），不改变任何业务数据。"""
        conn = self._c()
        conn.execute("PRAGMA wal_checkpoint(TRUNCATE)")
        conn.execute("VACUUM")

    # ------------------------------------------------------------------ #
    # fragments
    # ------------------------------------------------------------------ #
    def upsert_fragment(self, frag: FragmentSpec) -> str:
        """按 ``fragment_id`` 插入或更新片段，返回 fragment_id。

        更新时保留数据库中已有的 ``created_at``（仅当传入非空 ``created_at`` 时才覆盖），
        ``updated_at`` 始终刷新为当前时间（或调用方显式给的非空值）。
        """
        if not frag.fragment_id:
            raise ValueError("FragmentSpec.fragment_id 不能为空")
        conn = self._c()
        row = _fragment_to_row(frag)
        raw_created = row["created_at"]
        now = utcnow_str()
        row["created_at"] = raw_created or now
        row["updated_at"] = row["updated_at"] or row["created_at"]
        row["raw_created_at"] = raw_created
        conn.execute(
            """
            INSERT INTO fragments (
                fragment_id, name, molblock, smiles, inchi_key, formula,
                n_atoms, n_heavy_atoms, sites_json, source, props_json,
                created_at, updated_at
            ) VALUES (
                :fragment_id, :name, :molblock, :smiles, :inchi_key, :formula,
                :n_atoms, :n_heavy_atoms, :sites_json, :source, :props_json,
                :created_at, :updated_at
            )
            ON CONFLICT(fragment_id) DO UPDATE SET
                name          = excluded.name,
                molblock      = excluded.molblock,
                smiles        = excluded.smiles,
                inchi_key     = excluded.inchi_key,
                formula       = excluded.formula,
                n_atoms       = excluded.n_atoms,
                n_heavy_atoms = excluded.n_heavy_atoms,
                sites_json    = excluded.sites_json,
                source        = excluded.source,
                props_json    = excluded.props_json,
                created_at    = CASE
                                    WHEN :raw_created_at <> '' THEN :raw_created_at
                                    ELSE fragments.created_at
                                END,
                updated_at    = excluded.updated_at
            """,
            row,
        )
        return frag.fragment_id

    def get_fragment(self, fragment_id: str) -> FragmentSpec | None:
        """按 id 读取片段，不存在返回 ``None``。"""
        row = self._c().execute(
            "SELECT * FROM fragments WHERE fragment_id = ?", (fragment_id,)
        ).fetchone()
        return None if row is None else _fragment_from_row(row)

    def list_fragments(
        self, *, limit: int | None = None, offset: int = 0
    ) -> list[FragmentSpec]:
        """按 ``fragment_id`` 升序列出片段；``limit=None`` 表示全部。"""
        _check_limit(limit)
        _check_offset(offset)
        conn = self._c()
        sql = "SELECT * FROM fragments ORDER BY fragment_id ASC"
        params: list[Any] = []
        if limit is not None:
            sql += " LIMIT ?"
            params.append(int(limit))
            if offset:
                sql += " OFFSET ?"
                params.append(int(offset))
        elif offset:
            sql += " LIMIT -1 OFFSET ?"
            params.append(int(offset))
        return [_fragment_from_row(row) for row in conn.execute(sql, params).fetchall()]

    def update_fragment(self, fragment_id: str, **fields: Any) -> bool:
        """白名单字段更新片段，返回是否有行被更新（“是否匹配到该 id”）。

        支持字段：name/molblock/smiles/inchi_key/formula/n_atoms/n_heavy_atoms/
        sites/source/props/created_at/updated_at；其中 ``sites`` 收 ``list[SiteSpec]``、
        ``props`` 收 dict，写库时自动 JSON 序列化。未知字段抛 ``ValueError``。
        """
        conn = self._c()
        updates: dict[str, Any] = {}
        for key, value in fields.items():
            if key not in _FRAGMENT_UPDATABLE_COLUMNS:
                allowed = ", ".join(sorted(_FRAGMENT_UPDATABLE_COLUMNS))
                raise ValueError(f"update_fragment 不支持字段 {key!r}；可用字段: {allowed}")
            column = _FRAGMENT_UPDATABLE_COLUMNS[key]
            if key == "sites":
                updates[column] = _sites_to_json(value)
            elif key == "props":
                updates[column] = _json_dumps(dict(value or {}))
            elif key == "created_at" and not value:
                continue
            else:
                updates[column] = value
        if not updates:
            return False
        updates.setdefault("updated_at", utcnow_str())
        assignments = ", ".join(f"{column} = ?" for column in updates)
        params = list(updates.values()) + [fragment_id]
        cursor = conn.execute(
            f"UPDATE fragments SET {assignments} WHERE fragment_id = ?", params
        )
        return int(cursor.rowcount) > 0

    def delete_fragment(self, fragment_id: str) -> bool:
        """按 id 删除片段，返回是否删除成功（不存在返回 False）。"""
        cursor = self._c().execute(
            "DELETE FROM fragments WHERE fragment_id = ?", (fragment_id,)
        )
        return int(cursor.rowcount) > 0

    def count_fragments(self) -> int:
        """片段总数。"""
        return int(self._c().execute("SELECT COUNT(*) FROM fragments").fetchone()[0])

    def find_fragment_by_inchi_key(self, inchi_key: str) -> FragmentSpec | None:
        """按 InChIKey 查找片段（CSV 增量导入的旧片段去重入口）。

        同一结构只应入库一次；若历史上存在多个同 key 记录（旧数据），返回最近更新的一条。
        空 key 返回 ``None``。
        """
        if not inchi_key:
            return None
        row = self._c().execute(
            "SELECT * FROM fragments WHERE inchi_key = ? ORDER BY updated_at DESC LIMIT 1",
            (str(inchi_key),),
        ).fetchone()
        return None if row is None else _fragment_from_row(row)

    def existing_fragment_inchi_keys(self, keys: Iterable[str]) -> set[str]:
        """批量判断哪些片段 InChIKey 已入库（分块 IN 查询；忽略空串）。"""
        unique_keys = [key for key in dict.fromkeys(str(k) for k in keys) if key]
        if not unique_keys:
            return set()
        conn = self._c()
        found: set[str] = set()
        chunk_size = max(1, int(_IN_CHUNK_SIZE))
        for start in range(0, len(unique_keys), chunk_size):
            chunk = unique_keys[start : start + chunk_size]
            placeholders = ", ".join("?" for _ in chunk)
            sql = f"SELECT inchi_key FROM fragments WHERE inchi_key IN ({placeholders})"
            found.update(
                str(row[0]) for row in conn.execute(sql, chunk).fetchall() if row[0]
            )
        return found

    # ------------------------------------------------------------------ #
    # 片段 CSV 导入状态机（fragment_ingest_rows）
    # ------------------------------------------------------------------ #
    def upsert_ingest_row(self, run_id: str, row: Mapping[str, Any]) -> None:
        """写入/更新一条片段导入流水线状态（以 ``(run_id, row_index)`` 为主键）。"""
        if not run_id:
            raise ValueError("run_id 不能为空")
        if "row_index" not in row:
            raise ValueError("ingest row 缺少 row_index")
        now = utcnow_str()
        params = {
            "run_id": str(run_id),
            "row_index": int(row["row_index"]),
            "name": str(row.get("name") or ""),
            "smiles_input": str(row.get("smiles_input") or ""),
            "smiles": str(row.get("smiles") or ""),
            "inchi_key": str(row.get("inchi_key") or ""),
            "fragment_id": row.get("fragment_id"),
            "state": str(row.get("state") or "RECEIVED"),
            "method": str(row.get("method") or ""),
            "energy": (None if row.get("energy") is None else float(row["energy"])),
            "error": str(row.get("error") or ""),
            "history_json": _json_dumps(list(row.get("history") or [])),
            "created_at": str(row.get("created_at") or now),
            "updated_at": str(row.get("updated_at") or now),
        }
        self._c().execute(
            """
            INSERT INTO fragment_ingest_rows (
                run_id, row_index, name, smiles_input, smiles, inchi_key, fragment_id,
                state, method, energy, error, history_json, created_at, updated_at
            ) VALUES (
                :run_id, :row_index, :name, :smiles_input, :smiles, :inchi_key, :fragment_id,
                :state, :method, :energy, :error, :history_json, :created_at, :updated_at
            )
            ON CONFLICT(run_id, row_index) DO UPDATE SET
                name         = excluded.name,
                smiles_input = excluded.smiles_input,
                smiles       = excluded.smiles,
                inchi_key    = excluded.inchi_key,
                fragment_id  = excluded.fragment_id,
                state        = excluded.state,
                method       = excluded.method,
                energy       = excluded.energy,
                error        = excluded.error,
                history_json = excluded.history_json,
                updated_at   = excluded.updated_at
            """,
            params,
        )

    def list_ingest_rows(
        self,
        run_id: str,
        *,
        state: str | None = None,
        limit: int | None = None,
    ) -> list[dict[str, Any]]:
        """按行号升序列出某次导入的运行状态记录。"""
        sql = "SELECT * FROM fragment_ingest_rows WHERE run_id = ?"
        params: list[Any] = [str(run_id)]
        if state is not None:
            sql += " AND state = ?"
            params.append(str(state))
        sql += " ORDER BY row_index ASC"
        if limit is not None:
            sql += " LIMIT ?"
            params.append(int(limit))
        rows = self._c().execute(sql, params).fetchall()
        out: list[dict[str, Any]] = []
        for row in rows:
            out.append(
                {
                    "run_id": str(row["run_id"]),
                    "row_index": int(row["row_index"]),
                    "name": str(row["name"]),
                    "smiles_input": str(row["smiles_input"]),
                    "smiles": str(row["smiles"]),
                    "inchi_key": str(row["inchi_key"]),
                    "fragment_id": row["fragment_id"],
                    "state": str(row["state"]),
                    "method": str(row["method"]),
                    "energy": row["energy"],
                    "error": str(row["error"]),
                    "history": _parse_json_dict(row["history_json"]) if False else json.loads(row["history_json"] or "[]"),
                    "created_at": str(row["created_at"]),
                    "updated_at": str(row["updated_at"]),
                }
            )
        return out

    def ingest_row_stats(self, run_id: str) -> dict[str, int]:
        """某次导入按状态计数（``{state: count}``，JSON 友好）。"""
        rows = self._c().execute(
            "SELECT state, COUNT(*) FROM fragment_ingest_rows WHERE run_id = ? GROUP BY state",
            (str(run_id),),
        ).fetchall()
        return {str(row[0]): int(row[1]) for row in rows}

    # ------------------------------------------------------------------ #
    # runs
    # ------------------------------------------------------------------ #
    def create_run(
        self, run_id: str, config: dict, *, started_at: str | None = None
    ) -> None:
        """新建运行记录（status 初始 ``"running"``，finished_at 为 NULL）。

        :raises sqlite3.IntegrityError: run_id 已存在（run_id 是主键，不做隐式覆盖）。
        """
        if not run_id:
            raise ValueError("run_id 不能为空")
        conn = self._c()
        conn.execute(
            """
            INSERT INTO runs (run_id, config_json, started_at, finished_at, status, stats_json)
            VALUES (?, ?, ?, NULL, 'running', '{}')
            """,
            (run_id, _json_dumps(config), started_at or utcnow_str()),
        )

    def finish_run(self, run_id: str, *, status: str, stats: dict) -> None:
        """结束运行：写入 status / stats_json / finished_at（UTC now）。

        :raises KeyError: run_id 不存在。
        """
        conn = self._c()
        cursor = conn.execute(
            """
            UPDATE runs
               SET status = ?, stats_json = ?, finished_at = ?
             WHERE run_id = ?
            """,
            (str(status), _json_dumps(stats), utcnow_str(), run_id),
        )
        if int(cursor.rowcount) <= 0:
            raise KeyError(f"run 不存在: {run_id!r}")

    def get_run(self, run_id: str) -> dict | None:
        """读取运行记录；返回 dict（config/stats 已反序列化）或 ``None``。"""
        row = self._c().execute(
            "SELECT * FROM runs WHERE run_id = ?", (run_id,)
        ).fetchone()
        if row is None:
            return None
        return {
            "run_id": str(row["run_id"]),
            "config": _parse_json_dict(row["config_json"]),
            "started_at": str(row["started_at"]),
            "finished_at": row["finished_at"],
            "status": str(row["status"]),
            "stats": _parse_json_dict(row["stats_json"]),
        }

    def list_runs(self, *, limit: int = 50) -> list[dict]:
        """按 started_at / run_id 倒序列出最近运行记录。"""
        if int(limit) <= 0:
            return []
        rows = self._c().execute(
            "SELECT * FROM runs ORDER BY started_at DESC, run_id DESC LIMIT ?",
            (int(limit),),
        ).fetchall()
        return [
            {
                "run_id": str(row["run_id"]),
                "config": _parse_json_dict(row["config_json"]),
                "started_at": str(row["started_at"]),
                "finished_at": row["finished_at"],
                "status": str(row["status"]),
                "stats": _parse_json_dict(row["stats_json"]),
            }
            for row in rows
        ]

    # ------------------------------------------------------------------ #
    # products：写入
    # ------------------------------------------------------------------ #
    def insert_product(self, rec: ProductRecord) -> int | None:
        """插入单个装配节点，返回新 ``product_id``；最终产物 inchi 冲突返回 ``None``。

        * ``kind='product'``：受部分唯一索引保护，重复 inchi_key 不插入并返回 ``None``；
        * 其它 kind（core/arm）：不做去重，总是插入（inchi_key 允许与已有节点重复）；
        * ``rec.product_id`` 非 None 时按该 id 写入（replay/导入用），否则自增分配。
        """
        return self._insert_product_row(rec)

    def insert_products(self, recs: list[ProductRecord]) -> InsertStats:
        """单事务批量插入；返回 inserted / duplicates 统计。

        最终产物的重复 inchi_key 计入 ``duplicates``，非最终产物一律计入 ``inserted``。
        中途任何数据库错误都会回滚整批（异常向上抛）。
        """
        stats = InsertStats()
        if not recs:
            return stats
        with self.transaction():
            for rec in recs:
                new_id = self._insert_product_row(rec)
                if new_id is None:
                    stats.duplicates += 1
                else:
                    stats.inserted += 1
        return stats

    def _insert_product_row(self, rec: ProductRecord) -> int | None:
        """内部单行插入（调用方负责事务）；重复最终产物返回 ``None``。"""
        conn = self._c()
        row = product_to_row(rec)
        params: dict[str, Any] = {column: row[column] for column in _PRODUCT_COLUMNS}
        # 空 inchi_key 存 NULL：SQLite 的 UNIQUE 索引认为多个 NULL 互不冲突。
        if not params["inchi_key"]:
            params["inchi_key"] = None
        if rec.product_id is None:
            cursor = conn.execute(_INSERT_PRODUCT_SQL, params)
        else:
            params["product_id"] = int(rec.product_id)
            cursor = conn.execute(_INSERT_PRODUCT_WITH_ID_SQL, params)
        if int(cursor.rowcount) <= 0:
            return None
        new_id = cursor.lastrowid
        return None if new_id is None else int(new_id)

    # ------------------------------------------------------------------ #
    # products：读取 / 查询
    # ------------------------------------------------------------------ #
    def get_product(self, product_id: int) -> ProductRecord | None:
        """按 product_id 读取节点，不存在返回 ``None``。"""
        row = self._c().execute(
            "SELECT * FROM products WHERE product_id = ?", (int(product_id),)
        ).fetchone()
        return None if row is None else product_from_row(row)

    def get_product_by_inchi_key(
        self, inchi_key: str, *, kind: str | Kind | None = _FINAL_KIND
    ) -> ProductRecord | None:
        """按 InChIKey 读取节点；``kind`` 默认只查最终产物，``None`` 表示不限 kind。"""
        if not inchi_key:
            return None
        clauses = ["inchi_key = ?"]
        params: list[Any] = [str(inchi_key)]
        if kind is not None:
            clauses.append("kind = ?")
            params.append(_enum_value(kind))
        sql = (
            "SELECT * FROM products WHERE "
            + " AND ".join(clauses)
            + " ORDER BY product_id ASC LIMIT 1"
        )
        row = self._c().execute(sql, params).fetchone()
        return None if row is None else product_from_row(row)

    def product_exists(
        self, inchi_key: str, *, kind: str | Kind | None = _FINAL_KIND
    ) -> bool:
        """判断 InChIKey 是否已存在；``kind`` 默认只在最终产物中查。"""
        return self.get_product_by_inchi_key(inchi_key, kind=kind) is not None

    def existing_inchi_keys(
        self, keys: Iterable[str], *, kind: str | Kind | None = _FINAL_KIND
    ) -> set[str]:
        """批量判断哪些 InChIKey 已存在（分块 IN 查询，默认只看最终产物）。

        空字符串 key 被忽略（它们不参与去重）；``kind=None`` 表示不限 kind。
        """
        unique_keys = [key for key in dict.fromkeys(str(k) for k in keys) if key]
        if not unique_keys:
            return set()
        conn = self._c()
        found: set[str] = set()
        kind_clause = ""
        kind_params: list[Any] = []
        if kind is not None:
            kind_clause = " AND kind = ?"
            kind_params = [_enum_value(kind)]
        chunk_size = max(1, int(_IN_CHUNK_SIZE))
        for start in range(0, len(unique_keys), chunk_size):
            chunk = unique_keys[start : start + chunk_size]
            placeholders = ", ".join("?" for _ in chunk)
            sql = (
                f"SELECT inchi_key FROM products WHERE inchi_key IN ({placeholders})"
                + kind_clause
            )
            found.update(
                str(row[0])
                for row in conn.execute(sql, [*chunk, *kind_params]).fetchall()
                if row[0] is not None
            )
        return found

    def existing_smiles(
        self, smiles_keys: Iterable[str], *, kind: str | Kind | None = _FINAL_KIND
    ) -> set[str]:
        """批量判断哪些 canonical SMILES 已存在（分块 IN 查询，默认只看最终产物）。

        用途：极少数结构无法生成 InChIKey（如特殊价态/金属配合物导致 InChI 失败）时，
        用 canonical SMILES 作为跨 run 去重的兜底标识。空字符串被忽略；
        ``kind=None`` 表示不限 kind。
        """
        unique_keys = [key for key in dict.fromkeys(str(k) for k in smiles_keys) if key]
        if not unique_keys:
            return set()
        conn = self._c()
        found: set[str] = set()
        kind_clause = ""
        kind_params: list[Any] = []
        if kind is not None:
            kind_clause = " AND kind = ?"
            kind_params = [_enum_value(kind)]
        chunk_size = max(1, int(_IN_CHUNK_SIZE))
        for start in range(0, len(unique_keys), chunk_size):
            chunk = unique_keys[start : start + chunk_size]
            placeholders = ", ".join("?" for _ in chunk)
            sql = (
                f"SELECT smiles FROM products WHERE smiles IN ({placeholders})"
                + kind_clause
            )
            found.update(
                str(row[0])
                for row in conn.execute(sql, [*chunk, *kind_params]).fetchall()
                if row[0]
            )
        return found

    def load_inchi_keys(
        self, *, kind: str | Kind | None = _FINAL_KIND
    ) -> set[str]:
        """载入数据库中全部非空 InChIKey（默认只载入最终产物）供内存去重。"""
        sql = "SELECT DISTINCT inchi_key FROM products WHERE inchi_key IS NOT NULL"
        params: list[Any] = []
        if kind is not None:
            sql += " AND kind = ?"
            params.append(_enum_value(kind))
        return {
            str(row[0])
            for row in self._c().execute(sql, params).fetchall()
            if row[0] is not None
        }

    def _query_products(
        self,
        filters: Mapping[str, Any],
        *,
        order_by: str = "product_id",
        descending: bool = False,
        limit: int | None = None,
        offset: int = 0,
        after_product_id: int | None = None,
    ) -> list[ProductRecord]:
        """内部统一查询：过滤 + 排序 + 分页（``iter_products`` 的 keyset 复用）。"""
        _check_limit(limit)
        _check_offset(offset)
        column = _resolve_order_column(order_by)
        clauses, params = _build_product_filters(filters)
        if after_product_id is not None:
            clauses.append("product_id > ?")
            params.append(int(after_product_id))
        sql = "SELECT * FROM products"
        if clauses:
            sql += " WHERE " + " AND ".join(clauses)
        direction = "DESC" if descending else "ASC"
        sql += f" ORDER BY {column} {direction}"
        if column != "product_id":
            # 排序键可能并列：附加 product_id 保证分页顺序确定。
            sql += ", product_id ASC"
        if limit is not None:
            sql += " LIMIT ?"
            params.append(int(limit))
            if offset:
                sql += " OFFSET ?"
                params.append(int(offset))
        elif offset:
            sql += " LIMIT -1 OFFSET ?"
            params.append(int(offset))
        rows = self._c().execute(sql, params).fetchall()
        return [product_from_row(row) for row in rows]

    def list_products(
        self,
        *,
        run_id: str | None = None,
        kind: str | Kind | None = None,
        layer: int | None = None,
        min_layer: int | None = None,
        max_layer: int | None = None,
        status: str | Status | None = None,
        min_score: float | None = None,
        max_score: float | None = None,
        formula: str | None = None,
        parent_id: int | None = None,
        fragment_id: str | None = None,
        inchi_key: str | None = None,
        limit: int | None = 100,
        offset: int = 0,
        order_by: str = "product_id",
        descending: bool = False,
    ) -> list[ProductRecord]:
        """按过滤条件列出节点（排序字段白名单，默认 product_id 升序）。"""
        filters = {
            "run_id": run_id,
            "kind": kind,
            "layer": layer,
            "min_layer": min_layer,
            "max_layer": max_layer,
            "status": status,
            "min_score": min_score,
            "max_score": max_score,
            "formula": formula,
            "parent_id": parent_id,
            "fragment_id": fragment_id,
            "inchi_key": inchi_key,
        }
        return self._query_products(
            filters,
            order_by=order_by,
            descending=descending,
            limit=limit,
            offset=offset,
        )

    def iter_products(
        self, *, batch_size: int = 1000, **filters: Any
    ) -> Iterator[ProductRecord]:
        """分批（keyset）迭代满足过滤条件的节点，内存占用与总数无关。

        顺序固定为 ``product_id`` 升序；``filters`` 与 :meth:`list_products` 的过滤参数一致，
        但不接受 ``order_by`` / ``descending``（传入抛 ``ValueError``）。
        """
        if int(batch_size) <= 0:
            raise ValueError(f"batch_size 必须 > 0，实际为 {batch_size!r}")
        for forbidden in ("order_by", "descending", "limit", "offset"):
            if forbidden in filters:
                raise ValueError(
                    f"iter_products 不支持参数 {forbidden!r}；迭代顺序固定为 product_id 升序"
                )
        last_id: int | None = None
        while True:
            batch = self._query_products(
                filters,
                order_by="product_id",
                descending=False,
                limit=int(batch_size),
                offset=0,
                after_product_id=last_id,
            )
            if not batch:
                return
            for rec in batch:
                yield rec
            tail_id = batch[-1].product_id
            if tail_id is None:  # pragma: no cover - 数据库主键不可能为 NULL
                return
            last_id = int(tail_id)

    def count_products(self, **filters: Any) -> int:
        """按过滤条件计数（过滤字段同 :meth:`list_products`，不支持分页/排序参数）。"""
        clauses, params = _build_product_filters(filters)
        sql = "SELECT COUNT(*) FROM products"
        if clauses:
            sql += " WHERE " + " AND ".join(clauses)
        return int(self._c().execute(sql, params).fetchone()[0])

    # ------------------------------------------------------------------ #
    # products：更新 / 删除
    # ------------------------------------------------------------------ #
    def update_product(self, product_id: int, **fields: Any) -> bool:
        """白名单字段更新节点，返回是否匹配到该 product_id。

        支持 ProductRecord 的标量字段、``seed_fragment_ids``（list[str]）、
        ``atom_sources``（list[AtomSource]）、``open_sites``（list[OpenSite]）、
        ``assessment``（AssessmentResult|None，会同步冗余 ``score_total``）。
        未给 ``updated_at`` 时自动刷新；未知字段抛 ``ValueError``。
        """
        conn = self._c()
        updates: dict[str, Any] = {}
        for key, value in fields.items():
            if key not in _PRODUCT_UPDATABLE_COLUMNS:
                allowed = ", ".join(sorted(_PRODUCT_UPDATABLE_COLUMNS))
                raise ValueError(f"update_product 不支持字段 {key!r}；可用字段: {allowed}")
            column = _PRODUCT_UPDATABLE_COLUMNS[key]
            if key == "seed_fragment_ids":
                updates[column] = _json_dumps([str(item) for item in value])
            elif key == "atom_sources":
                updates[column] = atom_sources_to_json(value)
            elif key == "open_sites":
                updates[column] = open_sites_to_json(value)
            elif key == "assessment":
                if value is None:
                    updates[column] = ""
                    updates.setdefault("score_total", 0.0)
                else:
                    if not isinstance(value, AssessmentResult):
                        raise TypeError(
                            "update_product(assessment=...) 需要 AssessmentResult 或 None，"
                            f"实际为 {type(value).__name__}"
                        )
                    updates[column] = _json_dumps(value.to_dict())
                    updates.setdefault("score_total", float(value.total_score))
            elif key == "inchi_key":
                updates[column] = value or None
            elif key in ("kind", "status"):
                updates[column] = _enum_value(value)
            elif key == "created_at" and not value:
                continue
            else:
                updates[column] = value
        if not updates:
            return False
        updates.setdefault("updated_at", utcnow_str())
        assignments = ", ".join(f"{column} = ?" for column in updates)
        params = list(updates.values()) + [int(product_id)]
        cursor = conn.execute(
            f"UPDATE products SET {assignments} WHERE product_id = ?", params
        )
        return int(cursor.rowcount) > 0

    def delete_product(self, product_id: int, *, cascade: bool = True) -> int:
        """删除节点，返回删除的节点数（不存在返回 0）。

        * ``cascade=True``（默认）：递归删除全部后代（由深到浅，单事务）；返回总数。
        * ``cascade=False``：只删该节点；若仍有子节点，外键约束抛
          ``sqlite3.IntegrityError``（不会静默级联）。
        """
        conn = self._c()
        exists = conn.execute(
            "SELECT 1 FROM products WHERE product_id = ?", (int(product_id),)
        ).fetchone()
        if exists is None:
            return 0
        if not cascade:
            cursor = conn.execute(
                "DELETE FROM products WHERE product_id = ?", (int(product_id),)
            )
            return int(cursor.rowcount)
        levels = self._descendant_levels(int(product_id))
        total = 1 + sum(len(level) for level in levels)
        with self.transaction():
            for level in reversed(levels):
                placeholders = ", ".join("?" for _ in level)
                conn.execute(
                    f"DELETE FROM products WHERE product_id IN ({placeholders})",
                    level,
                )
            conn.execute(
                "DELETE FROM products WHERE product_id = ?", (int(product_id),)
            )
        return total

    def _descendant_levels(self, product_id: int) -> list[list[int]]:
        """BFS 收集后代，按"距离根节点层数"分组（返回 [[子...], [孙...], ...]）。"""
        conn = self._c()
        levels: list[list[int]] = []
        frontier = [int(product_id)]
        seen = {int(product_id)}
        while frontier:
            placeholders = ", ".join("?" for _ in frontier)
            rows = conn.execute(
                f"SELECT product_id FROM products WHERE parent_id IN ({placeholders}) "
                "ORDER BY product_id ASC",
                frontier,
            ).fetchall()
            next_frontier = [int(row[0]) for row in rows if int(row[0]) not in seen]
            if not next_frontier:
                break
            seen.update(next_frontier)
            levels.append(next_frontier)
            frontier = next_frontier
        return levels

    # ------------------------------------------------------------------ #
    # products：lineage
    # ------------------------------------------------------------------ #
    def get_children(
        self, product_id: int, *, kind: str | Kind | None = None
    ) -> list[ProductRecord]:
        """直接子节点（按 product_id 升序），可用 ``kind`` 过滤。"""
        clauses = ["parent_id = ?"]
        params: list[Any] = [int(product_id)]
        if kind is not None:
            clauses.append("kind = ?")
            params.append(_enum_value(kind))
        rows = self._c().execute(
            "SELECT * FROM products WHERE "
            + " AND ".join(clauses)
            + " ORDER BY product_id ASC",
            params,
        ).fetchall()
        return [product_from_row(row) for row in rows]

    def get_ancestors(self, product_id: int) -> list[ProductRecord]:
        """祖先链（root-first，不含自身）；节点不存在或为根时返回空列表。"""
        conn = self._c()
        start = conn.execute(
            "SELECT parent_id FROM products WHERE product_id = ?", (int(product_id),)
        ).fetchone()
        if start is None or start["parent_id"] is None:
            return []
        parent_id = int(start["parent_id"])
        rows = conn.execute(
            """
            WITH RECURSIVE ancestors(product_id) AS (
                SELECT parent_id FROM products
                 WHERE product_id = ? AND parent_id IS NOT NULL
                UNION
                SELECT p.parent_id
                  FROM products p
                  JOIN ancestors a ON p.product_id = a.product_id
                 WHERE p.parent_id IS NOT NULL
            )
            SELECT product_id FROM ancestors
            """,
            (int(product_id),),
        ).fetchall()
        ids = [int(row[0]) for row in rows]
        if not ids:
            return []
        placeholders = ", ".join("?" for _ in ids)
        records = {
            int(row["product_id"]): product_from_row(row)
            for row in conn.execute(
                f"SELECT * FROM products WHERE product_id IN ({placeholders})", ids
            ).fetchall()
        }
        chain: list[ProductRecord] = []
        visited: set[int] = set()
        current: int | None = parent_id
        while current is not None and current in records and current not in visited:
            visited.add(current)
            rec = records[current]
            chain.append(rec)
            current = rec.parent_id
        chain.reverse()
        return chain

    def get_descendants(self, product_id: int) -> list[ProductRecord]:
        """全部后代（按 (layer, product_id) 升序；不含自身）。"""
        conn = self._c()
        rows = conn.execute(
            """
            WITH RECURSIVE descendants(product_id) AS (
                SELECT product_id FROM products WHERE parent_id = ?
                UNION
                SELECT p.product_id
                  FROM products p
                  JOIN descendants d ON p.parent_id = d.product_id
            )
            SELECT pr.*
              FROM products pr
              JOIN descendants d ON pr.product_id = d.product_id
             ORDER BY pr.layer ASC, pr.product_id ASC
            """,
            (int(product_id),),
        ).fetchall()
        return [product_from_row(row) for row in rows]

    # ------------------------------------------------------------------ #
    # 统计
    # ------------------------------------------------------------------ #
    def stats(self) -> dict[str, Any]:
        """数据库统计信息（JSON 可序列化）。

        键：``total``（节点总数）、``by_kind``、``by_status``（固定含全部枚举值，无记录为 0）、
        ``by_layer``（int 键 -> 数量）、``max_score`` / ``avg_score``（无记录为 0.0）、
        ``n_runs``、``n_fragments``。
        """
        conn = self._c()
        by_kind: dict[str, int] = {kind.value: 0 for kind in Kind}
        for row in conn.execute(
            "SELECT kind, COUNT(*) FROM products GROUP BY kind"
        ).fetchall():
            by_kind[str(row[0])] = int(row[1])
        by_status: dict[str, int] = {status.value: 0 for status in Status}
        for row in conn.execute(
            "SELECT status, COUNT(*) FROM products GROUP BY status"
        ).fetchall():
            by_status[str(row[0])] = int(row[1])
        by_layer = {
            int(row[0]): int(row[1])
            for row in conn.execute(
                "SELECT layer, COUNT(*) FROM products GROUP BY layer ORDER BY layer ASC"
            ).fetchall()
        }
        total = int(conn.execute("SELECT COUNT(*) FROM products").fetchone()[0])
        agg = conn.execute(
            "SELECT MAX(score_total), AVG(score_total) FROM products"
        ).fetchone()
        max_score = 0.0 if agg[0] is None else float(agg[0])
        avg_score = 0.0 if agg[1] is None else float(agg[1])
        n_runs = int(conn.execute("SELECT COUNT(*) FROM runs").fetchone()[0])
        n_fragments = int(conn.execute("SELECT COUNT(*) FROM fragments").fetchone()[0])
        return {
            "total": total,
            "by_kind": by_kind,
            "by_status": by_status,
            "by_layer": by_layer,
            "max_score": max_score,
            "avg_score": avg_score,
            "n_runs": n_runs,
            "n_fragments": n_fragments,
        }
