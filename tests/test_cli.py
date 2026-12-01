"""cli.py 单元测试：通过 cli.main(argv) 直接驱动全部主要子命令。"""

from __future__ import annotations

import json

import pytest

from molassembly import cli
from molassembly.examples import write_examples
from molassembly.fragments import FragmentLibrary


@pytest.fixture()
def workdir(tmp_path):
    return tmp_path / "cli"


def test_init_db(workdir):
    db = workdir / "t.db"
    rc = cli.main(["init-db", "--db", str(db)])
    assert rc == 0
    assert db.exists()


def test_fragments_build_list_show_delete(workdir):
    db = workdir / "f.db"
    assert cli.main(["fragments", "build", "--db", str(db), "--name", "吡啶", "--smiles", "c1ccncc1"]) == 0
    assert cli.main(["fragments", "build", "--db", str(db), "--name", "噻吩", "--smiles", "c1ccsc1"]) == 0
    assert cli.main(["fragments", "list", "--db", str(db), "--json"]) == 0

    from molassembly.db import Database

    with Database(db) as d:
        frags = d.list_fragments()
    assert len(frags) == 2
    fid = next(f.fragment_id for f in frags if f.name == "吡啶")
    assert cli.main(["fragments", "show", "--db", str(db), "--id", fid, "--json"]) == 0
    assert cli.main(["fragments", "show", "--db", str(db), "--id", "nope"]) == 1
    assert cli.main(["fragments", "delete", "--db", str(db), "--id", fid]) == 0
    with Database(db, create=False) as d:
        assert len(d.list_fragments()) == 1


def test_fragments_import_and_assemble_trace_export(workdir, capsys):
    paths = write_examples(workdir / "ex")
    db = workdir / "all.db"
    assert cli.main(["fragments", "import", "--db", str(db), "--json", str(paths["fragments_json"])]) == 0
    lib = FragmentLibrary.from_json(paths["fragments_json"])
    ids = [f.fragment_id for f in lib if f.name in ("苯", "吡啶", "噻吩")]
    config = workdir / "cfg.json"
    config.write_text(
        json.dumps({
            "core": {"core_id": "bz", "units": [ids[0]]},
            "layers": 1,
            "fragment_ids": ids,
            "n_workers": 1,
            "chunk_size": 16,
        }),
        encoding="utf-8",
    )
    assert cli.main(["assembly", "run", "--db", str(db), "--config", str(config), "--quiet"]) == 0

    # products list --json 应输出可解析 JSON
    capsys.readouterr()
    assert cli.main(["products", "list", "--db", str(db), "--json", "--limit", "50"]) == 0
    out = capsys.readouterr().out
    products = json.loads(out[out.index("["):])
    assert len(products) > 0
    pid = products[0]["product_id"]

    assert cli.main(["products", "show", "--db", str(db), "--id", str(pid), "--json"]) == 0
    assert cli.main(["trace", "--db", str(db), "--id", str(pid), "--verify"]) == 0
    assert cli.main(["trace", "--db", str(db), "--id", str(pid), "--atom", "0"]) == 0
    assert cli.main(["trace", "--db", str(db), "--id", str(pid), "--tree"]) == 0
    trace_sdf = workdir / "traced.sdf"
    assert cli.main(["trace", "--db", str(db), "--id", str(pid), "--sdf", str(trace_sdf)]) == 0
    assert trace_sdf.exists() and trace_sdf.stat().st_size > 500
    assert cli.main(["stats", "--db", str(db), "--json"]) == 0
    assert cli.main(["runs", "list", "--db", str(db), "--json"]) == 0

    for fmt, suffix in (("sdf", "sdf"), ("csv", "csv"), ("jsonl", "jsonl")):
        out_path = workdir / f"export.{suffix}"
        assert cli.main(["export", "--db", str(db), "--format", fmt, "--out", str(out_path)]) == 0
        assert out_path.exists() and out_path.stat().st_size > 0


def test_assembly_run_cli_defaults(workdir):
    """无 --config/--layers 时默认 layers=2；单片段库应能快速跑通。"""
    paths = write_examples(workdir / "ex2")
    lib = FragmentLibrary.from_json(paths["fragments_json"])
    fid = next(f.fragment_id for f in lib if f.name == "苯")
    db = workdir / "default.db"
    rc = cli.main([
        "assembly", "run", "--db", str(db), "--fragments", str(paths["fragments_json"]),
        "--core-units", fid, "--fragment-ids", fid, "--workers", "1", "--quiet",
    ])
    assert rc == 0


def test_assess_and_dedupe_commands(workdir):
    paths = write_examples(workdir / "ex3")
    db = workdir / "a.db"
    assert cli.main(["fragments", "import", "--db", str(db), "--json", str(paths["fragments_json"])]) == 0
    assert cli.main(["assess", "--smiles", "c1ccc(-c2ccncc2)cc1", "--json"]) == 0
    # 未入库分子 → 返回 1
    assert cli.main(["dedupe", "--db", str(db), "--smiles", "CCO", "--json"]) == 1


def test_demo_command(workdir):
    out = workdir / "demo"
    rc = cli.main([
        "demo", "--workdir", str(out), "--layers", "1", "--workers", "1",
        "--max-products", "6", "--force", "--quiet",
    ])
    assert rc == 0
    for name in ("molassembly.db", "fragments.json", "assembly.json", "products.sdf", "products.csv"):
        assert (out / name).exists(), name


def test_products_update_delete(workdir):
    paths = write_examples(workdir / "ex4")
    db = workdir / "u.db"
    config = workdir / "cfg.json"
    lib = FragmentLibrary.from_json(paths["fragments_json"])
    fid = next(f.fragment_id for f in lib if f.name == "苯")
    config.write_text(json.dumps({
        "core": {"core_id": "bz", "units": [fid]},
        "layers": 0,
        "fragment_ids": [fid],
        "n_workers": 1,
    }), encoding="utf-8")
    assert cli.main(["assembly", "run", "--db", str(db), "--fragments", str(paths["fragments_json"]),
                     "--config", str(config), "--quiet"]) == 0
    from molassembly.db import Database

    with Database(db) as d:
        products = d.list_products(kind="product")
    pid = products[0].product_id
    assert cli.main(["products", "update", "--db", str(db), "--id", str(pid), "--status", "warn"]) == 0
    with Database(db) as d:
        assert d.get_product(pid).status == "warn"
    assert cli.main(["products", "delete", "--db", str(db), "--id", str(pid)]) == 0
    with Database(db) as d:
        assert d.get_product(pid) is None


def test_dedupe_from_exported_sdf(workdir):
    """导出的 SDF（带 atom map + provenance 属性）可被 dedupe 正确识别。"""
    out = workdir / "demo2"
    assert cli.main([
        "demo", "--workdir", str(out), "--layers", "1", "--workers", "1",
        "--max-products", "4", "--force", "--quiet",
    ]) == 0
    db = out / "molassembly.db"
    from molassembly.db import Database

    with Database(db) as d:
        d.list_products(kind="product", limit=1)
    assert cli.main(["dedupe", "--db", str(db), "--mol", str(out / "products.sdf"), "--json"]) == 0


def test_package_main_entry_available():
    """`python -m molassembly` 入口可用（__main__.py 暴露 cli.main）。"""
    import molassembly.__main__ as entry

    assert callable(entry.main)
    assert entry.main is cli.main
