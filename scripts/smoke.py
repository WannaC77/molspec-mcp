"""PyMOL 插件冒烟：全程无窗口，覆盖 事实层 / 表达层 / 判定层。

.venv/Scripts/python.exe scripts/smoke.py [--pdb data/1K4T.pdb]
"""
from __future__ import annotations

import json
import sys
import time
import traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

def _data(*parts):
    """data 目录解析：插件自带 data/ 优先，其次工作区根的 data/。"""
    for base in (ROOT / "data", ROOT.parents[1] / "data", ROOT.parents[3] / "data"):
        p = base.joinpath(*parts)
        if p.exists():
            return p
    return ROOT / "data" / parts[0]

sys.path.insert(0, str(ROOT / "src"))

from molspec_mcp import figures, ligprep, paths, qa, runner  # noqa: E402
from molspec_mcp.verify import diff_images  # noqa: E402

out = paths.workdir()
report = {"started": time.strftime("%Y-%m-%d %H:%M:%S"), "workdir": str(out), "steps": []}


def step(name, fn):
    t0 = time.time()
    try:
        r = fn()
        ok = True if not isinstance(r, dict) else r.get("ok", True)
        report["steps"].append({"step": name, "ok": bool(ok), "elapsed_s": round(time.time() - t0, 2),
                                "result": r})
        print(f"[{'OK  ' if ok else 'FAIL'}] {name}  {round(time.time()-t0,2)}s")
        return r
    except Exception as e:  # noqa: BLE001
        report["steps"].append({"step": name, "ok": False, "elapsed_s": round(time.time() - t0, 2),
                                "error": f"{type(e).__name__}: {e}",
                                "tb": traceback.format_exc()[-1200:]})
        print(f"[FAIL] {name}  {type(e).__name__}: {e}")
        return None


pdb = sys.argv[sys.argv.index("--pdb") + 1] if "--pdb" in sys.argv else str(_data("1K4T.pdb"))
pdb = str(Path(pdb).resolve())

# ---------------------------------------------------------------- 环境
step("pm_info", runner.version)

# ---------------------------------------------------------------- 事实层
a = step("pm_audit", lambda: runner.run_pmviz("audit", {"struct": pdb})["result"])
if a:
    over = a.get("overlapping_het") or []
    assert over, "1K4T 应报出 TTC/TTG 双构象重叠，没报说明审计失效"
    print(f"       altloc={len(a['altloc_groups'])} overlap={over[0]['min_atom_distance']}Å "
          f"breaks={len(a['chain_breaks'])}")

i1 = step("pm_interactions_lig_protein", lambda: runner.run_pmviz("interactions", {
    "struct": pdb, "sel1": "resn TTC", "sel2": "chain A and polymer", "cutoff": 4.0})["result"])
if i1:
    print(f"       counts={i1['counts']} 首位={i1['residues'][0]['label']} "
          f"{i1['residues'][0]['min_dist']}Å")

i2 = step("pm_interactions_lig_dna", lambda: runner.run_pmviz("interactions", {
    "struct": pdb, "sel1": "resn TTC", "sel2": "chain B+C+D and polymer", "cutoff": 4.5})["result"])
if i2:
    assert i2["counts"]["pi_pi"] > 0, "topotecan 嵌插应有 π–π（核酸环系必须能被识别）"

i3 = step("pm_covalent", lambda: runner.run_pmviz("interactions", {
    "struct": pdb, "sel1": "resn PTR", "sel2": "chain B+C+D", "cutoff": 2.2})["result"])
if i3:
    cov = i3.get("covalent") or []
    assert cov and abs(cov[0]["dist"] - 1.43) < 0.05, "Tyr723–DNA 共价键应被检出（1.43 Å）"
    print(f"       covalent={cov[0]['a']} — {cov[0]['b']} = {cov[0]['dist']}Å")

step("pm_site", lambda: runner.run_pmviz("site", {
    "struct": pdb, "ligand": "resn TTC", "target": "chain A and polymer", "cutoff": 4.5})["result"])
step("pm_query", lambda: runner.query(pdb, "polymer", max_residues=8))

# ---------------------------------------------------------------- 表达层
fig_cfg = {
    "struct": pdb, "out": str(out / "smoke-fig.png"), "size": [1200, 900], "dpi": 120,
    "style": "journal_soft",
    "objects": [
        {"sel": "chain A and polymer", "rep": "cartoon", "color": "protein"},
        {"sel": "chain B+C+D and polymer", "rep": "cartoon", "color": "dna", "nucleic": "ribbon"},
        {"sel": "resn TTC", "rep": "sticks", "color": "ligand", "c_color": "#E8913A", "radius": 0.25},
        {"sel": "resn TTG", "rep": "sticks", "color": "ligand_alt", "c_color": "#3E8E8A", "radius": 0.25},
    ],
    "camera": {"focus": "polymer or resn TTC", "target_cover": 0.80},
    "annotations": [
        {"text": "Top1（A 链）", "anchor": "chain A and resi 500 and name CA", "dx": 90, "dy": -90},
    ],
    "scalebar": {"anchor": "resn TTC", "length": 10, "corner": "bl"},
    "panel": {"text": "a", "size": 46},
    # 冒烟验的是"管线通不通"，不是"构图好不好"：min_cover 放松（正式图由 examples 卡 0.78+）
    "qa": {"role_colors": ["#9AA7B1", "#B9A489", "#E08A3C", "#3E8E8A"],
           "ligand_color": "#E8913A", "min_font_px": 24, "min_cover": 0.55},
}
f1 = step("pm_figure", lambda: figures.build(fig_cfg))
if f1:
    print(f"       qa.ok={f1['ok']} failed={f1['qa']['failed']} boxes={len(f1['annotated_boxes'])}")

f2 = step("pm_figure_repeat", lambda: figures.build({**fig_cfg, "out": str(out / "smoke-fig2.png")}))
if f1 and f2:
    v1 = json.loads(Path(f1["spec"]).read_text(encoding="utf-8"))["view"]
    v2 = json.loads(Path(f2["spec"]).read_text(encoding="utf-8"))["view"]
    d = diff_images(Path(out / "smoke-fig.png"), Path(out / "smoke-fig2.png"))
    report["steps"].append({"step": "view_reproducible", "ok": v1 == v2,
                            "result": {"view_equal": v1 == v2, "pixels_differing": d["pixels_differing"]}})
    print(f"[{'OK  ' if v1 == v2 else 'FAIL'}] view_reproducible  pixels_differing={d['pixels_differing']}")

step("pm_ligand_sn38", lambda: {**ligprep.build("SN-38", str(out / "ligands")), "ok": True})
step("pm_ligand_superpose", lambda: ligprep.superpose_to_crystal(
    str(out / "ligands" / "SN38.pdb"), pdb, "TTC", str(out / "ligands" / "SN38-in1K4T.pdb")))
step("pm_structure_2d", lambda: ligprep.depict_grid(
    ["CPT-11", "SN-38"], str(out / "ligands" / "smoke-2d.png")))

# ---------------------------------------------------------------- 判定层
step("pm_qa_pass", lambda: qa.check(str(out / "smoke-fig.png"), min_width=100, min_height=100,
                                    role_colors=["#9AA7B1", "#B9A489", "#E08A3C", "#3E8E8A"],
                                    ligand_color="#E8913A", min_cover=0.55,
                                    mask_source=str(out / "smoke-fig_raw.png")))
# 合成坏图回归（不依赖外部桌面旧图）
import tempfile
from PIL import Image, ImageDraw
with tempfile.TemporaryDirectory() as _td:
    _bad = Path(_td) / "synthetic-clipped.png"
    _im = Image.new("RGB", (1200, 900), (255, 255, 255))
    ImageDraw.Draw(_im).rectangle([0, 150, 1199, 800], fill=(90, 130, 170))
    _im.save(_bad)
    q = qa.check(str(_bad), min_width=100, min_height=100)
    ok = (not q["ok"]) and ("not_clipped" in q["failed"])
    report["steps"].append({"step": "pm_qa_regression_synthetic_bad", "ok": ok, "result": q})
    print(f"[{'OK  ' if ok else 'FAIL'}] pm_qa_regression_synthetic_bad  failed={q['failed']}")

report["finished"] = time.strftime("%Y-%m-%d %H:%M:%S")
passed = sum(1 for s in report["steps"] if s["ok"])
report["summary"] = {"passed": passed, "failed": len(report["steps"]) - passed, "total": len(report["steps"])}
p = out / f"molspec-smoke-{time.strftime('%Y%m%d-%H%M%S')}.json"
p.write_text(json.dumps(report, ensure_ascii=False, indent=1, default=str), encoding="utf-8")
print(json.dumps(report["summary"], ensure_ascii=False), "->", p)
