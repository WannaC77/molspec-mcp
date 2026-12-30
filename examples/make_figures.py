# -*- coding: utf-8 -*-
"""生成 1K4T 三张交付图（可复现脚本）。

用法：
  .venv/Scripts/python.exe examples/make_figures.py [输出目录]

产物（每张 = PNG + _raw.png + _markers.png + .pse + .spec.json）：
  fig1-overview.png   全景：Top1 + DNA + topotecan A/B 双构象
  fig2-site.png       位点：氢键/共价键 + 双构象标签
  fig3-ligands.png    分子对照：CPT-11 → SN-38 → topotecan（2D 结构 + 中文说明）

事实口径（全部程序化取得，脚本可复算）：
  - 1K4T 的配体是 topotecan（TTC=A 闭环内酯 occ 0.64 / TTG=B 开环羧酸 occ 0.37），不是 SN-38；
  - PTR723 O3P–DT10 C3' = 1.43 Å 共价（Tyr723 磷酸酪氨酸中间体）；
  - TTC–Asp533 OD2 2.93 Å、Lys532 NZ 3.33 Å、Arg364 NH2 3.48 Å；
  - TTC 与 DA113/DC112/DT10 环心距 3.7–4.3 Å、夹角 4–17°（嵌插），π–π 由程序判定。
"""
from __future__ import annotations

import json
import sys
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

from molspec_mcp import annotate, figures, ligprep  # noqa: E402

PDB = str(_data("1K4T.pdb"))
OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "_figs"
OUT.mkdir(parents=True, exist_ok=True)

ROLE_COLORS = ["#9AA7B1", "#B9A489", "#E08A3C", "#3E8E8A"]

# ---------------------------------------------------------------- 图 1 全景
fig1 = {
    "struct": PDB, "out": str(OUT / "fig1-overview.png"),
    "size": [2400, 1700], "dpi": 300, "style": "journal_soft",
    "pse": str(OUT / "fig1-overview.pse"),
    "objects": [
        {"sel": "chain A and polymer", "rep": "cartoon", "color": "protein"},
        {"sel": "chain B+C+D and polymer", "rep": "cartoon", "color": "dna", "nucleic": "ribbon"},
        {"sel": "resn TTC", "rep": "sticks", "color": "ligand", "c_color": "#E8913A", "radius": 0.3},
        {"sel": "resn TTG", "rep": "sticks", "color": "ligand_alt", "c_color": "#3E8E8A", "radius": 0.3},
    ],
    "camera": {"focus": "polymer or resn TTC", "target_cover": 0.86},
    "annotations": [
        {"text": "Top1（A 链）", "anchor": "chain A and resi 500 and name CA", "dx": 120, "dy": -120},
        {"text": "DNA（B/C/D 链）", "anchor": "chain B and resi 10 and name C3'", "dx": -260, "dy": -140},
        {"text": "topotecan 双构象（橙 A / 青 B）", "anchor": "resn TTC and name C6", "dx": 160, "dy": 200},
    ],
    "scalebar": {"anchor": "resn TTC", "length": 20, "corner": "bl"},
    "panel": {"text": "a", "size": 60},
    # 1K4T 的长 DNA 臂决定：不切边前提下最多撑到 ~0.68，硬要 0.78 必切边
    "qa": {"role_colors": ROLE_COLORS, "ligand_color": "#E8913A", "min_font_px": 30,
           "min_cover": 0.64},
}

# ---------------------------------------------------------------- 图 2 位点
fig2 = {
    "struct": PDB, "out": str(OUT / "fig2-site.png"),
    "size": [2400, 1800], "dpi": 300, "style": "journal_soft",
    "pse": str(OUT / "fig2-site.pse"),
    "objects": [
        {"sel": "byres (chain A within 15.0 of (resn TTC or resn TTG))",
         "rep": "cartoon", "color": "protein", "transparency": 0.55},
        {"sel": "byres ((chain B+C+D and polymer) within 10.0 of (resn TTC or resn TTG))",
         "rep": "cartoon", "color": "dna", "nucleic": "ribbon", "transparency": 0.25},
        {"sel": "byres (chain A within 6.0 of (resn TTC or resn TTG)) and not (name N+C+O+CA)",
         "rep": "sticks", "color": "protein_dark", "radius": 0.14,
         "extra": [["cartoon_transparency", 0.2]]},
        {"sel": "resn TTC", "rep": "sticks", "color": "ligand", "c_color": "#E8913A", "radius": 0.26},
        # B 构象与 A 只差 0.11 Å，画细一档才看得出偏移
        {"sel": "resn TTG", "rep": "sticks", "color": "ligand_alt", "c_color": "#3E8E8A", "radius": 0.11},
    ],
    "distances": [
        {"name": "hb_533", "a": "chain A and resi 533 and name OD2", "b": "resn TTC and name O24",
         "color": "hbond"},
        {"name": "hb_532", "a": "chain A and resi 532 and name NZ", "b": "resn TTC and name O23",
         "color": "hbond"},
        {"name": "hb_364", "a": "chain A and resi 364 and name NH2", "b": "resn TTC and name O24",
         "color": "hbond"},
        {"name": "cov_143", "a": "resn PTR and name O3P", "b": "chain B and resi 10 and name C3'",
         "color": "covalent"},
    ],
    "camera": {"focus": "byres ((chain A and polymer) within 11.0 of resn TTC) or resn TTC or resn TTG or resn PTR",
               "target_cover": 0.82},
    "annotations": [
        {"text": "Asp533  2.93 Å", "anchor": "chain A and resi 533 and name OD2", "dx": -420, "dy": 160},
        {"text": "Lys532  3.33 Å", "anchor": "chain A and resi 532 and name NZ", "dx": -420, "dy": 260},
        {"text": "Arg364  3.48 Å", "anchor": "chain A and resi 364 and name NH2", "dx": 340, "dy": 300},
        {"text": "Tyr723–DNA 共价 1.43 Å", "anchor": "resn PTR and name O3P", "dx": -360, "dy": -40},
        {"text": "A 内酯型 occ 0.64", "anchor": "resn TTC and name C6", "dx": 420, "dy": -140},
        {"text": "B 羧酸型 occ 0.37", "anchor": "resn TTG and name C6", "dx": 420, "dy": -30},
    ],
    "scalebar": {"anchor": "resn TTC", "length": 5, "corner": "bl"},
    "panel": {"text": "b", "size": 60},
    "qa": {"role_colors": ROLE_COLORS, "ligand_color": "#E8913A", "min_font_px": 30,
           "max_box_subject_overlap": 0.10},
}


def build_ligand_panel() -> dict:
    """图 3：三个分子的 2D 结构（RDKit）+ 中文说明层。"""
    ligdir = OUT / "ligands"
    ligdir.mkdir(parents=True, exist_ok=True)
    facts = {}
    for k in ("CPT-11", "SN-38", "topotecan"):
        facts[k] = ligprep.build(k, ligdir)
        f = ligdir / f"{k.replace('-', '')}.pdb"
        sup = ligprep.superpose_to_crystal(str(f), PDB, "TTC", str(ligdir / f"{k.replace('-', '')}-in1K4T.pdb"))
        facts[k]["superpose"] = {x: sup.get(x) for x in ("ok", "mcs_atoms", "rmsd_core", "error")}
    im_path = str(OUT / "fig3-ligands.png")
    grid = ligprep.depict_grid(
        ["CPT-11", "SN-38", "topotecan"], im_path, cell=(1100, 620),
        legends=["Irinotecan (CPT-11)  prodrug", "SN-38  active metabolite",
                 "Topotecan  1K4T crystal ligand"],
        caption="CPT-11 需经羧酸酯酶水解为 SN-38 才具活性；1K4T 晶体中是同族类似物 topotecan，"
                "用于示意 SN-38 与 Top1–DNA 的作用模式（非 SN-38 本体）")
    annotate.annotate(im_path, im_path, [], anchors=[], panel={"text": "c", "size": 60})
    return {"ok": True, "path": im_path, "facts": {
        k: {"formula": v["formula"], "mw": v["mw"], "inchikey_ok": v["provenance"]["inchikey_match"],
            "superpose": v["superpose"]} for k, v in facts.items()}}


def main() -> None:
    report = {}
    for name, cfg in (("fig1", fig1), ("fig2", fig2)):
        r = figures.build(cfg)
        report[name] = {"ok": r.get("ok"), "path": r.get("path"),
                        "qa_failed": (r.get("qa") or {}).get("failed"),
                        "cover": (r.get("qa") or {}).get("cover"),
                        "servo": r.get("servo"), "elapsed_s": r.get("elapsed_s")}
        print(f"[{name}] ok={r.get('ok')} cover={(r.get('qa') or {}).get('cover')} "
              f"failed={(r.get('qa') or {}).get('failed')} {r.get('elapsed_s')}s")
    report["fig3"] = build_ligand_panel()
    print("[fig3]", report["fig3"]["path"])
    (OUT / "figures-report.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=1, default=str), encoding="utf-8")


if __name__ == "__main__":
    main()
