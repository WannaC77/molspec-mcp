"""MCP 服务端（PyMOL 插件 v0.4）。

工具全名 `pm_*`。任何时候都不调用 Blender；几何/渲染请用 `blender` 插件。
跨插件协同仅通过 `scene_manifest.json` + 标准结构文件（`.pdb` / `.sdf` / `.obj`）。
默认零窗口：全部走 `pymol -cq`，不起 GUI、不开 RPC。
"""
from __future__ import annotations

import json
from pathlib import Path

from mcp.server.mcpserver import MCPServer

from . import annotate, chem_typing, docking, figures, ligprep, manifest, medchem, paths, presets, qa, runner
from .pmviz import ROLES, STYLES
from .verify import check_image, diff_images

MAX_CHARS = 24000

server = MCPServer(
    name="molspec",
    title="PyMOL Structure, MedChem & Figures",
    version="0.4.0",
    instructions=(
        "只做 PyMOL 侧的事：结构审计、精确相互作用、位点、配体拟合/药化、出图、判定、导出 scene_manifest.json。"
        "渲染跨尺度几何/封面图请用 blender 插件。"
        "默认零窗口（pymol -cq），不会弹 GUI。"
        "距离/接触/氢键/盐桥/π–π 只来自 pm_interactions / pm_site，禁止目测。"
        "配体构象/叠合/碰撞检查只用 pm_ligand / pm_ligand_fit，禁止手写 pml 猜。"
        "出图后必看 pm_qa：ok=false 就是不合格。"
        "中文标注只能走 pm_figure 的 annotations（PIL 层）。"
    ),
)


def _shrink(payload: dict) -> dict:
    s = json.dumps(payload, ensure_ascii=False, default=str)
    if len(s) <= MAX_CHARS:
        return payload
    payload = dict(payload)
    payload["truncated"] = True
    payload["hint"] = "结果超预算；缩小 selection / 降低 limit / 减少 max_residues"
    for k in ("residues", "pairs", "interaction_pairs", "checks", "annotated_boxes", "ligands", "results"):
        v = payload.get(k)
        if isinstance(v, list) and len(v) > 1:
            while len(json.dumps(payload, ensure_ascii=False, default=str)) > MAX_CHARS and len(v) > 1:
                payload[k] = v = v[:-1]
    return payload


# ------------------------------------------------------------------ 环境

@server.tool(description="PyMOL 环境：可执行文件、版本、首帧耗时。不发任何窗口")
def pm_info() -> dict:
    return _shrink(runner.version())


@server.tool(description="默认产物目录、可执行文件、临时目录")
def pm_env() -> dict:
    return {"workdir": str(paths.workdir()), "pymol": paths.pymol_exe(), "tmp": str(paths.tmpdir())}


@server.tool(description="出图风格与语义色板清单")
def pm_presets() -> dict:
    return {"styles": sorted(STYLES), "roles": ROLES, "legacy_presets": presets.list_all()}


# ------------------------------------------------------------------ 事实层

@server.tool(description="结构审计：原始水/氢计数、altloc、occupancy、重叠配体、缺失主链、断链（兼容插入码）、非标准残基")
def pm_audit(struct: str, drop_water: bool = True, drop_additives: bool = False) -> dict:
    return _shrink(runner.run_pmviz("audit", {
        "struct": struct, "drop_water": drop_water, "drop_additives": drop_additives})["result"])


@server.tool(description="精确相互作用分类：极性接触/氢键(有氢判角) / 严格盐桥 / π–π(Jacobi法向) / π–阳离子 / 非极性疏水 / 共价。"
                         "传入 ligand_sdf/ligand_smiles 可启用 RDKit 精确芳环与离子化分型；默认按残基粒度保留主 altloc")
def pm_interactions(struct: str, sel1: str, sel2: str, cutoff: float = 4.0,
                    pi_cutoff: float = 4.5, max_residues: int = 60,
                    drop_water: bool = False, altloc: str = "per_residue_primary",
                    ligand_sdf: str | None = None, ligand_smiles: str | None = None,
                    ligand_resn: str | None = None) -> dict:
    lig_typing = None
    if ligand_sdf or ligand_smiles:
        lig_typing = chem_typing.type_ligand(
            sdf_path=ligand_sdf, smiles=ligand_smiles, pdb_path=struct, resn=ligand_resn)
    return _shrink(runner.run_pmviz("interactions", {
        "struct": struct, "sel1": sel1, "sel2": sel2, "cutoff": cutoff,
        "pi_cutoff": pi_cutoff, "max_residues": max_residues, "drop_water": drop_water,
        "altloc": altloc, "ligand_typing": lig_typing})["result"])


@server.tool(description="位点邻域：配体周边残基表（残基/最小距离/作用类型）+ 共价键告警")
def pm_site(struct: str, ligand: str, target: str = "polymer", cutoff: float = 4.5,
            altloc: str = "per_residue_primary", ligand_sdf: str | None = None,
            ligand_smiles: str | None = None, ligand_resn: str | None = None) -> dict:
    lig_typing = None
    if ligand_sdf or ligand_smiles:
        lig_typing = chem_typing.type_ligand(
            sdf_path=ligand_sdf, smiles=ligand_smiles, pdb_path=struct, resn=ligand_resn)
    return _shrink(runner.run_pmviz("site", {
        "struct": struct, "ligand": ligand, "target": target, "cutoff": cutoff,
        "altloc": altloc, "ligand_typing": lig_typing})["result"])


@server.tool(description="结构化查询：原子/残基/链/元素/质心/包围盒（轻量体检）")
def pm_query(struct: str, selection: str = "polymer", max_residues: int = 200) -> dict:
    return _shrink(runner.query(struct, selection=selection, max_residues=max_residues))


# ------------------------------------------------------------------ 表达与配体层

@server.tool(description="声明式出图：objects / camera / annotations(PIL 中文避让) / scalebar / transparent。"
                         "一次返回 图 + QA + spec + .pse")
def pm_figure(spec: dict) -> dict:
    return _shrink(figures.build(spec))


@server.tool(description="通用配体准备：支持任意 smiles / 本地 sdf_path / 别名(KNOWN 或 PubChem)，"
                         "同时输出 .sdf + .pdb + .json 溯源清单；传 crystal_pdb 可做单构象 MCS 叠合")
def pm_ligand(outdir: str, name: str | None = None, smiles: str | None = None,
              sdf_path: str | None = None, offline: bool = False,
              crystal_pdb: str | None = None, crystal_resn: str = "TTC") -> dict:
    info = ligprep.build(key=name, outdir=outdir, smiles=smiles, sdf_path=sdf_path, offline=offline)
    res = {"ligand": info}
    if crystal_pdb:
        stem = Path(info["pdb"]).stem
        out = str(Path(outdir) / f"{stem}-in_{crystal_resn}.pdb")
        res["superpose"] = ligprep.superpose_to_crystal(info["pdb"], crystal_pdb, crystal_resn, out)
    return _shrink(res)


@server.tool(description="多构象口袋拟合：ETKDGv3 生成多构象 + 对称 MCS 匹配遍历 + 受体碰撞与张力能联合打分，导出最优 SDF/PDB 与位阻明细")
def pm_ligand_fit(crystal_pdb: str, crystal_resn: str, outdir: str,
                  name: str | None = None, smiles: str | None = None,
                  sdf_path: str | None = None, n_confs: int = 30,
                  seed: int = 0xC0FFEE, offline: bool = False) -> dict:
    return _shrink(ligprep.fit_to_pocket(
        crystal_pdb=crystal_pdb, crystal_resn=crystal_resn, outdir=outdir,
        name=name, smiles=smiles, sdf_path=sdf_path, n_confs=n_confs,
        seed=seed, offline=offline))


@server.tool(description="批量成药性体检（100% RDKit 离线）：MW/cLogP/TPSA/HBD/HBA/Fsp3/Lipinski/Veber/QED/SA Score/PAINS/Brenk，可选导出 CSV/MD")
def pm_drug_profile(molecules: list[dict | str], export_csv: str | None = None,
                    export_md: str | None = None, offline: bool = True) -> dict:
    return _shrink(medchem.drug_profile(
        molecules, export_csv=export_csv, export_md=export_md, offline=offline))


@server.tool(description="构效关系 SAR 2D 对照图：MCS 共同母核对齐朝向 + 差异取代基彩色高亮 + MW/cLogP/QED/SA 角标")
def pm_sar_grid(molecules: list[dict | str], out: str, cols: int | None = None,
                caption: str | None = None, offline: bool = True) -> dict:
    return _shrink(medchem.sar_grid(molecules, out, cols=cols, caption=caption, offline=offline))


@server.tool(description="AutoDock Vina 1.2.7 靶向分子对接（Meeko + OpenBabel，保留 DNA 与非标准残基如 PTR）。"
                         "输出 poses.sdf / top1.sdf / dock_report.json，可选 auto_manifest 衔接 Blender")
def pm_dock(receptor_pdb: str, outdir: str, ligand_name: str | None = None,
            ligand_smiles: str | None = None, ligand_sdf: str | None = None,
            ref_ligand: str | None = None, box_center: list[float] | None = None,
            box_size: list[float] | None = None, remove_resn: list[str] | None = None,
            padding: float = 6.0, exhaustiveness: int = 8, n_poses: int = 9,
            seed: int = 42, auto_manifest: bool = False, offline: bool = False) -> dict:
    return _shrink(docking.dock(
        receptor_pdb=receptor_pdb, outdir=outdir, ligand_name=ligand_name,
        ligand_smiles=ligand_smiles, ligand_sdf=ligand_sdf, ref_ligand=ref_ligand,
        box_center=box_center, box_size=box_size, remove_resn=remove_resn,
        padding=padding, exhaustiveness=exhaustiveness, n_poses=n_poses,
        seed=seed, auto_manifest=auto_manifest, offline=offline,
    ))


@server.tool(description="2D 结构式网格（RDKit 绘制）：支持 KNOWN 别名或任意 smiles_list")
def pm_structure_2d(names: list[str], out: str, legends: list[str] | None = None,
                    cols: int = 1, caption: str | None = None,
                    smiles_list: list[str] | None = None) -> dict:
    return _shrink(ligprep.depict_grid(
        names, out, legends=legends, cols=cols, caption=caption, smiles_list=smiles_list))


@server.tool(description="多面板拼版 + 整版中文图注；layout 支持 1xN / Nx1 / grid")
def pm_compose(panels: list[str], out: str, labels: list[str] | None = None,
               caption: str | None = None, layout: str = "1xN", cols: int | None = None) -> dict:
    return _shrink(annotate.compose(panels, out, labels=labels, caption=caption, layout=layout, cols=cols))


# ------------------------------------------------------------------ 跨插件导出层

@server.tool(description="导出 PyMOL 原生 SES 分子表面 .obj（世界坐标系 Å），并返回顶点包围盒校验")
def pm_export_surface(struct: str, selection: str, out_obj: str,
                      quality: int = 2, solvent_radius: float = 1.4,
                      drop_water: bool = True) -> dict:
    return _shrink(runner.run_pmviz("export_surface", {
        "struct": struct, "selection": selection, "out_obj": out_obj,
        "quality": quality, "solvent_radius": solvent_radius, "drop_water": drop_water})["result"])


@server.tool(description="导出跨插件协同清单 scene_manifest.json（v1.0）：含清洗受体 PDB、位点残基、相互作用坐标对、可选 SES .obj 与色板")
def pm_export_manifest(struct: str, ligand_sel: str, outdir: str, title: str = "",
                       ligand_name: str | None = None, ligand_sdf: str | None = None,
                       ligand_smiles: str | None = None, target_sel: str = "polymer",
                       remove_resn: list[str] | None = None, pocket_cutoff: float = 4.5,
                       export_surface: bool = True, surface_cutoff: float = 6.0,
                       surface_quality: int = 2, carbon_color: str = "#E8913A",
                       altloc: str = "per_residue_primary") -> dict:
    return _shrink(manifest.export_manifest(
        struct=struct, ligand_sel=ligand_sel, outdir=outdir, title=title,
        ligand_name=ligand_name, ligand_sdf=ligand_sdf, ligand_smiles=ligand_smiles,
        target_sel=target_sel, remove_resn=remove_resn, pocket_cutoff=pocket_cutoff,
        export_surface=export_surface, surface_cutoff=surface_cutoff,
        surface_quality=surface_quality, carbon_color=carbon_color, altloc=altloc))


# ------------------------------------------------------------------ 判定层

@server.tool(description="出图硬断言：构图覆盖/居中/裁切 + 标注遮挡/字号/对比度 + 配色可辨（含色盲模拟）+ 配体可见")
def pm_qa(path: str, labels_json: str | None = None, mask_source: str | None = None,
          role_colors: list[str] | None = None, ligand_color: str | None = None,
          min_cover: float = 0.78, min_font_px: int = 18) -> dict:
    boxes = json.loads(labels_json) if labels_json else None
    return _shrink(qa.check(path, boxes=boxes, mask_source=mask_source,
                            role_colors=role_colors, ligand_color=ligand_color,
                            min_cover=min_cover, min_font_px=min_font_px))


@server.tool(description="传统弱判据自检（尺寸/主体/贴边/纯色/md5），保留兼容；正式验收请用 pm_qa")
def pm_check(path: str, min_width: int = 1600, min_height: int = 1000) -> dict:
    return check_image(path, min_width=min_width, min_height=min_height)


@server.tool(description="两图逐像素差异；pixels_differing==0 即可复现（md5 不同不算失败）")
def pm_diff(path_a: str, path_b: str) -> dict:
    return diff_images(path_a, path_b)


@server.tool(description="直接跑一个完整 PyMOL .py（不注入 header）。仅用于复杂定制流程")
def pm_script(script_path: str, timeout: int = 300) -> dict:
    return _shrink(runner.raw(script_path, timeout=timeout))


def main() -> None:
    server.run(transport="stdio")


if __name__ == "__main__":
    main()
