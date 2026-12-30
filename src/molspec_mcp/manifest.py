# -*- coding: utf-8 -*-
"""跨插件协同清单生成器：`scene_manifest.json` (v1.0)。

只输出标准 JSON + 标准化学格式文件（`.pdb` / `.sdf` / `.obj`），
保持 `molspec-mcp` 与 `nanostage-mcp` 零代码耦合。
"""
from __future__ import annotations

import json
import time
from pathlib import Path

from . import chem_typing, runner
from .pmviz import ROLES

_KIND_COLOR = {
    "polar": ROLES["hbond"],
    "hbond": ROLES["hbond"],
    "salt_bridge": ROLES["salt"],
    "pi_pi": ROLES["pipi"],
    "pi_cation": ROLES["pipi"],
    "covalent": ROLES["covalent"],
    "hydrophobic": "#8A96A0",
}


def export_manifest(
    struct: str,
    ligand_sel: str,
    outdir: str | Path,
    title: str = "",
    ligand_name: str | None = None,
    ligand_sdf: str | None = None,
    ligand_smiles: str | None = None,
    target_sel: str = "polymer",
    remove_resn: list[str] | str | None = None,
    pocket_cutoff: float = 4.5,
    export_surface: bool = True,
    surface_cutoff: float = 6.0,
    surface_quality: int = 2,
    carbon_color: str = "#E8913A",
    altloc: str = "per_residue_primary",
) -> dict:
    """导出可供 `nanostage-mcp` `bl_from_manifest` 直接消费的 `scene_manifest.json`。"""
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)

    # 1) RDKit 精确化学分型（若提供了 SDF/SMILES）
    lig_typing = None
    if ligand_sdf or ligand_smiles:
        lig_typing = chem_typing.type_ligand(sdf_path=ligand_sdf, smiles=ligand_smiles)

    # 2) 计算精确位点与相互作用坐标对
    site_res = runner.run_pmviz("site", {
        "struct": struct,
        "ligand": ligand_sel,
        "target": target_sel,
        "cutoff": pocket_cutoff,
        "altloc": altloc,
        "ligand_typing": lig_typing,
    })
    site = site_res["result"]
    if not site.get("ok"):
        return {"ok": False, "stage": "site", "error": site.get("error")}

    # 3) 导出清洗后的受体 PDB（保留蛋白 + 核酸，移除指定配体/水）
    rm_list = remove_resn or []
    if isinstance(rm_list, str):
        rm_list = [x.strip() for x in rm_list.split(",") if x.strip()]
    clean_pdb = out / "cleaned_receptor.pdb"
    rec_res = runner.run_pmviz("save_clean_receptor", {
        "struct": struct,
        "out_pdb": str(clean_pdb),
        "keep_sel": target_sel,
        "remove_resn": rm_list,
        "drop_water": True,
    })
    rec = rec_res["result"]
    if not rec.get("ok"):
        return {"ok": False, "stage": "clean_receptor", "error": rec.get("error")}

    # 4) 可选：导出 PyMOL 真 SES 口袋表面 .obj
    surface_info = None
    if export_surface:
        surf_obj = out / "pocket_ses.obj"
        pocket_sel = f"byres (({target_sel}) within {float(surface_cutoff):.1f} of ({ligand_sel}))"
        sr = runner.run_pmviz("export_surface", {
            "struct": struct,
            "selection": pocket_sel,
            "out_obj": str(surf_obj),
            "quality": surface_quality,
            "drop_water": True,
        })
        sres = sr["result"]
        if sres.get("ok"):
            surface_info = {
                "path": str(surf_obj),
                "coord_space": "world_angstrom",
                "axis_import": {"forward_axis": "Y", "up_axis": "Z", "global_scale": 0.1},
                "bbox_atoms_angstrom": sres.get("bbox_atoms_angstrom"),
                "bbox_obj_angstrom": sres.get("bbox_obj_angstrom"),
                "centroid_diff_angstrom": sres.get("centroid_diff_angstrom"),
                "n_verts": sres.get("n_verts"),
            }

    # 5) 整理相互作用坐标对（只保留可视化高价值类别）
    inter_lines = []
    for p in site.get("interaction_pairs") or []:
        kind = p.get("kind", "polar")
        if kind == "hydrophobic":
            continue
        inter_lines.append({
            **p,
            "color": _KIND_COLOR.get(kind, ROLES["hbond"]),
        })

    manifest = {
        "schema_version": "1.0",
        "created_at": time.strftime("%Y-%m-%d %H:%M:%S"),
        "units": "angstrom",
        "title": title or f"{Path(struct).stem} complex",
        "receptor": {
            "pdb_path": str(clean_pdb),
            "source_struct": str(struct),
            "altloc_policy": altloc,
            "chains": rec.get("chains", {"protein": [], "nucleic": []}),
            "n_atoms": rec.get("n_atoms", 0),
        },
        "ligand": {
            "name": ligand_name or ligand_sel,
            "selection": ligand_sel,
            "sdf_path": str(ligand_sdf) if ligand_sdf else None,
            "carbon_color": carbon_color,
        },
        "pocket": {
            "cutoff_angstrom": float(pocket_cutoff),
            "residues": [
                {
                    "chain": r["chain"],
                    "resi": r["resi"],
                    "resn": r["resn"],
                    "min_dist": r["min_dist"],
                    "types": r["types"],
                }
                for r in site.get("residues") or []
            ],
            "surface_obj": surface_info,
        },
        "interactions": inter_lines,
        "counts": site.get("counts", {}),
        "ring_typing_mode": site.get("ring_typing_mode"),
        "caveat": site.get("caveat"),
        "palette": {
            "protein": ROLES["protein"],
            "dna": ROLES["dna"],
            "ligand_c": carbon_color,
            "hbond": ROLES["hbond"],
            "salt": ROLES["salt"],
            "pipi": ROLES["pipi"],
            "covalent": ROLES["covalent"],
        },
    }
    mf_path = out / "scene_manifest.json"
    mf_path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
    return {"ok": True, "path": str(mf_path), "manifest": manifest}
