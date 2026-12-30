# -*- coding: utf-8 -*-
"""轻量分子对接引擎（AutoDock Vina v1.2.7 + Meeko 0.9.0 + OpenBabel 受体制备）。

工程铁律：
1. `vina.exe` 是 C++ 程序，若路径含中文/空格易失败 → 在纯 ASCII 临时目录运行，
   输入输出全部经由 Python 文本读回用户指定 `outdir`。
2. 默认保留蛋白与核酸（绝不误删 Top1–DNA 中的 DNA 链），并保留非标准残基（如 `PTR723`）。
3. 按残基粒度过滤 `altloc`，避免多构象重复原子影响网格势能。
"""
from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import tempfile
import time
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import rdFMCS

from . import ligprep, manifest

RDLogger.DisableLog("rdApp.*")

_VINA_RESULT_RE = re.compile(r"REMARK VINA RESULT:\s+(-?\d+(?:\.\d+)?)\s+(-?\d+(?:\.\d+)?)\s+(-?\d+(?:\.\d+)?)")
_WATER = {"HOH", "WAT", "DOD", "H2O"}
_AA20 = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
         "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"}
_NUCLEIC = {"A", "C", "G", "T", "U", "DA", "DC", "DG", "DT", "DU", "RA", "RC", "RG", "RU"}


def vina_exe() -> str | None:
    v = os.environ.get("VINA_EXE")
    if v and Path(v).exists():
        return v
    # 仓根 vendor/vina/vina.exe
    repo_root = Path(__file__).resolve().parents[4]
    cand = repo_root / "vendor" / "vina" / "vina.exe"
    if cand.exists():
        return str(cand)
    return shutil.which("vina") or shutil.which("vina.exe")


def _clean_receptor_lines(pdb_path: str, remove_resn: set[str]) -> tuple[str, dict]:
    """保留蛋白/核酸与非移除残基（含 PTR 等），按残基粒度保留主 altloc。"""
    lines = Path(pdb_path).read_text(encoding="utf-8", errors="replace").splitlines()
    raw_atoms: list[tuple[tuple, str, float, str]] = []
    model_done = False
    in_model = False
    for ln in lines:
        rec = ln[:6]
        if rec == "MODEL ":
            if model_done:
                break
            in_model = True
            continue
        if rec == "ENDMDL":
            if in_model:
                model_done = True
                break
            continue
        if rec not in ("ATOM  ", "HETATM") or len(ln) < 54:
            continue
        resn = ln[17:20].strip()
        if resn in _WATER or resn in remove_resn:
            continue
        ch = ln[21:22]
        resi = ln[22:26].strip()
        icode = ln[26:27].strip()
        alt = ln[16:17].strip()
        try:
            occ = float(ln[54:60]) if len(ln) >= 60 and ln[54:60].strip() else 1.0
        except ValueError:
            occ = 1.0
        raw_atoms.append(((ch, resi, icode), alt, occ, ln))

    by_cr: dict[tuple, dict[str, list[tuple[float, str]]]] = {}
    for cr, alt, occ, ln in raw_atoms:
        by_cr.setdefault(cr, {}).setdefault(alt, []).append((occ, ln))

    kept_lines: list[str] = []
    nonstd: set[str] = set()
    alt_filtered = 0
    for cr, grp in by_cr.items():
        non_empty = sorted(k for k in grp if k)
        if len(non_empty) <= 1:
            chosen = [ln for lst in grp.values() for _, ln in lst]
        else:
            best = min(non_empty, key=lambda L: (-sum(o for o, _ in grp[L]) / len(grp[L]), L))
            chosen = [ln for _, ln in grp.get("", [])] + [ln for _, ln in grp[best]]
            alt_filtered += 1
        for ln in chosen:
            # 清除 altloc 标识并保持标准 80 列对齐
            if ln[16:17] != " ":
                ln = ln[:16] + " " + ln[17:]
            kept_lines.append(ln)
            resn = ln[17:20].strip()
            if resn not in _AA20 and resn not in _NUCLEIC:
                nonstd.add(f"{resn}{cr[1]}({cr[0].strip()})")

    pdb_text = "\n".join(kept_lines) + "\nEND\n"
    info = {
        "n_atoms_kept": len(kept_lines),
        "altloc_residues_filtered": alt_filtered,
        "nonstandard_preserved": sorted(nonstd),
        "removed_resn": sorted(remove_resn),
    }
    return pdb_text, info


def _auto_box_from_resn(pdb_path: str, ref_resn: str, padding: float = 6.0,
                        min_size: float = 18.0, max_size: float = 30.0) -> tuple[list[float], list[float]]:
    coords = []
    for ln in Path(pdb_path).read_text(encoding="utf-8", errors="replace").splitlines():
        if ln[:6] in ("ATOM  ", "HETATM") and ln[17:20].strip() == ref_resn and len(ln) >= 54:
            coords.append((float(ln[30:38]), float(ln[38:46]), float(ln[46:54])))
    if not coords:
        raise ValueError(f"{pdb_path} 中找不到参考配体残基 {ref_resn}")
    xs = [c[0] for c in coords]
    ys = [c[1] for c in coords]
    zs = [c[2] for c in coords]
    center = [round((min(xs) + max(xs)) * 0.5, 3),
              round((min(ys) + max(ys)) * 0.5, 3),
              round((min(zs) + max(zs)) * 0.5, 3)]
    size = [
        round(min(max_size, max(min_size, (max(xs) - min(xs)) + 2.0 * padding)), 2),
        round(min(max_size, max(min_size, (max(ys) - min(ys)) + 2.0 * padding)), 2),
        round(min(max_size, max(min_size, (max(zs) - min(zs)) + 2.0 * padding)), 2),
    ]
    return center, size


def _prepare_receptor_pdbqt(clean_pdb_text: str) -> tuple[str, str]:
    """用 OpenBabel (pybel) 制备刚性受体 PDBQT（支持蛋白 + DNA + 非标准残基如 PTR）。"""
    from openbabel import pybel

    mol = pybel.readstring("pdb", clean_pdb_text)
    mol.OBMol.AddHydrogens(False, True, 7.4)
    pdbqt = mol.write("pdbqt", opt={"r": None})
    # OpenBabel 偶尔在刚性受体中残留 ROOT/BRANCH（极少数情况），仅保留 ATOM/HETATM/TER/END
    cleaned = [
        ln for ln in pdbqt.splitlines()
        if ln.startswith(("ATOM", "HETATM", "TER", "REMARK", "END"))
    ]
    return "\n".join(cleaned) + "\n", "openbabel_rigid_pH7.4"


def _prepare_ligand_pdbqt(smiles: str, seed: int = 42) -> tuple[str, Chem.Mol]:
    from meeko import MoleculePreparation, PDBQTWriterLegacy

    mol_h = ligprep.embed(smiles, seed=seed)
    prep = MoleculePreparation()
    setups = prep.prepare(mol_h)
    if not setups:
        raise RuntimeError("Meeko 配体准备失败（setups 为空）")
    pdbqt, ok, err = PDBQTWriterLegacy.write_string(setups[0])
    if not ok:
        raise RuntimeError(f"Meeko 写出 PDBQT 失败：{err}")
    return pdbqt, mol_h


def _parse_vina_results(out_pdbqt: str) -> list[dict]:
    poses = []
    for ln in out_pdbqt.splitlines():
        m = _VINA_RESULT_RE.match(ln.strip())
        if m:
            poses.append({
                "pose": len(poses) + 1,
                "affinity_kcal": float(m.group(1)),
                "rmsd_lb": float(m.group(2)),
                "rmsd_ub": float(m.group(3)),
            })
    return poses


def _pdbqt_to_sdf(out_pdbqt: str, poses_meta: list[dict], out_sdf: Path, top1_sdf: Path, title: str) -> int:
    from meeko import PDBQTMolecule, RDKitMolCreate

    pm = PDBQTMolecule(out_pdbqt, skip_typing=True)
    mols = RDKitMolCreate.from_pdbqt_mol(pm)
    if not mols or mols[0] is None:
        raise RuntimeError("Meeko 无法将对接输出 PDBQT 转回 RDKit 分子")
    mol = mols[0]
    n_confs = mol.GetNumConformers()
    all_blocks = []
    top1_block = ""
    for ci in range(n_confs):
        m_one = Chem.RemoveHs(Chem.Mol(mol, confId=ci))
        m_one.SetProp("_Name", f"{title}_pose{ci + 1}")
        blk = Chem.MolToMolBlock(m_one)
        if not blk.endswith("\n"):
            blk += "\n"
        meta = poses_meta[ci] if ci < len(poses_meta) else {}
        props = f">  <VINA_POSE>\n{ci + 1}\n\n"
        if "affinity_kcal" in meta:
            props += f">  <VINA_AFFINITY_KCAL>\n{meta['affinity_kcal']}\n\n"
        entry = blk + props + "$$$$\n"
        all_blocks.append(entry)
        if ci == 0:
            top1_block = entry
    out_sdf.write_text("".join(all_blocks), encoding="utf-8")
    if top1_block:
        top1_sdf.write_text(top1_block, encoding="utf-8")
    return n_confs


def compute_pose_rmsd_vs_crystal(pose_sdf: str | Path, crystal_pdb: str | Path, crystal_resn: str) -> dict:
    """用 MCS 原子映射计算未重新对齐的直接空间 RMSD（真红对接 RMSD，非 Kabsch 叠合后 RMSD）。"""
    import numpy as np

    ref = ligprep._extract_crystal_resn_mol(str(crystal_pdb), crystal_resn)
    txt = Path(pose_sdf).read_text(encoding="utf-8", errors="replace").split("$$$$")[0].lstrip("\r\n")
    prb = Chem.MolFromMolBlock(txt, sanitize=True, removeHs=True)
    if prb is None:
        return {"ok": False, "error": "pose SDF 解析失败"}
    mcs = rdFMCS.FindMCS(
        [ref, prb], timeout=15,
        atomCompare=rdFMCS.AtomCompare.CompareElements,
        bondCompare=rdFMCS.BondCompare.CompareAny,
        ringMatchesRingOnly=True, completeRingsOnly=False, matchValences=False,
    )
    if mcs.numAtoms < 8:
        return {"ok": False, "error": f"MCS 原子过少：{mcs.numAtoms}"}
    core = Chem.MolFromSmarts(mcs.smartsString)
    m_ref = ref.GetSubstructMatch(core)
    matches_prb = prb.GetSubstructMatches(core, uniquify=False, maxMatches=64)
    if not m_ref or not matches_prb:
        return {"ok": False, "error": "MCS 匹配失败"}
    cref = ref.GetConformer()
    cprb = prb.GetConformer()
    Q = np.array([list(cref.GetAtomPosition(i)) for i in m_ref], dtype=float)
    best = 999.0
    for mp in matches_prb:
        P = np.array([list(cprb.GetAtomPosition(i)) for i in mp], dtype=float)
        rmsd = float(np.sqrt(((P - Q) ** 2).sum(axis=1).mean()))
        if rmsd < best:
            best = rmsd
    return {"ok": True, "mcs_atoms": int(mcs.numAtoms), "rmsd_A": round(best, 3)}


def dock(
    receptor_pdb: str,
    outdir: str | Path,
    ligand_name: str | None = None,
    ligand_smiles: str | None = None,
    ligand_sdf: str | None = None,
    ref_ligand: str | None = None,
    box_center: list[float] | None = None,
    box_size: list[float] | None = None,
    remove_resn: list[str] | str | None = None,
    padding: float = 6.0,
    exhaustiveness: int = 8,
    n_poses: int = 9,
    seed: int = 42,
    auto_manifest: bool = False,
    offline: bool = False,
    timeout: int = 300,
) -> dict:
    """运行 AutoDock Vina 1.2.7 靶向对接并返回打分表与 SDF 姿势。"""
    exe = vina_exe()
    if not exe:
        return {"ok": False, "error": "找不到 vina.exe（请置入 vendor/vina/vina.exe 或设置 VINA_EXE）"}

    t0 = time.time()
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)

    info = ligprep.resolve_ligand(name=ligand_name, smiles=ligand_smiles, sdf_path=ligand_sdf, offline=offline)
    rm_set: set[str] = set()
    if remove_resn:
        items = [x.strip() for x in remove_resn.split(",")] if isinstance(remove_resn, str) else list(remove_resn)
        rm_set.update(x for x in items if x)
    if ref_ligand:
        # 兼容传 "TTC" 或 "resn TTC"
        m_res = re.search(r"([A-Za-z0-9]{1,3})$", ref_ligand.strip())
        ref_resn = m_res.group(1).upper() if m_res else ref_ligand.strip().upper()
        rm_set.add(ref_resn)
    else:
        ref_resn = None

    if box_center and box_size:
        center, size = [float(x) for x in box_center], [float(x) for x in box_size]
    elif ref_resn:
        center, size = _auto_box_from_resn(receptor_pdb, ref_resn, padding=padding)
    else:
        return {"ok": False, "error": "必须提供 ref_ligand 或 (box_center, box_size)"}

    clean_pdb_text, rec_info = _clean_receptor_lines(receptor_pdb, rm_set)
    rec_pdbqt, rec_prep_mode = _prepare_receptor_pdbqt(clean_pdb_text)
    lig_pdbqt, _ = _prepare_ligand_pdbqt(info["smiles"], seed=seed)

    # 在纯 ASCII 临时目录执行 vina.exe（彻底规避中文路径问题）
    with tempfile.TemporaryDirectory(prefix="pm_vina_") as td:
        td_p = Path(td)
        rf = td_p / "receptor.pdbqt"
        lf = td_p / "ligand.pdbqt"
        of = td_p / "out.pdbqt"
        rf.write_text(rec_pdbqt, encoding="utf-8")
        lf.write_text(lig_pdbqt, encoding="utf-8")
        cmd = [
            exe,
            "--receptor", str(rf),
            "--ligand", str(lf),
            "--center_x", str(center[0]),
            "--center_y", str(center[1]),
            "--center_z", str(center[2]),
            "--size_x", str(size[0]),
            "--size_y", str(size[1]),
            "--size_z", str(size[2]),
            "--exhaustiveness", str(int(exhaustiveness)),
            "--num_modes", str(int(n_poses)),
            "--seed", str(int(seed)),
            "--out", str(of),
        ]
        proc = subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8",
                              errors="replace", timeout=timeout)
        if proc.returncode != 0 or not of.exists():
            return {
                "ok": False,
                "stage": "vina",
                "rc": proc.returncode,
                "stderr": (proc.stderr or "")[-1200:],
                "stdout": (proc.stdout or "")[-1200:],
            }
        out_pdbqt_text = of.read_text(encoding="utf-8", errors="replace")

    poses_meta = _parse_vina_results(out_pdbqt_text)
    poses_sdf = out / "poses.sdf"
    top1_sdf = out / "top1.sdf"
    n_written = _pdbqt_to_sdf(out_pdbqt_text, poses_meta, poses_sdf, top1_sdf, info["key"])

    redock_rmsd = None
    if ref_resn:
        redock_rmsd = compute_pose_rmsd_vs_crystal(top1_sdf, receptor_pdb, ref_resn)

    report = {
        "ok": True,
        "ligand": info["key"],
        "smiles": info["smiles"],
        "inchikey": info.get("inchikey"),
        "vina_exe": exe,
        "receptor_prep": rec_prep_mode,
        "receptor_info": rec_info,
        "box_center": center,
        "box_size": size,
        "exhaustiveness": int(exhaustiveness),
        "seed": int(seed),
        "n_poses": n_written,
        "best_affinity_kcal": poses_meta[0]["affinity_kcal"] if poses_meta else None,
        "poses": poses_meta,
        "redock_top1_rmsd": redock_rmsd,
        "poses_sdf": str(poses_sdf),
        "top1_sdf": str(top1_sdf),
        "elapsed_s": round(time.time() - t0, 2),
        "protonation_note": "受体经 OpenBabel 按 pH 7.4 加氢；配体未做互变异构体/多质子态枚举，复杂体系请人工复核质子化态。",
    }
    (out / "dock_report.json").write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")

    if auto_manifest and ref_resn:
        clean_pdb_file = out / "receptor_cleaned.pdb"
        clean_pdb_file.write_text(clean_pdb_text, encoding="utf-8")
        mf = manifest.export_manifest(
            struct=str(receptor_pdb),
            ligand_sel=f"resn {ref_resn}",
            outdir=out / "manifest",
            ligand_name=info["key"],
            ligand_sdf=str(top1_sdf),
            ligand_smiles=info["smiles"],
            remove_resn=sorted(rm_set),
            export_surface=True,
        )
        report["manifest"] = mf.get("path") if mf.get("ok") else None
    return report
