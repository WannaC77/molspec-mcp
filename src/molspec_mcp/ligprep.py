# -*- coding: utf-8 -*-
"""配体准备（主进程，rdkit）。

v0.4 升级：
1. 修复 `KNOWN["camptothecin"]["smiles"]`（此前缺失内酰胺 N-C(=O)，InChIKey 不匹配）。
2. 支持三类输入：任意 `smiles`、本地 `.sdf`、或名称（先查 `KNOWN` 别名，可选查 PubChem REST）。
3. 统一输出 `.sdf`（保完整键级，供 Blender / 对接使用）+ `.pdb`（供 PyMOL）+ `.json` 溯源清单。
4. 全程走 Python 文本 + RDKit `MolFrom*Block` 接口，兼容含中文/空格的 Windows 路径。
"""
from __future__ import annotations

import json
import re
import time
import urllib.parse
import urllib.request
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Descriptors, rdFMCS, rdMolDescriptors
from rdkit.Chem.Draw import rdMolDraw2D

RDLogger.DisableLog("rdApp.*")

# 可引用来源：InChIKey 均已与 RDKit 实算核对通过
KNOWN = {
    "CPT-11": {
        "name": "Irinotecan (CPT-11)",
        "smiles": "CCc1c2CN3C(=O)C4=C(C=C3c2nc5ccc(OC(=O)N6CCC(CC6)N7CCCCC7)cc15)[C@@](O)(CC)C(=O)OC4",
        "inchikey": "UWKQSNNFCGGAFS-XIFFEERXSA-N",
        "role": "prodrug",
        "note": "前药；C10 位为双哌啶基碳酸酯，需 CES 水解才活化",
    },
    "SN-38": {
        "name": "SN-38 (7-ethyl-10-hydroxycamptothecin)",
        "smiles": "CCc1c2CN3C(=O)C4=C(C=C3c2nc5ccc(O)cc15)[C@@](O)(CC)C(=O)OC4",
        "inchikey": "FJHBVJOVLFPMQE-QFIPXVFZSA-N",
        "role": "active",
        "note": "活性代谢物；C10 位游离羟基，Top1 捕获能力约百倍于 CPT-11",
    },
    "topotecan": {
        "name": "Topotecan",
        "smiles": "CC[C@@]1(O)C(=O)OCC2=C1C=C3N(Cc4cc5c(CN(C)C)c(O)ccc5nc34)C2=O",
        "inchikey": "UCFGDBYHRUNTLO-QHCPKHFHSA-N",
        "role": "crystal_ligand",
        "note": "1K4T 晶体配体（TTC 闭环 / TTG 开环两构象）；与 SN-38 同族但不同药",
    },
    "camptothecin": {
        "name": "Camptothecin (母核)",
        "smiles": "CC[C@@]1(O)C(=O)OCC2=C1C=C3N(Cc4cc5ccccc5nc34)C2=O",
        "inchikey": "VSJKWCGYPAHWDS-FQEVSTJZSA-N",
        "role": "core",
        "note": "五环母核参照，仅用于说明结构关系",
    },
}

VDW = {
    "C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "H": 1.10,
    "F": 1.47, "CL": 1.75, "BR": 1.85, "I": 1.98, "FE": 1.90, "ZN": 1.40,
    "MG": 1.73, "CA": 1.90, "NA": 2.27, "K": 2.75, "SE": 1.90,
}


def _safe_stem(name: str) -> str:
    s = re.sub(r"[^0-9A-Za-z_]+", "", name.replace("-", ""))
    return s or "ligand"


def _mol(smiles: str, add_h: bool = True) -> Chem.Mol:
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        raise ValueError(f"SMILES 解析失败：{smiles}")
    return Chem.AddHs(m) if add_h else m


def _fetch_pubchem_smiles(name: str, timeout: int = 20) -> dict | None:
    q = urllib.parse.quote(name.strip())
    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{q}/property/CanonicalSMILES,InChIKey/JSON"
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "molspec-mcp/0.4"})
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            data = json.loads(resp.read().decode("utf-8", "replace"))
        props = (data.get("PropertyTable") or {}).get("Properties") or []
        if not props:
            return None
        row = props[0]
        smi = row.get("CanonicalSMILES") or row.get("ConnectivitySMILES") or row.get("IsomericSMILES")
        if not smi:
            return None
        return {
            "smiles": smi,
            "inchikey": row.get("InChIKey"),
            "cid": row.get("CID"),
            "source": f"PubChem REST ({url})",
            "fetched_at": time.strftime("%Y-%m-%d %H:%M:%S"),
        }
    except Exception:
        return None


def resolve_ligand(name: str | None = None, smiles: str | None = None,
                   sdf_path: str | None = None, offline: bool = False) -> dict:
    """统一解析配体输入（SMILES / 本地 SDF / KNOWN 别名 / PubChem）。"""
    if sdf_path:
        p = Path(sdf_path)
        if not p.exists():
            raise FileNotFoundError(f"SDF 不存在：{p}")
        block = p.read_text(encoding="utf-8", errors="replace").split("$$$$")[0]
        mol = Chem.MolFromMolBlock(block, sanitize=True, removeHs=False)
        if mol is None:
            raise ValueError(f"SDF 解析失败：{p}")
        noh = Chem.RemoveHs(mol)
        return {
            "key": name or p.stem,
            "name": name or p.stem,
            "smiles": Chem.MolToSmiles(noh),
            "inchikey": Chem.MolToInchiKey(noh),
            "role": "user_sdf",
            "note": f"来自本地 SDF：{p.name}",
            "mol_3d": mol if mol.GetNumConformers() else None,
            "source": f"local_sdf:{p}",
        }
    if smiles:
        m = _mol(smiles, add_h=False)
        return {
            "key": name or "custom",
            "name": name or "custom",
            "smiles": Chem.MolToSmiles(m),
            "inchikey": Chem.MolToInchiKey(m),
            "role": "custom_smiles",
            "note": "来自用户传入 SMILES",
            "mol_3d": None,
            "source": "user_smiles",
        }
    if name:
        # 大小写不敏感查 KNOWN
        hit = next((k for k in KNOWN if k.lower() == name.strip().lower()), None)
        if hit:
            return {"key": hit, **KNOWN[hit], "mol_3d": None, "source": "builtin_KNOWN"}
        if offline:
            raise KeyError(f"离线模式未知配体 {name}；内置可选 {sorted(KNOWN)}，或直接传 smiles/sdf_path")
        pc = _fetch_pubchem_smiles(name)
        if pc is None:
            raise KeyError(f"PubChem 未检索到配体：{name}（请直接传 smiles 或 sdf_path）")
        return {
            "key": name,
            "name": name,
            "smiles": pc["smiles"],
            "inchikey": pc["inchikey"],
            "cid": pc["cid"],
            "role": "pubchem",
            "note": f"PubChem CID {pc['cid']}（查询于 {pc['fetched_at']}）",
            "mol_3d": None,
            "source": pc["source"],
        }
    raise ValueError("必须提供 name / smiles / sdf_path 之一")


def embed(smiles: str, seed: int = 0xC0FFEE, max_iters: int = 600) -> Chem.Mol:
    """ETKDGv3 嵌入 + MMFF94s 优化，返回带 3D 坐标（含氢）的分子。"""
    m = _mol(smiles, add_h=True)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    params.useSmallRingTorsions = True
    if AllChem.EmbedMolecule(m, params) != 0:
        # 兜底随机坐标
        params.useRandomCoords = True
        if AllChem.EmbedMolecule(m, params) != 0:
            raise RuntimeError("3D 嵌入失败")
    if AllChem.MMFFHasAllMoleculeParams(m):
        AllChem.MMFFOptimizeMolecule(m, maxIters=max_iters, mmffVariant="MMFF94s")
    else:
        AllChem.UFFOptimizeMolecule(m, maxIters=max_iters)
    return m


def embed_confs(smiles: str, n_confs: int = 30, seed: int = 0xC0FFEE,
                max_iters: int = 600, prune_rms: float = 0.25) -> tuple[Chem.Mol, list[tuple[int, float]]]:
    """生成多构象并 MMFF94s 优化，返回 `(mol_with_H, [(conf_id, rel_energy_kcal), ...])`。"""
    m = _mol(smiles, add_h=True)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    params.useSmallRingTorsions = True
    params.pruneRmsThresh = prune_rms
    cids = list(AllChem.EmbedMultipleConfs(m, numConfs=n_confs, params=params))
    if not cids:
        params.useRandomCoords = True
        cids = list(AllChem.EmbedMultipleConfs(m, numConfs=max(5, n_confs // 2), params=params))
    if not cids:
        raise RuntimeError("多构象 3D 嵌入失败")
    if AllChem.MMFFHasAllMoleculeParams(m):
        res = AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=max_iters, mmffVariant="MMFF94s")
    else:
        res = AllChem.UFFOptimizeMoleculeConfs(m, maxIters=max_iters)
    energies = [(cid, float(e)) for cid, (_, e) in zip(cids, res)]
    e_min = min(e for _, e in energies)
    rel = [(cid, e - e_min) for cid, e in energies]
    rel.sort(key=lambda t: t[1])
    return m, rel


def to_sdf(mol: Chem.Mol, out: str | Path, title: str = "", props: dict | None = None,
           heavy_only: bool = True, conf_id: int = -1) -> Path:
    """写 V2000 SDF（文本接口，兼容 Windows 中文路径），完整保留键级与自定义属性。"""
    m = Chem.Mol(mol, confId=conf_id) if conf_id >= 0 else Chem.Mol(mol)
    if heavy_only:
        m = Chem.RemoveHs(m)
    Chem.AssignStereochemistry(m, cleanIt=True, force=True)
    if title:
        m.SetProp("_Name", title)
    block = Chem.MolToMolBlock(m)
    if not block.endswith("\n"):
        block += "\n"
    extra = ""
    if props:
        for k, v in props.items():
            extra += f">  <{k}>\n{v}\n\n"
    p = Path(out)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(block + extra + "$$$$\n", encoding="utf-8")
    return p


def to_pdb(mol: Chem.Mol, out: str | Path, resn: str = "LIG", heavy_only: bool = True,
           conf_id: int = -1) -> Path:
    """写 PDB：残基名统一、原子名用 元素+序号（可稳定复现与叠合）。"""
    m = Chem.Mol(mol, confId=conf_id) if conf_id >= 0 else Chem.Mol(mol)
    if heavy_only:
        m = Chem.RemoveHs(m)
    for i, at in enumerate(m.GetAtoms()):
        at.SetProp("_TriposAtomName", f"{at.GetSymbol()}{i + 1}")
    m.SetProp("_Name", resn)
    block = Chem.MolToPDBBlock(m, flavor=2)
    lines = []
    resn3 = resn[:3].upper().rjust(3)
    for ln in block.splitlines():
        if ln.startswith(("ATOM", "HETATM")):
            ln = "HETATM" + ln[6:]
            ln = ln[:17] + resn3 + ln[20:]
        lines.append(ln)
    lines.append("END")
    p = Path(out)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return p


def describe(smiles: str) -> dict:
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        raise ValueError(f"SMILES 解析失败：{smiles}")
    return {
        "formula": rdMolDescriptors.CalcMolFormula(m),
        "mw": round(Descriptors.MolWt(m), 2),
        "n_heavy": m.GetNumHeavyAtoms(),
        "n_rings": rdMolDescriptors.CalcNumRings(m),
        "inchikey": Chem.MolToInchiKey(m),
        "canonical_smiles": Chem.MolToSmiles(m),
    }


def build(key: str | None = None, outdir: str | Path = ".",
          smiles: str | None = None, sdf_path: str | None = None,
          offline: bool = False, seed: int = 0xC0FFEE) -> dict:
    """构建任意配体的 3D `.sdf` + `.pdb` + `.json` 溯源清单。"""
    info = resolve_ligand(name=key, smiles=smiles, sdf_path=sdf_path, offline=offline)
    stem = _safe_stem(info["key"])
    resn = (stem[:3] or "LIG").upper()
    mol_3d = info.pop("mol_3d", None)
    if mol_3d is not None:
        mol = mol_3d
        conf_note = "保留输入 SDF 原始 3D 构象"
    else:
        mol = embed(info["smiles"], seed=seed)
        conf_note = "RDKit ETKDGv3 嵌入 + MMFF94s 优化（计算构象，非晶体坐标）"

    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    sdf_out = to_sdf(mol, outdir / f"{stem}.sdf", title=info["name"],
                     props={"INCHIKEY": info.get("inchikey", ""), "SOURCE": info.get("source", "")})
    pdb_out = to_pdb(mol, outdir / f"{stem}.pdb", resn=resn)
    desc = describe(info["smiles"])
    match_ok = (desc["inchikey"] == info["inchikey"]) if info.get("inchikey") else True
    prov = {
        **info,
        **desc,
        "sdf": str(sdf_out),
        "pdb": str(pdb_out),
        "resn": resn,
        "provenance": {
            "smiles_source": info.get("source"),
            "confirmed_inchikey": info.get("inchikey"),
            "recomputed_inchikey": desc["inchikey"],
            "inchikey_match": match_ok,
            "conformer": conf_note,
            "seed": seed,
        },
    }
    (outdir / f"{stem}.json").write_text(json.dumps(prov, ensure_ascii=False, indent=1), encoding="utf-8")
    return prov


# ------------------------------------------------------------------ 叠合 & 位阻评分

def _extract_crystal_resn_mol(crystal_pdb: str, crystal_resn: str) -> Chem.Mol:
    lines = Path(crystal_pdb).read_text(encoding="utf-8", errors="replace").splitlines()
    het, serials = [], set()
    for ln in lines:
        if ln.startswith(("ATOM  ", "HETATM")) and ln[17:20].strip() == crystal_resn:
            het.append(ln)
            try:
                serials.add(int(ln[6:11]))
            except ValueError:
                pass
    if not het:
        raise ValueError(f"{crystal_pdb} 里找不到残基 {crystal_resn}")
    conect = []
    for ln in lines:
        if ln.startswith("CONECT"):
            nums = [int(ln[i:i + 5]) for i in range(6, len(ln.rstrip()), 5) if ln[i:i + 5].strip()]
            if nums and nums[0] in serials:
                keep = [n for n in nums if n in serials]
                if len(keep) >= 2:
                    conect.append("CONECT" + "".join(f"{n:5d}" for n in keep))
    block = "\n".join(het + conect) + "\nEND\n"
    ref = Chem.MolFromPDBBlock(block, sanitize=False, removeHs=False, proximityBonding=(len(conect) == 0))
    if ref is None:
        raise RuntimeError("晶体配体 PDB 解析失败")
    ref.UpdatePropertyCache(strict=False)
    Chem.GetSymmSSSR(ref)
    Chem.FastFindRings(ref)
    return ref


def _load_receptor_atoms(crystal_pdb: str, exclude_resn: set[str]) -> list[tuple[str, float, float, float]]:
    out = []
    for ln in Path(crystal_pdb).read_text(encoding="utf-8", errors="replace").splitlines():
        if ln[:6] not in ("ATOM  ", "HETATM") or len(ln) < 54:
            continue
        resn = ln[17:20].strip()
        if resn in exclude_resn:
            continue
        el = ln[76:78].strip().upper() if len(ln) >= 78 else ""
        if not el:
            el = ("".join(c for c in ln[12:16] if c.isalpha())[:1] or "C").upper()
        if el == "H":
            continue
        out.append((el, float(ln[30:38]), float(ln[38:46]), float(ln[46:54])))
    return out


def _kabsch(P, Q):
    import numpy as np

    Pc = P - P.mean(0)
    Qc = Q - Q.mean(0)
    H = Pc.T @ Qc
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    t = Q.mean(0) - R @ P.mean(0)
    return R, t


def _score_clashes(coords: list[tuple[str, float, float, float]],
                   receptor: list[tuple[str, float, float, float]]) -> dict:
    """按 vdW 半径差计算空间位阻重叠（severe > 0.6 Å，mild 0.3–0.6 Å）。"""
    import numpy as np

    if not coords or not receptor:
        return {"clash_severe": 0, "clash_mild": 0, "clash_atoms": 0,
                "min_receptor_dist": None, "worst_overlaps": []}
    rec_xyz = np.array([[r[1], r[2], r[3]] for r in receptor], dtype=np.float64)
    rec_r = np.array([VDW.get(r[0], 1.70) for r in receptor], dtype=np.float64)
    severe = mild = clash_atoms = 0
    min_dist = 999.0
    overlaps = []
    for idx, (el, x, y, z) in enumerate(coords):
        p = np.array([x, y, z], dtype=np.float64)
        d = np.sqrt(((rec_xyz - p) ** 2).sum(axis=1))
        j = int(np.argmin(d))
        dmin = float(d[j])
        if dmin < min_dist:
            min_dist = dmin
        gap = (VDW.get(el, 1.70) + rec_r[j]) - dmin
        if gap > 0.6:
            severe += 1
            clash_atoms += 1
            overlaps.append({"atom": f"{el}{idx + 1}", "with": receptor[j][0],
                             "dist_A": round(dmin, 2), "overlap_A": round(float(gap), 2),
                             "severity": "severe"})
        elif gap > 0.3:
            mild += 1
            clash_atoms += 1
            overlaps.append({"atom": f"{el}{idx + 1}", "with": receptor[j][0],
                             "dist_A": round(dmin, 2), "overlap_A": round(float(gap), 2),
                             "severity": "mild"})
    overlaps.sort(key=lambda t: -t["overlap_A"])
    return {
        "clash_severe": severe,
        "clash_mild": mild,
        "clash_atoms": clash_atoms,
        "min_receptor_dist": round(min_dist, 2),
        "worst_overlaps": overlaps[:5],
    }


def superpose_to_crystal(mobile_pdb: str, crystal_pdb: str, crystal_resn: str,
                         out_pdb: str, timeout: int = 20) -> dict:
    """单构象 MCS 叠合（保留向后兼容）。进阶推荐 `fit_to_pocket`。"""
    import numpy as np

    ref = _extract_crystal_resn_mol(crystal_pdb, crystal_resn)
    mob_text = Path(mobile_pdb).read_text(encoding="utf-8", errors="replace").replace("\r\n", "\n")
    mob_block = "\n".join(ln for ln in mob_text.splitlines() if ln.startswith(("ATOM", "HETATM"))) + "\nEND\n"
    mob = Chem.MolFromPDBBlock(mob_block, sanitize=False, removeHs=True, proximityBonding=True)
    if mob is None:
        raise RuntimeError("mobile PDB 解析失败")
    mob.UpdatePropertyCache(strict=False)
    Chem.GetSymmSSSR(mob)
    Chem.FastFindRings(mob)

    res = rdFMCS.FindMCS(
        [ref, mob], timeout=timeout, atomCompare=rdFMCS.AtomCompare.CompareElements,
        bondCompare=rdFMCS.BondCompare.CompareAny, ringMatchesRingOnly=True,
        completeRingsOnly=False, matchValences=False,
    )
    if res.numAtoms < 8:
        return {"ok": False, "error": f"MCS 太小（{res.numAtoms} 原子），不做叠合"}
    core = Chem.MolFromSmarts(res.smartsString)
    m_ref = ref.GetSubstructMatch(core)
    m_mob = mob.GetSubstructMatch(core)
    if not m_ref or not m_mob or len(m_ref) != len(m_mob):
        return {"ok": False, "error": "MCS 子结构匹配失败"}

    conf_ref = ref.GetConformer()
    conf_mob = mob.GetConformer()
    P = np.array([list(conf_mob.GetAtomPosition(i)) for i in m_mob], dtype=float)
    Q = np.array([list(conf_ref.GetAtomPosition(i)) for i in m_ref], dtype=float)
    R, t = _kabsch(P, Q)
    Qa = (R @ P.T).T + t
    rmsd = float(np.sqrt(((Qa - Q) ** 2).sum(1).mean()))
    for i in range(mob.GetNumAtoms()):
        p = np.array(list(conf_mob.GetAtomPosition(i)))
        conf_mob.SetAtomPosition(i, tuple(R @ p + t))
    to_pdb(mob, out_pdb, resn="SUP", heavy_only=True)
    return {
        "ok": True, "out": out_pdb, "mcs_atoms": int(res.numAtoms),
        "mcs_smarts": res.smartsString, "core_atoms_matched": len(m_ref),
        "rmsd_core": round(rmsd, 3),
        "note": "单构象 MCS 母核叠合；侧链位阻请用 pm_ligand_fit。",
    }


def fit_to_pocket(
    crystal_pdb: str,
    crystal_resn: str,
    outdir: str | Path,
    name: str | None = None,
    smiles: str | None = None,
    sdf_path: str | None = None,
    n_confs: int = 30,
    seed: int = 0xC0FFEE,
    exclude_resn: list[str] | None = None,
    offline: bool = False,
    timeout: int = 30,
) -> dict:
    """多构象 ETKDGv3 + 对称 MCS 匹配遍历 + 受体碰撞与张力能联合打分。"""
    import numpy as np

    info = resolve_ligand(name=name, smiles=smiles, sdf_path=sdf_path, offline=offline)
    ref = _extract_crystal_resn_mol(crystal_pdb, crystal_resn)
    mol_h, conf_energies = embed_confs(info["smiles"], n_confs=n_confs, seed=seed)
    mob_noh = Chem.RemoveHs(mol_h)

    res = rdFMCS.FindMCS(
        [ref, mob_noh], timeout=timeout,
        atomCompare=rdFMCS.AtomCompare.CompareElements,
        bondCompare=rdFMCS.BondCompare.CompareAny,
        ringMatchesRingOnly=True, completeRingsOnly=False, matchValences=False,
    )
    if res.numAtoms < 8:
        return {"ok": False, "error": f"MCS 太小（{res.numAtoms} 原子），无法拟合"}
    core = Chem.MolFromSmarts(res.smartsString)
    m_ref = ref.GetSubstructMatch(core)
    mob_matches = mob_noh.GetSubstructMatches(core, uniquify=False, maxMatches=64)
    if not m_ref or not mob_matches:
        return {"ok": False, "error": "MCS 子结构匹配失败"}

    excl = set(exclude_resn or []) | {crystal_resn, "HOH", "WAT", "DOD", "H2O", "PG4", "SO4", "EDO", "GOL", "HG"}
    # 若参考配体为 1K4T TTC，默认同时排除同位点 alt B 配体 TTG，避免虚高碰撞
    if crystal_resn == "TTC":
        excl.add("TTG")
    receptor = _load_receptor_atoms(crystal_pdb, excl)
    conf_ref = ref.GetConformer()
    Q = np.array([list(conf_ref.GetAtomPosition(i)) for i in m_ref], dtype=float)

    best = None
    best_tuple = None
    n_eval = 0
    for cid, strain in conf_energies:
        conf_m = mob_noh.GetConformer(cid)
        all_p = np.array([list(conf_m.GetAtomPosition(i)) for i in range(mob_noh.GetNumAtoms())], dtype=float)
        elems = [at.GetSymbol().upper() for at in mob_noh.GetAtoms()]
        for mm in mob_matches:
            if len(mm) != len(m_ref):
                continue
            P = all_p[list(mm)]
            R, t = _kabsch(P, Q)
            Qa = (R @ P.T).T + t
            rmsd = float(np.sqrt(((Qa - Q) ** 2).sum(1).mean()))
            placed = (R @ all_p.T).T + t
            coords = [(elems[i], float(placed[i, 0]), float(placed[i, 1]), float(placed[i, 2]))
                      for i in range(len(elems))]
            cl = _score_clashes(coords, receptor)
            score_key = (cl["clash_severe"], cl["clash_mild"], round(rmsd + 0.05 * strain, 4))
            n_eval += 1
            if best_tuple is None or score_key < best_tuple:
                best_tuple = score_key
                best = {
                    "conf_id": int(cid),
                    "strain_kcal": round(strain, 2),
                    "rmsd_core": round(rmsd, 3),
                    "placed": placed,
                    **cl,
                }

    if best is None:
        return {"ok": False, "error": "未能生成有效叠合构象"}

    # 将最优坐标写入新分子并导出 SDF + PDB
    out_mol = Chem.Mol(mob_noh, confId=best["conf_id"])
    conf_out = out_mol.GetConformer()
    for i in range(out_mol.GetNumAtoms()):
        xyz = best["placed"][i]
        conf_out.SetAtomPosition(i, (float(xyz[0]), float(xyz[1]), float(xyz[2])))

    stem = _safe_stem(info["key"])
    resn = (stem[:3] or "FIT").upper()
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    sdf_out = to_sdf(
        out_mol, outdir / f"{stem}_fit.sdf", title=f"{info['name']} (fit to {crystal_resn})",
        props={
            "RMSD_CORE_A": best["rmsd_core"],
            "CLASH_SEVERE": best["clash_severe"],
            "CLASH_MILD": best["clash_mild"],
            "STRAIN_KCAL": best["strain_kcal"],
        },
        heavy_only=True,
    )
    pdb_out = to_pdb(out_mol, outdir / f"{stem}_fit.pdb", resn=resn, heavy_only=True)
    return {
        "ok": True,
        "ligand": info["key"],
        "crystal_resn": crystal_resn,
        "n_confs_generated": len(conf_energies),
        "n_poses_evaluated": n_eval,
        "mcs_atoms": int(res.numAtoms),
        "rmsd_core": best["rmsd_core"],
        "strain_kcal": best["strain_kcal"],
        "clash_severe": best["clash_severe"],
        "clash_mild": best["clash_mild"],
        "clash_atoms": best["clash_atoms"],
        "min_receptor_dist": best["min_receptor_dist"],
        "worst_overlaps": best["worst_overlaps"],
        "excluded_resn": sorted(excl),
        "sdf": str(sdf_out),
        "pdb": str(pdb_out),
        "resn": resn,
    }


def depict_grid(keys: list[str], out_png: str, cell: tuple[int, int] = (900, 620),
                legends: list[str] | None = None, cols: int = 1,
                caption: str | None = None, smiles_list: list[str] | None = None) -> dict:
    """2D 结构式网格：支持 KNOWN 别名或任意 `smiles_list`。"""
    import io

    from PIL import Image, ImageDraw

    from .annotate import font

    cw, ch = cell
    tiles = []
    meta = []
    if smiles_list:
        pairs = [(keys[i] if i < len(keys) else f"mol_{i + 1}", smiles_list[i]) for i in range(len(smiles_list))]
    else:
        pairs = [(k, KNOWN[k]["smiles"]) for k in keys]

    for label, smi in pairs:
        m = _mol(smi, add_h=False)
        d = rdMolDraw2D.MolDraw2DCairo(cw, ch)
        opts = d.drawOptions()
        opts.bondLineWidth = 3
        opts.baseFontSize = 0.85
        opts.padding = 0.14
        opts.addStereoAnnotation = False
        rdMolDraw2D.PrepareAndDrawMolecule(d, m)
        d.FinishDrawing()
        tiles.append(Image.open(io.BytesIO(d.GetDrawingText())).convert("RGB"))
        if label in KNOWN:
            meta.append({"key": label, **{x: KNOWN[label][x] for x in ("name", "role", "note", "inchikey")}})
        else:
            meta.append({"key": label, "inchikey": Chem.MolToInchiKey(m)})

    rows = (len(tiles) + cols - 1) // cols
    legend_h = 54 if legends else 0
    W = cw * cols
    H = (ch + legend_h) * rows
    canvas = Image.new("RGB", (W, H), "#FFFFFF")
    dr = ImageDraw.Draw(canvas)
    f = font(30)
    for i, tile in enumerate(tiles):
        r, c = divmod(i, cols)
        x = c * cw
        y = r * (ch + legend_h)
        canvas.paste(tile, (x, y))
        if legends and i < len(legends):
            txt = legends[i]
            box = dr.textbbox((0, 0), txt, font=f)
            dr.text((x + (cw - (box[2] - box[0])) / 2, y + ch + 6), txt, font=f, fill="#22282E")
    if caption:
        fc = font(26)
        max_w = W - 48
        lines, cur = [], ""
        for ch_ in caption:
            if fc.getlength(cur + ch_) > max_w:
                lines.append(cur)
                cur = ch_
            else:
                cur += ch_
        if cur:
            lines.append(cur)
        pad = 22
        line_h = 38
        out = Image.new("RGB", (W, H + line_h * len(lines) + pad * 2), "#FFFFFF")
        out.paste(canvas, (0, 0))
        d2 = ImageDraw.Draw(out)
        for i, ln in enumerate(lines):
            d2.text((24, H + pad + i * line_h), ln, font=fc, fill="#22282E")
        canvas = out
    Path(out_png).parent.mkdir(parents=True, exist_ok=True)
    canvas.save(out_png)
    return {"ok": True, "path": out_png, "size": list(canvas.size), "n": len(tiles), "molecules": meta}
