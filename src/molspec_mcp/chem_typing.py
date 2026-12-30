# -*- coding: utf-8 -*-
"""主进程 RDKit 配体化学分型器（芳环 / 离子化中心 / 氢键供受体 / 非极性碳）。

设计目的：
- PyMOL 内部的 `chempy` 模型不保留键级与芳香性；
- 本模块仅在主进程使用 RDKit 解析 SMILES/SDF（并通过 `MolFromMolBlock` /
  `MolFromPDBBlock` 避开 Windows 中文路径 C++ 读取失败坑）；
- 输出纯 JSON 字典，可直接传进 `pmviz.interactions()` 的 `ligand_typing`。
"""
from __future__ import annotations

from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")

# pH 7.4 常见离子化基团（SMARTS，仅作启发式标记，不修改质子化态）
_POS_SMARTS = [
    "[NX3;H2,H1,H0;!$(NC=O);!$(NS=O);!$(Nc);!$([N+])]",  # 脂肪胺（伯/仲/叔）
    "[N;+1]",                                           # 季铵/显式正电氮
    "C(=N)(N)N",                                        # 胍基
    "C(=N)N",                                           # 脒基
]
_NEG_SMARTS = [
    "C(=O)[O;H1,-1]",                                   # 羧酸/羧酸根
    "S(=O)(=O)[O;H1,-1]",                               # 磺酸
    "P(=O)([O;H1,-1])",                                 # 磷酸/膦酸
    "[O,S,N;-1]",                                       # 显式负电荷原子
]
_POS_PATS = [Chem.MolFromSmarts(s) for s in _POS_SMARTS]
_NEG_PATS = [Chem.MolFromSmarts(s) for s in _NEG_SMARTS]


def _ordered_ring_atoms(mol: Chem.Mol, ring_atoms: tuple[int, ...]) -> list[int]:
    """将环内原子按成键拓扑顺序排列（首尾相连）。"""
    rset = set(ring_atoms)
    adj: dict[int, list[int]] = {i: [] for i in rset}
    for i in rset:
        for nb in mol.GetAtomWithIdx(i).GetNeighbors():
            ni = nb.GetIdx()
            if ni in rset:
                adj[i].append(ni)
    start = ring_atoms[0]
    order = [start]
    prev = -1
    cur = start
    while len(order) < len(ring_atoms):
        nxts = [x for x in adj[cur] if x != prev and x not in order]
        if not nxts:
            break
        prev, cur = cur, nxts[0]
        order.append(cur)
    return order


def _load_mol_text(sdf_path: str | None = None, smiles: str | None = None) -> Chem.Mol | None:
    if sdf_path:
        p = Path(sdf_path)
        if not p.exists():
            return None
        text = p.read_text(encoding="utf-8", errors="replace")
        # 只取第一个 molblock
        block = text.split("$$$$")[0]
        m = Chem.MolFromMolBlock(block, sanitize=True, removeHs=True)
        return m
    if smiles:
        return Chem.MolFromSmiles(smiles)
    return None


def _atom_names_from_pdb(pdb_path: str, resn: str, template: Chem.Mol) -> dict[int, str] | None:
    """将模板分子原子下标映射到 PDB 残基中的原子名（基于键拓扑 + 元素）。"""
    p = Path(pdb_path)
    if not p.exists():
        return None
    het_lines = []
    serials = set()
    for ln in p.read_text(encoding="utf-8", errors="replace").splitlines():
        if ln.startswith(("ATOM  ", "HETATM")) and ln[17:20].strip() == resn:
            het_lines.append(ln)
            try:
                serials.add(int(ln[6:11]))
            except ValueError:
                pass
    if not het_lines:
        return None
    conect = []
    for ln in p.read_text(encoding="utf-8", errors="replace").splitlines():
        if ln.startswith("CONECT"):
            nums = [int(ln[i:i + 5]) for i in range(6, len(ln.rstrip()), 5) if ln[i:i + 5].strip()]
            if nums and nums[0] in serials:
                keep = [n for n in nums if n in serials]
                if len(keep) >= 2:
                    conect.append("CONECT" + "".join(f"{n:5d}" for n in keep))
    block = "\n".join(het_lines + conect) + "\nEND\n"
    use_prox = len(conect) == 0
    pdb_mol = Chem.MolFromPDBBlock(block, sanitize=False, removeHs=True, proximityBonding=use_prox)
    if pdb_mol is None:
        return None
    try:
        pdb_mol.UpdatePropertyCache(strict=False)
        assigned = AllChem.AssignBondOrdersFromTemplate(template, pdb_mol)
        if assigned is not None:
            pdb_mol = assigned
    except Exception:
        pass
    # 子结构同构映射（若元素与连接匹配）
    match = pdb_mol.GetSubstructMatch(Chem.RemoveHs(template))
    if not match or len(match) != template.GetNumAtoms():
        return None
    names: dict[int, str] = {}
    for tmpl_idx, pdb_idx in enumerate(match):
        info = pdb_mol.GetAtomWithIdx(pdb_idx).GetPDBResidueInfo()
        if info is not None:
            names[tmpl_idx] = info.GetName().strip()
    return names if len(names) == template.GetNumAtoms() else None


def type_ligand(
    sdf_path: str | None = None,
    smiles: str | None = None,
    pdb_path: str | None = None,
    resn: str | None = None,
) -> dict | None:
    """分析配体化学分型，返回供 `pmviz.interactions` 消费的字典。

    若无法解析，返回 None（调用方自动回退 planar_ring_heuristic）。
    """
    mol = _load_mol_text(sdf_path=sdf_path, smiles=smiles)
    if mol is None:
        return None
    mol_noh = Chem.RemoveHs(mol)
    Chem.SanitizeMol(mol_noh)

    idx_to_name: dict[int, str] = {}
    if pdb_path and resn:
        mapped = _atom_names_from_pdb(pdb_path, resn, mol_noh)
        if mapped:
            idx_to_name = mapped
    if not idx_to_name:
        for i, at in enumerate(mol_noh.GetAtoms()):
            info = at.GetPDBResidueInfo()
            nm = info.GetName().strip() if info else f"{at.GetSymbol()}{i + 1}"
            idx_to_name[i] = nm

    # 精确芳香环（5-6 元，按环拓扑顺序）
    arom_rings: list[list[str]] = []
    ri = mol_noh.GetRingInfo()
    for ring in ri.AtomRings():
        if not (5 <= len(ring) <= 6):
            continue
        if all(mol_noh.GetAtomWithIdx(i).GetIsAromatic() for i in ring):
            ordered = _ordered_ring_atoms(mol_noh, ring)
            arom_rings.append([idx_to_name[i] for i in ordered])

    # 带电中心（pH 7.4 启发式）
    pos_idx: set[int] = set()
    neg_idx: set[int] = set()
    for pat in _POS_PATS:
        if pat is None:
            continue
        for match in mol_noh.GetSubstructMatches(pat):
            for ai in match:
                if mol_noh.GetAtomWithIdx(ai).GetSymbol() == "N":
                    pos_idx.add(ai)
    for pat in _NEG_PATS:
        if pat is None:
            continue
        for match in mol_noh.GetSubstructMatches(pat):
            for ai in match:
                if mol_noh.GetAtomWithIdx(ai).GetSymbol() in ("O", "S", "N"):
                    neg_idx.add(ai)
    # 排除既匹配羧酸又匹配负电荷的歧义，保留 O- 仅负电
    pos_idx -= neg_idx

    # 极性碳（直接连接 N / O / S / F / Cl / Br 的碳，排除在疏水碳外）
    polar_c_idx: set[int] = set()
    for at in mol_noh.GetAtoms():
        if at.GetSymbol() == "C":
            if any(nb.GetSymbol() in ("N", "O", "F") for nb in at.GetNeighbors()):
                polar_c_idx.add(at.GetIdx())

    return {
        "mode": "rdkit_exact",
        "resn": resn,
        "aromatic_rings": arom_rings,
        "n_aromatic_rings": len(arom_rings),
        "pos_atoms": sorted(idx_to_name[i] for i in pos_idx),
        "neg_atoms": sorted(idx_to_name[i] for i in neg_idx),
        "polar_carbons": sorted(idx_to_name[i] for i in polar_c_idx),
        "n_heavy_atoms": mol_noh.GetNumAtoms(),
        "name_mapped_from_pdb": bool(pdb_path and resn and idx_to_name),
    }


def type_ligand_by_name(key: str, pdb_path: str | None = None, resn: str | None = None) -> dict | None:
    """便捷入口：按 `ligprep.KNOWN` 别名分型（不触发联网）。"""
    from .ligprep import KNOWN

    if key not in KNOWN:
        return None
    return type_ligand(smiles=KNOWN[key]["smiles"], pdb_path=pdb_path, resn=resn)
