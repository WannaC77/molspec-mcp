# -*- coding: utf-8 -*-
"""PyMOL 进程内运行时（结构事实层 + 出图执行层 + 表面/清单导出层）。

v0.4 结构性修复：
1. `_normal()` 改用纯 Python 3×3 协方差矩阵 Jacobi 特征分解：
   - 彻底绕开 PyMOL 内置 numpy `svd` 崩溃（`0xc06d007f`）；
   - 完全与原子排列顺序无关，对 5/6 元环拟合精度达到 ~1e-12。
2. `ARO_RINGS` 改为严格首尾相连的环拓扑序，并按字典查名取原子。
3. 配体 π 体系采用双轨诚实策略：
   - 有 `cfg["ligand_typing"]` 时走 `rdkit_exact`；
   - 仅传裸 PDB 时走 `planar_ring_heuristic`（环顶点最大偏离拟合平面 < 0.05 Å）。
4. `interactions()` 拆除 `if/elif` 互斥链，改为独立多标签判定：
   - `salt_bridge` 严格限定蛋白带电侧链原子（`OD/OE` ↔ `NH/NE/NZ/ND1/NE2`）或 RDKit 离子化原子；
   - `hydrophobic` 排除直接键连 N/O 的极性碳；
   - 动态检测氢原子数生成 `caveat`（删掉硬编码 `"1K4T 无氢原子"`）；
   - 默认 `altloc="per_residue_primary"`，按 `(chain, resi)` 粒度去重（不误删独占单构象残基如 TTG）。
5. `audit()` 在 `drop_water` 之前统计 `water_count`，并兼容插入码 `100A`。
6. `_marker_rgb()` 升级为 6×6×6 网格（214 个唯一非黑白标记色）。
7. 新增 `export_surface()`（PyMOL 真 SES `.obj` 导出 + 包围盒回读）与 `manifest_data()`。
"""
from __future__ import annotations

import math
import os
import re
from pathlib import Path

import numpy as np
try:
    from pymol import cmd
except ImportError:
    cmd = None  # 主进程 import 常量用，真正执行在 PyMOL 子进程内

# ------------------------------------------------------------------ 常量

AA20 = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
        "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"}
NUCLEIC = {"A", "C", "G", "T", "U", "DA", "DC", "DG", "DT", "DU", "RA", "RC", "RG", "RU"}
WATER = {"HOH", "WAT", "DOD", "H2O"}

# 蛋白带电侧链原子（用于严格盐桥判定，杜绝主链/Cβ 误报）
NEG_ATOMS = {
    "ASP": {"OD1", "OD2"},
    "GLU": {"OE1", "OE2"},
}
POS_ATOMS = {
    "ARG": {"NH1", "NH2", "NE"},
    "LYS": {"NZ"},
    "HIS": {"ND1", "NE2"},
}

# 严格首尾相连的环拓扑序（顺时针/逆时针）
ARO_RINGS = {
    "PHE": [["CG", "CD1", "CE1", "CZ", "CE2", "CD2"]],
    "TYR": [["CG", "CD1", "CE1", "CZ", "CE2", "CD2"]],
    "HIS": [["CG", "ND1", "CE1", "NE2", "CD2"]],
    "TRP": [["CG", "CD1", "NE1", "CE2", "CD2"], ["CD2", "CE2", "CZ2", "CH2", "CZ3", "CE3"]],
}
_PURINE = [["N1", "C2", "N3", "C4", "C5", "C6"], ["C4", "C5", "N7", "C8", "N9"]]
_PYRIMIDINE = [["N1", "C2", "N3", "C4", "C5", "C6"]]
for _r in ("DA", "DG", "A", "G"):
    ARO_RINGS[_r] = _PURINE
for _r in ("DC", "DT", "DU", "C", "T", "U"):
    ARO_RINGS[_r] = _PYRIMIDINE

ROLES = {
    "protein": "#9AA7B1",
    "protein_dark": "#6E7C88",
    "dna": "#B9A489",
    "dna_alt": "#8C7B65",
    "ligand": "#E08A3C",
    "ligand_alt": "#3E8E8A",
    "hbond": "#2F6FB2",
    "covalent": "#C0392B",
    "salt": "#7B4FA8",
    "pipi": "#2E8B57",
    "text": "#22282E",
    "muted": "#7A848C",
}

STYLES = {
    "journal_soft": {
        "bg_color": "white", "ray_opaque_background": 1, "antialias": 0,
        "ray_shadows": 1, "ray_shadow_decay_factor": 0.12,
        "ambient_occlusion_mode": 1, "ambient_occlusion_scale": 22,
        "ambient_occlusion_smooth": 6,
        "depth_cue": 1, "fog_start": 0.45,
        "ambient": 0.36, "direct": 0.62, "specular": 0.16, "shininess": 45,
        "hash_max": 800, "cartoon_sampling": 14, "cartoon_side_chain_helper": 1,
        "ray_trace_mode": 0, "transparency_mode": 2, "surface_quality": 1,
        "stick_radius": 0.16, "dash_round_ends": 1, "line_smooth": 1,
    },
    "journal_outline": {
        "bg_color": "white", "ray_opaque_background": 1, "antialias": 0,
        "ray_shadows": 0, "ambient_occlusion_mode": 0,
        "depth_cue": 0, "ambient": 0.62, "direct": 0.38, "specular": 0.0,
        "hash_max": 800, "cartoon_sampling": 14, "cartoon_side_chain_helper": 1,
        "ray_trace_mode": 3, "ray_trace_gain": 0.22,
        "ray_trace_color": [0.16, 0.17, 0.20],
        "surface_quality": 1, "stick_radius": 0.16, "dash_round_ends": 1,
    },
}

# 6×6×6 = 216 色，剔除纯黑 (0,0,0) 与纯白 (255,255,255) -> 214 个高区分度标记色
_MARKER_COLORS: list[tuple[int, int, int]] = [
    (r, g, b)
    for r in (255, 0, 204, 51, 153, 102)
    for g in (0, 255, 51, 204, 102, 153)
    for b in (0, 255, 204, 51, 153, 102)
    if not (r == 0 and g == 0 and b == 0) and not (r == 255 and g == 255 and b == 255)
]

_RESI_RE = re.compile(r"^(-?\d+)\s*([A-Za-z]*)$")


# ------------------------------------------------------------------ 基础工具

def _hex_rgb(h: str) -> list[float]:
    h = h.lstrip("#")
    return [int(h[i:i + 2], 16) / 255.0 for i in (0, 2, 4)]


def _parse_resi(s) -> tuple[int, str]:
    txt = str(s).strip()
    m = _RESI_RE.match(txt)
    if m:
        return int(m.group(1)), m.group(2)
    return 0, txt


def _atoms(sel: str) -> list:
    return list(cmd.get_model(sel, 1).atom)


def _xyz(atoms) -> np.ndarray:
    return np.array([a.coord for a in atoms], dtype=np.float64)


def _elem(a) -> str:
    return (getattr(a, "symbol", None) or (a.name[:1] if a.name else "?")).upper()


def _reskey(a) -> tuple:
    return (a.chain, str(a.resi), a.resn)


def _pairs(A: np.ndarray, B: np.ndarray, cutoff: float, chunk: int = 400):
    """yield (i, j, d) 所有 <= cutoff 的原子对，分块避免 O(N^2) 大内存矩阵。"""
    c2 = float(cutoff) ** 2
    for i0 in range(0, len(A), chunk):
        blk = A[i0:i0 + chunk]
        d2 = ((blk[:, None, :] - B[None, :, :]) ** 2).sum(-1)
        ii, jj = np.where(d2 <= c2)
        if len(ii) == 0:
            continue
        d = np.sqrt(d2[ii, jj])
        for k in range(len(ii)):
            yield i0 + int(ii[k]), int(jj[k]), float(d[k])


def _jacobi_smallest_eigvec_3x3(M: list[list[float]]) -> np.ndarray:
    """纯 Python 3×3 实对称矩阵 Jacobi 特征分解，返回最小特征值对应单位特征向量。

    不调用 numpy LAPACK（规避 PyMOL 3.1.0 内置 numpy `svd` 崩溃 `0xc06d007f`）。
    """
    A = [[float(M[i][j]) for j in range(3)] for i in range(3)]
    V = [[1.0 if i == j else 0.0 for j in range(3)] for i in range(3)]
    for _ in range(40):
        # 找最大非对角元素
        p, q, mx = 0, 1, abs(A[0][1])
        for i, j in ((0, 2), (1, 2)):
            val = abs(A[i][j])
            if val > mx:
                p, q, mx = i, j, val
        if mx < 1e-13:
            break
        diff = A[q][q] - A[p][p]
        if abs(diff) < 1e-15:
            theta = math.pi / 4.0
        else:
            theta = 0.5 * math.atan2(2.0 * A[p][q], diff)
        c = math.cos(theta)
        s = math.sin(theta)
        app, aqq, apq = A[p][p], A[q][q], A[p][q]
        A[p][p] = c * c * app - 2.0 * s * c * apq + s * s * aqq
        A[q][q] = s * s * app + 2.0 * s * c * apq + c * c * aqq
        A[p][q] = A[q][p] = 0.0
        for r in range(3):
            if r == p or r == q:
                continue
            arp, arq = A[r][p], A[r][q]
            A[r][p] = A[p][r] = c * arp - s * arq
            A[r][q] = A[q][r] = s * arp + c * arq
        for r in range(3):
            vrp, vrq = V[r][p], V[r][q]
            V[r][p] = c * vrp - s * vrq
            V[r][q] = s * vrp + c * vrq
    k = min(range(3), key=lambda i: A[i][i])
    vec = np.array([V[0][k], V[1][k], V[2][k]], dtype=np.float64)
    ln = math.sqrt(float(vec @ vec))
    return vec / ln if ln > 1e-12 else np.array([0.0, 0.0, 1.0])


def _normal(coords: np.ndarray) -> np.ndarray:
    """最佳拟合平面法向（与原子顺序完全无关，零 LAPACK 依赖）。"""
    c = np.asarray(coords, dtype=np.float64)
    if len(c) < 3:
        return np.array([0.0, 0.0, 1.0])
    c = c - c.mean(0)
    cov = [[float((c[:, i] * c[:, j]).sum()) for j in range(3)] for i in range(3)]
    return _jacobi_smallest_eigvec_3x3(cov)


def _plane_max_dev(coords: np.ndarray, normal: np.ndarray) -> float:
    """环原子偏离拟合平面的最大距离（Å）。真芳环 < 0.05 Å，椅/船式饱和六元环 > 0.12 Å。"""
    c = np.asarray(coords, dtype=np.float64)
    c = c - c.mean(0)
    return float(np.abs(c @ normal).max()) if len(c) else 99.0


def _rings_of(atoms, bonds, max_size: int = 6) -> list[list[int]]:
    """从键表找 5–6 元环（不依赖键级），返回原子下标列表。"""
    adj: dict[int, set] = {}
    for i, j in bonds:
        adj.setdefault(i, set()).add(j)
        adj.setdefault(j, set()).add(i)
    rings: dict[frozenset, list[int]] = {}

    def walk(start, cur, path):
        if len(path) > max_size:
            return
        for nb in adj.get(cur, ()):
            if nb == start and len(path) >= 5:
                rings.setdefault(frozenset(path), list(path))
            elif nb not in path and nb > start:
                walk(start, nb, path + [nb])

    for s in range(len(atoms)):
        walk(s, s, [s])
    return list(rings.values())


def _bonds_of(model, idx_map=None):
    """chempy 3.1.0 的 Bond 用 `.index = [i, j]`（0 基，模型内）。"""
    out = []
    for b in getattr(model, "bond", []) or []:
        i, j = int(b.index[0]), int(b.index[1])
        if idx_map is None:
            out.append((i, j))
        elif i in idx_map and j in idx_map:
            out.append((idx_map[i], idx_map[j]))
    return out


def _bonded_elements(model) -> dict[int, set[str]]:
    """模型内每个原子直接相连的邻原子元素集合（用于排除极性碳）。"""
    ats = list(model.atom)
    nb: dict[int, set[str]] = {}
    for b in getattr(model, "bond", []) or []:
        i, j = int(b.index[0]), int(b.index[1])
        if i < len(ats) and j < len(ats):
            nb.setdefault(i, set()).add(_elem(ats[j]))
            nb.setdefault(j, set()).add(_elem(ats[i]))
    return nb


def _filter_atoms_altloc(atoms: list, policy: str = "per_residue_primary") -> tuple[list, list[dict]]:
    """按 `(chain, resi)` 粒度处理 altloc。

    绝不粗暴全局删除 `alt B`——在 `1K4T` 中 `TTG(C,991)` 独占 `alt='B'`，
    全局删 `B` 会导致查询 `resn TTG` 返回空集。
    仅当**同一 `(chain, resi)`** 内存在多个 altloc 时，保留占据率最高（同占取字母最小）的构象。
    """
    if policy == "all":
        return atoms, []
    by_cr: dict[tuple, dict[str, list]] = {}
    for a in atoms:
        alt = str(getattr(a, "alt", "") or "")
        by_cr.setdefault((a.chain, str(a.resi)), {}).setdefault(alt, []).append(a)
    kept: list = []
    dropped_info: list[dict] = []
    for cr, groups in by_cr.items():
        non_empty = sorted(k for k in groups if k != "")
        if len(non_empty) <= 1:
            for lst in groups.values():
                kept.extend(lst)
            continue
        # 同一残基存在多个非空 altloc -> 选平均占据率最高者（平手取字母靠前）
        def score(letter: str):
            qs = [float(getattr(x, "q", 1.0)) for x in groups[letter]]
            return (-sum(qs) / max(1, len(qs)), letter)

        best = min(non_empty, key=score)
        kept.extend(groups.get("", []))
        kept.extend(groups[best])
        dropped = [L for L in non_empty if L != best]
        dropped_info.append({"chain": cr[0], "resi": cr[1], "kept": best, "dropped": dropped})
    return kept, dropped_info


# ------------------------------------------------------------------ 载入 + 审计

def load(struct: str, name: str = "obj", keep: str = "polymer or hetatm",
         drop_water: bool = True, drop_additives: bool = False):
    src = str(struct)
    if name in cmd.get_names("objects"):
        cmd.delete(name)
    if len(src) == 4 and src.isalnum() and not os.path.exists(src):
        cmd.fetch(src, name, async_=0)
    else:
        cmd.load(src, name)
    if name not in cmd.get_names("objects"):
        raise RuntimeError(f"结构未载入：{src}")
    if drop_water:
        cmd.remove(f"{name} and resn HOH+WAT+DOD+H2O")
    if drop_additives:
        cmd.remove(f"{name} and (resn PG4+SO4+EDO+GOL+PEG+ACT+CL+NA+MG+ZN+CA)")
    return name


def audit(cfg: dict) -> dict:
    """结构 QC。先统计原始水/氢数量，再按参数做过滤，所有数字可对质。"""
    drop_water = bool(cfg.get("drop_water", True))
    drop_additives = bool(cfg.get("drop_additives", False))
    name = load(cfg["struct"], cfg.get("name", "obj"),
                drop_water=False, drop_additives=False)
    raw_water_count = int(cmd.count_atoms(f"{name} and resn HOH+WAT+DOD+H2O"))
    raw_h_count = int(cmd.count_atoms(f"{name} and elem H"))
    if drop_water:
        cmd.remove(f"{name} and resn HOH+WAT+DOD+H2O")
    if drop_additives:
        cmd.remove(f"{name} and (resn PG4+SO4+EDO+GOL+PEG+ACT+CL+NA+MG+ZN+CA)")

    all_atoms = _atoms("all")
    res_atoms: dict[tuple, list] = {}
    for a in all_atoms:
        res_atoms.setdefault(_reskey(a), []).append(a)

    # altloc 分组
    alt_groups = []
    for k, ats in res_atoms.items():
        letters = sorted({str(getattr(x, "alt", "") or "") for x in ats} - {""})
        if letters:
            alt_groups.append({
                "residue": f"{k[2]}{k[1]}({k[0]})", "altlocs": letters,
                "atoms_per_alt": {L: sum(1 for x in ats if str(getattr(x, "alt", "")) == L)
                                  for L in letters},
                "occupancy": sorted({round(float(getattr(x, "q", 1.0)), 2) for x in ats}),
            })

    # 重叠杂原子（同一配体多构象/重复建模）
    het = {}
    for k, ats in res_atoms.items():
        if k[2] not in AA20 and k[2] not in NUCLEIC and k[2] not in WATER:
            het[k] = _xyz(ats)
    overlaps = []
    keys = list(het)
    for i in range(len(keys)):
        for j in range(i + 1, len(keys)):
            A, B = het[keys[i]], het[keys[j]]
            if len(A) == 0 or len(B) == 0:
                continue
            d2 = ((A[:, None, :] - B[None, :, :]) ** 2).sum(-1)
            dmin = float(np.sqrt(d2.min()))
            if dmin < 1.0:
                overlaps.append({
                    "a": f"{keys[i][2]}{keys[i][1]}({keys[i][0]})",
                    "b": f"{keys[j][2]}{keys[j][1]}({keys[j][0]})",
                    "min_atom_distance": round(dmin, 2),
                    "note": "同一配体的多个构象（或重复建模）——出图前必须显式决定画哪一个",
                })

    # 缺主链原子 / 断链（兼容插入码 100A）
    missing, breaks = [], []
    for k, ats in sorted(res_atoms.items(), key=lambda kv: (kv[0][0], _parse_resi(kv[0][1]), kv[0][2])):
        if k[2] in AA20:
            names = {x.name for x in ats}
            lack = [n for n in ("N", "CA", "C", "O") if n not in names]
            if lack:
                missing.append({"residue": f"{k[2]}{k[1]}({k[0]})", "missing": lack})
    chain_ca: dict[str, list] = {}
    for a in all_atoms:
        if a.name == "CA" and a.resn in AA20:
            chain_ca.setdefault(a.chain, []).append((_parse_resi(a.resi), str(a.resi), a.coord))
    for ch, lst in chain_ca.items():
        lst.sort(key=lambda t: t[0])
        for (_, r1, c1), (_, r2, c2) in zip(lst, lst[1:]):
            d = math.dist(c1, c2)
            if d > 4.5:
                breaks.append({"chain": ch, "between": [r1, r2], "ca_distance": round(d, 1)})

    nonstd = sorted({f"{k[2]}{k[1]}({k[0]})" for k in res_atoms
                     if k[2] not in AA20 and k[2] not in NUCLEIC and k[2] not in WATER})

    ligands = []
    for k in het:
        ats = res_atoms[k]
        ligands.append({
            "residue": f"{k[2]}{k[1]}({k[0]})", "n_atoms": len(ats),
            "hetatm": bool(getattr(ats[0], "hetatm", 0)),
            "center": [round(float(x), 2) for x in _xyz(ats).mean(0)],
            "occupancy": sorted({round(float(getattr(x, "q", 1.0)), 2) for x in ats}),
        })

    return {
        "ok": True,
        "chains": cmd.get_chains("polymer"),
        "n_atoms": len(all_atoms),
        "n_residues": len(res_atoms),
        "n_hydrogens": raw_h_count,
        "water_count": raw_water_count,
        "water_dropped": drop_water,
        "altloc_groups": alt_groups,
        "overlapping_het": overlaps,
        "missing_backbone": missing[:40],
        "chain_breaks": breaks[:20],
        "nonstandard_residues": nonstd,
        "ligands": ligands,
        "verdict": _audit_verdict(alt_groups, overlaps, missing, breaks),
    }


def _audit_verdict(alt, over, missing, breaks) -> list[str]:
    out = []
    if over:
        out.append(f"有 {len(over)} 组重叠杂原子 → 出图前必须选构象")
    if alt:
        out.append(f"有 {len(alt)} 个残基带 altloc → 棒图/表面默认会叠画，需显式 alt 选择")
    if missing:
        out.append(f"有 {len(missing)} 个残基缺主链原子（多为无序区）")
    if breaks:
        out.append(f"有 {len(breaks)} 处 CA–CA > 4.5 Å 的断链")
    return out


# ------------------------------------------------------------------ 相互作用

def _is_charged_pair(ai, bj, lig_typing: dict | None = None) -> bool:
    """严格盐桥判据：蛋白侧限定带电侧链原子；配体侧优先用 RDKit 分型。"""
    def charge_of(a) -> int:
        resn, nm = a.resn, a.name
        if resn in NEG_ATOMS and nm in NEG_ATOMS[resn]:
            return -1
        if resn in POS_ATOMS and nm in POS_ATOMS[resn]:
            return +1
        if lig_typing and (not lig_typing.get("resn") or lig_typing.get("resn") == resn):
            if nm in (lig_typing.get("pos_atoms") or ()):
                return +1
            if nm in (lig_typing.get("neg_atoms") or ()):
                return -1
        return 0

    ca, cb = charge_of(ai), charge_of(bj)
    return (ca * cb) < 0


def _is_nonpolar_carbon(atom, idx: int, nb_map: dict[int, set[str]], lig_typing: dict | None = None) -> bool:
    if _elem(atom) != "C":
        return False
    if lig_typing and (not lig_typing.get("resn") or lig_typing.get("resn") == atom.resn):
        if atom.name in (lig_typing.get("polar_carbons") or ()):
            return False
    neighbors = nb_map.get(idx, set())
    # 直接键连 N/O/F 的碳视作极性碳（羰基/酰胺/羧基/羟基碳等）
    return not bool(neighbors & {"N", "O", "F"})


def _calc_hbond_angle(donor_xyz: np.ndarray, h_xyz: np.ndarray, acc_xyz: np.ndarray) -> float:
    v1 = donor_xyz - h_xyz
    v2 = acc_xyz - h_xyz
    n1 = float(np.linalg.norm(v1))
    n2 = float(np.linalg.norm(v2))
    if n1 < 1e-6 or n2 < 1e-6:
        return 0.0
    cos_a = max(-1.0, min(1.0, float(np.dot(v1, v2) / (n1 * n2))))
    return math.degrees(math.acos(cos_a))


def _rings_of_model(model, side: str, lig_typing: dict | None = None,
                    max_plane_dev: float = 0.05) -> tuple[list[tuple], str]:
    """提取模型环系：(label, reskey, side, centroid, normal)。

    返回 `(rings, mode)`，其中 `mode` 为 `rdkit_exact` / `planar_ring_heuristic` / `standard_only`。
    """
    out = []
    pos_atoms = list(model.atom)
    bonds = [(int(b.index[0]), int(b.index[1])) for b in getattr(model, "bond", []) or []]
    res_pos: dict[tuple, list[int]] = {}
    for n, a in enumerate(pos_atoms):
        res_pos.setdefault(_reskey(a), []).append(n)
    mode = "standard_only"
    for k, plist in res_pos.items():
        if k[2] in WATER:
            continue
        known = ARO_RINGS.get(k[2])
        if known:
            by_name = {pos_atoms[p].name: pos_atoms[p] for p in plist}
            for ring in known:
                picked = [by_name[nm] for nm in ring if nm in by_name]
                if len(picked) >= 5:
                    c = _xyz(picked)
                    out.append((f"{k[2]}{k[1]}({k[0]})", k, side, c.mean(0), _normal(c)))
            continue
        if k[2] in NUCLEIC:
            continue
        # 配体 / 非标准残基：优先用 RDKit 精确芳香环
        if lig_typing and lig_typing.get("aromatic_rings") and (
            not lig_typing.get("resn") or lig_typing.get("resn") == k[2]
        ):
            by_name = {pos_atoms[p].name: pos_atoms[p] for p in plist}
            used_exact = False
            for r_names in lig_typing["aromatic_rings"]:
                picked = [by_name[nm] for nm in r_names if nm in by_name]
                if len(picked) >= 5:
                    c = _xyz(picked)
                    out.append((f"{k[2]}{k[1]}({k[0]})环", k, side, c.mean(0), _normal(c)))
                    used_exact = True
            if used_exact:
                mode = "rdkit_exact"
                continue
        # 回退：拓扑环 + 严格共面性筛除椅/船式饱和六元环
        ps = set(plist)
        local = {p: n for n, p in enumerate(plist)}
        sub_atoms = [pos_atoms[p] for p in plist]
        sub_bonds = [(local[i], local[j]) for i, j in bonds if i in ps and j in ps]
        for ring in _rings_of(sub_atoms, sub_bonds, 6):
            if len(ring) < 5:
                continue
            c = _xyz([sub_atoms[n] for n in ring])
            nrm = _normal(c)
            if _plane_max_dev(c, nrm) <= max_plane_dev:
                out.append((f"{k[2]}{k[1]}({k[0]})环", k, side, c.mean(0), nrm))
                if mode == "standard_only":
                    mode = "planar_ring_heuristic"
    return out, mode


def interactions(cfg: dict) -> dict:
    """两选择集之间的精确相互作用分类（独立多标签判定，按残基聚合）。"""
    name = load(cfg["struct"], cfg.get("name", "obj"),
                drop_water=cfg.get("drop_water", False),
                drop_additives=cfg.get("drop_additives", False))
    sel1, sel2 = cfg["sel1"], cfg["sel2"]
    cutoff = float(cfg.get("cutoff", 4.0))
    pi_cutoff = float(cfg.get("pi_cutoff", 4.5))
    max_res = int(cfg.get("max_residues", 200))
    altloc_policy = cfg.get("altloc", "per_residue_primary")
    lig_typing = cfg.get("ligand_typing")

    model_a = cmd.get_model(sel1, 1)
    model_b = cmd.get_model(sel2, 1)
    A_raw = list(model_a.atom)
    B_raw = list(model_b.atom)
    if not A_raw or not B_raw:
        return {"ok": False, "error": f"选择集为空：{sel1}={len(A_raw)} / {sel2}={len(B_raw)}"}

    # 按残基粒度过滤 altloc（保存原始下标以匹配 bond map）
    A, alt_drop_a = _filter_atoms_altloc(A_raw, altloc_policy)
    B, alt_drop_b = _filter_atoms_altloc(B_raw, altloc_policy)
    nb_a_raw = _bonded_elements(model_a)
    nb_b_raw = _bonded_elements(model_b)
    id_a = {id(a): idx for idx, a in enumerate(A_raw)}
    id_b = {id(b): idx for idx, b in enumerate(B_raw)}
    nb_a = {i: nb_a_raw.get(id_a[id(a)], set()) for i, a in enumerate(A)}
    nb_b = {j: nb_b_raw.get(id_b[id(b)], set()) for j, b in enumerate(B)}

    # 检测是否含氢原子以生成动态 caveat 与氢键角度判据
    n_h = int(cmd.count_atoms(f"{name} and elem H"))
    has_h = n_h > 0
    if has_h:
        # 记录每个重原子连接的氢原子坐标（仅当选择集包含氢时有效）
        h_of_a: dict[int, list[np.ndarray]] = {}
        h_of_b: dict[int, list[np.ndarray]] = {}
        for br in getattr(model_a, "bond", []) or []:
            u, v = int(br.index[0]), int(br.index[1])
            if _elem(A_raw[u]) == "H" and _elem(A_raw[v]) in ("N", "O"):
                h_of_a.setdefault(id(A_raw[v]), []).append(np.array(A_raw[u].coord, dtype=np.float64))
            elif _elem(A_raw[v]) == "H" and _elem(A_raw[u]) in ("N", "O"):
                h_of_a.setdefault(id(A_raw[u]), []).append(np.array(A_raw[v].coord, dtype=np.float64))
        for br in getattr(model_b, "bond", []) or []:
            u, v = int(br.index[0]), int(br.index[1])
            if _elem(B_raw[u]) == "H" and _elem(B_raw[v]) in ("N", "O"):
                h_of_b.setdefault(id(B_raw[v]), []).append(np.array(B_raw[u].coord, dtype=np.float64))
            elif _elem(B_raw[v]) == "H" and _elem(B_raw[u]) in ("N", "O"):
                h_of_b.setdefault(id(B_raw[u]), []).append(np.array(B_raw[v].coord, dtype=np.float64))
    else:
        h_of_a, h_of_b = {}, {}

    # 仅重原子进入距离矩阵
    A_hv = [(i, a) for i, a in enumerate(A) if _elem(a) != "H"]
    B_hv = [(j, b) for j, b in enumerate(B) if _elem(b) != "H"]
    xa = np.array([a.coord for _, a in A_hv], dtype=np.float64)
    xb = np.array([b.coord for _, b in B_hv], dtype=np.float64)
    ea = [_elem(a) for _, a in A_hv]
    eb = [_elem(b) for _, b in B_hv]

    agg: dict[tuple, dict] = {}
    covalent: list[dict] = []
    pair_records: list[dict] = []
    pol = hb_count = salt = hydro = 0

    def touch(ia, jb, d, kind):
        ai, bj = A[ia], B[jb]
        k = (bj.chain, str(bj.resi), bj.resn)
        rec = agg.setdefault(k, {"chain": bj.chain, "resi": str(bj.resi), "resn": bj.resn,
                                 "types": set(), "min_dist": 99.0, "n": 0, "pairs": []})
        rec["types"].add(kind)
        rec["n"] += 1
        if d < rec["min_dist"]:
            rec["min_dist"] = d
        entry = {
            "a": f"{ai.resn}{ai.resi}:{ai.name}",
            "b": f"{bj.resn}{bj.resi}:{bj.name}",
            "dist": round(d, 2),
            "type": kind,
        }
        if len(rec["pairs"]) < 6:
            rec["pairs"].append(entry)
        if len(pair_records) < 120:
            pair_records.append({
                "kind": kind,
                "a": {"label": entry["a"], "xyz": [round(float(v), 3) for v in ai.coord]},
                "b": {"label": entry["b"], "xyz": [round(float(v), 3) for v in bj.coord]},
                "dist": round(d, 2),
            })

    for hi, hj, d in _pairs(xa, xb, cutoff):
        ia, ai = A_hv[hi]
        jb, bj = B_hv[hj]
        if _reskey(ai) == _reskey(bj):
            continue
        if d < 1.9:
            covalent.append({
                "a": f"{ai.resn}{ai.resi}({ai.chain}):{ai.name}",
                "b": f"{bj.resn}{bj.resi}({bj.chain}):{bj.name}",
                "dist": round(d, 3),
                "note": "距离小于 1.9 Å，按共价键/异常碰撞处理，必须显式说明",
            })
            touch(ia, jb, d, "covalent")
            continue

        # 独立多标签判定（禁止 elif 吞并）
        is_no = ({ea[hi], eb[hj]} in ({"N", "O"}, {"O", "O"}, {"N", "N"}))
        if is_no and d <= 3.5:
            if has_h:
                pa = np.array(ai.coord, dtype=np.float64)
                pb = np.array(bj.coord, dtype=np.float64)
                best_ang = 0.0
                for hx in h_of_a.get(id(ai), ()):
                    best_ang = max(best_ang, _calc_hbond_angle(pa, hx, pb))
                for hx in h_of_b.get(id(bj), ()):
                    best_ang = max(best_ang, _calc_hbond_angle(pb, hx, pa))
                if best_ang >= 120.0:
                    hb_count += 1
                    touch(ia, jb, d, "hbond")
                else:
                    pol += 1
                    touch(ia, jb, d, "polar")
            else:
                pol += 1
                touch(ia, jb, d, "polar")

        if d <= 4.0 and _is_charged_pair(ai, bj, lig_typing=lig_typing):
            salt += 1
            touch(ia, jb, d, "salt_bridge")

        if (d <= 4.0
                and _is_nonpolar_carbon(ai, ia, nb_a, lig_typing=lig_typing)
                and _is_nonpolar_carbon(bj, jb, nb_b, lig_typing=lig_typing)):
            hydro += 1
            touch(ia, jb, d, "hydrophobic")

    # π 体系：仅在异侧之间配对，并基于 Jacobi 法向计算平面夹角
    rings_a, mode_a = _rings_of_model(model_a, "sel1", lig_typing=lig_typing)
    rings_b, mode_b = _rings_of_model(model_b, "sel2", lig_typing=lig_typing)
    arom = rings_a + rings_b
    ring_mode = (
        "rdkit_exact" if "rdkit_exact" in (mode_a, mode_b)
        else ("planar_ring_heuristic" if "planar_ring_heuristic" in (mode_a, mode_b) else "standard_only")
    )

    def touch_key(key, d, kind, note="", c_from=None, c_to=None):
        rec = agg.setdefault(key, {"chain": key[0], "resi": str(key[1]), "resn": key[2],
                                   "types": set(), "min_dist": 99.0, "n": 0, "pairs": []})
        rec["types"].add(kind)
        rec["n"] += 1
        rec["min_dist"] = min(rec["min_dist"], d)
        if note and len(rec["pairs"]) < 6:
            rec["pairs"].append({"a": note, "b": f"{key[2]}{key[1]}", "dist": round(d, 2), "type": kind})
        if c_from is not None and c_to is not None and len(pair_records) < 120:
            pair_records.append({
                "kind": kind,
                "a": {"label": note or f"{key[2]}{key[1]}", "xyz": [round(float(v), 3) for v in c_from]},
                "b": {"label": f"{key[2]}{key[1]}", "xyz": [round(float(v), 3) for v in c_to]},
                "dist": round(d, 2),
            })
        return rec

    pipi = picat = 0
    for i in range(len(arom)):
        for j in range(i + 1, len(arom)):
            la, ka, sa, ca, na = arom[i]
            lb, kb, sb, cb, nb = arom[j]
            if sa == sb or ka == kb:
                continue
            d = float(np.linalg.norm(ca - cb))
            if d > pi_cutoff:
                continue
            ang = math.degrees(math.acos(min(1.0, abs(float(np.dot(na, nb))))))
            geom = "parallel" if ang < 30 else ("T-shaped" if ang > 55 else "tilted")
            pipi += 1
            partner, key, c_from, c_to = (lb, ka, cb, ca) if sa == "sel2" else (la, kb, ca, cb)
            touch_key(key, d, "pi_pi", f"{partner} 环心⊥{ang:.0f}°({geom})", c_from, c_to)

    # π–阳离子：芳环中心 ↔ 异侧 Arg CZ / Lys NZ / RDKit 正电氮
    def _cations(atoms_list):
        out = []
        for a in atoms_list:
            if (a.resn == "ARG" and a.name == "CZ") or (a.resn == "LYS" and a.name == "NZ"):
                out.append((a, np.array(a.coord, dtype=np.float64)))
            elif lig_typing and a.name in (lig_typing.get("pos_atoms") or ()):
                out.append((a, np.array(a.coord, dtype=np.float64)))
        return out

    cation_a = _cations(A)
    cation_b = _cations(B)
    for la, ka, sa, ca, _ in arom:
        for atom, pos in (cation_b if sa == "sel1" else cation_a):
            d = float(np.linalg.norm(ca - pos))
            if d <= 5.0:
                picat += 1
                key = (atom.chain, str(atom.resi), atom.resn) if sa == "sel1" else ka
                touch_key(key, d, "pi_cation", f"{la} 环心–{atom.resn}{atom.resi}:{atom.name}", ca, pos)

    residues = []
    for rec in agg.values():
        rec["types"] = sorted(rec["types"])
        rec["min_dist"] = round(rec["min_dist"], 2)
        rec["label"] = f"{rec['resn']}{rec['resi']}"
        residues.append(rec)
    residues.sort(key=lambda r: r["min_dist"])

    struct_stem = Path(str(cfg["struct"])).name
    if has_h:
        caveat = f"{struct_stem} 含 {n_h} 个氢原子：D–H···A ≥ 120° 且重原子 ≤ 3.5 Å 计为 hbond，其余计为 polar。"
    else:
        caveat = f"{struct_stem} 无氢原子：极性接触按 N/O ≤ 3.5 Å 计，命名用『极性接触(polar)』而非『氢键』；角度不可判。"
    if ring_mode == "planar_ring_heuristic":
        caveat += " 配体环系未提供 SDF/SMILES，已按共面性(≤0.05 Å)启发式筛选芳环（可能仍混入平面非芳环）。"
    if alt_drop_a or alt_drop_b:
        caveat += f" 已按残基粒度保留主 altloc（过滤 {len(alt_drop_a) + len(alt_drop_b)} 个多构象残基的次要构象）。"

    counts = {
        "polar": pol,
        "salt_bridge": salt,
        "hydrophobic": hydro,
        "pi_pi": pipi,
        "pi_cation": picat,
        "covalent": len(covalent),
    }
    if has_h:
        counts["hbond"] = hb_count

    return {
        "ok": True,
        "sel1": sel1, "sel2": sel2, "cutoff": cutoff, "pi_cutoff": pi_cutoff,
        "n_atoms": {"sel1": len(A_hv), "sel2": len(B_hv)},
        "n_hydrogens": n_h,
        "ring_typing_mode": ring_mode,
        "altloc_policy": altloc_policy,
        "altloc_filtered": alt_drop_a + alt_drop_b,
        "counts": counts,
        "covalent": covalent[:10],
        "residues": residues[:max_res],
        "interaction_pairs": pair_records,
        "caveat": caveat,
    }


# ------------------------------------------------------------------ 位点

def site(cfg: dict) -> dict:
    """配体周边残基表（谁在口袋、多远、什么作用）。"""
    r = interactions({**cfg, "sel1": cfg["ligand"], "sel2": cfg.get("target", "polymer"),
                      "cutoff": cfg.get("cutoff", 4.5)})
    if not r.get("ok"):
        return r
    return {
        "ok": True,
        "ligand": cfg["ligand"],
        "n_residues": len(r["residues"]),
        "residues": r["residues"],
        "covalent": r["covalent"],
        "counts": r["counts"],
        "ring_typing_mode": r.get("ring_typing_mode"),
        "interaction_pairs": r.get("interaction_pairs", []),
        "labels": [f"{x['label']} {x['min_dist']}Å ({'/'.join(x['types'])})" for x in r["residues"]],
        "caveat": r["caveat"],
    }


# ------------------------------------------------------------------ 导出表面 + 清单数据

def export_surface(cfg: dict) -> dict:
    """导出 PyMOL 原生 SES 分子表面 `.obj`，并返回世界坐标系包围盒供下游校验。"""
    out_obj = Path(cfg["out_obj"])
    out_obj.parent.mkdir(parents=True, exist_ok=True)
    name = load(cfg["struct"], cfg.get("name", "obj"),
                drop_water=cfg.get("drop_water", True),
                drop_additives=cfg.get("drop_additives", False))
    sel = cfg["selection"]
    n_at = int(cmd.count_atoms(sel))
    if n_at == 0:
        return {"ok": False, "error": f"表面选择集为空：{sel}"}
    # 实测：cmd.reset() 会将顶点平移 -scene_origin（在 1K4T 上偏移 37 Å）！
    # 必须将视图矩阵设为单位矩阵且原点归零，PyMOL 导出的 OBJ 顶点才是精确 PDB 世界坐标。
    cmd.set_view([1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0,
                  0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.1, 1000.0, 0.0])
    cmd.hide("everything")
    cmd.set("surface_quality", int(cfg.get("quality", 2)))
    cmd.set("solvent_radius", float(cfg.get("solvent_radius", 1.4)))
    cmd.show("surface", sel)
    lo, hi = _extent_box(sel)
    cmd.save(str(out_obj))
    if not out_obj.exists():
        return {"ok": False, "error": f"OBJ 未落盘：{out_obj}"}

    # 独立解析导出 OBJ 的真实顶点包围盒（验证是否含相机变换）
    xs, ys, zs = [], [], []
    with out_obj.open("r", encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if ln.startswith("v "):
                parts = ln.split()
                if len(parts) >= 4:
                    xs.append(float(parts[1]))
                    ys.append(float(parts[2]))
                    zs.append(float(parts[3]))
    if not xs:
        return {"ok": False, "error": "导出 OBJ 不含顶点（表面可能未生成）"}
    obj_lo = [round(min(xs), 3), round(min(ys), 3), round(min(zs), 3)]
    obj_hi = [round(max(xs), 3), round(max(ys), 3), round(max(zs), 3)]
    atom_lo = [round(float(v), 3) for v in lo]
    atom_hi = [round(float(v), 3) for v in hi]
    obj_c = [(obj_lo[i] + obj_hi[i]) * 0.5 for i in range(3)]
    at_c = [(atom_lo[i] + atom_hi[i]) * 0.5 for i in range(3)]
    shift = round(math.sqrt(sum((obj_c[i] - at_c[i]) ** 2 for i in range(3))), 3)
    return {
        "ok": True,
        "path": str(out_obj),
        "bytes": out_obj.stat().st_size,
        "n_verts": len(xs),
        "n_atoms": n_at,
        "bbox_atoms_angstrom": [atom_lo, atom_hi],
        "bbox_obj_angstrom": [obj_lo, obj_hi],
        "centroid_diff_angstrom": shift,
    }


def save_clean_receptor(cfg: dict) -> dict:
    """导出清洗后的受体 PDB（保留指定 polymer，移除原配体/水，按残基保留主 altloc）。"""
    out_pdb = Path(cfg["out_pdb"])
    out_pdb.parent.mkdir(parents=True, exist_ok=True)
    name = load(cfg["struct"], cfg.get("name", "obj"),
                drop_water=cfg.get("drop_water", True),
                drop_additives=cfg.get("drop_additives", False))
    rm = cfg.get("remove_resn") or []
    if isinstance(rm, str):
        rm = [x.strip() for x in rm.split(",") if x.strip()]
    if rm:
        cmd.remove(f"{name} and resn {'+'.join(rm)}")
    keep_sel = cfg.get("keep_sel", "polymer")
    chains_prot = cmd.get_chains(f"({keep_sel}) and (resn {'+'.join(sorted(AA20))})")
    chains_na = cmd.get_chains(f"({keep_sel}) and (resn {'+'.join(sorted(NUCLEIC))})")
    cmd.save(str(out_pdb), keep_sel)
    return {
        "ok": out_pdb.exists(),
        "path": str(out_pdb),
        "n_atoms": int(cmd.count_atoms(keep_sel)),
        "chains": {"protein": chains_prot, "nucleic": chains_na},
    }


# ------------------------------------------------------------------ 出图

def _apply_style(style: str) -> None:
    s = STYLES.get(style)
    if s is None:
        raise KeyError(f"无此风格: {style}；可选: {sorted(STYLES)}")
    for k, v in s.items():
        if k == "bg_color":
            cmd.bg_color(v)
        else:
            cmd.set(k, v)


def _set_colors(roles: dict[str, str] | None = None) -> dict[str, str]:
    pal = dict(ROLES)
    if roles:
        pal.update(roles)
    for k, v in pal.items():
        cmd.set_color(f"role_{k}", _hex_rgb(v))
    return pal


def _nucleic(sel: str, mode: str = "ribbon") -> None:
    """核酸表示法。默认 ribbon —— 规避 PyMOL 默认的梯子轮辐模式。"""
    if mode == "ribbon":
        cmd.set("cartoon_nucleic_acid_mode", 2, sel)
        cmd.set("cartoon_ladder_mode", 0, sel)
    elif mode == "ladder":
        cmd.set("cartoon_nucleic_acid_mode", 4, sel)
        cmd.set("cartoon_ladder_mode", 1, sel)
        cmd.set("cartoon_ring_mode", 2, sel)
        cmd.set("cartoon_ring_width", 0.9, sel)
    elif mode == "tube":
        cmd.set("cartoon_ladder_mode", 0, sel)
        cmd.set("cartoon_ring_mode", 0, sel)


def figure(cfg: dict) -> dict:
    """声明式出图。支持 `transparent: bool`（透明底供 PPT/海报排版）。"""
    out = Path(cfg["out"])
    w, h = cfg.get("size", [2400, 1800])
    transparent = bool(cfg.get("transparent", False))
    pal = _set_colors(cfg.get("roles"))
    load(cfg["struct"], cfg.get("name", "obj"),
         drop_water=cfg.get("drop_water", True),
         drop_additives=cfg.get("drop_additives", False))
    _apply_style(cfg.get("style", "journal_soft"))
    if transparent:
        cmd.set("ray_opaque_background", 0)
    cmd.hide("everything")
    cmd.viewport(int(w), int(h))

    for oi, ob in enumerate(cfg.get("objects", [])):
        sel = ob["sel"]
        rep = ob.get("rep", "cartoon")
        cmd.show(rep, sel)
        if ob.get("nucleic"):
            _nucleic(sel, ob["nucleic"])
        color = ob.get("color")
        if color:
            cmd.color(f"role_{color}" if color in pal else color, sel)
        if ob.get("c_color"):
            cname = f"lig_c{oi}"
            cmd.set_color(cname, _hex_rgb(ob["c_color"]))
            cmd.color(cname, f"{sel} and elem C")
        if ob.get("radius") is not None:
            cmd.set("stick_radius", float(ob["radius"]), sel)
        if ob.get("transparency") is not None:
            cmd.set("cartoon_transparency", float(ob["transparency"]), sel)
        if ob.get("sphere_scale") is not None:
            cmd.set("sphere_scale", float(ob["sphere_scale"]), sel)
        if ob.get("extra"):
            for c in ob["extra"]:
                cmd.set(c[0], c[1], sel)

    for d in cfg.get("distances", []):
        if cmd.count_atoms(d["a"]) and cmd.count_atoms(d["b"]):
            nm = d.get("name", "meas")
            cmd.delete(nm)
            cmd.distance(nm, d["a"], d["b"])
            cmd.color(f"role_{d.get('color', 'hbond')}", nm)
            cmd.set("dash_radius", 0.05, nm)
            cmd.set("dash_gap", 0.30, nm)
            cmd.set("dash_length", 0.25, nm)
            cmd.hide("labels", nm)
            if d.get("label"):
                cmd.set("label_size", 18, nm)
                cmd.set("label_color", "black", nm)
                cmd.show("labels", nm)

    cam = cfg.get("camera", {})
    focus = cam.get("focus", "all")
    if cam.get("view"):
        cmd.set_view(cam["view"])
        view = list(cmd.get_view())
    else:
        cmd.orient(focus)
        cmd.zoom(focus, float(cam.get("buffer", 0.95)))
        for axis, deg in zip("xyz", cam.get("turn", [0, 0, 0])):
            if deg:
                cmd.turn(axis, deg)
        view = list(cmd.get_view())
        k = float(cam.get("distance_scale", 1.0))
        if k != 1.0:
            eye = np.array(view[9:12], dtype=float)
            org = np.array(view[12:15], dtype=float)
            new_eye = org + (eye - org) * k
            view[9:12] = list(new_eye)
            radius = _radius_of(focus)
            dist = float(np.linalg.norm(new_eye - org))
            view[15] = max(0.1, dist - radius * 1.5)
            view[16] = dist + radius * 1.5
        cmd.set_view(view)
        if cam.get("recenter", True):
            view = _recenter(view, focus)
            cmd.set_view(view)

    cmd.png(str(out), width=int(w), height=int(h), dpi=int(cfg.get("dpi", 300)), ray=1)

    pse = cfg.get("pse")
    if pse:
        try:
            cmd.set_view(view)
            cmd.save(str(pse))
        except Exception:
            pass

    annotations = cfg.get("annotations", [])
    marks = []
    marker_meta = []
    if annotations or cfg.get("scalebar"):
        for idx, a in enumerate(annotations):
            if a.get("anchor"):
                marks.append({"anchor": a["anchor"], "kind": "annotation", "idx": idx})
        sb = cfg.get("scalebar")
        if sb:
            marks.append({"anchor": sb.get("anchor", "all"), "kind": "scalebar_start",
                          "scale": sb.get("length", 10)})
            marks.append({"anchor": sb.get("anchor", "all"), "kind": "scalebar_end", "scale": 0})
        cmd.set_view(view)
        cmd.set("ray_opaque_background", 1)
        cmd.set("depth_cue", 0)
        cmd.set("ambient", 1.0)
        cmd.set("direct", 0.0)
        cmd.set("specular", 0.0)
        cmd.set("ray_shadows", 0)
        cmd.set("ambient_occlusion_mode", 0)
        cmd.set("ray_trace_mode", 0)
        cmd.set("transparency", 1.0, "all")
        cmd.set("cartoon_transparency", 1.0, "all")
        for n, m in enumerate(marks):
            rgb = _MARKER_COLORS[n % len(_MARKER_COLORS)]
            cmd.set_color(f"mk{n}", [c / 255.0 for c in rgb])
            mname = f"mkanchor{n}"
            pos = (_camera_right_offset(view, m["anchor"], m["scale"])
                   if m.get("scale") else _center_of(m["anchor"]))
            cmd.pseudoatom(mname, pos=pos)
            cmd.show("spheres", mname)
            cmd.set("sphere_scale", 0.9, mname)
            cmd.set("transparency", 0.0, mname)
            cmd.color(f"mk{n}", mname)
            marker_meta.append({"i": n, "rgb": list(rgb), "kind": m.get("kind", "annotation"),
                                "idx": m.get("idx")})
        marker_png = str(out.with_name(f"{out.stem}_markers.png"))
        cmd.set_view(view)
        cmd.png(marker_png, width=int(w), height=int(h), dpi=int(cfg.get("dpi", 300)), ray=1)
    else:
        marker_png = None

    return {
        "ok": True, "path": str(out), "marker_png": marker_png,
        "markers": marker_meta, "view": view,
        "size": [int(w), int(h)], "style": cfg.get("style", "journal_soft"),
        "transparent": transparent,
        "n_objects": len(cfg.get("objects", [])),
    }


def _center_of(sel: str) -> list[float]:
    return [float(x) for x in cmd.centerofmass(sel)]


def _extent_box(sel: str) -> tuple[np.ndarray, np.ndarray]:
    ext = cmd.get_extent(sel)
    if isinstance(ext[0], (list, tuple)):
        return np.array(ext[0], dtype=float), np.array(ext[1], dtype=float)
    arr = np.array(ext, dtype=float).reshape(2, 3)
    return arr[0], arr[1]


def _radius_of(sel: str) -> float:
    lo, hi = _extent_box(sel)
    return float(np.linalg.norm(hi - lo)) / 2.0


def _recenter(view: list, focus: str) -> list:
    lo, hi = _extent_box(focus)
    corners = np.array([[x, y, z] for x in (lo[0], hi[0]) for y in (lo[1], hi[1])
                        for z in (lo[2], hi[2])])
    right = np.array(view[0:3], dtype=float)
    up = np.array(view[3:6], dtype=float)
    d = corners - np.array(view[12:15], dtype=float)
    u = d @ right
    v = d @ up
    du = (u.max() + u.min()) / 2.0
    dv = (v.max() + v.min()) / 2.0
    if abs(du) < 0.5 and abs(dv) < 0.5:
        return list(cmd.get_view())
    cmd.translate([-du, -dv, 0.0], camera=1)
    return list(cmd.get_view())


def _camera_right_offset(view, sel, dist: float) -> list[float]:
    right = np.array(view[0:3], dtype=float)
    right /= np.linalg.norm(right) or 1.0
    base = np.array(_center_of(sel), dtype=float)
    return [float(x) for x in (base + right * dist)]
