# -*- coding: utf-8 -*-
"""药物化学轻量辅助层（100% RDKit 离线运行，零重依赖）。

提供两项直接服务论文与分子改构的核心工具：
1. `drug_profile()` — 理化性质、Lipinski Ro5 / Veber 判据、QED、SA Score、PAINS(A/B/C) + Brenk 结构警报，
   可选导出 CSV / Markdown 对照表。
2. `sar_grid()`     — MCS 共同母核 2D 对齐 + 差异取代基彩色高亮对比图，自动叠加理化角标与中文图注。
"""
from __future__ import annotations

import csv
import io
import sys
from pathlib import Path

from rdkit import Chem, RDConfig, RDLogger
from rdkit.Chem import AllChem, Crippen, Descriptors, FilterCatalog, QED, rdFMCS, rdMolDescriptors
from rdkit.Chem.Draw import rdMolDraw2D

from .ligprep import resolve_ligand

RDLogger.DisableLog("rdApp.*")

# 加载 RDKit 内置 Contrib/SA_Score
_SAS = None


def _get_sascorer():
    global _SAS
    if _SAS is not None:
        return _SAS
    sa_dir = Path(RDConfig.RDContribDir) / "SA_Score"
    if sa_dir.exists() and str(sa_dir) not in sys.path:
        sys.path.insert(0, str(sa_dir))
    import sascorer  # type: ignore

    _SAS = sascorer
    return _SAS


_PAINS_CATALOG = None
_BRENK_CATALOG = None


def _get_catalogs():
    global _PAINS_CATALOG, _BRENK_CATALOG
    if _PAINS_CATALOG is None:
        p = FilterCatalog.FilterCatalogParams()
        p.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS_A)
        p.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS_B)
        p.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS_C)
        _PAINS_CATALOG = FilterCatalog.FilterCatalog(p)
    if _BRENK_CATALOG is None:
        b = FilterCatalog.FilterCatalogParams()
        b.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
        _BRENK_CATALOG = FilterCatalog.FilterCatalog(b)
    return _PAINS_CATALOG, _BRENK_CATALOG


def _resolve_entry(item: dict | str, offline: bool = True) -> tuple[str, Chem.Mol, dict]:
    if isinstance(item, str):
        info = resolve_ligand(name=item, offline=offline)
    else:
        info = resolve_ligand(
            name=item.get("name"),
            smiles=item.get("smiles"),
            sdf_path=item.get("sdf_path"),
            offline=offline,
        )
    m = Chem.MolFromSmiles(info["smiles"])
    if m is None:
        raise ValueError(f"无法解析分子：{item}")
    return info["name"], m, info


def drug_profile(
    molecules: list[dict | str],
    export_csv: str | None = None,
    export_md: str | None = None,
    offline: bool = True,
) -> dict:
    """批量成药性体检与结构预警（Ro5 / Veber / QED / SA Score / PAINS / Brenk）。"""
    pains_cat, brenk_cat = _get_catalogs()
    sas = _get_sascorer()

    results = []
    for item in molecules:
        label, m, info = _resolve_entry(item, offline=offline)
        mw = round(Descriptors.MolWt(m), 2)
        clogp = round(Crippen.MolLogP(m), 2)
        tpsa = round(rdMolDescriptors.CalcTPSA(m), 2)
        hbd = int(rdMolDescriptors.CalcNumHBD(m))
        hba = int(rdMolDescriptors.CalcNumHBA(m))
        rot = int(rdMolDescriptors.CalcNumRotatableBonds(m))
        arom_rings = int(rdMolDescriptors.CalcNumAromaticRings(m))
        fsp3 = round(rdMolDescriptors.CalcFractionCSP3(m), 3)
        qed_val = round(float(QED.qed(m)), 3)
        sa_val = round(float(sas.calculateScore(m)), 2)

        ro5_violations = []
        if mw > 500:
            ro5_violations.append(f"MW={mw}>500")
        if clogp > 5:
            ro5_violations.append(f"cLogP={clogp}>5")
        if hbd > 5:
            ro5_violations.append(f"HBD={hbd}>5")
        if hba > 10:
            ro5_violations.append(f"HBA={hba}>10")

        veber_ok = (rot <= 10 and tpsa <= 140)
        pains_hits = [e.GetDescription() for e in pains_cat.GetMatches(m)]
        brenk_hits = [e.GetDescription() for e in brenk_cat.GetMatches(m)]

        results.append({
            "name": label,
            "formula": rdMolDescriptors.CalcMolFormula(m),
            "inchikey": Chem.MolToInchiKey(m),
            "canonical_smiles": Chem.MolToSmiles(m),
            "mw": mw,
            "clogp": clogp,
            "tpsa": tpsa,
            "hbd": hbd,
            "hba": hba,
            "rotatable_bonds": rot,
            "aromatic_rings": arom_rings,
            "fsp3": fsp3,
            "qed": qed_val,
            "sa_score": sa_val,
            "ro5_violations": len(ro5_violations),
            "ro5_detail": ro5_violations,
            "veber_pass": veber_ok,
            "pains_alerts": pains_hits,
            "brenk_alerts": brenk_hits[:10],
            "brenk_count": len(brenk_hits),
        })

    if export_csv:
        cp = Path(export_csv)
        cp.parent.mkdir(parents=True, exist_ok=True)
        fields = [
            "name", "formula", "mw", "clogp", "tpsa", "hbd", "hba",
            "rotatable_bonds", "aromatic_rings", "fsp3", "qed", "sa_score",
            "ro5_violations", "veber_pass", "pains_alerts", "brenk_count", "inchikey",
        ]
        with cp.open("w", encoding="utf-8-sig", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
            w.writeheader()
            for row in results:
                r2 = dict(row)
                r2["pains_alerts"] = "; ".join(r2["pains_alerts"])
                w.writerow(r2)

    if export_md:
        mp = Path(export_md)
        mp.parent.mkdir(parents=True, exist_ok=True)
        lines = [
            "| 分子 | 分子式 | MW | cLogP | TPSA | HBD/HBA | QED | SA | Ro5 违例 | Veber | PAINS | Brenk |",
            "|---|---|---:|---:|---:|---:|---:|---:|---:|---|---|---:|",
        ]
        for r in results:
            pa = "无" if not r["pains_alerts"] else ", ".join(r["pains_alerts"][:2])
            lines.append(
                f"| {r['name']} | {r['formula']} | {r['mw']:.2f} | {r['clogp']:.2f} | {r['tpsa']:.1f} "
                f"| {r['hbd']}/{r['hba']} | {r['qed']:.3f} | {r['sa_score']:.2f} "
                f"| {r['ro5_violations']} | {'✓' if r['veber_pass'] else '✗'} | {pa} | {r['brenk_count']} |"
            )
        mp.write_text("\n".join(lines) + "\n", encoding="utf-8")

    return {
        "ok": True,
        "count": len(results),
        "results": results,
        "csv": export_csv,
        "md": export_md,
        "note": "QED 范围 0–1（越高越像成药分子）；SA Score 范围 1–10（越低越易合成）。",
    }


def sar_grid(
    molecules: list[dict | str],
    out_png: str,
    cols: int | None = None,
    cell: tuple[int, int] = (920, 680),
    caption: str | None = None,
    highlight_colors: list[tuple[float, float, float]] | None = None,
    offline: bool = True,
) -> dict:
    """MCS 母核 2D 对齐 + 差异取代基彩色高亮对比图（附理化指标角标）。"""
    from PIL import Image, ImageDraw

    from .annotate import font

    if len(molecules) < 2:
        raise ValueError("sar_grid 至少需要 2 个分子以提取共同母核")

    entries = [_resolve_entry(x, offline=offline) for x in molecules]
    mols = [m for _, m, _ in entries]
    names = [nm for nm, _, _ in entries]

    # 1) 提取共同母核 MCS 并生成统一 2D 坐标模板
    mcs = rdFMCS.FindMCS(
        mols,
        atomCompare=rdFMCS.AtomCompare.CompareElements,
        bondCompare=rdFMCS.BondCompare.CompareAny,
        ringMatchesRingOnly=True,
        completeRingsOnly=True,
        timeout=20,
    )
    core = Chem.MolFromSmarts(mcs.smartsString) if mcs.numAtoms >= 5 else None
    if core is not None:
        AllChem.Compute2DCoords(core)

    palette = highlight_colors or [
        (0.90, 0.36, 0.25),  # 珊瑚红
        (0.18, 0.62, 0.45),  # 青绿
        (0.22, 0.47, 0.80),  # 钢蓝
        (0.85, 0.56, 0.16),  # 琥珀橙
        (0.55, 0.34, 0.72),  # 紫
    ]
    sas = _get_sascorer()
    cw, ch = cell
    tiles = []
    meta = []

    for i, (nm, m, _) in enumerate(entries):
        m_draw = Chem.Mol(m)
        hi_atoms: list[int] = []
        hi_bonds: list[int] = []
        if core is not None:
            try:
                AllChem.GenerateDepictionMatching2DStructure(m_draw, core)
            except Exception:
                AllChem.Compute2DCoords(m_draw)
            match = m_draw.GetSubstructMatch(core)
            if match:
                mset = set(match)
                hi_atoms = [a.GetIdx() for a in m_draw.GetAtoms() if a.GetIdx() not in mset]
                hi_bonds = [
                    b.GetIdx() for b in m_draw.GetBonds()
                    if b.GetBeginAtomIdx() not in mset or b.GetEndAtomIdx() not in mset
                ]
        else:
            AllChem.Compute2DCoords(m_draw)

        col = palette[i % len(palette)]
        atom_cols = {idx: col for idx in hi_atoms}
        bond_cols = {idx: col for idx in hi_bonds}

        d = rdMolDraw2D.MolDraw2DCairo(cw, ch)
        opts = d.drawOptions()
        opts.bondLineWidth = 3
        opts.baseFontSize = 0.82
        opts.padding = 0.16
        opts.highlightRadius = 0.32
        opts.highlightBondWidthMultiplier = 10
        rdMolDraw2D.PrepareAndDrawMolecule(
            d, m_draw,
            highlightAtoms=hi_atoms,
            highlightAtomColors=atom_cols,
            highlightBonds=hi_bonds,
            highlightBondColors=bond_cols,
        )
        d.FinishDrawing()
        tile = Image.open(io.BytesIO(d.GetDrawingText())).convert("RGB")

        mw = Descriptors.MolWt(m)
        clogp = Crippen.MolLogP(m)
        qed_v = QED.qed(m)
        sa_v = sas.calculateScore(m)
        tiles.append((tile, nm, f"MW {mw:.1f}  |  cLogP {clogp:.2f}  |  QED {qed_v:.2f}  |  SA {sa_v:.2f}"))
        meta.append({
            "name": nm,
            "n_diff_atoms": len(hi_atoms),
            "n_diff_bonds": len(hi_bonds),
            "mw": round(mw, 2),
            "clogp": round(clogp, 2),
            "qed": round(qed_v, 3),
            "sa_score": round(sa_v, 2),
        })

    n_cols = cols or min(len(tiles), 3)
    n_rows = (len(tiles) + n_cols - 1) // n_cols
    legend_h = 96
    gap = 20
    W = cw * n_cols + gap * (n_cols - 1)
    H = (ch + legend_h) * n_rows + gap * (n_rows - 1)
    canvas = Image.new("RGB", (W, H), "#FFFFFF")
    dr = ImageDraw.Draw(canvas)
    f_title = font(32)
    f_sub = font(24)

    for idx, (tile, nm, stats) in enumerate(tiles):
        r, c = divmod(idx, n_cols)
        x = c * (cw + gap)
        y = r * (ch + legend_h + gap)
        canvas.paste(tile, (x, y))
        dr.text((x + cw // 2, y + ch + 10), nm, font=f_title, fill="#1E242B", anchor="ma")
        dr.text((x + cw // 2, y + ch + 52), stats, font=f_sub, fill="#5D6770", anchor="ma")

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
        lh = 38
        out = Image.new("RGB", (W, H + len(lines) * lh + pad * 2), "#FFFFFF")
        out.paste(canvas, (0, 0))
        d2 = ImageDraw.Draw(out)
        for li, ln in enumerate(lines):
            d2.text((24, H + pad + li * lh), ln, font=fc, fill="#22282E")
        canvas = out

    out_p = Path(out_png)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    canvas.save(out_p)
    return {
        "ok": True,
        "path": str(out_p),
        "size": list(canvas.size),
        "mcs_atoms": int(mcs.numAtoms),
        "aligned_by_mcs": core is not None,
        "molecules": meta,
    }
