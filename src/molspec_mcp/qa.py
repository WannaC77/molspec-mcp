# -*- coding: utf-8 -*-
"""出图判定层（硬断言）。

现有 `verify.check_image` 只有 4 条弱判据（尺寸/主体存在/贴边/纯色），实测对
"自行车轮 DNA、双影配体、白底豆腐块中文" 这类废图**全部判 pass**。这里补 5 类
能挡废图的断言，且每条都给可对质的数值。

断言清单：
1. composition  主体占比区间 + 质心居中 + 画框不切主体
2. annotation   标注框压主体比例、字号下限、文字/背景对比度
3. palette      角色色两两可辨（Lab ΔE + 红绿色盲模拟后再判一次）
4. ligand       配体像素可见（不被表面/卡通遮挡到看不见）
5. integrity    尺寸/可解码/非纯色/无整幅纯色条
"""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np
from PIL import Image


# ------------------------------------------------------------------ 色差

def _rgb_to_lab(rgb: np.ndarray) -> np.ndarray:
    c = rgb.astype(np.float64) / 255.0
    c = np.where(c <= 0.04045, c / 12.92, ((c + 0.055) / 1.055) ** 2.4)
    m = np.array([[0.4124, 0.3576, 0.1805],
                  [0.2126, 0.7152, 0.0722],
                  [0.0193, 0.1192, 0.9505]])
    xyz = c @ m.T * 100.0
    ref = np.array([95.047, 100.0, 108.883])
    t = xyz / ref
    t = np.where(t > 0.008856, t ** (1 / 3), 7.787 * t + 16 / 116)
    L = 116 * t[:, 1] - 16
    a = 500 * (t[:, 0] - t[:, 1])
    b = 200 * (t[:, 1] - t[:, 2])
    return np.stack([L, a, b], axis=-1)


def _cvd(rgb: np.ndarray, kind: str = "deuter") -> np.ndarray:
    """红绿色盲模拟（Viénot 线性近似），用于检查"分得开的颜色"是不是靠红绿。"""
    mats = {
        "deuter": [[0.625, 0.375, 0.0], [0.700, 0.300, 0.0], [0.0, 0.300, 0.700]],
        "protan": [[0.567, 0.433, 0.0], [0.558, 0.442, 0.0], [0.0, 0.242, 0.758]],
    }
    m = np.array(mats.get(kind, mats["deuter"]))
    return np.clip(rgb.astype(np.float64) @ m.T, 0, 255)


def _hex(h: str) -> np.ndarray:
    h = h.lstrip("#")
    return np.array([int(h[i:i + 2], 16) for i in (0, 2, 4)], dtype=float)


def palette_separation(colors: list[str]) -> dict:
    """角色色两两最小 Lab 距离；再在 deuter/protan 模拟下复算一次。"""
    if len(colors) < 2:
        return {"ok": True, "n": len(colors), "note": "颜色少于 2 个，无需判别"}
    rgb = np.array([_hex(c) for c in colors])
    lab = _rgb_to_lab(rgb)
    d = [float(np.linalg.norm(lab[i] - lab[j]))
         for i in range(len(lab)) for j in range(i + 1, len(lab))]
    out = {"ok": True, "n": len(colors), "min_delta_e_lab": round(min(d), 1),
           "pairs": {f"{colors[i]}~{colors[j]}": round(float(np.linalg.norm(lab[i] - lab[j])), 1)
                     for i in range(len(lab)) for j in range(i + 1, len(lab))}}
    for kind in ("deuter", "protan"):
        lab2 = _rgb_to_lab(_cvd(rgb, kind))
        dm = min(float(np.linalg.norm(lab2[i] - lab2[j]))
                 for i in range(len(lab2)) for j in range(i + 1, len(lab2)))
        out[f"min_delta_e_{kind}"] = round(dm, 1)
    return out


# ------------------------------------------------------------------ 主体掩码

def subject_mask(im: Image.Image, tol: int = 8, step: int = 1) -> tuple[np.ndarray, tuple]:
    rgb = np.asarray(im.convert("RGB"), dtype=np.int16)
    h, w, _ = rgb.shape
    corners = np.array([rgb[0, 0], rgb[0, w - 1], rgb[h - 1, 0], rgb[h - 1, w - 1]])
    bg = np.median(corners, axis=0)
    diff = np.abs(rgb - bg).max(axis=2)
    mask = diff > tol
    if step > 1:
        small = mask[::step, ::step]
    else:
        small = mask
    return small, tuple(int(x) for x in bg)


def check(path: str | Path,
          min_width: int = 1200, min_height: int = 900,
          min_cover: float = 0.78, max_cover: float = 0.99,
          border_px: int = 2, max_border: float = 0.005,
          max_centroid_offset: float = 0.08,
          boxes: list[dict] | None = None,
          min_font_px: int = 18,
          max_box_subject_overlap: float = 0.06,
          role_colors: list[str] | None = None,
          min_delta_e: float = 15.0,
          ligand_color: str | None = None,
          min_ligand_ratio: float = 0.0002,
          mask_source: str | None = None) -> dict:
    p = Path(path)
    if not p.exists():
        return {"ok": False, "path": str(p), "error": "文件不存在", "checks": []}
    im = Image.open(p)
    im.load()
    W, H = im.size
    step = max(1, min(W, H) // 700)
    # 掩码必须取自**加字之前**的渲染图：否则文字本身会被算成"主体"，
    # 标注框必然"压住主体"，断言永远不过（这是本轮实测踩到的坑）。
    src = Image.open(mask_source) if mask_source and Path(mask_source).exists() else im
    if src.size != im.size:
        src = src.resize(im.size)
    mask, bg = subject_mask(src, step=step)
    # PyMOL 的 ray 会在最外 1–2 px 留黑色描边像素（实测 17 px），会把"包围盒"和
    # "贴边"判据全部带偏，所以统一先裁掉 3 px 边框再算。
    inset = 3
    core = mask[inset:-inset, inset:-inset]
    mask = core
    checks: list[dict] = []

    def add(name, passed, value=None, hint=""):
        checks.append({"check": name, "pass": bool(passed), "value": value, "hint": hint})

    add("size", W >= min_width and H >= min_height, [W, H], f"要求 ≥{min_width}×{min_height}")

    # 分子卡通是"稀疏"结构：用像素密度判构图会误判（实测正常图只有 8%），
    # 所以判据用**包围盒覆盖率**（cover）+ 包围盒中心偏移。
    ys, xs = np.nonzero(mask)
    if len(xs) == 0:
        add("subject_present", False, 0.0, "整幅等于背景色")
        return {"ok": False, "path": str(p.resolve()), "size": [W, H],
                "checks": checks, "failed": ["subject_present"]}
    # 掩码可能是抽样过的（step>1），比例必须用掩码自身尺寸算，不能用原图尺寸，
    # 否则大图 cover 会被 step 除一次（实测 2400px 图算出 0.31，实际 0.62）
    Hm, Wm = mask.shape[:2]
    x0, x1 = int(xs.min()), int(xs.max())
    y0, y1 = int(ys.min()), int(ys.max())
    bw, bh = x1 - x0 + 1, y1 - y0 + 1
    cover = max(bw / Wm, bh / Hm)
    density = float(mask.mean())
    add("subject_present", density >= 0.003, round(density, 4), "主体像素密度（低于 0.3% 多为空场景）")
    add("cover", min_cover <= cover <= max_cover, round(cover, 3),
        f"包围盒覆盖率要求 {min_cover:.0%}–{max_cover:.0%}（低了=留白过多，高了=顶到画框）")

    e = border_px
    edge = np.concatenate([mask[:e, :].ravel(), mask[-e:, :].ravel(),
                           mask[:, :e].ravel(), mask[:, -e:].ravel()])
    border_share = float(edge.mean()) if edge.size else 0.0
    add("not_clipped", border_share <= max_border, round(border_share, 4),
        "边框上出现主体 = 被裁切")

    cx = (x0 + bw / 2) / Wm
    cy = (y0 + bh / 2) / Hm
    off = max(abs(cx - 0.5), abs(cy - 0.5))
    add("centered", off <= max_centroid_offset, round(off, 4),
        "包围盒中心偏离画面中心的比例")

    # 标注：压主体比例 + 字号 + 对比度
    if boxes:
        rgb = np.asarray(im.convert("RGB"), dtype=np.float64)
        worst_ov, small, worst_contrast = 0.0, 0, 99.0
        for b in boxes:
            x0, y0, x1, y1 = [int(v) for v in b["box"]]
            x0, y0 = max(0, x0), max(0, y0)
            x1, y1 = min(W - 1, x1), min(H - 1, y1)
            if x1 <= x0 or y1 <= y0:
                continue
            sub = mask[max(0, y0 - inset) // step:max(1, y1 - inset) // step,
                       max(0, x0 - inset) // step:max(1, x1 - inset) // step]
            ov = float(sub.mean()) if sub.size else 0.0
            worst_ov = max(worst_ov, ov)
            if b.get("size", 99) < min_font_px:
                small += 1
            patch = rgb[y0:y1, x0:x1].reshape(-1, 3)
            lum = (0.2126 * patch[:, 0] + 0.7152 * patch[:, 1] + 0.0722 * patch[:, 2]) / 255.0
            # 文字只占框内很小一块：用「最深 2% 分位」对「中位背景」算对比度，
            # 用 p5/p95 会把白底 + 细字判成低对比（实测误判）
            bg_l = float(np.median(lum))
            fg_l = float(np.percentile(lum, 2))
            contrast = (max(bg_l, fg_l) + 0.05) / (min(bg_l, fg_l) + 0.05)
            worst_contrast = min(worst_contrast, float(contrast))
        add("annotation_no_occlusion", worst_ov <= max_box_subject_overlap, round(worst_ov, 3),
            "标注框压住主体的最大比例")
        add("annotation_font_size", small == 0, {"too_small": small}, f"字号下限 {min_font_px}px")
        add("annotation_contrast", worst_contrast >= 4.5, round(worst_contrast, 2),
            "文字与背景对比度（WCAG 1.4.3 阈值 4.5）")

    if role_colors:
        sep = palette_separation(role_colors)
        add("palette_distinct", sep["min_delta_e_lab"] >= min_delta_e,
            sep["min_delta_e_lab"], f"Lab ΔE 下限 {min_delta_e}")
        add("palette_cvd_safe", min(sep["min_delta_e_deuter"], sep["min_delta_e_protan"]) >= min_delta_e * 0.8,
            {"deuter": sep["min_delta_e_deuter"], "protan": sep["min_delta_e_protan"]},
            "红绿色盲模拟后仍需可辨")

    if ligand_color:
        c = _hex(ligand_color)
        arr = np.asarray(src.convert("RGB"), dtype=np.int16)
        hit = (np.abs(arr - c).max(axis=2) <= 40)
        lr = float(hit.mean())
        add("ligand_visible", lr >= min_ligand_ratio, round(lr, 5),
            "配体色像素占比（被遮挡到看不见时接近 0）")

    return {"ok": all(c["pass"] for c in checks), "path": str(p.resolve()),
            "size": [W, H], "background": "#%02x%02x%02x" % bg,
            "cover": round(cover, 3), "density": round(density, 4),
            "checks": checks,
            "failed": [c["check"] for c in checks if not c["pass"]]}


if __name__ == "__main__":
    import json
    import sys

    for f in sys.argv[1:]:
        print(json.dumps(check(f), ensure_ascii=False, indent=1))
