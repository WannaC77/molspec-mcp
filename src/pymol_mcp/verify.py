"""出图像素自检。判据用像素差，不用 md5（md5 会被 PNG 元数据带偏）。"""
from __future__ import annotations

import hashlib
from pathlib import Path

from PIL import Image


def _bg_from_corners(im: Image.Image) -> tuple[int, int, int]:
    w, h = im.size
    pts = [(0, 0), (w - 1, 0), (0, h - 1), (w - 1, h - 1)]
    cs = [im.getpixel(p)[:3] for p in pts]
    return max(set(cs), key=cs.count)


def check_image(path: str | Path, min_width: int = 1600, min_height: int = 1000,
                edge_px: int = 3, bg_tol: int = 10) -> dict:
    """{ok, checks[], stats{}}。ok=False 时不得对外宣称出图成功。"""
    p = Path(path)
    checks: list[dict] = []

    def add(name, passed, value=None, hint=""):
        checks.append({"check": name, "pass": bool(passed), "value": value, "hint": hint})

    if not p.exists():
        return {"ok": False, "path": str(p), "error": "文件不存在", "checks": []}
    size_bytes = p.stat().st_size
    add("file_exists", True, size_bytes)
    add("file_not_empty", size_bytes > 2048, size_bytes)
    try:
        im = Image.open(p)
        im.load()
    except Exception as e:  # noqa: BLE001
        add("decodable", False, str(e)[:120])
        return {"ok": False, "path": str(p), "checks": checks}

    w, h = im.size
    add("width_ok", w >= int(min_width * 0.95), w, f"请求 {min_width}px")
    add("height_ok", h >= int(min_height * 0.95), h, f"请求 {min_height}px")

    has_alpha = im.mode in ("RGBA", "LA") or (im.mode == "P" and "transparency" in im.info)
    rgb = im.convert("RGBA") if has_alpha else im.convert("RGB")

    # PyMOL 的 PNG 常是 RGBA 但全不透明：此时必须按 RGB 判背景，否则主体占比恒为 100%
    use_alpha = False
    if has_alpha:
        hist = rgb.getchannel("A").histogram()
        transparent_ratio = sum(hist[:9]) / (w * h)
        use_alpha = transparent_ratio > 0.05

    px = rgb.load()
    if use_alpha:
        subj = 0
        total = 0
        step = max(1, min(w, h) // 400)
        for x in range(0, w, step):
            for y in range(0, h, step):
                total += 1
                if px[x, y][3] > 8:
                    subj += 1
        subj_ratio = subj / max(total, 1)
        bg_desc = "transparent"
    else:
        bg = _bg_from_corners(rgb)
        subj = 0
        total = 0
        step = max(1, min(w, h) // 400)
        for x in range(0, w, step):
            for y in range(0, h, step):
                total += 1
                r, g, b = px[x, y][:3]
                if abs(r - bg[0]) > bg_tol or abs(g - bg[1]) > bg_tol or abs(b - bg[2]) > bg_tol:
                    subj += 1
        subj_ratio = subj / max(total, 1)
        bg_desc = "#%02x%02x%02x" % bg

    edge_hit = edge_total = 0
    ring = []
    for x in range(0, w, step):
        ring += [(x, y) for y in range(0, edge_px, max(1, step))]
        ring += [(x, y) for y in range(h - edge_px, h, max(1, step))]
    for y in range(0, h, step):
        ring += [(x, y) for x in range(0, edge_px, max(1, step))]
        ring += [(x, y) for x in range(w - edge_px, w, max(1, step))]
    for (x, y) in ring:
        edge_total += 1
        if use_alpha:
            if px[x, y][3] > 8:
                edge_hit += 1
        else:
            r, g, b = px[x, y][:3]
            if abs(r - bg[0]) > bg_tol or abs(g - bg[1]) > bg_tol or abs(b - bg[2]) > bg_tol:
                edge_hit += 1
    edge_ratio = edge_hit / max(edge_total, 1)

    add("subject_present", subj_ratio > 0.01, round(subj_ratio, 4), "主体占比 <1% 多为空场景")
    add("not_cropped", edge_ratio < 0.35, round(edge_ratio, 4), "边框非背景过多 → 主体可能被裁")

    colors = rgb.convert("RGB").getcolors(maxcolors=200000)
    ncolors = len(colors) if colors else 200000
    add("not_uniform", ncolors > 24, ncolors)

    return {
        "ok": all(c["pass"] for c in checks),
        "path": str(p.resolve()),
        "md5": hashlib.md5(p.read_bytes()).hexdigest(),
        "checks": checks,
        "stats": {"width": w, "height": h, "mode": im.mode, "bytes": size_bytes,
                  "background": bg_desc, "subject_ratio": round(subj_ratio, 4),
                  "border_ratio": round(edge_ratio, 4), "ncolors": ncolors},
    }


def fit_content(path: str | Path, margin: float = 0.08, bg: str = "auto",
                min_cover: float = 0.80, target: tuple[int, int] | None = None) -> dict:
    """按内容裁边再居中：解决 `pymol -cq` 下 orient 不撑满画面的问题。

    target=(w,h) 时最终输出就是该尺寸；配合超采样渲染（先大后缩），不会因放大而糊。
    """
    p = Path(path)
    im = Image.open(p).convert("RGB")
    w, h = im.size
    if bg == "auto":
        bgc = _bg_from_corners(im)
    else:
        bgc = tuple(int(bg[i:i + 2], 16) for i in (1, 3, 5))

    # 用容差做前景掩码
    tol = 8
    mask = Image.new("L", im.size, 0)
    px_src = im.load()
    px_dst = mask.load()
    step = max(1, min(w, h) // 600)
    xs, ys = [], []
    for x in range(0, w, step):
        for y in range(0, h, step):
            r, g, b = px_src[x, y]
            if abs(r - bgc[0]) > tol or abs(g - bgc[1]) > tol or abs(b - bgc[2]) > tol:
                px_dst[x, y] = 255
                xs.append(x)
                ys.append(y)
    if not xs:
        return {"changed": False, "reason": "全图等于背景色"}

    x0, x1 = min(xs), max(xs)
    y0, y1 = min(ys), max(ys)
    bw, bh = x1 - x0, y1 - y0
    if bw <= 0 or bh <= 0:
        return {"changed": False, "reason": "内容尺寸为 0"}

    cover_before = max(bw / w, bh / h)
    if cover_before >= min_cover:
        return {"changed": False, "cover": round(cover_before, 3), "bbox": [x0, y0, x1, y1]}

    mx = int(bw * margin)
    my = int(bh * margin)
    crop = im.crop((max(0, x0 - mx), max(0, y0 - my), min(w, x1 + mx), min(h, y1 + my)))

    tw, th = target if target else (w, h)
    # 等比缩放进目标画布（target 给定 → 通常是缩小，不会糊）
    scale = min(tw / crop.width, th / crop.height)
    new = crop.resize((max(1, int(crop.width * scale)), max(1, int(crop.height * scale))),
                      Image.LANCZOS)
    canvas = Image.new("RGB", (tw, th), bgc)
    canvas.paste(new, ((tw - new.width) // 2, (th - new.height) // 2))
    canvas.save(p)
    return {"changed": True, "cover_before": round(cover_before, 3),
            "cover_after": round(max(new.width / tw, new.height / th), 3),
            "bbox": [x0, y0, x1, y1], "scale": round(scale, 3),
            "size": [tw, th]}


def diff_images(a: str | Path, b: str | Path) -> dict:
    """可复现性判据：pixels_differing == 0 即视觉一致（md5 不同不算失败）。"""
    ia, ib = Image.open(a).convert("RGB"), Image.open(b).convert("RGB")
    if ia.size != ib.size:
        return {"same_size": False, "size_a": ia.size, "size_b": ib.size}
    from PIL import ImageChops

    diff = ImageChops.difference(ia, ib)
    hist = diff.convert("L").histogram()
    n = sum(hist)
    return {
        "same_size": True,
        "max_abs_diff": max(e[1] for e in diff.getextrema()),
        "mean_abs_diff": round(sum(i * c for i, c in enumerate(hist)) / max(n, 1), 6),
        "pixels_differing": n - hist[0],
        "identical": diff.getbbox() is None,
    }
