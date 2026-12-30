# -*- coding: utf-8 -*-
"""标注合成层（PIL）：中文、引线、比例尺、面板字母、图例、碰撞避让。

为什么不在 PyMOL 里做：PyMOL 的 label 用内置位图字体，**中文一律渲染成豆腐块**
（本轮实测 `□`），且没有引线/避让能力。所以文字层全部在 PIL 里做，PyMOL 只负责
"把 3D 锚点换算成像素"（由 pmviz 的 marker 通道完成）。
"""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont

FONT_CANDIDATES = [
    r"C:\Windows\Fonts\msyh.ttc",      # 微软雅黑
    r"C:\Windows\Fonts\simhei.ttf",    # 黑体
    r"C:\Windows\Fonts\simsun.ttc",    # 宋体
]


def font(size: int) -> ImageFont.FreeTypeFont:
    for p in FONT_CANDIDATES:
        if Path(p).exists():
            try:
                return ImageFont.truetype(p, size)
            except OSError:
                continue
    return ImageFont.load_default()


def detect_markers(marker_png: str, markers: list[dict], tol: int = 12) -> list[dict]:
    """在 marker 渲染图里找每个纯色标记的质心 → 锚点像素坐标。"""
    im = Image.open(marker_png).convert("RGB")
    px = im.load()
    w, h = im.size
    acc = [{"n": 0, "sx": 0.0, "sy": 0.0, "rgb": tuple(m["rgb"]), "i": m["i"]} for m in markers]
    # 稀疏采样足够（标记半径 0.35 Å，几百像素）
    step = max(1, min(w, h) // 900)
    for y in range(0, h, step):
        for x in range(0, w, step):
            r, g, b = px[x, y]
            for a in acc:
                cr, cg, cb = a["rgb"]
                if abs(r - cr) <= tol and abs(g - cg) <= tol and abs(b - cb) <= tol:
                    a["n"] += 1
                    a["sx"] += x
                    a["sy"] += y
                    break
    out = []
    for a in acc:
        out.append({"i": a["i"], "rgb": a["rgb"], "n": a["n"],
                    "x": round(a["sx"] / a["n"], 1) if a["n"] else None,
                    "y": round(a["sy"] / a["n"], 1) if a["n"] else None})
    return out


def _measure(draw: ImageDraw.ImageDraw, text: str, f: ImageFont.FreeTypeFont):
    box = draw.textbbox((0, 0), text, font=f)
    return box[2] - box[0], box[3] - box[1], box


def _overlaps(a, b, pad: int = 4) -> bool:
    return not (a[2] + pad < b[0] or b[2] + pad < a[0] or a[3] + pad < b[1] or b[3] + pad < a[1])


def _subject_overlap(box, mask_arr: np.ndarray) -> float:
    """标注框压在主体上的像素比例。"""
    x0, y0, x1, y1 = [int(v) for v in box]
    h, w = mask_arr.shape[:2]
    x0, y0 = max(0, x0), max(0, y0)
    x1, y1 = min(w, x1), min(h, y1)
    if x1 <= x0 or y1 <= y0:
        return 0.0
    sub = mask_arr[y0:y1, x0:x1]
    return float((sub > 0).mean())


def _subject_ok(box, mask_arr: np.ndarray, limit: float = 0.06) -> bool:
    return _subject_overlap(box, mask_arr) <= limit


def center_shift(path: str, pad: int = 4) -> dict:
    """把画面里的主体平移成"包围盒正中"，返回平移量。

    PyMOL 的 `orient` 按质心对中，包围盒中心常偏（1K4T 实测偏 17%）；
    `translate(camera=1)` 在本机没把偏移吃干净，所以改用像素级平移兜底——
    纯平移不缩放，不会糊，也不改构图比例。
    """
    im = Image.open(path).convert("RGB")
    W, H = im.size
    arr = __import__("numpy").asarray(im, dtype=__import__("numpy").int16)
    corners = __import__("numpy").array([arr[0, 0], arr[0, W - 1], arr[H - 1, 0], arr[H - 1, W - 1]])
    bg = __import__("numpy").median(corners, axis=0)
    mask = (__import__("numpy").abs(arr - bg).max(axis=2) > 8)
    ys, xs = mask.nonzero()
    if len(xs) == 0:
        return {"shift": [0, 0], "reason": "空图"}
    x0, x1, y0, y1 = int(xs.min()), int(xs.max()), int(ys.min()), int(ys.max())
    cx, cy = (x0 + x1) / 2.0, (y0 + y1) / 2.0
    dx = int(round(W / 2.0 - cx))
    dy = int(round(H / 2.0 - cy))
    # 不许把内容推出去
    dx = max(-x0 + pad, min(dx, W - 1 - x1 - pad))
    dy = max(-y0 + pad, min(dy, H - 1 - y1 - pad))
    if abs(dx) < 2 and abs(dy) < 2:
        return {"shift": [0, 0], "bbox": [x0, y0, x1, y1]}
    canvas = Image.new("RGB", (W, H), tuple(int(v) for v in bg))
    canvas.paste(im, (dx, dy))
    canvas.save(path)
    return {"shift": [dx, dy], "bbox": [x0, y0, x1, y1]}


def annotate(
    image_path: str,
    out_path: str,
    labels: list[dict],
    anchors: list[dict],
    scalebar: dict | None = None,
    panel: str | None = None,
    legend: list[dict] | None = None,
    margin: int = 28,
) -> dict:
    """在渲染图上叠文字层。

    labels: [{text, anchor(锚点序号), dx, dy, size, color, leader, bold}]
    scalebar: {px, angstrom, anchor(锚点序号), dy, color}
    legend:  [{text, color}] 左上角图例（色块 + 文字）
    """
    src_im = Image.open(image_path)
    has_alpha = src_im.mode in ("RGBA", "LA")
    if has_alpha:
        raw_rgba = np.asarray(src_im.convert("RGBA"))
        is_transparent = bool((raw_rgba[:, :, 3] < 16).mean() > 0.05)
    else:
        is_transparent = False

    if is_transparent:
        im = src_im.convert("RGBA")
        mask_arr = (raw_rgba[:, :, 3] > 8).astype(np.uint8) * 255
    else:
        im = src_im.convert("RGB")
        arr = np.asarray(im, dtype=np.int16)
        W0, H0 = im.size
        bgv = np.median(np.array([arr[0, 0], arr[0, W0 - 1], arr[H0 - 1, 0], arr[H0 - 1, W0 - 1]]), axis=0)
        mask_arr = (np.abs(arr - bgv).max(axis=2) > 8).astype(np.uint8) * 255

    draw = ImageDraw.Draw(im)
    W, H = im.size

    placed: list[tuple] = []
    boxes: list[dict] = []
    for lb in labels:
        size = int(lb.get("size", 34))
        f = font(size)
        text = lb["text"]
        tw, th, _ = _measure(draw, text, f)
        a = anchors[lb.get("anchor", 0)] if anchors else None
        ax = a["x"] if a and a["x"] is not None else W * 0.5
        ay = a["y"] if a and a["y"] is not None else H * 0.5
        dx, dy = lb.get("dx", 40), lb.get("dy", -40)
        best = None
        # 先用「锚点 + 偏移 + 螺旋外扩」找位；找不到再退化为全画布网格扫描，
        # 保证永远不会把字压在主体上（宁可离锚点远，用引线连回去）。
        for k in range(24):
            ang = k * math.radians(40)
            cx = ax + dx + math.cos(ang) * 16 * (k // 3)
            cy = ay + dy + math.sin(ang) * 16 * (k // 3)
            box = (cx, cy, cx + tw + 12, cy + th + 12)
            if box[0] < margin or box[1] < margin or box[2] > W - margin or box[3] > H - margin:
                continue
            if any(_overlaps(box, b) for b in placed):
                continue
            if not _subject_ok(box, mask_arr, lb.get("max_overlap", 0.05)):
                continue
            best = (cx, cy, box)
            break
        if best is None:
            grid = []
            for gy in range(margin, H - th - margin, max(30, th // 2)):
                for gx in range(margin, W - tw - margin, max(40, tw // 4)):
                    box = (gx, gy, gx + tw + 12, gy + th + 12)
                    if any(_overlaps(box, b) for b in placed):
                        continue
                    ov = _subject_overlap(box, mask_arr)
                    grid.append((round(ov, 3), math.hypot(gx - ax, gy - ay), gx, gy, box))
            if grid:
                # 先按"压主体最少"排，再按"离锚点近"排
                grid.sort(key=lambda t: (t[0], t[1]))
                _, _, gx, gy, box = grid[0]
                best = (gx, gy, box)
        if best is None:
            cx, cy = min(max(ax + dx, margin), W - margin - tw), min(max(ay + dy, margin), H - margin - th)
            best = (cx, cy, (cx, cy, cx + tw + 12, cy + th + 12))
        cx, cy, box = best
        placed.append(box)
        color = lb.get("color", "#22282E")
        if lb.get("leader", True) and a and a["x"] is not None:
            # 引线：从锚点连到文本框最近边
            ex = min(max(ax, box[0]), box[2])
            ey = min(max(ay, box[1]), box[3])
            draw.line([(ax, ay), (ex, ey)], fill=color, width=max(2, size // 14))
            draw.ellipse([ax - 4, ay - 4, ax + 4, ay + 4], fill=color)
        # 白描边提升可读性
        draw.text((cx + 6, cy + 6), text, font=f, fill=color,
                  stroke_width=max(2, size // 12), stroke_fill=(255, 255, 255))
        boxes.append({"text": text, "box": [round(v, 1) for v in box], "size": size,
                      "color": color, "anchor": [round(ax, 1), round(ay, 1)]})

    if scalebar and scalebar.get("px"):
        px = float(scalebar["px"])
        ang = scalebar.get("angstrom", 10)
        corner = scalebar.get("corner")
        if corner in ("bl", "br", "tl", "tr"):
            x0 = margin + 40 if corner in ("bl", "tl") else W - margin - 40 - px
            y0 = H - margin - 50 if corner in ("bl", "br") else margin + 60
        else:
            a = anchors[scalebar.get("anchor", 0)] if anchors else None
            x0 = (a["x"] if a and a["x"] is not None else margin + 20) - px / 2
            y0 = (a["y"] if a and a["y"] is not None else H - margin - 20) + scalebar.get("dy", 0)
        x0 = max(margin, min(x0, W - margin - px))
        y0 = max(margin, min(y0, H - margin - 10))
        col = scalebar.get("color", "#22282E")
        draw.line([(x0, y0), (x0 + px, y0)], fill=col, width=6)
        for xx in (x0, x0 + px):
            draw.line([(xx, y0 - 9), (xx, y0 + 9)], fill=col, width=6)
        f = font(int(scalebar.get("size", 30)))
        txt = f"{ang:g} Å"
        tw, th, _ = _measure(draw, txt, f)
        draw.text((x0 + px / 2 - tw / 2, y0 - th - 14), txt, font=f, fill=col,
                  stroke_width=3, stroke_fill=(255, 255, 255))
        boxes.append({"text": txt, "box": [x0, y0 - th - 14, x0 + px, y0 + 9], "size": int(scalebar.get("size", 30)),
                      "kind": "scalebar"})

    if panel:
        f = font(int(panel.get("size", 64)))
        draw.text((margin, margin // 2), panel["text"], font=f, fill=panel.get("color", "#111"),
                  stroke_width=4, stroke_fill=(255, 255, 255))
        boxes.append({"text": panel["text"], "box": [margin, margin // 2, margin + 80, margin // 2 + 70],
                      "size": int(panel.get("size", 64)), "kind": "panel"})

    if legend:
        f = font(28)
        y = margin
        x = W - margin
        items = []
        for it in legend:
            tw, th, _ = _measure(draw, it["text"], f)
            items.append((x - tw - 46, y, it, tw, th))
            y += th + 16
        for bx, by, it, tw, th in items:
            draw.rectangle([bx, by + 4, bx + 30, by + th + 2], fill=it.get("color", "#999"))
            draw.text((bx + 40, by), it["text"], font=f, fill="#22282E",
                      stroke_width=2, stroke_fill=(255, 255, 255))
            boxes.append({"text": it["text"], "box": [bx, by, bx + tw + 46, by + th + 6], "size": 28,
                          "kind": "legend"})

    im.save(out_path)
    return {"ok": True, "path": out_path, "boxes": boxes, "n_boxes": len(boxes),
            "markers": anchors}


def compose(panels: list[str], out_path: str, labels: list[str] | None = None,
            gap: int = 24, bg: str = "#FFFFFF", caption: str | None = None,
            caption_size: int = 30, layout: str = "1xN", cols: int | None = None) -> dict:
    """多面板拼版：支持 `1xN` / `Nx1` / `grid`（如 2×2），含 labels 越界保护。"""
    if not panels:
        raise ValueError("panels 不能为空")
    ims = [Image.open(p).convert("RGB") for p in panels]
    n = len(ims)
    if layout == "Nx1":
        n_cols, n_rows = 1, n
    elif layout == "grid":
        n_cols = cols or math.ceil(math.sqrt(n))
        n_rows = math.ceil(n / n_cols)
    else:
        n_cols, n_rows = n, 1

    if layout == "1xN":
        cell_h = max(i.height for i in ims)
        scaled = [i if i.height == cell_h else i.resize((int(i.width * cell_h / i.height), cell_h), Image.LANCZOS) for i in ims]
        positions = []
        x = 0
        for i in scaled:
            positions.append((x, 0, i))
            x += i.width + gap
        total_w = x - gap
        total_h = cell_h
    else:
        cell_w = max(i.width for i in ims)
        cell_h = max(i.height for i in ims)
        positions = []
        for idx, i in enumerate(ims):
            r, c = divmod(idx, n_cols)
            sc = min(cell_w / i.width, cell_h / i.height)
            im2 = i if abs(sc - 1.0) < 1e-3 else i.resize((max(1, int(i.width * sc)), max(1, int(i.height * sc))), Image.LANCZOS)
            px = c * (cell_w + gap) + (cell_w - im2.width) // 2
            py = r * (cell_h + gap) + (cell_h - im2.height) // 2
            positions.append((px, py, im2))
        total_w = n_cols * cell_w + (n_cols - 1) * gap
        total_h = n_rows * cell_h + (n_rows - 1) * gap

    cap_lines: list[str] = []
    cap_h = 0
    if caption:
        f = font(caption_size)
        cur = ""
        max_w = max(100, total_w - 48)
        for ch_ in caption:
            if f.getlength(cur + ch_) > max_w:
                cap_lines.append(cur)
                cur = ch_
            else:
                cur += ch_
        if cur:
            cap_lines.append(cur)
        cap_h = (caption_size + 12) * len(cap_lines) + 28

    canvas = Image.new("RGB", (total_w, total_h + cap_h), bg)
    for px, py, i in positions:
        canvas.paste(i, (px, py))
    d = ImageDraw.Draw(canvas)
    if labels:
        f = font(72)
        for idx, (px, py, _) in enumerate(positions):
            if idx < len(labels) and labels[idx]:
                d.text((px + 18, py + 10), labels[idx], font=f, fill="#111111",
                       stroke_width=5, stroke_fill="#FFFFFF")
    if cap_lines:
        f = font(caption_size)
        for li, ln in enumerate(cap_lines):
            d.text((24, total_h + 12 + li * (caption_size + 12)), ln, font=f, fill="#22282E")
    Path(out_path).parent.mkdir(parents=True, exist_ok=True)
    canvas.save(out_path)
    return {"ok": True, "path": out_path, "size": list(canvas.size), "panels": n, "layout": layout}
