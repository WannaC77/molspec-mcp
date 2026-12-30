# -*- coding: utf-8 -*-
"""出图编排：PyMOL 渲染 → 锚点换算 → 中文标注合成 → 硬断言 → 交付三元组。

一次 `build()` 产出：
  figure.png        最终交付图（带中文标注/比例尺/面板字母）
  figure_markers.png 锚点色标图（调试用，保留以便复查锚点是否打偏）
  figure.pse        PyMOL 会话快照（相机/表示/颜色全部固化）
  figure.spec.json  可回放参数（含相机 view、每步设置、所有数字来源）
"""
from __future__ import annotations

import json
import time
from pathlib import Path

from . import annotate, qa, runner


def _map_anchors(result: dict, labels_cfg: list[dict]) -> tuple[list[dict], dict]:
    """把 marker 图里的像素坐标分配给每条标注；比例尺顺带量出 px/Å。"""
    markers = result.get("markers") or []
    if not markers or not result.get("marker_png"):
        return [], {}
    found = annotate.detect_markers(result["marker_png"], markers)
    by_i = {m["i"]: m for m in found}
    out = []
    for m in markers:
        if m["kind"] == "annotation":
            out.append({**m, **(by_i.get(m["i"]) or {"x": None, "y": None, "n": 0})})
    sb_px = 0.0
    s_start = next((m for m in markers if m["kind"] == "scalebar_start"), None)
    s_end = next((m for m in markers if m["kind"] == "scalebar_end"), None)
    sb_anchor_i = None
    if s_start and s_end:
        a, b = by_i.get(s_start["i"]), by_i.get(s_end["i"])
        if a and b and a["x"] is not None and b["x"] is not None:
            sb_px = abs(b["x"] - a["x"])
        if s_start["i"] in by_i:
            # 将 scalebar_start 坐标附到 anchors 末尾供非角标比例尺定位
            sb_anchor_i = len(out)
            out.append({**s_start, **by_i[s_start["i"]]})
    return out, {
        "px": round(sb_px, 1),
        "start": by_i.get(s_start["i"]) if s_start else None,
        "anchor_idx": sb_anchor_i,
    }


def save_pse(struct: str, out_pse: str, view: list | None = None) -> dict:
    """保存 .pse 快照（相机 + 表示 + 颜色）。"""
    body = f"cmd.load({struct!r}, 'obj')\n"
    if view:
        body += f"cmd.set_view({view!r})\n"
    body += f"cmd.save({out_pse!r})\nRESULT['pse'] = {out_pse!r}\n"
    r = runner.run_script(body)
    return {"ok": Path(out_pse).exists(), "path": out_pse, "rc": r["rc"],
            "bytes": Path(out_pse).stat().st_size if Path(out_pse).exists() else 0}


def _servo_camera(cfg: dict, target: float = 0.82, tol: float = 0.03,
                  iterations: int = 5) -> tuple[float, list]:
    """构图伺服：二分 `distance_scale`，在"不切边"前提下尽量撑满。

    三条实测约束（都踩过）：
    1. `zoom(buffer)` 在 headless 下几乎无效（0.2–1.0 覆盖率只差 0.4%）→ 只能推进相机；
    2. 探针必须与成品**同宽高比**，否则取景到成品会切边；
    3. 切边与撑满是硬矛盾（1K4T 有长 DNA 臂）→ 返回"最大且不切边"的那一档，
       不硬凑目标值。
    """
    cam = dict(cfg.get("camera") or {})
    if cam.get("view") or cam.get("fit") is False:
        return float(cam.get("distance_scale", 1.0)), []

    probe = dict(cfg)
    w0, h0 = cfg.get("size") or [1400, 1000]
    probe["size"] = [600, max(160, round(600 * h0 / w0))]   # 同宽高比的小探针
    probe["dpi"] = 72
    probe["annotations"] = []
    probe["scalebar"] = None
    probe["out"] = str(Path(cfg["out"]).with_name("_probe_fit.png"))

    def probe_at(k: float) -> tuple[float, bool]:
        c = dict(cam)
        c["distance_scale"] = k
        probe["camera"] = c
        r = runner.run_pmviz("figure", probe)
        if not r.get("ok"):
            return 0.0, True
        q = qa.check(probe["out"], min_width=10, min_height=10)
        return float(q.get("cover") or 0.0), ("not_clipped" in (q.get("failed") or []))

    lo, hi = 0.30, 1.60      # lo 假设"太近会切边"，hi 假设"太远"
    k = float(cam.get("distance_scale", 1.0))
    best = {"k": k, "cover": 0.0}
    trail = []
    for _ in range(iterations):
        cover, clipped = probe_at(k)
        trail.append({"k": round(k, 4), "cover": cover, "clipped": clipped})
        if clipped:
            lo = k
        else:
            hi = k
            if cover > best["cover"]:
                best = {"k": k, "cover": cover}
            if cover >= target - tol:
                break
        nxt = round((lo + hi) / 2.0, 4)
        if abs(nxt - k) < 0.01:
            break
        k = nxt
    return best["k"], trail


def build(cfg: dict) -> dict:
    """配置 → 图。cfg 见 pmviz.figure；额外支持：
    annotations 的每条可带 text/dx/dy/size/color/leader
    scalebar: {anchor, length, label, dy}
    panel: {text, size}
    legend: [{text, color}]
    qa: {...qa.check 的覆盖项}
    """
    t0 = time.time()
    out = Path(cfg["out"])
    out.parent.mkdir(parents=True, exist_ok=True)
    cfg = dict(cfg)
    cfg["camera"] = dict(cfg.get("camera") or {})
    servo_trail = []
    if cfg["camera"].get("fit", True) and not cfg["camera"].get("view"):
        k, servo_trail = _servo_camera(cfg, target=float(cfg["camera"].get("target_cover", 0.88)))
        cfg["camera"]["distance_scale"] = k

    render_cfg = {k: v for k, v in cfg.items()
                  if k not in ("panel", "legend", "qa", "captions")}

    r = runner.run_pmviz("figure", render_cfg)
    res = r["result"]
    if not res.get("ok"):
        return {"ok": False, "stage": "render", "rc": r["rc"], "elapsed_s": r["elapsed_s"],
                "error": res.get("error"), "log": r["log"][-1500:]}

    anchors, sb = _map_anchors(res, cfg.get("annotations", []))
    labels = []
    for idx, a in enumerate(cfg.get("annotations", [])):
        if not a.get("text"):
            continue
        mi = next((m["i"] for m in anchors if m["idx"] == idx), None)
        labels.append({
            "text": a["text"], "anchor": mi if mi is not None else 0,
            "dx": a.get("dx", 50), "dy": a.get("dy", -50),
            "size": a.get("size", 34), "color": a.get("color", "#22282E"),
            "leader": a.get("leader", True),
        })

    sb_cfg = cfg.get("scalebar")
    scalebar = None
    if sb_cfg and sb.get("px"):
        scalebar = {
            "px": sb["px"],
            "angstrom": sb_cfg.get("length", 10),
            "anchor": sb.get("anchor_idx") if sb.get("anchor_idx") is not None else 0,
            "dy": sb_cfg.get("dy", 60),
            "corner": sb_cfg.get("corner"),
            "color": sb_cfg.get("color", "#22282E"),
        }

    raw = out.with_name(out.stem + "_raw.png")
    Path(str(out)).replace(raw) if out.exists() else None
    is_transparent = bool(cfg.get("transparent", False))
    shift = {"shift": [0, 0]} if is_transparent else annotate.center_shift(str(raw))
    dx, dy = shift.get("shift", [0, 0])
    if dx or dy:  # 锚点跟着图一起挪，否则引线会跑偏
        for a in anchors:
            if a.get("x") is not None:
                a["x"] = round(a["x"] + dx, 1)
                a["y"] = round(a["y"] + dy, 1)
    ann = annotate.annotate(str(raw), str(out), labels, anchors,
                            scalebar=scalebar, panel=cfg.get("panel"),
                            legend=cfg.get("legend"))

    q = qa.check(str(out), boxes=ann["boxes"], mask_source=str(raw),
                 role_colors=(cfg.get("qa") or {}).get("role_colors"),
                 ligand_color=(cfg.get("qa") or {}).get("ligand_color"),
                 **{k: v for k, v in (cfg.get("qa") or {}).items()
                    if k in ("min_width", "min_height", "min_cover", "max_cover",
                             "max_centroid_offset", "min_font_px", "min_delta_e",
                             "min_ligand_ratio", "max_box_subject_overlap")})

    pse = cfg.get("pse")
    pse_res = ({"ok": Path(pse).exists(), "path": pse,
                "bytes": Path(pse).stat().st_size if Path(pse).exists() else 0} if pse else None)

    spec = {
        "built_at": time.strftime("%Y-%m-%d %H:%M:%S"),
        "struct": cfg.get("struct"), "style": cfg.get("style"),
        "size": [x * 1 for x in (cfg.get("size") or [])],
        "view": res.get("view"),
        "objects": cfg.get("objects"), "distances": cfg.get("distances"),
        "annotations": cfg.get("annotations"), "scalebar": cfg.get("scalebar"),
        "anchors_px": anchors, "scalebar_px": sb,
        "elapsed_s": round(time.time() - t0, 2),
    }
    spec_path = out.with_suffix(".spec.json")
    spec_path.write_text(json.dumps(spec, ensure_ascii=False, indent=1, default=str), encoding="utf-8")

    return {"ok": bool(q.get("ok")), "path": str(out), "qa": q, "servo": servo_trail,
            "annotated_boxes": ann["boxes"], "anchors": anchors,
            "scalebar_px": sb.get("px"), "pse": pse_res, "spec": str(spec_path),
            "elapsed_s": round(time.time() - t0, 2)}
