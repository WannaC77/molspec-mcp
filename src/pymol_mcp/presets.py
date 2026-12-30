"""PyMOL 出图配方。

参数来源（可追溯）：
- pastel / goodsell / flat：`WUWeifeng710/protein-figure-skill` 的 templates/*.yaml
  （PyMOL-PUB 谱系），只取参数不引代码，已按 PyMOL 3.1.0 复验。
- mechanism_1k4t：本课题（Top1-DNA-SN-38 共价复合物）定制。

每个配方都是"命令列表 + 颜色表"，可直接喂给 `pymol -cq`。
关键：所有配方默认 `set antialias, 0`——这是 md5/像素级复现的前提（本机实测）。
"""
from __future__ import annotations

# 通用：白底、无阴影、关 AA
_BASE = [
    "bg_color white",
    "set ray_opaque_background, 1",
    "set ray_shadows, 0",
    "set antialias, 0",
    "set hash_max, 300",
    "set ambient_occlusion_mode, 1",
]

PRESETS: dict[str, dict] = {
    "journal_pastel": {
        "desc": "淡彩按链着色 + 半透明白色表面壳，白底柔光，期刊主图",
        "colors": {
            "soft_blue": (0.63, 0.75, 0.94),
            "rose_pink": (0.94, 0.69, 0.75),
            "lavender": (0.78, 0.72, 0.84),
            "soft_cream": (0.98, 0.93, 0.80),
            "deep_teal": (0.16, 0.45, 0.48),
            "warm_gray": (0.72, 0.70, 0.67),
        },
        "chain_palette": ["soft_blue", "rose_pink", "lavender", "soft_cream", "deep_teal", "warm_gray"],
        "commands": _BASE + [
            "hide everything",
            "show cartoon",
            "set cartoon_fancy_helices, 1",
            "set cartoon_smooth_loops, 1",
            "set cartoon_flat_sheets, 0",
            "set ambient, 0.35",
            "set direct, 0.55",
            "set specular, 0.15",
            "set stick_radius, 0.16",
            "set surface_quality, 1",
            "set transparency, 0.60",
        ],
    },
    "mechanism_1k4t": {
        "desc": "三元复合物机制图：DNA 灰 / 蛋白淡青 / 配体按元素球棍，蛋白半透以露出配体",
        "colors": {"lig_c": (0.20, 0.60, 0.25), "lig_o": (0.85, 0.15, 0.15), "lig_n": (0.15, 0.25, 0.85)},
        "commands": _BASE + [
            "hide everything",
            "set cartoon_transparency, 0.25",
            "set stick_radius, 0.14",
            "set sphere_scale, 0.25",
            "set valence, 0",
            "set dash_width, 2.0",
            "set dash_gap, 0.25",
        ],
    },
    "goodsell": {
        "desc": "Goodsell 风格：暖底 + 柔和阴影 + 低饱和，适合封面/示意图",
        "colors": {},
        "commands": [
            "bg_color #f7f4ec",
            "set ray_opaque_background, 1",
            "set ray_shadows, 1",
            "set ray_shadow_decay_factor, 0.1",
            "set ambient, 0.5",
            "set direct, 0.4",
            "set specular, 0.1",
            "set antialias, 0",
        ],
    },
    "flat": {
        "desc": "扁平矢量感：无阴影无高光，最适合加标注与拼版",
        "colors": {},
        "commands": [
            "bg_color white",
            "set ray_opaque_background, 1",
            "set ray_shadows, 0",
            "set ambient, 1.0",
            "set direct, 0.0",
            "set specular, 0.0",
            "set antialias, 0",
        ],
    },
    "surface_milky": {
        "desc": "磨砂半透表面：cartoon 藏在表面壳里，展示整体轮廓",
        "colors": {},
        "commands": _BASE + [
            "hide everything",
            "show cartoon",
            "show surface",
            "set transparency, 0.55",
            "set surface_quality, 1",
            "set solvent_radius, 1.4",
            "set ambient, 0.45",
            "set direct, 0.5",
        ],
    },
    "interface": {
        "desc": "界面图：两条链各一色，界面残基 sticks 突出",
        "colors": {"chain_a": (0.28, 0.47, 0.72), "chain_b": (0.85, 0.55, 0.35)},
        "commands": _BASE + [
            "hide everything",
            "show cartoon",
            "set cartoon_transparency, 0.15",
            "set stick_radius, 0.18",
            "set ambient, 0.4",
            "set direct, 0.5",
        ],
    },
}


def get(name: str) -> dict:
    if name not in PRESETS:
        raise KeyError(f"无此配方: {name}；可选: {sorted(PRESETS)}")
    return PRESETS[name]


def list_all() -> dict[str, str]:
    return {k: v["desc"] for k, v in PRESETS.items()}
