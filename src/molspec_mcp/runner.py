"""无头执行器：所有 PyMOL 任务都走 `pymol -cq script.py`。

为什么不做 RPC：`pymol -R` 必须初始化 GUI 窗口，会在用户屏幕上闪（实测 EnumWindows
查窗口为空也仍有机率在启动瞬间可见）。批量任务不需要窗口，就彻底不启动它。

代价与对策：每次调用是独立进程（冷启 ~0.6 s，无状态）。
需要多步迭代时用 `quicklook` 出小图（同样 0.6 s），比开窗口更快。
"""
from __future__ import annotations

import json
import re
import subprocess
import tempfile
import time
import uuid
from pathlib import Path

from . import paths, presets
from .verify import check_image, fit_content

_HEADER = '''# -*- coding: utf-8 -*-
import json, os, traceback
from pymol import cmd

RESULT = {}
_OUT = os.environ["PM_RESULT_PATH"]


def _finish():
    try:
        with open(_OUT, "w", encoding="utf-8") as fh:
            json.dump(RESULT, fh, ensure_ascii=False, default=str)
    except Exception:
        pass


def _load(source, name="obj"):
    """4 位 PDB ID 走 fetch，否则按路径 load。返回对象名。"""
    src = str(source)
    if len(src) == 4 and src.isalnum() and not os.path.exists(src):
        cmd.fetch(src, name, async_=0)
    else:
        cmd.load(src, name)
    if name not in cmd.get_names("objects"):
        raise RuntimeError("结构未载入：" + src + "（fetch 失败多半是网络/代理）")
    cmd.hide("everything", name)
    return name


def _apply_preset(name):
    p = __PRESETS__[name]
    for cname, rgb in p.get("colors", {}).items():
        cmd.set_color(cname, list(rgb))
    for c in p["commands"]:
        cmd.do(c)


def _color_chains(palette_name="journal_pastel", selection="polymer"):
    pal = __PRESETS__.get(palette_name, {}).get("chain_palette") or []
    chains = cmd.get_chains(selection)
    for i, ch in enumerate(chains):
        if pal:
            cmd.color(pal[i % len(pal)], f"chain {ch} and {selection}")
    return chains
'''


def _indent(code: str, n: int = 4) -> str:
    pad = " " * n
    return "\n".join(pad + ln if ln.strip() else ln for ln in code.splitlines())


def _build(body: str) -> str:
    header = _HEADER.replace("__PRESETS__", repr(presets.PRESETS))
    return header + "\ntry:\n" + _indent(body) + (
        "\nexcept Exception:\n    RESULT['error'] = traceback.format_exc()[-3000:]\n"
        "\n_finish()\n"
    )


def run_script(body: str, timeout: int = 300) -> dict:
    """执行一段 PyMOL python（不含 header），返回 {rc, elapsed_s, result, log}。"""
    exe = paths.pymol_exe()
    if not exe:
        raise RuntimeError("找不到 pymol 可执行文件，设 PYMOL_EXE")
    tmp = paths.tmpdir()
    script = tmp / f"pm_{uuid.uuid4().hex}.py"
    result_path = tmp / f"pm_{uuid.uuid4().hex}.json"
    log_path = tmp / f"pm_{uuid.uuid4().hex}.log"
    script.write_text(_build(body), encoding="utf-8")

    import os

    env = dict(os.environ)
    env["PM_RESULT_PATH"] = str(result_path)
    env.pop("PYMOL_PATH", None)
    t0 = time.time()
    try:
        with open(log_path, "w", encoding="utf-8") as fh:
            proc = subprocess.run([exe, "-cq", str(script)], stdout=fh,
                                  stderr=subprocess.STDOUT, env=env, timeout=timeout)
        rc = proc.returncode
        log = log_path.read_text(encoding="utf-8", errors="replace")
    finally:
        for f in (script,):
            try:
                f.unlink()
            except OSError:
                pass
    result = {}
    if result_path.exists():
        try:
            result = json.loads(result_path.read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            pass
        try:
            result_path.unlink()
        except OSError:
            pass
    try:
        log_path.unlink()
    except OSError:
        pass
    return {"rc": rc, "elapsed_s": round(time.time() - t0, 2), "result": result, "log": log[-3000:]}


def _py(p) -> str:
    """转成 PyMOL 里安全的路径字面量（headless 是 Python 调用，不怕引号，但要正斜杠）。"""
    return repr(str(Path(p).as_posix()))


_SRC_DIR = str(Path(__file__).resolve().parents[1])


def run_pmviz(func: str, cfg: dict, timeout: int = 600) -> dict:
    """在 PyMOL 进程内调用 `molspec_mcp.pmviz.<func>(cfg)`。

    与 `run_script` 的区别：真正的业务代码在包里（可 lint、可单测），
    这里只负责"把 cfg 传进去、把 RESULT 拿回来"。
    """
    exe = paths.pymol_exe()
    if not exe:
        raise RuntimeError("找不到 pymol 可执行文件，设 PYMOL_EXE")
    tmp = paths.tmpdir()
    cfg_path = tmp / f"pmcfg_{uuid.uuid4().hex}.json"
    cfg_path.write_text(json.dumps(cfg, ensure_ascii=False, default=str), encoding="utf-8")
    body = (
        f"import sys\n"
        f"sys.path.insert(0, {_SRC_DIR!r})\n"
        f"from molspec_mcp import pmviz as V\n"
        f"with open({str(cfg_path)!r}, encoding='utf-8') as fh:\n"
        f"    CFG = json.load(fh)\n"
        f"RESULT.update(V.{func}(CFG))\n"
    )
    r = run_script(body, timeout=timeout)
    try:
        cfg_path.unlink()
    except OSError:
        pass
    r["ok"] = "error" not in r["result"]
    return r


def _load_snippet(struct: str, name: str = "obj") -> str:
    return f"_load({struct!r}, {name!r})"


# ------------------------------------------------------------------ 高层任务

def query(struct: str, selection: str = "polymer", max_residues: int = 400,
          name: str = "obj") -> dict:
    body = f"""
{_load_snippet(struct, name)}
sel = {selection!r}
model = cmd.get_model(sel, 1)
atoms = model.atom
seen, residues, elements = set(), [], {{}}
for a in atoms:
    # chempy.Atom 用 symbol，没有 elem 属性（3.1.0 实测）
    _e = getattr(a, "symbol", None) or (a.name[:1] if a.name else "?")
    elements[_e] = elements.get(_e, 0) + 1
    key = (a.chain, a.resi, a.resn)
    if key in seen:
        continue
    seen.add(key)
    if len(residues) < {max_residues}:
        residues.append({{"chain": a.chain, "resi": str(a.resi), "resn": a.resn}})
xs = [a.coord[0] for a in atoms]
ys = [a.coord[1] for a in atoms]
zs = [a.coord[2] for a in atoms]
RESULT.update({{
    "selection": sel,
    "atom_count": len(atoms),
    "residue_count": len(seen),
    "chain_count": len({{a.chain for a in atoms}}),
    "residues": residues,
    "truncated": len(seen) > {max_residues},
    "elements": elements,
    "centroid": [round(sum(xs)/len(xs), 3), round(sum(ys)/len(ys), 3), round(sum(zs)/len(zs), 3)] if atoms else None,
    "extent": [round(max(xs)-min(xs), 2), round(max(ys)-min(ys), 2), round(max(zs)-min(zs), 2)] if atoms else None,
    "chains": cmd.get_chains(sel),
}})
"""
    r = run_script(body)
    return {**r, "ok": "error" not in r["result"]}


def contacts(struct: str, sel1: str, sel2: str, cutoff: float = 4.0,
             limit: int = 20, name: str = "obj") -> dict:
    body = f"""
{_load_snippet(struct, name)}
A = cmd.get_model({sel1!r}, 1).atom
B = cmd.get_model({sel2!r}, 1).atom
cut2 = {float(cutoff)} ** 2
pairs = []
for a in A:
    ax, ay, az = a.coord
    for b in B:
        dx = ax - b.coord[0]; dy = ay - b.coord[1]; dz = az - b.coord[2]
        d2 = dx*dx + dy*dy + dz*dz
        if d2 <= cut2:
            pairs.append((d2 ** 0.5, a, b))
pairs.sort(key=lambda t: t[0])
RESULT.update({{
    "sel1": {sel1!r}, "sel2": {sel2!r}, "cutoff": {float(cutoff)},
    "n_atoms_1": len(A), "n_atoms_2": len(B), "pair_count": len(pairs),
    "pairs": [{{
        "dist": round(d, 3),
        "a": {{"chain": a.chain, "resi": str(a.resi), "resn": a.resn, "name": a.name}},
        "b": {{"chain": b.chain, "resi": str(b.resi), "resn": b.resn, "name": b.name}},
    }} for d, a, b in pairs[:{int(limit)}]],
    "truncated": len(pairs) > {int(limit)},
}})
"""
    r = run_script(body)
    return {**r, "ok": "error" not in r["result"]}


def render(
    struct: str,
    out: str,
    preset: str = "journal_pastel",
    width: int = 2400,
    height: int = 1800,
    dpi: int = 300,
    commands: list[str] | None = None,
    zoom: str | None = None,
    zoom_buffer: float = 1.1,
    color_chains: bool = True,
    name: str = "obj",
    check: bool = True,
    autocrop: bool = True,
) -> dict:
    p = presets.get(preset)
    out_path = Path(out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    user_cmds = list(commands or [])
    body = f"""
{_load_snippet(struct, name)}
_apply_preset({preset!r})
"""
    if color_chains and p.get("chain_palette"):
        body += f'_color_chains({preset!r}, "polymer")\n'
    body += f"""
cmd.show("cartoon", "polymer")
for c in {user_cmds!r}:
    cmd.do(c)
"""
    # 超采样渲染再裁到目标尺寸：既撑满画面，又不因放大而糊
    ss = 1.6
    rw, rh = int(width * ss), int(height * ss)
    if zoom:
        body += f'cmd.viewport({rw}, {rh})\ncmd.zoom({zoom!r}, {zoom_buffer})\n'
    else:
        body += f'cmd.viewport({rw}, {rh})\ncmd.orient("all")\ncmd.zoom("all", 1.1)\n'
    body += f"""
cmd.ray({rw}, {rh})
cmd.png({_py(out_path)}, dpi={dpi})
RESULT.update({{
    "path": {str(out_path)!r},
    "preset": {preset!r},
    "objects": cmd.get_names("objects"),
    "atoms": cmd.count_atoms("all"),
    "chains": cmd.get_chains("polymer"),
}})
"""
    r = run_script(body)
    res = {"rc": r["rc"], "elapsed_s": r["elapsed_s"], "result": r["result"], "path": str(out_path)}
    if "error" in r["result"]:
        res["ok"] = False
        res["error"] = r["result"]["error"]
        return res
    if autocrop and out_path.exists():
        res["fit"] = fit_content(out_path, target=(width, height))
    if check:
        res["selfcheck"] = check_image(out_path, min_width=width, min_height=height)
        res["ok"] = res["selfcheck"]["ok"]
    else:
        res["ok"] = out_path.exists()
    return res


def quicklook(struct: str, out: str, commands: list[str] | None = None,
              preset: str = "flat", name: str = "obj") -> dict:
    """800×600 快速预览，用于迭代时自己看，不进正式交付。"""
    return render(struct, out, preset=preset, width=800, height=600, dpi=72,
                  commands=commands, color_chains=True, name=name)


def raw(script_path: str, timeout: int = 300) -> dict:
    """直接跑一个完整的 .py（自带 header，不注入）。"""
    exe = paths.pymol_exe()
    if not exe:
        raise RuntimeError("找不到 pymol 可执行文件")
    sp = Path(script_path)
    if not sp.exists():
        raise FileNotFoundError(sp)
    log_path = paths.tmpdir() / f"pm_{uuid.uuid4().hex}.log"
    t0 = time.time()
    try:
        with open(log_path, "w", encoding="utf-8") as fh:
            proc = subprocess.run([exe, "-cq", str(sp)], stdout=fh, stderr=subprocess.STDOUT, timeout=timeout)
        rc = proc.returncode
        log = log_path.read_text(encoding="utf-8", errors="replace")[-3000:]
    finally:
        try:
            log_path.unlink()
        except OSError:
            pass
    return {"rc": rc, "elapsed_s": round(time.time() - t0, 2), "log": log}


def version() -> dict:
    exe = paths.pymol_exe()
    if not exe:
        return {"found": False}
    r = run_script('RESULT["version"] = cmd.get_version()[0]\nRESULT["cwd"] = cmd.pwd()')
    return {"found": True, "exe": exe, "version": r["result"].get("version"),
            "elapsed_s": r["elapsed_s"], "log_tail": r["log"][-400:]}


_SAFE_NAME = re.compile(r"^[0-9A-Za-z]{4}$")
