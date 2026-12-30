# molspec-mcp

![python](https://img.shields.io/badge/python-3.11%2B-blue)
![license](https://img.shields.io/badge/license-MIT-green)
![mcp](https://img.shields.io/badge/MCP-stdio%20server-purple)
![tools](https://img.shields.io/badge/tools-21-orange)
[![CI](https://github.com/WannaC77/molspec-mcp/actions/workflows/ci.yml/badge.svg)](https://github.com/WannaC77/molspec-mcp/actions/workflows/ci.yml)

**Turn structural biology ideas and mechanisms into accurate, reproducible, QA-gated PyMOL figures.**

> **English** | [简体中文](README.zh-CN.md)

---

## Why the Name `MolSpec`?

**MolSpec = Molecular Specification** — think of it as an *architectural blueprint and specification sheet* for molecular figures. Before a single render reaches a journal or slide, `MolSpec` locks down the exact geometry, bond orders, ring-plane normals, salt bridges, steric clashes, and visual QA checks into a verifiable `scene_manifest.json`. Its companion **[NanoStage](https://github.com/WannaC77/nanostage-mcp)** (*Nanoscale Stage*) then puts that verified specification on a physically lit 3D stage.

> **Spec first (`MolSpec`), then Stage (`NanoStage`).**

## Philosophy: Precision Visualization, Not Black-Box Discovery

`molspec-mcp` is built for one clear purpose: **helping researchers translate hypotheses, mechanisms, and molecular ideas into high-precision, error-free models and publication figures** — not to claim *de novo* drug discovery or replace wet-lab / free-energy validation.

Every distance, ring plane angle, salt bridge, clash count, and chemical descriptor shown on a figure is computed programmatically and audited by automated QA assertions.

```
Research Idea / Mechanism Hypothesis
    │
    ▼
molspec-mcp (this repo)
  ├── Fact Layer        ── pm_audit / pm_interactions / pm_site / pm_query
  ├── Pre-Viz Checks    ── pm_ligand / pm_ligand_fit / pm_drug_profile / pm_sar_grid / pm_dock (optional)
  ├── Figure Layer      ── pm_figure (CJK PIL annotations) / pm_structure_2d / pm_compose
  ├── QA Gate           ── pm_qa (coverage, occlusion, contrast, CVD safety) / pm_diff (pixel reproducibility)
  └── Bridge Export     ── pm_export_surface (SES .obj) / pm_export_manifest (scene_manifest.json)
                                       │
                                       ▼
                        nanostage-mcp (Cycles 3D hero & nanocarrier renders)
```

---

## Showcase

| MCS-Aligned SAR Highlighting (`pm_sar_grid`) | Verified 1K4T Structural Figure (`pm_figure`) |
| :---: | :---: |
| ![SAR grid demo](docs/images/sar_demo.png) | ![PyMOL overview demo](docs/images/pymol_overview_demo.png) |

---

## Why It Exists (Real Bugs It Eliminates)

| Common Failure in Scripted PyMOL Figures | How `molspec-mcp` Solves It |
|---|---|
| `np.linalg.svd` crashes PyMOL's bundled NumPy on Windows | Pure-Python 3×3 Jacobi eigendecomposition (order-invariant, `< 0.1°` error vs SVD) |
| Salt bridges misclassified as generic polar contacts or matching backbone atoms | Independent multi-label checks strictly restricted to charged atoms |
| Saturated ligand rings treated as aromatic π–π systems | Dual-track typing: RDKit exact aromaticity (SDF/SMILES) or `< 0.05 Å` planarity filter (bare PDB) |
| CJK labels render as tofu boxes (`□□□`) inside PyMOL | Marker-channel pixel mapping + PIL leader-line annotation layer with subject-avoidance |
| Dropping `alt B` accidentally deletes unique alternate-conformation ligands | Per-`(chain, resi)` primary `altloc` filtering |
| `cmd.save("surf.obj")` silently offsets vertices by `-scene_origin` | Forced identity view matrix before export (world-space Ångströms) |

---

## Installation

### Core (Zero-Compile, Cross-Platform)

```bash
git clone https://github.com/WannaC77/molspec-mcp.git
cd molspec-mcp
python -m venv .venv
.venv/Scripts/python.exe -m pip install -e .    # Linux/macOS: .venv/bin/python
```

Install PyMOL separately (e.g., `conda create -n molviz -c conda-forge pymol-open-source`). `molspec-mcp` auto-detects `PYMOL_EXE`, conda `molviz` environments, and `PATH`.

### Optional Docking Extra (`pm_dock`)

```bash
.venv/Scripts/python.exe -m pip install -e ".[docking]"
```

Download the official `AutoDock Vina` binary (e.g. `v1.2.7`) and set `VINA_EXE` (or place it in `PATH`).

---

## MCP Client Configuration

```json
{
  "mcpServers": {
    "molspec": {
      "command": "/path/to/molspec-mcp/.venv/Scripts/python",
      "args": ["-m", "molspec_mcp.server"],
      "env": {
        "PYTHONIOENCODING": "utf-8",
        "PYMOL_EXE": "/path/to/pymol",
        "MOLSPEC_MCP_WORKDIR": "/path/to/output_figures"
      }
    }
  }
}
```

---

## Tool Catalog (21 Tools)

| Category | Tools | Purpose |
|---|---|---|
| Environment | `pm_info`, `pm_env`, `pm_presets` | Executable probe, paths, styles & semantic palettes |
| Structural Facts | `pm_audit`, `pm_interactions`, `pm_site`, `pm_query` | QC checks, exact multi-label contacts, binding-site tables |
| Ligands & Pre-Viz Verification | `pm_ligand`, `pm_ligand_fit`, `pm_drug_profile`, `pm_sar_grid`, `pm_dock` | Any SMILES/SDF/PubChem prep, clash-checked conformer fit, Ro5/QED/SA/PAINS tables, MCS-aligned SAR grids, optional Vina docking |
| Rendering & Export | `pm_figure`, `pm_structure_2d`, `pm_compose`, `pm_export_surface`, `pm_export_manifest` | Headless journal figures (supports `transparent`), 2D grids, `1xN`/`Nx1`/`grid` compositing, world-space SES `.obj`, `scene_manifest.json` |
| QA & Escape Hatch | `pm_qa`, `pm_check`, `pm_diff`, `pm_script` | Hard composition/occlusion/contrast/CVD checks, pixel-diff reproducibility, custom scripts |

---

## Companion Repository

For Cycles-lit nanocarriers (liposomes, PEGylated liposomes, micelles) and cover-quality 3D renders consuming `scene_manifest.json`, see **[nanostage-mcp](https://github.com/WannaC77/nanostage-mcp)**.

## License

MIT License — © 2026 WannaC77. See [LICENSE](LICENSE) and [CITATION.cff](CITATION.cff).
