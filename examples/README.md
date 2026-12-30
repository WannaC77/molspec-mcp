# Examples

All examples use public RCSB PDB entries (e.g., `1K4T`, `1UBQ`). No copyrighted datasets are bundled inside this repository.

## 1. Three-Panel Structural Mechanism Figure (`make_figures.py`)

Download `1K4T.pdb` into `data/1K4T.pdb` (or pass your own PDB path), then run:

```bash
python examples/make_figures.py ./out_figs
```

Outputs per panel: final `.png` (with CJK PIL annotations & scalebar), `_raw.png`, `_markers.png`, `.pse` session snapshot, and `.spec.json` reproducible spec.

## 2. Export `scene_manifest.json` for Blender Cycles

```python
from molspec_mcp import manifest

manifest.export_manifest(
    struct="data/1K4T.pdb",
    ligand_sel="resn TTC",
    outdir="./out_manifest",
    title="Top1-DNA-Topotecan complex",
    ligand_name="topotecan",
    remove_resn=["TTC", "TTG"],
    export_surface=True,
)
```

Feed `./out_manifest/scene_manifest.json` directly into `nanostage-mcp`'s `bl_from_manifest` tool.
