# Changelog

## v0.4.0 (2026-12-30)

- **Scientific accuracy fixes**:
  - Replaced cross-product ring normal with pure-Python 3×3 Jacobi eigendecomposition (zero LAPACK crashes, order-invariant, `< 0.1°` vs SVD on `1K4T`).
  - Removed `if/elif` swallowing between polar contacts and salt bridges; restricted salt bridges strictly to charged atoms (zero backbone false positives).
  - Added dual-track ligand ring typing (`rdkit_exact` via SDF/SMILES, `planar_ring_heuristic` `< 0.05 Å` for bare PDBs).
  - Switched `altloc` handling to per-`(chain, resi)` primary selection so single-altloc residues are never dropped.
  - Fixed `water_count` ordering in `pm_audit`, insertion-code sorting (`100A`), hardcoded caveat strings, and `camptothecin` reference SMILES.
- **Visualization & QA upgrades**:
  - Expanded marker color table from 10 to 214 unique high-separation RGB markers.
  - Removed stale `id(mask)` global cache in `annotate.py`.
  - Added `transparent` rendering, `1xN` / `Nx1` / `grid` multi-panel layouts, and `pm_export_surface` (identity-view world-space `.obj`).
- **Pre-visualization chemistry verification**:
  - Generalized `pm_ligand` to arbitrary SMILES / SDF / PubChem names.
  - Added `pm_ligand_fit` (multi-conformer MCS alignment with clash quantification), `pm_drug_profile` (Ro5/Veber/QED/SA/PAINS/Brenk), `pm_sar_grid` (MCS-aligned differential substituent highlighting), and optional `pm_dock` (AutoDock Vina 1.2.7 + Meeko 0.9.0).
- **Cross-tool interoperability**:
  - Added `pm_export_manifest` outputting `scene_manifest.json` (v1.0) for seamless rendering in `nanostage-mcp`.
