# `scene_manifest.json` Specification (v1.0)

`scene_manifest.json` decouples **structural fact extraction** (e.g., `molspec-mcp`) from **high-end 3D rendering** (e.g., `nanostage-mcp` or any custom renderer).

## Coordinate & Unit Contract

- All coordinates, distances, and exported `.obj` meshes are stored in **world space · Ångströms (Å)**.
- When exporting from PyMOL, set an **identity view matrix** (`[1,0,0, 0,1,0, 0,0,1, 0,0,0, 0,0,0, 0.1,1000,0]`) before `cmd.save("pocket_ses.obj")`. Note that `cmd.reset()` translates exported vertices by `-scene_origin`.
- Downstream Blender importers should convert `Å → nm` via `global_scale=0.1` and explicit axis mapping (`forward_axis='Y'`, `up_axis='Z'`).

## Top-Level Fields

| Field | Type | Description |
|---|---|---|
| `schema_version` | string | `"1.0"` |
| `units` | string | `"angstrom"` |
| `title` | string | Human-readable scene title |
| `receptor` | object | `{pdb_path, altloc_policy, chains: {protein, nucleic}, n_atoms}` |
| `ligand` | object | `{name, selection, sdf_path, carbon_color}` |
| `pocket` | object | `{cutoff_angstrom, residues[], surface_obj?}` |
| `interactions` | array | `[{kind, a: {label, xyz}, b: {label, xyz}, dist, color}]` |
| `palette` | object | Semantic hex color palette shared across 2D & 3D renders |
| `caveat` | string | Dynamically computed hydrogen/ring-typing/altloc disclosure |
