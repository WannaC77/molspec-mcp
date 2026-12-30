# Contributing

Thank you for helping keep `molspec-mcp` accurate, minimal, and maintainable!

## Design Principles

1. **Visualization fidelity over hype**: Every distance, angle, interaction label, or clash count shown on a figure must come from verifiable computation, never visual guesswork.
2. **Low maintenance**: Keep core dependencies minimal (`mcp`, `pillow`, `numpy`, `rdkit`). Docking dependencies stay under the optional `[docking]` extra.
3. **Cross-platform & Unicode safe**: Never hardcode personal paths. Use text-block RDKit interfaces (`MolFromMolBlock` / `MolFromPDBBlock`) so non-ASCII paths work cleanly on Windows.

## Local Verification

```bash
python -m pip install -e .
python -m unittest discover -s tests -v
```

To also run PyMOL integration tests locally, set `PYMOL_EXE` and `MOLSPEC_MCP_SAMPLE_PDB` (for example, a local copy of RCSB `1K4T.pdb`).

## Pull Requests

- Keep changes focused on a single concern.
- Add a regression test asserting concrete numeric behavior (not just exit code 0).
- Update both `README.md` and `README.zh-CN.md` when adding or changing MCP tool signatures.
