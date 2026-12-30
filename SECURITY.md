# Security Policy

`molspec-mcp` is designed as a **local stdio MCP server** running under the user's own OS account.

## Important Security Notes

- The `pm_script` tool executes a local PyMOL Python script supplied by the caller. **Do not expose this MCP server over an unauthenticated network endpoint** or pass untrusted third-party scripts into `pm_script`.
- Local file paths provided to tools are read directly using the permissions of the local user running the server.
- No telemetry, credentials, or user data are transmitted externally (optional PubChem name lookup only runs when `offline=False` and an unknown name is requested).

## Reporting Issues

Please open a private security advisory on GitHub (<https://github.com/WannaC77/molspec-mcp/security/advisories>) for any vulnerability report.
