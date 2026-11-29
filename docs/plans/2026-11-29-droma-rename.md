# Rename the package to droma

**Goal:** Use `droma` for the R package and service code, with `droma_*`
functions and `DROMA_*` environment variables.

**Scope:** Keep the repository at `droma/droma_database`; preserve the detached
`phd/dromas` service checkpoint and the historical records of its old name.
Keep database filenames, contents, and statistical behavior unchanged.

1. Add a test requiring the `droma` namespace, public exports, and both
   registered native routines. Verify that it fails before the rename.
2. Rename the main checkout's service and R-package directories. Update package
   metadata, R and C++ symbols, runtime configuration, scripts, Web, MCP,
   deployment files, and current documentation. Regenerate R documentation.
3. Run the package tests and build/install checks. Exercise Web/API and both
   MCP modes using separate ports, and verify the existing checkpoint stays up.
4. Review remaining old-name references, then commit and push the change.
