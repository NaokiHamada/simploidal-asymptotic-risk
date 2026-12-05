# December 5 worktree archive

This archive supplements the [selected December 5 replays](../README.md) and the [verified graph-design replays](../../2026-12-06/legacy-graph-replays/README.md). It contains the original review transcripts, PR drafts, validation scripts, inputs, and outputs recovered from two retired worktree ZIPs. The original bytes are preserved. The [source indexes](source-index/) and [manifest](manifest.json) record the source worktree, revision, paths, and SHA-256 digests. The downloaded Actionlint and ChkTeX distributions were omitted and are identified in the manifest.

The prior preservation revision was `3339824aa21ca9ed433310ce6987bf91b414ac67`. The manifest and the 1,792 captured files were carried over byte-for-byte. The PDF and generated TeX archive use Git LFS. Their SHA-256 values are checked alongside the rest of the archive.

## Verify the archive

Run from the root of the theory repository with Git LFS enabled and Python 3.11 or later.

```sh
git lfs pull
python -B research/evidence/2026-12-05/worktree-archive/verify_archive.py
```

The optional `--zip-root <directory>` argument supports comparison with the original ZIPs if a copy is available. It checks their digests and inventory coverage.

## Replay the research material

Use the maintained commands in the [December 5 evidence record](../README.md) for the numerical experiments. The archived scripts are under `files/<source-archive>/<worktree>/`. For stand-alone scripts, start in the captured directory. For scripts that import `tools.risk_research`, add the appropriate monograph checkout to `PYTHONPATH` and use the revision and dependencies indicated by the script or source index. The captured `.research` paths are versioned here.

The [monograph](../../../../docs/index.rst) gives the mathematical statements. Older transcripts and search outputs preserve the evidence and discussion for their recorded cases.
