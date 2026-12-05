"""Verify the saved files and, optionally, the two legacy ZIP inputs."""

import argparse
from hashlib import file_digest, sha256
import json
from pathlib import Path
from zipfile import ZipFile


def file_hash(path: Path) -> str:
    with path.open("rb") as source:
        return file_digest(source, "sha256").hexdigest()


def verify(root: Path, zip_root: Path | None) -> None:
    manifest = json.loads((root / "manifest.json").read_text(encoding="utf-8"))
    expected_files: dict[str, str] = {}
    expected_members: dict[str, dict[str, str]] = {key: {} for key in manifest["archives"]}
    for entry in manifest["metadata"] + manifest["entries"]:
        archive_members = expected_members[entry["archive"]]
        member, expected = entry["member"], entry["sha256"]
        if archive_members.setdefault(member, expected) != expected:
            raise SystemExit(f"Conflicting source digests: {member}")
        relative = entry.get("path")
        if relative is None:
            original = entry["original_path"].replace("\\", "/").split("/")
            if (
                entry["archive"] != "worktree"
                or original[:1] != ["build"]
                or len(original) < 3
                or original[1] not in {"actionlint-tool", "chktex-tool"}
            ):
                raise SystemExit(f"Unexpected omitted evidence: {entry['original_path']}")
            continue
        if expected_files.setdefault(relative, expected) != expected:
            raise SystemExit(f"Conflicting saved digests: {relative}")

    if len(expected_files) != manifest["summary"]["files"] + len(manifest["metadata"]):
        raise SystemExit("Saved file count does not match the inventory")
    for relative, expected in expected_files.items():
        path = (root / relative).resolve(strict=True)
        if not path.is_relative_to(root) or file_hash(path) != expected:
            raise SystemExit(f"Saved file failed verification: {relative}")
    print(f"Verified {len(expected_files)} saved files against the manifest.")

    if zip_root is None:
        return
    for kind, entry in manifest["archives"].items():
        path = zip_root / entry["name"]
        if file_hash(path) != entry["sha256"]:
            raise SystemExit(f"Archive digest mismatch: {path}")
        with ZipFile(path) as source:
            members = {info.filename for info in source.infolist() if not info.is_dir()}
            if members != set(expected_members[kind]):
                raise SystemExit(f"Archive member coverage mismatch: {path}")
            for member, expected in expected_members[kind].items():
                if sha256(source.read(member)).hexdigest() != expected:
                    raise SystemExit(f"Archive member verification failed: {member}")
        print(f"Verified {len(members)} indexed members in {path.name}.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--zip-root", type=Path, help="Directory containing both original archives.")
    options = parser.parse_args()
    verify(Path(__file__).resolve().parent, options.zip_root)
