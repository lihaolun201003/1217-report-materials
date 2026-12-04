"""Create and check the Phase 5 publication manifest. No Git mutation is performed."""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import subprocess
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "archive" / "PUBLISH_ALLOWLIST.csv"
EXCLUSIONS = ROOT / "archive" / "PUBLISH_EXCLUSIONS.csv"
REPLAY = ROOT / "archive" / "publication_replay"
GIT_PREFIX = "experiments/" + ROOT.name + "/"
TEXT_SUFFIXES = {".csv", ".json", ".md", ".ps1", ".py", ".txt", ".tsv"}
FIELD_SUFFIXES = {
    ".dat", ".dataindex", ".fld", ".fst", ".grd", ".ind", ".log",
    ".mon", ".msh", ".nef", ".pcs", ".pdr", ".pfd", ".pmn", ".pmr",
    ".ptm", ".seed", ".tmn", ".vdt",
}
DATA_ARRAYS = {
    "N_incoherent_multimode_network/network_validity_mask.npz",
    "N_incoherent_multimode_network/board_power_transfer_matrix.npz",
}
PORTABLE_METADATA = {
    "00_audit/REAL_GEOMETRY_REQUIREMENTS.csv",
    "00_audit/geometry_evidence.json",
    "M_single_channel_budget/board_per_route_loss_v2.csv",
    "M_single_channel_budget/route_component_intervals.csv",
    "M_single_channel_budget/source_manifest.json",
    "N_incoherent_multimode_network/source_manifest.json",
    "checkpoint.json",
}
PACK_MIN = 8 * 1024**2
FILE_MAX = 32 * 1024**2
BLOCK = 1024**2
PRIVATE_LOCATION = re.compile(
    r'(?i)(?:\b[a-z]:[/\\]+(?=[^\s/\\"]+)|'
    r'(?<![\w./\\-])\\{2,8}[-.\w]+\\{1,8}[-.$\w]+(?:[/\\]|(?=["\s,]|$))|'
    r'/(?:Users|home|mnt|private|var/(?:tmp|folders))[/\\][\w.-]+|'
    r'\b(?:AppData|OneDrive|Graduation Project)[/\\]+)'
)
CREDENTIAL = re.compile(
    r'(?i)(?:-----BEGIN (?:[A-Z0-9 ]* )?PRIVATE KEY-----|'
    r'\b(?:gh[pousr]_[a-z0-9]{20,}|github_pat_[a-z0-9_]{20,}|'
    r'AKIA[0-9A-Z]{16}|ASIA[0-9A-Z]{16}|xox[baprs]-[a-z0-9-]{10,}|'
    r'AIza[a-z0-9_-]{30,}|sk-(?:proj-)?[a-z0-9_-]{24,})\b|'
    r'https?://[^/\s:@]+:[^/\s@]+@|'
    r'(?:password|passwd|secret|access.?token|api.?key)\s*["\x27]?\s*[:=]\s*'
    r'["\x27][a-z0-9+/_=-]{8,}["\x27])'
)
LICENSE_CONTENT = re.compile(
    r'(?im)^(?:SERVER\s+\S+\s+\S+|VENDOR\s+\S+|'
    r'(?:INCREMENT|FEATURE)\s+\S+\s+\S+\s+\S+)|'
    r'\b(?:(?:LM|SNPSLMD|RSOFT|RSLM)_' r'LICENSE_FILE|FLEXLM_' r'DIAGNOSTICS)\b'
)


def relative(path):
    return path.relative_to(ROOT).as_posix()


def local_path(value):
    component = PurePosixPath(value)
    if component.is_absolute() or not component.parts or any(
        part in {"..", "."} or ":" in part or "\\" in part
        for part in component.parts
    ):
        raise ValueError(f"invalid manifest path: {value!r}")
    path = ROOT.joinpath(*component.parts)
    if not path.resolve().is_relative_to(ROOT):
        raise ValueError(f"path outside Phase 5: {value!r}")
    return path


def hash_stream(stream):
    digest = hashlib.sha256()
    for block in iter(lambda: stream.read(BLOCK), b""):
        digest.update(block)
    return digest.hexdigest()


def sha256(path):
    with path.open("rb") as stream:
        return hash_stream(stream)


def content_issue(content):
    if CREDENTIAL.search(content):
        return "credential_pattern"
    if LICENSE_CONTENT.search(content):
        return "software_license_content"
    if PRIVATE_LOCATION.search(content):
        return "machine_absolute_or_private_path"
    return ""


def scan_text(stream):
    try:
        with io.TextIOWrapper(stream, encoding="utf-8-sig", errors="strict") as reader:
            tail = ""
            for block in iter(lambda: reader.read(BLOCK), ""):
                if "\0" in block:
                    return "binary_in_text"
                issue = content_issue(tail + block)
                if issue:
                    return issue
                tail = block[-512:]
    except UnicodeDecodeError:
        return "unverified_text_encoding"
    return ""


def scan_npy(stream):
    if stream.read(6) != b"\x93NUMPY":
        return "invalid_array_header"
    version = stream.read(2)
    header_size = 2 if version[:1] == b"\x01" else 4
    size = int.from_bytes(stream.read(header_size), "little")
    if size <= 0 or size > 16_384:
        return "invalid_array_header"
    import ast
    try:
        header = ast.literal_eval(stream.read(size).decode("latin-1"))
        dtype = header["descr"]
    except (ValueError, SyntaxError, KeyError, TypeError):
        return "invalid_array_header"
    if not isinstance(dtype, str) or not re.fullmatch(r"[<>=|][?biufcUS]\d+", dtype):
        return "array_dtype_outside_schema"
    if dtype[1] in "US":
        encoding = "utf-8"
        if dtype[1] == "U":
            encoding = "utf-32-be" if dtype[0] == ">" else "utf-32-le"
        tail = ""
        for block in iter(lambda: stream.read(BLOCK), b""):
            try:
                decoded = block.decode(encoding).replace("\0", " ")
            except UnicodeDecodeError:
                return "unverified_array_text_encoding"
            issue = content_issue(tail + decoded)
            if issue:
                return issue
            tail = decoded[-512:]
    return ""


def scan_npz(stream):
    try:
        with zipfile.ZipFile(stream) as archive:
            items = archive.infolist()
            if not items or len(items) > 400 or sum(item.file_size for item in items) > 512 * 1024**2:
                return "array_archive_size_outside_schema"
            for item in items:
                if not re.fullmatch(r"[A-Za-z0-9_-]+\.npy", item.filename):
                    return "array_archive_member_outside_schema"
                with archive.open(item) as member:
                    issue = scan_npy(member)
                    if issue:
                        return issue
                    for _ in iter(lambda: member.read(BLOCK), b""):
                        pass
    except (zipfile.BadZipFile, RuntimeError, ValueError):
        return "invalid_array_archive"
    return ""


def exclusion(path, filesystem_path=None):
    filesystem_path = filesystem_path or path
    location = relative(path)
    parts = path.relative_to(ROOT).parts
    folded = {part.lower() for part in parts}
    if parts == (".gitattributes",):
        return "" if path.read_bytes() == b"* -text\n" else "unreviewed_archive_attributes"
    if path == EXCLUSIONS:
        return "local_detailed_exclusion_inventory"
    if parts[:3] == ("logs", "q_scheduler", "attempts") or path.name == "control.json":
        return "runtime_attempt_cache_or_control"
    if parts[:2] == ("board_results", "replay") or parts[:2] == ("logs", "publication_acceptance"):
        return "independent_replay_scratch_data"
    if parts[0] == "archive" and (path == MANIFEST or path.is_relative_to(REPLAY)):
        return "managed_publication_metadata"
    if path.is_symlink() or any(part in {".git", "__pycache__", ".pytest_cache"} for part in folded):
        return "link_or_tool_cache"
    if any(part.startswith(".") for part in parts) or path.suffix in {".pid", ".lock", ".tmp"}:
        return "runtime_control_or_hidden_file"
    if any(re.search(r"(^|[_.-])(?:licen[cs]e|flexlm|credential|token|secret)(?:[_.-]|$)", part, re.I)
           for part in parts):
        return "credential_or_software_license_filename"
    if any(part in {"native", "prelaunch_path_failure", "solver_logs"} or
           part.startswith("native_") and part.endswith("_raw") for part in folded):
        return "local_native_or_raw_solver_artifact"
    if re.search(r"^(?:source|workspace|cache|raw|runtime)_(?:root|location|directories)\.", path.name, re.I):
        return "local_runtime_inventory"
    if path.suffix in FIELD_SUFFIXES or re.fullmatch(r"\.[pm]\d+", path.suffix, re.I):
        return "local_native_or_raw_solver_artifact"
    if content_issue(location):
        return "private_or_sensitive_relative_name"
    if location.endswith("/board_power_transfer_matrix.npz") and path.stat().st_size > FILE_MAX:
        return "local_large_derived_topology_array_indexed"
    if location in DATA_ARRAYS:
        with filesystem_path.open("rb") as stream:
            return scan_npz(stream)
    if path.suffix not in TEXT_SUFFIXES:
        return "format_outside_reviewed_release_scope"
    with filesystem_path.open("rb") as stream:
        return scan_text(stream)


def dump_csv(path, fields, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as stream:
        output = csv.DictWriter(stream, fields, lineterminator="\n")
        output.writeheader()
        output.writerows(rows)


def pack(source, target, digest):
    if target.is_file():
        try:
            with gzip.open(target, "rb") as stream:
                if hash_stream(stream) == digest:
                    return
        except (OSError, EOFError):
            pass
        raise FileExistsError(f"stale archive for {relative(source)}; inspect before replacing")
    target.parent.mkdir(parents=True, exist_ok=True)
    with source.open("rb") as original, target.open("xb") as packed:
        with gzip.GzipFile(filename="", mode="wb", fileobj=packed, compresslevel=6, mtime=0) as stream:
            shutil.copyfileobj(original, stream, BLOCK)


def workspace_substitutions():
    native_name = "仿真"
    bindings = [
        (ROOT.parents[1], "REPO_ROOT"),
        (ROOT.parents[2] / native_name, "NATIVE_READONLY"),
    ]
    substitutions = {}
    for path, label in bindings:
        for separator in ("\\", "/"):
            for count in ((1, 2, 4, 8) if separator == "\\" else (1,)):
                marks = separator * count
                prefix = str(path).replace("\\", "/").replace("/", marks)
                extensions = ("", marks + marks + "?" + marks) if separator == "\\" else ("",)
                for extension in extensions:
                    origin = (extension + prefix).encode("utf-8")
                    token = label.encode("ascii")
                    substitutions[origin + marks.encode("ascii")] = token + b"/"
                    substitutions[origin] = token
    return sorted(substitutions.items(), key=lambda item: len(item[0]), reverse=True)


def historical_workspace_pattern():
    patterns = []
    for separator in ("\\", "/"):
        for count in ((1, 2, 4, 8) if separator == "\\" else (1,)):
            marks = separator * count
            prefix = str(ROOT.parents[2]).replace("\\", "/").replace("/", marks)
            project = re.escape((prefix + marks + "work" + marks).encode("utf-8"))
            patterns.append(project + rb"[A-Za-z0-9][A-Za-z0-9_.-]+" + re.escape(marks.encode("utf-8")))
    return re.compile(b"|".join(sorted(patterns, key=len, reverse=True)))


def pack_portable(source, target):
    replacements = workspace_substitutions()
    historical = historical_workspace_pattern()
    workspace_name = ROOT.parents[2].name.encode("utf-8")
    digest = hashlib.sha256()
    target.parent.mkdir(parents=True, exist_ok=True)
    pending = tempfile.NamedTemporaryFile(
        dir=target.parent, prefix=target.name + ".", suffix=".tmp", delete=False
    )
    temporary = Path(pending.name)
    try:
        with source.open("rb") as original, pending:
            with gzip.GzipFile(filename="", mode="wb", fileobj=pending, compresslevel=6, mtime=0) as output:
                for line in original:
                    if workspace_name in line:
                        line = historical.sub(b"LEGACY_ROUTE_ARCHIVE/", line)
                        for private, portable in replacements:
                            line = line.replace(private, portable)
                    digest.update(line)
                    output.write(line)
        expected = digest.hexdigest()
        with gzip.open(temporary, "rb") as stream:
            if hash_stream(stream) != expected:
                raise ValueError(f"portable archive digest mismatch: {relative(source)}")
        with gzip.open(temporary, "rb") as stream:
            issue = scan_text(stream)
        if not issue:
            os.replace(temporary, target)
        return expected, issue
    finally:
        temporary.unlink(missing_ok=True)

def create_manifest():
    rows = []
    exclusions = []
    walk_root = ROOT
    if os.name == "nt":
        walk_root = Path("\\\\?\\" + str(ROOT))
    files = (
        (ROOT / (Path(folder) / name).relative_to(walk_root), Path(folder) / name)
        for folder, _, names in os.walk(walk_root)
        for name in names
    )
    for path, filesystem_path in sorted(files):
        issue = exclusion(path, filesystem_path)
        if issue == "managed_publication_metadata":
            continue
        source_sha = ""
        restored_sha = ""
        transformation = ""
        payload = path
        port = issue == "machine_absolute_or_private_path" and relative(path) in PORTABLE_METADATA
        if not issue or port:
            source_sha = sha256(filesystem_path)
            if port or filesystem_path.stat().st_size > PACK_MIN:
                payload = REPLAY / (relative(path) + ".gz")
                if port:
                    restored_sha, issue = pack_portable(path, payload)
                    transformation = "portable_workspace_provenance"
                else:
                    pack(path, payload, source_sha)
                    restored_sha = source_sha
                    transformation = "gzip_original"
            if not issue and payload.stat().st_size > FILE_MAX:
                issue = "compressed_payload_over_release_size_limit"
        if issue or payload != path:
            exclusions.append({
                "phase5_path": relative(path),
                "bytes": filesystem_path.stat().st_size,
                "reason": issue or ("original_contains_private_provenance" if port else "original_encoded_as_verified_gzip"),
                "sha256_if_indexed": source_sha,
            })
        if not issue:
            rows.append({
                "git_path": GIT_PREFIX + relative(payload),
                "bytes": payload.stat().st_size,
                "sha256": sha256(payload) if payload != path else source_sha,
                "restore_as": relative(path) if payload != path else "",
                "restored_sha256": restored_sha,
                "source_sha256": source_sha,
                "transformation": transformation,
            })
    approved = {row["git_path"] for row in rows}
    for path in sorted(REPLAY.rglob("*.gz")):
        if GIT_PREFIX + relative(path) not in approved:
            exclusions.append({
                "phase5_path": relative(path),
                "bytes": path.stat().st_size,
                "reason": "replay_pack_not_manifested",
            })
    fields = ["git_path", "bytes", "sha256", "restore_as", "restored_sha256", "source_sha256", "transformation"]
    dump_csv(MANIFEST, fields, sorted(rows, key=lambda row: row["git_path"]))
    dump_csv(EXCLUSIONS, ["phase5_path", "bytes", "reason", "sha256_if_indexed"], exclusions)
    print(f"approved payloads={len(rows)} bytes={sum(row['bytes'] for row in rows)}")
    print(f"exclusion rows={len(exclusions)} compressed payloads={sum(bool(row['restore_as']) for row in rows)}")


def verified_rows():
    with MANIFEST.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    names = set()
    restore = set()
    for row in rows:
        name = row["git_path"]
        if not name.startswith(GIT_PREFIX) or name in names or content_issue(name):
            raise ValueError(f"invalid publication path: {name!r}")
        names.add(name)
        path = local_path(name[len(GIT_PREFIX):])
        if path.is_symlink() or path.stat().st_size > FILE_MAX or path.stat().st_size != int(row["bytes"]):
            raise ValueError(f"invalid file or size: {name}")
        if sha256(path) != row["sha256"]:
            raise ValueError(f"SHA-256 mismatch: {name}")
        destination = row["restore_as"]
        if destination:
            transformation = row["transformation"]
            if transformation not in {"gzip_original", "portable_workspace_provenance"}:
                raise ValueError(f"invalid transformation: {name}")
            if transformation == "gzip_original" and row["restored_sha256"] != row["source_sha256"]:
                raise ValueError(f"lossless replay digest mismatch: {name}")
            if transformation == "portable_workspace_provenance" and destination not in PORTABLE_METADATA:
                raise ValueError(f"unexpected provenance transformation: {name}")
            if not re.fullmatch(r"[a-f0-9]{64}", row["source_sha256"]):
                raise ValueError(f"missing original digest: {name}")
            if destination in restore or path != REPLAY / (destination + ".gz") or content_issue(destination):
                raise ValueError(f"invalid restore mapping: {name}")
            restore.add(destination)
            restored = local_path(destination)
            with gzip.open(path, "rb") as stream:
                if hash_stream(stream) != row["restored_sha256"]:
                    raise ValueError(f"restored SHA-256 mismatch: {name}")
            if destination in DATA_ARRAYS:
                with gzip.open(path, "rb") as stream:
                    issue = scan_npz(stream)
            elif restored.suffix in TEXT_SUFFIXES:
                with gzip.open(path, "rb") as stream:
                    issue = scan_text(stream)
            else:
                issue = "restore_format_outside_reviewed_release_scope"
        elif row["sha256"] != row["source_sha256"] or row["transformation"] or row["restored_sha256"]:
            issue = "invalid_standalone_payload_provenance"
        elif path.is_relative_to(REPLAY):
            issue = "archive_missing_restore_mapping"
        else:
            issue = exclusion(path)
        if issue:
            raise ValueError(f"release content check failed: {name}: {issue}")
        yield row, path


def verify_index(rows):
    repo = ROOT.parents[1]
    expected = {row["git_path"]: row["sha256"] for row, _ in rows}
    expected[GIT_PREFIX + relative(MANIFEST)] = sha256(MANIFEST)
    actual = subprocess.check_output(
        ["git", "diff", "--cached", "--name-only", "--no-renames", "-z"], cwd=repo
    ).decode("utf-8").rstrip("\0").split("\0")
    if set(actual) != set(expected):
        raise ValueError(f"index scope mismatch: expected={len(expected)}, actual={len(actual)}")
    for name, digest in expected.items():
        with subprocess.Popen(["git", "cat-file", "blob", ":" + name], cwd=repo, stdout=subprocess.PIPE) as process:
            actual_hash = hash_stream(process.stdout)
            if process.wait() or actual_hash != digest:
                raise ValueError(f"staged bytes differ: {name}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["inventory", "verify", "restore", "paths", "verify-index"])
    args = parser.parse_args()
    if args.action == "inventory":
        create_manifest()
        return
    rows = list(verified_rows())
    if args.action == "paths":
        for row, _ in rows:
            print(row["git_path"])
        print(GIT_PREFIX + relative(MANIFEST))
        return
    if args.action == "restore":
        for row, packed in rows:
            if row["restore_as"]:
                target = local_path(row["restore_as"])
                if target.is_file():
                    if sha256(target) not in {row["restored_sha256"], row["source_sha256"]}:
                        raise FileExistsError(f"existing non-matching file: {relative(target)}")
                    continue
                target.parent.mkdir(parents=True, exist_ok=True)
                with gzip.open(packed, "rb") as stream, target.open("xb") as output:
                    shutil.copyfileobj(stream, output, BLOCK)
                if sha256(target) != row["restored_sha256"]:
                    raise ValueError(f"restored file failed digest check: {relative(target)}")
    if args.action == "verify-index":
        verify_index(rows)
    print(f"{args.action}: {len(rows)} checked payloads")


if __name__ == "__main__":
    main()
