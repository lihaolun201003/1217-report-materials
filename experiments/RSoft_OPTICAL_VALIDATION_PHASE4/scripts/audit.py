"""Audit the immutable evidence and raw archive chain."""
from collections import Counter
import json
from zipfile import ZipFile

from runtime import ROOT, P3
from run_rsoft import digest, write_json


def main():
    folders = [ROOT.parents[1]/"仿真/RSoft_OPTICAL_VALIDATION_1024",
               ROOT.parent/"RSoft_OPTICAL_VALIDATION_PHASE2",P3]
    results = []
    for folder in folders:
        manifest = folder/"MANIFEST.json"
        data = json.loads(manifest.read_text(encoding="utf-8"))
        items = data["files"]
        absent, mismatches, types = [], [], Counter()
        for label, entry in items.items():
            path = folder/label
            if not path.is_file():
                absent.append(label)
                continue
            if digest(path) != entry["sha256"]:
                mismatches.append(label)
            types[path.suffix] += 1
        results.append(dict(directory=folder.name,manifest_sha256=digest(manifest),
                            indexed=len(items),verified=sum(types.values())-len(mismatches),
                            types=types,absent=absent,hash_differences=mismatches))
    def archives(node):
        if "name" in node:
            yield node
        else:
            for key in ("base","overlay"):
                if node.get(key):
                    yield from archives(node[key])
    zip_results = []
    for entry in archives(data["archived_native_outputs"]):
        path = P3.parent/entry["name"]
        sha = digest(path)
        if sha != entry["sha256"]:
            raise ValueError(f"Raw archive hash differs: {path}")
        with ZipFile(path) as archive:
            count = len(archive.namelist())
        zip_results.append(dict(name=path.name,sha256=sha,members=count))
    write_json(ROOT/"00_baseline_audit/source_audit.json",dict(
        reference_commit="bf64cb69f541ba3f602c322b0c00fcf11c4bca04", phases=results,
        verified_archive_sha256=zip_results))


if __name__ == "__main__":
    main()
