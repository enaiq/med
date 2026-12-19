"""Compare the two official StateNet ZIPs: BioCode v1.0 then GitHub."""
import json
import sys
from hashlib import sha256
from pathlib import Path, PurePosixPath
from zipfile import ZipFile

def manifest(path):
    digest = lambda value: sha256(value).hexdigest()
    path = Path(path)
    with ZipFile(path) as archive:
        entries = [item for item in archive.infolist() if not item.is_dir()]
        paths = [PurePosixPath(item.filename).parts for item in entries]
        assert all(len(parts) >= 2 for parts in paths)
        assert len({parts[0] for parts in paths}) == 1
        subpaths = ["/".join(parts[1:]) for parts in paths]
        assert len(set(subpaths)) == len(entries)
        content = {name: archive.read(item) for name, item in zip(subpaths, entries)}
        meta = {"size": path.stat().st_size, "sha256": digest(path.read_bytes()),
                "comment": archive.comment.decode("ascii")}
        return meta, content

bio, bio_files = manifest(sys.argv[1])
git, git_files = manifest(sys.argv[2])
assert bio["comment"] == git["comment"]
assert bio_files == git_files
print(json.dumps({"biocode": bio, "github": git,
                  "identical_source_files_sha256":
                  {k: sha256(v).hexdigest() for k,v in sorted(bio_files.items())}}, indent=2))
