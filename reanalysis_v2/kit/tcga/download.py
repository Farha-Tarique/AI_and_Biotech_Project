import json, hashlib, io, tarfile, subprocess, sys, pathlib
base = pathlib.Path.home() / "crc_repro/tcga"; out = base / "files"
hits = json.load(open(base / "files.json"))["data"]["hits"]
todo = [h for h in hits if not (out / h["file_name"]).exists()]
print("to download:", len(todo), flush=True)
for i in range(0, len(todo), 60):
    batch = todo[i:i + 60]
    body = json.dumps({"ids": [h["file_id"] for h in batch]})
    r = subprocess.run(["curl", "-sS", "-m", "1800", "--retry", "3", "-A", "data-client", "-H", "Content-Type: application/json",
                        "-X", "POST", "https://api.gdc.cancer.gov/data", "-d", body], capture_output=True, check=True)
    with tarfile.open(fileobj=io.BytesIO(r.stdout), mode="r:gz") as tf:
        for m in tf.getmembers():
            if m.isfile() and m.name.endswith(".tsv"):
                (out / pathlib.Path(m.name).name).write_bytes(tf.extractfile(m).read())
    print("batch", i // 60 + 1, "done", flush=True)
bad = [h["file_name"] for h in hits if hashlib.md5((out / h["file_name"]).read_bytes()).hexdigest() != h["md5sum"]]
print("files:", len(hits), "md5 mismatches:", len(bad), bad[:3])
