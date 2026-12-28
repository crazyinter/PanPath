import json
import urllib.request

URL = "https://zenodo.org/api/records/12692732"
with urllib.request.urlopen(URL, timeout=60) as resp:
    rec = json.load(resp)

print("title:", rec.get("metadata", {}).get("title", ""))
for f in rec["files"]:
    size_mb = f["size"] / 1e6
    print(f"{f['key']}\t{size_mb:.1f} MB\t{f['links']['self']}")
