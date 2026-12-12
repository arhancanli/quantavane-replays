# Data extraction only: reads H9_witness.json (key "F") and the text of C37aMasterH9.lean (h9Mask, h9Terms).
# Writes certs/h9_json.txt and certs/h9_lean.txt (512 chars '0'/'1', index y = sum x_i 2^i) and certs/h9_terms_lean.txt.
import json, re, sys, os
d = sys.argv[1]
w = json.load(open(os.path.join(d, "H9_witness.json")))
F = w["F"]; assert len(F) == 512 and all(v in (0, 1) and type(v) is int for v in F), (len(F))
src = open(os.path.join(d, "C37aMasterH9.lean")).read()
m = int(re.search(r"def h9Mask : ℕ := 0x([0-9a-fA-F]+)", src).group(1), 16)
assert m < 2**512
L = [(m >> y) & 1 for y in range(512)]
blk = src[src.index("def h9Terms"):]; blk = blk[:blk.index("]")]
terms = [(int(a), int(b)) for a, b in re.findall(r"\((\d+),\s*(-?\d+)\)", blk)]
os.makedirs("certs", exist_ok=True)
open("certs/h9_json.txt", "w").write("".join(map(str, F)) + "\n")
open("certs/h9_lean.txt", "w").write("".join(map(str, L)) + "\n")
open("certs/h9_terms_lean.txt", "w").write("".join(f"{a} {b}\n" for a, b in terms))
print("extract: json==lean", F == L, "terms", len(terms), "keys", sorted(w.keys()))
