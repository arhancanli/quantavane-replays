# Red tables: R1 flip H9 at y=511 (all ones), R2 flip H9 at y=1 (unit vector e_0).
t = open("certs/h9_json.txt").read().strip()
for name, y in (("red_flip511", 511), ("red_flip1", 1)):
    l = list(t); l[y] = "1" if l[y] == "0" else "0"; open(f"certs/{name}.txt", "w").write("".join(l) + "\n")
