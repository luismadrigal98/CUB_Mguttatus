"""Synthetic check of divergence_by_gene.py --utr-tracks.

One chromosome, one plus-strand gene with a 5' UTR, two CDS pieces and a 3' UTR, plus
another gene's CDS inside the first gene's 5' UTR. Each outgroup is a one-block MAF
that aligns the whole chromosome with a few substitutions. The UTR track must carry the
outgroup base at every UTR position outside any CDS and '-' everywhere else, and the
default outputs must not change when the flag is given.
Run from the repository root: python3 tests/test_divergence_utr_tracks.py
"""
import gzip
import os
import subprocess
import sys
import tempfile

SCRIPT = os.path.join("miscellanea_code", "divergence_by_gene.py")


def main():
    tmp = tempfile.mkdtemp()
    L = 700
    ref = bytearray(b"ACGT" * (L // 4))
    gen = os.path.join(tmp, "g.fa")
    open(gen, "wb").write(b">Chr_01\n" + bytes(ref) + b"\n")
    gff = os.path.join(tmp, "a.gff3")
    with open(gff, "w") as f:
        f.write("##gff-version 3\n")
        f.write("Chr_01\tt\tgene\t101\t520\t.\t+\t.\tID=MgIM767.01G000100\n")
        f.write("Chr_01\tt\tmRNA\t101\t520\t.\t+\t.\tID=MgIM767.01G000100.1;Parent=MgIM767.01G000100;longest=1\n")
        f.write("Chr_01\tt\tfive_prime_UTR\t101\t150\t.\t+\t.\tParent=MgIM767.01G000100.1\n")
        f.write("Chr_01\tt\tCDS\t151\t200\t.\t+\t0\tParent=MgIM767.01G000100.1\n")
        f.write("Chr_01\tt\tCDS\t401\t480\t.\t+\t1\tParent=MgIM767.01G000100.1\n")
        f.write("Chr_01\tt\tthree_prime_UTR\t481\t520\t.\t+\t.\tParent=MgIM767.01G000100.1\n")
        f.write("Chr_01\tt\tgene\t120\t130\t.\t+\t.\tID=MgIM767.01G000900\n")
        f.write("Chr_01\tt\tmRNA\t120\t130\t.\t+\t.\tID=MgIM767.01G000900.2;Parent=MgIM767.01G000900\n")
        f.write("Chr_01\tt\tCDS\t120\t130\t.\t+\t0\tParent=MgIM767.01G000900.2\n")
    aln = os.path.join(tmp, "aln")
    for t, subs in (("JUNG1", {110: ord("T"), 500: ord("A")}), ("KONZA", {})):
        q = bytearray(ref)
        for p1, b in subs.items():
            q[p1 - 1] = b
        d = os.path.join(aln, "Chr_01", t); os.makedirs(d)
        with open(os.path.join(d, "aln.maf"), "wb") as fh:
            fh.write(b"##maf version=1\na score=0\n")
            fh.write(b"s Chr_01 0 %d + %d " % (L, L) + bytes(ref) + b"\n")
            fh.write(b"s q 0 %d + %d " % (L, L) + bytes(q) + b"\n\n")

    def run(out, extra):
        r = subprocess.run([sys.executable, SCRIPT, "--genome", gen, "--gff", gff, "--aln-dir", aln,
                            "--chroms", "Chr_01", "--out-dir", out] + extra, capture_output=True, text=True)
        if r.returncode != 0:
            sys.exit(r.stderr)

    base, new = os.path.join(tmp, "base"), os.path.join(tmp, "new")
    run(base, []); run(new, ["--utr-tracks"])
    ok = True
    for fn in sorted(os.listdir(base)):
        a, b = open(os.path.join(base, fn), "rb").read(), open(os.path.join(new, fn), "rb").read()
        if fn.endswith(".gz"):
            a, b = gzip.decompress(a), gzip.decompress(b)
        if a != b:
            print("FAIL: default output changes with --utr-tracks:", fn); ok = False
    for t, expect110, expect500 in (("JUNG1", "T", "A"), ("KONZA", chr(ref[109]), chr(ref[499]))):
        seq = gzip.open(os.path.join(new, f"utr_outgroup_{t}.fa.gz")).read().split(b"\n")[1].decode()
        keep = set(range(101, 120)) | set(range(131, 151)) | set(range(481, 521))   # 1-based
        bad = [p for p in range(1, L + 1) if (seq[p - 1] != "-") != (p in keep)]
        if bad:
            print(f"FAIL {t}: track coverage wrong at {bad[:10]}"); ok = False
        if seq[109] != expect110 or seq[499] != expect500:
            print(f"FAIL {t}: bases at 110/500 are {seq[109]}/{seq[499]}"); ok = False
    if not ok:
        sys.exit(1)
    print("divergence UTR track test passed")


if __name__ == "__main__":
    main()
