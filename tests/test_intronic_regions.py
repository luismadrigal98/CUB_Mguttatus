"""Synthetic check of the mapping-control modes of calculate_intronic_twostatepi.py.

One plus-strand gene with a 5' UTR, two CDS pieces, a 3' UTR and one intron, plus a
second gene whose (non-primary) transcript has a CDS inside the first gene's 5' UTR.
  * --region utr: UTR sites are kept, the site inside the other gene's CDS is not,
    and the polarized output is split into _utr5 and _utr3 files with plain gene ids;
  * --junction-window 30,60: intronic sites 31-60 bp from a splice site are kept,
    a site in the intron core is not;
  * the default run keeps every trimmed intronic site.
Run from the repository root: python3 tests/test_intronic_regions.py
"""
import csv
import gzip
import os
import subprocess
import sys
import tempfile

SCRIPT = os.path.join("miscellanea_code", "calculate_intronic_twostatepi.py")
N_LINES = 60


def genotype_cols(ref_hom, alt_hom):
    cols = ["0/0:20,0"] * ref_hom + ["1/1:0,20"] * alt_hom
    return cols + ["./.:0,0"] * (N_LINES - len(cols))


def main():
    tmp = tempfile.mkdtemp()
    chrom_len = 700
    gff = os.path.join(tmp, "a.gff3")
    with open(gff, "w") as f:
        f.write("##gff-version 3\n")
        f.write("chr1\tt\tgene\t101\t520\t.\t+\t.\tID=MgIM767.01G000100\n")
        f.write("chr1\tt\tmRNA\t101\t520\t.\t+\t.\tID=MgIM767.01G000100.1;Parent=MgIM767.01G000100;longest=1\n")
        f.write("chr1\tt\tfive_prime_UTR\t101\t150\t.\t+\t.\tParent=MgIM767.01G000100.1\n")
        f.write("chr1\tt\tCDS\t151\t200\t.\t+\t0\tParent=MgIM767.01G000100.1\n")
        f.write("chr1\tt\tCDS\t401\t480\t.\t+\t0\tParent=MgIM767.01G000100.1\n")
        f.write("chr1\tt\tthree_prime_UTR\t481\t520\t.\t+\t.\tParent=MgIM767.01G000100.1\n")
        # another gene's CDS overlapping the 5' UTR above (its transcript is not primary)
        f.write("chr1\tt\tgene\t120\t130\t.\t+\t.\tID=MgIM767.01G000900\n")
        f.write("chr1\tt\tmRNA\t120\t130\t.\t+\t.\tID=MgIM767.01G000900.2;Parent=MgIM767.01G000900\n")
        f.write("chr1\tt\tCDS\t120\t130\t.\t+\t0\tParent=MgIM767.01G000900.2\n")
    # intron 201-400: trimmed 231-370; junction window 30,60 keeps 231-260 and 341-370
    # (pos, ref, alt, ref_hom, alt_hom, JUNG1, KONZA)
    sites = [
        (110, "A", "C", 50, 10, "A", "A"),   # 5' UTR          -> utr5 S A>C k=10
        (125, "A", "C", 50, 10, "A", "A"),   # inside other CDS -> excluded from UTR
        (500, "G", "T", 40, 20, "G", "G"),   # 3' UTR          -> utr3 S G>T k=20
        (240, "A", "C", 45, 15, "A", "A"),   # intron, window  -> junction and default
        (300, "A", "G", 30, 30, "A", "A"),   # intron core     -> default only
        (360, "T", "C", 55, 5, "T", "T"),    # intron, window  -> junction and default
    ]
    special = {s[0] for s in sites}
    vcf = os.path.join(tmp, "a.vcf")
    with open(vcf, "w") as f:
        f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
                + "\t".join(f"s{i}" for i in range(N_LINES)) + "\n")
        for pos in range(101, 521):
            if pos in special:
                s = [x for x in sites if x[0] == pos][0]
                f.write(f"chr1\t{pos}\t.\t{s[1]}\t{s[2]}\t.\tPASS\t.\tGT:AD\t"
                        + "\t".join(genotype_cols(s[3], s[4])) + "\n")
            else:
                f.write(f"chr1\t{pos}\t.\tA\t.\t.\tPASS\t.\tGT:AD\t" + "\t".join(genotype_cols(60, 0)) + "\n")
    tracks = {}
    for name, idx in (("JUNG1", 5), ("KONZA", 6)):
        seq = bytearray(b"-" * chrom_len)
        for pos in range(101, 521):
            seq[pos - 1] = ord("A")
        for s in sites:
            seq[s[0] - 1] = ord(s[idx])
        p = os.path.join(tmp, f"{name}.fa.gz")
        with gzip.open(p, "wb") as fh:
            fh.write(b">chr1\n" + bytes(seq) + b"\n")
        tracks[name] = p

    def run(tag, extra):
        out = os.path.join(tmp, f"{tag}.csv"); pol = os.path.join(tmp, f"{tag}_pol.csv")
        cmd = [sys.executable, SCRIPT, vcf, gff, out, "--min-called", "10", "--min-called-outgroup", "50",
               "--outgroup", f"JUNG1={tracks['JUNG1']}", "--outgroup", f"KONZA={tracks['KONZA']}",
               "--polarized-out", pol] + extra
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode != 0:
            sys.exit(f"{tag} failed:\n{r.stderr}")
        return pol

    def seg(path):
        rows = list(csv.DictReader(open(path)))
        return {(r["Gene"], r["anc"], r["der"], int(r["k"])) for r in rows if r["Kind"] == "S"}

    ok = True
    pol_u = run("utr", ["--region", "utr"])
    u5, u3 = seg(pol_u.replace(".csv", "_utr5.csv")), seg(pol_u.replace(".csv", "_utr3.csv"))
    if u5 != {("01G000100", "A", "C", 10)}:
        print("FAIL utr5:", u5); ok = False
    if u3 != {("01G000100", "G", "T", 20)}:
        print("FAIL utr3:", u3); ok = False
    pol_up = run("utr_par", ["--region", "utr", "--workers", "2", "--batch-size", "1000"])
    for lab in ("utr5", "utr3"):
        if open(pol_u.replace(".csv", f"_{lab}.csv")).read() != open(pol_up.replace(".csv", f"_{lab}.csv")).read():
            print(f"FAIL: serial and parallel {lab} outputs differ"); ok = False
    j = seg(run("junction", ["--junction-window", "30,60"]))
    if j != {("01G000100", "A", "C", 15), ("01G000100", "T", "C", 5)}:
        print("FAIL junction window:", j); ok = False
    d = seg(run("default", []))
    if d != {("01G000100", "A", "C", 15), ("01G000100", "A", "G", 30), ("01G000100", "T", "C", 5)}:
        print("FAIL default introns:", d); ok = False
    bad = subprocess.run([sys.executable, SCRIPT, vcf, gff, os.path.join(tmp, "x.csv"),
                          "--region", "utr", "--junction-window", "30,60"], capture_output=True, text=True)
    if bad.returncode == 0:
        print("FAIL: --junction-window with --region utr was accepted"); ok = False
    print("utr5:", u5, "utr3:", u3); print("junction:", j); print("default:", d)
    if not ok:
        sys.exit(1)
    print("intronic region modes test passed")


if __name__ == "__main__":
    main()
