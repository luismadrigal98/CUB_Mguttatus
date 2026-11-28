"""Synthetic check of calculate_intronic_twostatepi.py --polarized-out.

Two genes (one on each strand), each with one intron, a hand-built all-sites
VCF and two outgroup tracks, so every polarized count is known in advance:
  * plus-strand gene g1: sites where both outgroups agree with the reference,
    with the alternate, disagree, carry a third base, or are missing;
  * minus-strand gene g2: the same in reverse complement (transcript
    orientation must be applied to lines and outgroups alike).
Also checks that the per-gene tables and SFS are identical with and without
--polarized-out (the new output must not change the existing ones), and that
serial and parallel runs agree.

Run from the repository root: python3 tests/test_intronic_polarized.py
"""
import csv
import gzip
import os
import subprocess
import sys
import tempfile

SCRIPT = os.path.join("miscellanea_code", "calculate_intronic_twostatepi.py")
COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}
N_LINES = 60


def genotype_cols(ref_hom, alt_hom):
    cols = ["0/0:20,0"] * ref_hom + ["1/1:0,20"] * alt_hom
    return cols + ["./.:0,0"] * (N_LINES - len(cols))


def main():
    tmp = tempfile.mkdtemp()
    chrom_len = 2000
    gff = os.path.join(tmp, "a.gff3")
    with open(gff, "w") as f:
        f.write("##gff-version 3\n")
        # g1 (+): exons 101-200 and 401-500 -> intron 201-400, trimmed 231-370
        f.write("chr1\tt\tgene\t101\t500\t.\t+\t.\tID=MgIM767.01G000100\n")
        f.write("chr1\tt\tmRNA\t101\t500\t.\t+\t.\tID=MgIM767.01G000100.1;Parent=MgIM767.01G000100;longest=1\n")
        f.write("chr1\tt\texon\t101\t200\t.\t+\t.\tParent=MgIM767.01G000100.1\n")
        f.write("chr1\tt\texon\t401\t500\t.\t+\t.\tParent=MgIM767.01G000100.1\n")
        # g2 (-): exons 1101-1200 and 1401-1500 -> intron 1201-1400, trimmed 1231-1370
        f.write("chr1\tt\tgene\t1101\t1500\t.\t-\t.\tID=MgIM767.01G000200\n")
        f.write("chr1\tt\tmRNA\t1101\t1500\t.\t-\t.\tID=MgIM767.01G000200.1;Parent=MgIM767.01G000200;longest=1\n")
        f.write("chr1\tt\texon\t1101\t1200\t.\t-\t.\tParent=MgIM767.01G000200.1\n")
        f.write("chr1\tt\texon\t1401\t1500\t.\t-\t.\tParent=MgIM767.01G000200.1\n")

    # (pos, ref, alt or '.', ref_hom, alt_hom, JUNG1 base, KONZA base) on the + strand
    sites = [
        (240, "A", ".", 60, 0, "A", "A"),   # g1 monomorphic A, polarizable -> A site
        (241, "C", ".", 60, 0, "T", "T"),   # g1 fixed C, outgroups T -> D (T->C, IM lineage)
        (242, "A", "C", 55, 5, "A", "A"),   # g1 anc A, derived C, k = 5
        (243, "A", "C", 55, 5, "C", "C"),   # g1 anc C (= alt), derived A, k = 55
        (244, "G", "T", 30, 30, "G", "T"),  # g1 outgroups disagree on the two alleles -> K (anc G)
        (245, "G", "T", 30, 30, "A", "A"),  # g1 third base -> nothing
        (246, "T", "A", 59, 1, "T", "-"),   # g1 KONZA missing -> nothing
        (247, "C", "G", 20, 20, "C", "C"),  # g1 only 40 called (< 50) -> nothing
        (1240, "A", "G", 50, 10, "A", "A"), # g2 (-): transcript anc T, derived C, k = 10
        (1241, "C", ".", 60, 0, "C", "C"),  # g2 (-): transcript monomorphic G -> G site
    ]
    vcf = os.path.join(tmp, "a.vcf")
    with open(vcf, "w") as f:
        f.write("##fileformat=VCFv4.2\n")
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" +
                "\t".join(f"s{i}" for i in range(N_LINES)) + "\n")
        # invariant filler so the all-sites check passes
        used = {s[0] for s in sites}
        for pos in list(range(231, 371)) + list(range(1231, 1371)):
            if pos in used:
                continue
            f.write(f"chr1\t{pos}\t.\tA\t.\t.\tPASS\t.\tGT:AD\t" + "\t".join(genotype_cols(60, 0)) + "\n")
        for pos, ref, alt, rh, ah, j, k in sites:
            if rh + ah < N_LINES and ah:
                pass
            f.write(f"chr1\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT:AD\t" + "\t".join(genotype_cols(rh, ah)) + "\n")
    # sort by position (VCF order does not matter to the script, but keep it tidy)
    with open(vcf) as f:
        hdr = [l for l in f if l.startswith("#")]
    with open(vcf) as f:
        body = sorted((l for l in f if not l.startswith("#")), key=lambda l: int(l.split("\t")[1]))
    with open(vcf, "w") as f:
        f.writelines(hdr + body)

    tracks = {}
    for name, idx in (("JUNG1", 5), ("KONZA", 6)):
        seq = bytearray(b"-" * chrom_len)
        for pos in list(range(231, 371)) + list(range(1231, 1371)):
            seq[pos - 1] = ord("A")
        for s in sites:
            seq[s[0] - 1] = ord(s[idx])
        p = os.path.join(tmp, f"{name}.fa.gz")
        with gzip.open(p, "wb") as fh:
            fh.write(b">chr1\n" + bytes(seq) + b"\n")
        tracks[name] = p

    def run(out, extra, workers=1):
        cmd = [sys.executable, SCRIPT, vcf, gff, out, "--min-called", "10", "--min-called-outgroup", "50",
               "--workers", str(workers), "--batch-size", "1000",
               "--outgroup", f"JUNG1={tracks['JUNG1']}", "--outgroup", f"KONZA={tracks['KONZA']}"] + extra
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode != 0:
            sys.exit("script failed:\n" + r.stderr)
        return r.stderr

    base = os.path.join(tmp, "base.csv"); new = os.path.join(tmp, "new.csv"); par = os.path.join(tmp, "par.csv")
    pol = os.path.join(tmp, "pol.csv"); polp = os.path.join(tmp, "polp.csv")
    run(base, [])
    run(new, ["--polarized-out", pol])
    run(par, ["--polarized-out", polp], workers=2)

    ok = True
    for suffix in ("", "_sfs_by_gene", "_JUNG1", "_KONZA"):
        a = open(base.replace(".csv", suffix + ".csv")).read()
        b = open(new.replace(".csv", suffix + ".csv")).read()
        if a != b:
            print(f"FAIL: output {suffix or 'main'} changes with --polarized-out"); ok = False
    if open(pol).read() != open(polp).read():
        print("FAIL: serial and parallel polarized outputs differ"); ok = False

    rows = list(csv.DictReader(open(pol)))
    A = {(r["Gene"], r["anc"]): int(r["count"]) for r in rows if r["Kind"] == "A"}
    S = {(r["Gene"], r["anc"], r["der"], int(r["n"]), int(r["k"])): int(r["count"]) for r in rows if r["Kind"] == "S"}
    want_S = {("01G000100", "A", "C", 60, 5): 1, ("01G000100", "C", "A", 60, 55): 1,
              ("01G000200", "T", "C", 60, 10): 1}
    if S != want_S:
        print("FAIL: polarized spectrum", S, "expected", want_S); ok = False
    # A sites: g1 filler (139 invariant A positions minus the 8 used) + 240 + the 2 segregating
    # polarized sites; g2 filler on the minus strand reads T in transcript orientation.
    g1_A = A.get(("01G000100", "A"), 0); g1_C = A.get(("01G000100", "C"), 0)
    g2_T = A.get(("01G000200", "T"), 0); g2_G = A.get(("01G000200", "G"), 0)
    if (g1_C, g2_G) != (1, 1) or g1_A != (140 - 8) + 1 + 1 or g2_T != (140 - 2) + 1:
        print("FAIL: ancestral composition", A); ok = False
    D = {(r["Gene"], r["anc"], r["der"]): int(r["count"]) for r in rows if r["Kind"] == "D"}
    K = {(r["Gene"], r["anc"], r["der"], int(r["n"]), int(r["k"])): int(r["count"]) for r in rows if r["Kind"] == "K"}
    # site 241: lines fixed for C, both outgroups T -> a T->C substitution on the IM lineage
    if D != {("01G000100", "T", "C"): 1}:
        print("FAIL: IM-lineage fixed differences", D); ok = False
    # site 244: G/T 30/30, JUNG1 G, KONZA T -> shared with the sister, ancestral G
    if K != {("01G000100", "G", "T", 60, 30): 1}:
        print("FAIL: sister-shared polymorphisms", K); ok = False
    print("fixed on the IM lineage:", D)
    print("shared with the sister:", K)
    print("polarized spectrum:", S)
    print("ancestral sites:", A)
    if not ok:
        sys.exit(1)
    print("intronic polarized output test passed")


if __name__ == "__main__":
    main()
