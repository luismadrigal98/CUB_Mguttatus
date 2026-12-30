"""Check of calculate_intronic_twostatepi.py --context-fasta against a known truth.

A random genome with one plus- and one minus-strand gene (UTRs, CDS, one intron each),
random genotypes and two outgroup tracks. The expected polarized table, flanking bases
included, is recomputed here site by site from the genome (reverse complement of the
three-base window for the minus strand), independently of the script. Checks:
  * introns, junction window and UTRs give exactly the expected rows;
  * summed over prev and next, the output is the one of a run without the option;
  * serial and parallel runs agree; a soft-masked (lower-case) FASTA changes nothing;
  * a FASTA of another assembly, or one lacking a chromosome, stops the run and writes nothing;
  * the option without --polarized-out is refused.
Run from the repository root: python3 tests/test_polarized_context.py
"""
import csv
import os
import random
import subprocess
import sys
import tempfile
from collections import Counter

SCRIPT = os.path.join("miscellanea_code", "calculate_intronic_twostatepi.py")
COMP = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}
N_LINES = 60
CHROM_LEN = 3000


def rc(s):
    return "".join(COMP[b] for b in reversed(s))


def main():
    rng = random.Random(7)
    tmp = tempfile.mkdtemp()
    genome = [rng.choice("ACGT") for _ in range(CHROM_LEN)]
    genome[599] = "N"                                 # position 600, inside intron 1
    genome = "".join(genome)
    gff = os.path.join(tmp, "a.gff3")
    # gene -> (strand, start of the 5'-most piece in genome coordinates); same layout twice
    layout = [("01G000100", "+", 101), ("01G000200", "-", 1601)]
    regions = {"intron": [], "junction": [], "utr5": [], "utr3": []}
    with open(gff, "w") as f:
        f.write("##gff-version 3\n")
        for g, strand, s in layout:
            left, right = ("five_prime_UTR", "three_prime_UTR") if strand == "+" else ("three_prime_UTR", "five_prime_UTR")
            pieces = [(left, s, s + 99), ("CDS", s + 100, s + 299), ("CDS", s + 900, s + 1049), (right, s + 1050, s + 1149)]
            f.write(f"chr1\tt\tgene\t{s}\t{s + 1149}\t.\t{strand}\t.\tID=MgIM767.{g}\n")
            f.write(f"chr1\tt\tmRNA\t{s}\t{s + 1149}\t.\t{strand}\t.\tID=MgIM767.{g}.1;Parent=MgIM767.{g};longest=1\n")
            for feat, a, b in pieces:
                f.write(f"chr1\tt\t{feat}\t{a}\t{b}\t.\t{strand}\t.\tParent=MgIM767.{g}.1\n")
            i0, i1 = s + 300, s + 899                  # intron; trimmed by 30 at both ends
            regions["intron"].append((g, strand, set(range(i0 + 30, i1 - 29))))
            regions["junction"].append((g, strand, set(range(i0 + 30, i0 + 150)) | set(range(i1 - 149, i1 - 29))))
            u5, u3 = ((s, s + 99), (s + 1050, s + 1149)) if strand == "+" else ((s + 1050, s + 1149), (s, s + 99))
            regions["utr5"].append((g, strand, set(range(u5[0], u5[1] + 1))))
            regions["utr3"].append((g, strand, set(range(u3[0], u3[1] + 1))))

    # genotypes: 40% of sites segregating or fixed for a non-reference base
    sites, tracks = {}, {"JUNG1": bytearray(b"-" * CHROM_LEN), "KONZA": bytearray(b"-" * CHROM_LEN)}
    vcf = os.path.join(tmp, "a.vcf")
    with open(vcf, "w") as f:
        f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
                + "\t".join(f"s{i}" for i in range(N_LINES)) + "\n")
        for pos in range(101, 2751):
            ref = genome[pos - 1]
            if ref == "N":
                continue
            alt, n_alt = ".", 0
            n = rng.choice([60, 60, 55, 50, 45])       # 45 is below --min-called-outgroup
            if rng.random() < 0.4:
                alt = rng.choice([b for b in "ACGT" if b != ref])
                n_alt = rng.choice([1, 3, 10, 30, n - 1, n])
            out = {}
            for t in tracks:
                u = rng.random()
                b = ref if u < 0.7 else (alt if u < 0.85 and alt != "." else rng.choice("ACGT-"))
                out[t] = b
                tracks[t][pos - 1] = ord(b)
            sites[pos] = (ref, alt, n, n_alt, out["JUNG1"], out["KONZA"])
            cols = ["0/0:20,0"] * (n - n_alt) + ["1/1:0,20"] * n_alt + ["./.:0,0"] * (N_LINES - n)
            f.write(f"chr1\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT:AD\t" + "\t".join(cols) + "\n")
    tpath = {}
    for t, q in tracks.items():
        tpath[t] = os.path.join(tmp, f"{t}.fa")
        with open(tpath[t], "wb") as fh:
            fh.write(b">chr1\n" + bytes(q) + b"\n")

    def fasta(name, seq, chrom="chr1"):
        p = os.path.join(tmp, name)
        with open(p, "w") as fh:
            fh.write(f">{chrom} some description\n")
            fh.writelines(seq[i:i + 60] + "\n" for i in range(0, len(seq), 60))
        return p

    def expected(region):
        """(Kind, Gene, anc, der, n, k, prev, next) -> count, from the site table alone."""
        want = Counter()
        for g, strand, positions in regions[region]:
            for pos in positions:
                if pos not in sites:
                    continue
                ref, alt, n, n_alt, j, k = sites[pos]
                if n < 50 or "-" in (j, k):
                    continue
                win = genome[pos - 2:pos + 1]
                if strand == "-":
                    win, ref, j, k = rc(win), COMP[ref], COMP[j], COMP[k]
                    alt = COMP.get(alt, alt)
                ctx = (win[0], win[2])
                present = {b: c for b, c in ((ref, n - n_alt), (alt, n_alt)) if c > 0}
                if len(present) == 2:
                    if j == k and j in present:
                        d = next(b for b in present if b != j)
                        want[("A", g, j, "", "", "") + ctx] += 1
                        want[("S", g, j, d, str(n), str(present[d])) + ctx] += 1
                    elif j != k and {j, k} == set(present):
                        want[("K", g, j, k, str(n), str(present[k])) + ctx] += 1
                elif j == k:
                    b = next(iter(present))
                    want[("A", g, j, "", "", "") + ctx if b == j else ("D", g, j, b, "", "") + ctx] += 1
        return want

    good = fasta("ref.fa", genome)
    soft = fasta("soft.fa", "".join(b.lower() if i % 3 else b for i, b in enumerate(genome)))

    def run(tag, extra, context=good, polarized=True, expect=0):
        out, pol = os.path.join(tmp, f"{tag}.csv"), os.path.join(tmp, f"{tag}_pol.csv")
        cmd = [sys.executable, SCRIPT, vcf, gff, out, "--min-called", "10", "--min-called-outgroup", "50",
               "--allow-variants-only", "--outgroup", f"JUNG1={tpath['JUNG1']}", "--outgroup", f"KONZA={tpath['KONZA']}"]
        cmd += (["--polarized-out", pol] if polarized else []) + (["--context-fasta", context] if context else []) + extra
        r = subprocess.run(cmd, capture_output=True, text=True)
        if (r.returncode != 0) != (expect != 0) or (expect == 3 and r.returncode != 3):
            sys.exit(f"{tag}: exit {r.returncode}, expected {expect}\n{r.stderr}")
        if expect and (os.path.exists(out) or os.path.exists(pol)):
            sys.exit(f"{tag}: output written by a run that should have stopped")
        return pol

    def table(path):
        c = Counter()
        for r in csv.DictReader(open(path)):
            c[tuple(r[x] for x in ("Kind", "Gene", "anc", "der", "n", "k", "prev", "next"))] += int(r["count"])
        return c

    ok = True

    def check(cond, msg):
        nonlocal ok
        print(("ok    " if cond else "FAIL  ") + msg)
        ok = ok and cond

    paths = {"intron": run("intron", []), "junction": run("junction", ["--junction-window", "30,150"])}
    utr = run("utr", ["--region", "utr"])
    for lab in ("utr5", "utr3"):
        paths[lab] = utr.replace(".csv", f"_{lab}.csv")
    for region, path in paths.items():
        got, want = table(path), expected(region)
        kinds = Counter(k[0] for k in want.elements())
        check(got == want and all(kinds[k] > 0 for k in "ASD"), f"{region}: rows and flanking bases as recomputed {dict(kinds)}")
    check(any(k[6] == "N" or k[7] == "N" for k in table(paths["intron"])), "a neighbor that is N in the genome is reported as N")

    plain = [r[:6] + (int(r[6]),) for r in (tuple(l.rstrip("\n").split(",")) for l in open(run("plain", [], context=None)))
             if r[0] != "Kind"]
    summed = Counter()
    for k, v in table(paths["intron"]).items():
        summed[k[:6]] += v
    check({p[:6]: p[6] for p in plain} == dict(summed), "summed over prev and next = the run without the option")
    check(open(paths["intron"]).read() == open(run("par", ["--workers", "2", "--batch-size", "1000"])).read(), "serial = parallel")
    check(open(paths["intron"]).read() == open(run("soft", [], context=soft)).read(), "soft-masked FASTA = upper case")
    shifted = fasta("shifted.fa", genome[1:] + "A")
    run("wrong", [], context=shifted, expect=3)
    run("nochrom", [], context=fasta("other.fa", genome, chrom="chrZ"), expect=1)
    run("nopol", [], polarized=False, expect=1)
    check(True, "wrong assembly, missing chromosome and missing --polarized-out all stop the run")
    if not ok:
        sys.exit(1)
    print("polarized context test passed")


if __name__ == "__main__":
    main()
