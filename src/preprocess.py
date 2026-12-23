#!/usr/bin/env python3
"""Steps 1-4: FASTQ -> random subsample -> PEAR merge -> CDR3 excision -> quality filter.

Emits per-clone CDR3 nucleotide counts at the QUALITY-PASSING stage, before
any functional filter, because the published analysis normalises depth at that
stage (step 5) and only then applies the functional filter (step 6).
"""
import argparse, csv, glob, gzip, os, random, shutil, subprocess, sys, zipfile
from collections import Counter

PROBE5, PROBE3, UMI_LEN, MINQ = "TATCGCTGT", "TGGGGCCAGGGG", 14, 30
QCHAR = chr(33 + MINQ)
RC = str.maketrans("ACGTN", "TGCAN")


def find_probe(seq, probe, start=0, mm=1):
    hit = seq.find(probe, start)
    if hit >= 0 or mm == 0:
        return hit
    n, m = len(seq), len(probe)
    for i in range(start, n - m + 1):
        bad = 0
        for j in range(m):
            if seq[i + j] != probe[j]:
                bad += 1
                if bad > mm:
                    break
        else:
            return i
    return -1


def member_zip(raw, member):
    for z in sorted(glob.glob(os.path.join(raw, "*.zip"))):
        with zipfile.ZipFile(z) as zf:
            if member in zf.namelist():
                return z
    raise FileNotFoundError(member)


def subsample(raw, sample, work, n, seed):
    outs = []
    for read in ("R1", "R2"):
        member = f"clean/{sample}_{read}.clean.fastq.gz"
        gz = os.path.join(work, f"{sample}_{read}.gz")
        with zipfile.ZipFile(member_zip(raw, member)) as zf, zf.open(member) as fi, \
                open(gz, "wb") as fo:
            shutil.copyfileobj(fi, fo, 1 << 22)
        outs.append(gz)
    o1 = os.path.join(work, f"{sample}_sub_R1.fastq")
    o2 = os.path.join(work, f"{sample}_sub_R2.fastq")
    rng = random.Random(seed)
    res, total = [], 0
    with gzip.open(outs[0], "rt") as f1, gzip.open(outs[1], "rt") as f2:
        while True:
            a = [f1.readline() for _ in range(4)]
            if not a[0]:
                break
            b = [f2.readline() for _ in range(4)]
            total += 1
            rec = ("".join(a), "".join(b))
            if len(res) < n:
                res.append(rec)
            else:
                j = int(rng.random() * total)
                if j < n:
                    res[j] = rec
    with open(o1, "w") as g1, open(o2, "w") as g2:
        for a, b in res:
            g1.write(a); g2.write(b)
    written = len(res)
    for f in outs:
        os.remove(f)
    return o1, o2, written, total


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", required=True)
    ap.add_argument("--raw-dir", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--n", type=int, default=1_000_000)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--probe-mismatch", type=int, default=1,
                    help="substitutions allowed when locating each flanking anchor")
    a = ap.parse_args()

    work = os.path.join(os.environ.get("TMPDIR", "/tmp"), f"pre_{a.sample}")
    os.makedirs(work, exist_ok=True)
    os.makedirs(a.out_dir, exist_ok=True)
    try:
        s1, s2, n_sub, n_total = subsample(a.raw_dir, a.sample, work, a.n, a.seed)
        pre = os.path.join(work, a.sample)
        v = subprocess.run(["pear", "-h"], capture_output=True, text=True)
        for line in (v.stdout or v.stderr).splitlines():
            if line.startswith("PEAR"):
                print("  " + line.strip()); break
        r = subprocess.run(["pear", "-f", s1, "-r", s2, "-o", pre, "-j", str(a.threads)],
                           capture_output=True, text=True)
        if r.returncode != 0:
            sys.exit(r.stderr[-2000:])
        os.remove(s1); os.remove(s2)

        st = Counter()
        qpass_nt = Counter()
        with open(pre + ".assembled.fastq") as fh:
            while True:
                h = fh.readline()
                if not h:
                    break
                s = fh.readline().strip(); fh.readline(); q = fh.readline().strip()
                st["merged"] += 1
                i5 = find_probe(s, PROBE5, mm=a.probe_mismatch)
                if i5 < 0:
                    rc = s.translate(RC)[::-1]
                    j = find_probe(rc, PROBE5, mm=a.probe_mismatch)
                    if j < 0:
                        st["fail_probe"] += 1; continue
                    s, q, i5 = rc, q[::-1], j
                    st["revcomp"] += 1
                st5 = i5 + len(PROBE5)
                i3 = find_probe(s, PROBE3, st5, mm=a.probe_mismatch)
                if i3 < 0:
                    st["fail_probe"] += 1; continue
                if i3 <= st5:
                    st["fail_order"] += 1; continue
                if len(s) < UMI_LEN or s[4] != "T" or s[9] != "T":
                    st["fail_umi"] += 1; continue
                st["extracted"] += 1
                cdr3, cq = s[st5:i3], q[st5:i3]
                if cq and min(cq) < QCHAR:
                    continue
                st["qpass"] += 1
                qpass_nt[cdr3] += 1

        base = os.path.join(a.out_dir, a.sample)
        with open(base + "_qpass_cdr3_nt.csv", "w", newline="") as fh:
            w = csv.writer(fh); w.writerow(["cdr3_nt", "n_reads"])
            w.writerows(qpass_nt.most_common())
        row = dict(sample=a.sample, subsample="random", seed=a.seed,
                   n_raw_pairs=n_total,
                   n_sampled=n_sub, n_merged=st["merged"], n_revcomp=st["revcomp"],
                   n_fail_probe=st["fail_probe"], n_fail_order=st["fail_order"],
                   n_fail_umi=st["fail_umi"], n_extracted=st["extracted"],
                   n_qpass=st["qpass"], n_distinct_qpass_nt=len(qpass_nt))
        with open(base + "_stats.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(row)); w.writeheader(); w.writerow(row)
        print("  " + "  ".join(f"{k}={v}" for k, v in row.items() if k.startswith("n_")))
    finally:
        shutil.rmtree(work, ignore_errors=True)


if __name__ == "__main__":
    main()
