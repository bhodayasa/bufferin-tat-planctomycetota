"""Shared FASTA and logging helpers. Standard library only.
"""
import math, os, random, re, subprocess, sys

def log(msg):
    print(msg, flush=True)

def read_faa(path, trunc=None):
    """Yield (id, seq). id is the first whitespace-delimited token."""
    cur, buf = None, []
    with open(path) as fh:
        for ln in fh:
            ln = ln.rstrip()
            if ln.startswith(">"):
                if cur is not None:
                    s = "".join(buf)
                    yield cur, (s[:trunc] if trunc else s)
                cur, buf = ln[1:].split()[0], []
            elif ln:
                buf.append(ln)
    if cur is not None:
        s = "".join(buf)
        yield cur, (s[:trunc] if trunc else s)

def read_tsv(path):
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for ln in fh:
            if not ln.strip():
                continue
            yield dict(zip(hdr, ln.rstrip("\n").split("\t")))

# ---------- statistics ----------
def _lg(n):
    return math.lgamma(n + 1)

def fisher(a, b, c, d):
    """Two-sided Fisher exact on [[a,b],[c,d]]."""
    N = a + b + c + d
    if N == 0:
        return 1.0
    def p(a_):
        b_, c_ = a + b - a_, a + c - a_
        d_ = N - a_ - b_ - c_
        if min(b_, c_, d_) < 0:
            return 0.0
        return math.exp(_lg(a+b) + _lg(c+d) + _lg(a+c) + _lg(b+d)
                        - _lg(N) - _lg(a_) - _lg(b_) - _lg(c_) - _lg(d_))
    obs, tot = p(a), 0.0
    for k in range(max(0, a - d), min(a + b, a + c) + 1):
        q = p(k)
        if q <= obs * (1 + 1e-9):
            tot += q
    return min(1.0, tot)

def fold_ci(a, n1, c, n2):
    """Fold-change (a/n1)/(c/n2) with a 95% CI on the log scale."""
    if a == 0 or c == 0 or n1 == 0 or n2 == 0:
        return None, None, None
    r = (a / n1) / (c / n2)
    se = math.sqrt(1/a - 1/n1 + 1/c - 1/n2)
    return r, math.exp(math.log(r) - 1.96*se), math.exp(math.log(r) + 1.96*se)

def mannwhitney(x, y):
    """Rank-sum U with tie-corrected normal approximation. Returns (U, p)."""
    nx, ny = len(x), len(y)
    if nx == 0 or ny == 0:
        return None, 1.0
    allv = sorted([(v, 0) for v in x] + [(v, 1) for v in y])
    ranks, i, ties = [0.0]*len(allv), 0, []
    while i < len(allv):
        j = i
        while j + 1 < len(allv) and allv[j+1][0] == allv[i][0]:
            j += 1
        r = (i + j + 2) / 2.0
        for k in range(i, j+1):
            ranks[k] = r
        ties.append(j - i + 1)
        i = j + 1
    Rx = sum(r for r, (_, g) in zip(ranks, allv) if g == 0)
    U = Rx - nx*(nx+1)/2.0
    mu = nx*ny/2.0
    N = nx + ny
    tcorr = sum(t**3 - t for t in ties)
    var = nx*ny/12.0 * ((N + 1) - tcorr/(N*(N-1))) if N > 1 else 0.0
    if var <= 0:
        return U, 1.0
    z = (U - mu) / math.sqrt(var)
    p = 2 * (1 - 0.5*(1 + math.erf(abs(z)/math.sqrt(2))))
    return U, min(1.0, p)

def perm_diff_means(x, y, reps=20000, seed=11):
    """Permutation test on the difference of means. Returns (diff, p)."""
    rnd = random.Random(seed)
    obs = (sum(x)/len(x)) - (sum(y)/len(y))
    pool, nx = list(x) + list(y), len(x)
    hits = 0
    for _ in range(reps):
        rnd.shuffle(pool)
        d = (sum(pool[:nx])/nx) - (sum(pool[nx:])/(len(pool)-nx))
        if abs(d) >= abs(obs) - 1e-12:
            hits += 1
    return obs, (hits + 1) / (reps + 1)

# ---------- motif rules ----------
HYD = set("AGILVFMWSTCP")
STRONG = set("AILMFVW")
LIPO_RE = re.compile(r"[LVIAMFGW][ASTVILMGF][GAS]C")

def consensus_hits(s, i):
    """Matches at the non-RR positions of the SRRxFLK consensus (first R at i)."""
    n = 0
    if i-1 >= 0 and s[i-1] in "ST": n += 1
    if i+3 < len(s) and s[i+3] in "FLIVMWY": n += 1
    if i+4 < len(s) and s[i+4] in "LIVMFA": n += 1
    if i+5 < len(s) and s[i+5] in "KR": n += 1
    return n

def tat_rule(s, min_consensus=2, hfrac=0.75, window=40, hlen=16):
    """Twin-arginine call. Tunable; calibrated against SignalP in ov_calibrate."""
    for m in re.finditer(r"RR", s[:window]):
        i = m.start()
        if consensus_hits(s, i) < min_consensus:
            continue
        h = s[i+3:i+3+hlen]
        if len(h) < 10:
            continue
        if sum(1 for c in h if c in HYD) / len(h) >= hfrac:
            return True
    return False

def lipobox(s):
    return bool(LIPO_RE.search(s[10:45]))

def sec_hregion(s, run=8):
    r = 0
    for c in s[:40]:
        r = r + 1 if c in STRONG else 0
        if r >= run:
            return True
    return False

# ---------- environment ----------
def which(prog):
    for d in os.environ.get("PATH", "").split(os.pathsep):
        p = os.path.join(d, prog)
        if os.path.isfile(p) and os.access(p, os.X_OK):
            return p
    return None

def find_pfam():
    """Locate antiSMASH's Pfam-A.hmm."""
    roots = []
    cp = os.environ.get("CONDA_PREFIX")
    if cp:
        roots.append(cp)
    roots += [os.path.expanduser("~/miniconda3/envs/antismash"),
              os.path.expanduser("~/anaconda3/envs/antismash")]
    for r in roots:
        for py in ("python3.12", "python3.11", "python3.10"):
            p = os.path.join(r, "lib", py, "site-packages", "antismash",
                             "databases", "pfam", "35.0", "Pfam-A.hmm")
            if os.path.isfile(p):
                return p
    return None

def extract_profiles(pfam_path, wanted, out_path):
    """Stream Pfam-A.hmm and write the profiles whose NAME or ACC matches.
    `wanted` is a set of names/accessions (accessions matched without .version).
    Returns the set actually found."""
    want = {w.upper() for w in wanted}
    found, block, keep = set(), [], False
    with open(pfam_path) as fh, open(out_path, "w") as out:
        for ln in fh:
            block.append(ln)
            if ln.startswith("NAME "):
                nm = ln.split(None, 1)[1].strip().upper()
                if nm in want:
                    keep = True; found.add(nm)
            elif ln.startswith("ACC "):
                ac = ln.split(None, 1)[1].strip().upper().split(".")[0]
                if ac in want:
                    keep = True; found.add(ac)
            elif ln.startswith("//"):
                if keep:
                    out.writelines(block)
                block, keep = [], False
    return found

def run(cmd, **kw):
    return subprocess.run(cmd, capture_output=True, text=True, **kw)
