"""Maximum-eigenvalue SDPs with known answers, written as SDPA sparse files.

minimize t  subject to  t*I - M >= 0   (SDPA: m=1, c=[1], F_1 = I, F_0 = M, so F(y) = y1*F_1 - F_0)
Answer: lambda_max(M). SDPA dual: maximize M.Y subject to tr(Y) = 1, Y >= 0, optimum Y = v v^T.
Usage: gen_maxeig.py <outdir>
"""
import hashlib, json, os, sys
import numpy as np


def write_sdpa(path, blocks, comment):
    """blocks: list of symmetric matrices M_b. F_1 = I on every block, F_0 = M, c = [1]."""
    lines = [f'"{comment}']
    lines += ["1", str(len(blocks)), " ".join(str(len(b)) for b in blocks), "1.0"]
    for bi, M in enumerate(blocks, start=1):
        n = len(M)
        for i in range(n):
            for j in range(i, n):
                if M[i, j] != 0.0:
                    lines.append(f"0 {bi} {i + 1} {j + 1} {M[i, j]:.17g}")
        for i in range(n):
            lines.append(f"1 {bi} {i + 1} {i + 1} 1.0")
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")


def rand_sym(rng, n):
    A = rng.standard_normal((n, n))
    return (A + A.T) / 2


def main(outdir):
    os.makedirs(outdir, exist_ok=True)
    rng = np.random.default_rng(20261101)
    cases = {"maxeig_5": [rand_sym(rng, 5)], "maxeig_50": [rand_sym(rng, 50)], "maxeig_2blk": [rand_sym(rng, 6), rand_sym(rng, 4) + 2.0 * np.eye(4)]}
    truth = {}
    for name, blocks in cases.items():
        path = os.path.join(outdir, name + ".dat-s")
        write_sdpa(path, blocks, f"max-eigenvalue SDP {name}: min t s.t. t*I - M >= 0; optimum lambda_max(M)")
        per_block = []
        for M in blocks:
            w, V = np.linalg.eigh(M)
            per_block.append(dict(lambda_max=float(w[-1]), top_vec=V[:, -1].tolist()))
        k = int(np.argmax([p["lambda_max"] for p in per_block]))
        truth[name] = dict(file=name + ".dat-s", sha256=hashlib.sha256(open(path, "rb").read()).hexdigest(),
                           block_sizes=[len(b) for b in blocks], lambda_max=per_block[k]["lambda_max"], argmax_block=k,
                           per_block=per_block, M=[b.tolist() for b in blocks])
        print(f"{name}: lambda_max={truth[name]['lambda_max']:.15g} (block {k}) sha256={truth[name]['sha256'][:12]}")
    json.dump(truth, open(os.path.join(outdir, "truth.json"), "w"), indent=1)


main(sys.argv[1])
