#!/usr/bin/env python
# gen_pooled_gbm1.py - Pool multiple PanGBank species pangenomes into one
# genome-by-family GBM1 bitmap (data preparation only; experiments run in C++).
# Families are namespaced per species (prefix|family) to avoid collisions.
# Usage: python gen_pooled_gbm1.py out.txt prefix1=path1.h5 prefix2=path2.h5 ...
import sys
import numpy as np
import hdf5plugin  # noqa: F401  (registers blosc2 filter)
import h5py


def load_species(path, prefix):
    h = h5py.File(path, 'r')
    genomes = [n.decode() for n in h['annotations/genomes']['name']]
    gidx = {g: i for i, g in enumerate(genomes)}
    ctg = h['annotations/contigs']
    ctg_genome = {int(cid): gen.decode() for cid, gen in zip(ctg['ID'], ctg['genome'])}
    genes = h['annotations/genes']
    g_ids = genes['ID']
    g_ctg = genes['contig']
    fams = [n.decode() for n in h['geneFamiliesInfo']['name']]
    gf = h['geneFamilies']
    gf_gene = gf['gene']
    gf_fam = gf['geneFam']
    order = np.argsort(gf_gene, kind='stable')
    gf_gene_s = gf_gene[order]
    gf_fam_s = gf_fam[order]
    pos = np.searchsorted(gf_gene_s, g_ids)
    pos_clip = np.minimum(pos, len(gf_gene_s) - 1)
    hit = gf_gene_s[pos_clip] == g_ids
    fam_of_gene = gf_fam_s[pos_clip]
    # geneFam column holds family NAME strings -> map to family indices
    fam_index = {fn.encode(): i for i, fn in enumerate(fams)}
    fi = np.fromiter((fam_index.get(x, -1) for x in fam_of_gene),
                     dtype=np.int64, count=len(fam_of_gene))
    # genome local index per gene (presence only)
    gi = np.fromiter(
        (gidx.get(ctg_genome.get(int(cid), ''), -1) for cid in g_ctg),
        dtype=np.int64, count=len(g_ctg))
    ok = (gi >= 0) & hit & (fi >= 0)
    return genomes, fams, gi[ok], fi[ok]


def main():
    out = sys.argv[1]
    spec = sys.argv[2:]  # prefix=path pairs
    N_tot = 0
    fam_names = []
    rows = []
    for s in spec:
        prefix, path = s.split('=', 1)
        genomes, fams, gi, fi = load_species(path, prefix)
        n = len(genomes)
        namespaced = [f"{prefix}|{f}" for f in fams]
        rows.append((n, gi, fi, namespaced))
        N_tot += n
        fam_names.extend(namespaced)
        print(f"{prefix}: N={n} M={len(fams)} presences={len(gi)}", flush=True)
    assert len(set(fam_names)) == len(fam_names), "family name collision"
    fidx = {f: i for i, f in enumerate(fam_names)}
    M = len(fam_names)
    words = (N_tot + 63) // 64
    print(f"pooled: N={N_tot} M={M} words={words} bitmap_bytes={M*words*8/1e9:.2f}GB", flush=True)
    mat = np.zeros((M, words), dtype=np.uint64)
    offset = 0
    for n, gi, fi, namespaced in rows:
        fj = np.fromiter((fidx[namespaced[int(f)]] for f in fi),
                         dtype=np.int64, count=len(fi))
        gj = gi + offset
        flat = fj * words + (gj >> 6)
        bits = gj & 63
        uflat, inv = np.unique(flat, return_inverse=True)
        vals = np.zeros(len(uflat), dtype=np.uint64)
        np.bitwise_or.at(vals, inv, (np.uint64(1) << bits.astype(np.uint64)))
        mat.ravel()[uflat] = vals
        offset += n
    bm = np.unpackbits(mat.view(np.uint8), axis=1, bitorder='little')[:, :N_tot]
    sup = bm.sum(axis=1)
    print(f"support: min={sup.min()} max={sup.max()} mean={sup.mean():.1f}", flush=True)
    with open(out, 'wb') as fo:
        fo.write(f"GBM1 {N_tot} {M}\n".encode())
        for j in range(M):
            row = (bm[j].astype(np.uint8) + 48).tobytes()  # 0/1 -> '0'/'1'
            fo.write(fam_names[j].encode())
            fo.write(b' ')
            fo.write(row)
            fo.write(b'\n')
            if j % 50000 == 0:
                print(f"  wrote {j}/{M}", flush=True)
    print('WROTE', out, flush=True)


if __name__ == '__main__':
    main()
