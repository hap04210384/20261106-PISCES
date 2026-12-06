#!/usr/bin/env python
# filter_cross_species_gbm1.py - Keep only families present in >=2 species
# from a pooled multi-species GBM1 matrix. The remaining cross-species screen
# targets shared/mobile gene families and avoids trivial within-species
# marker correlations. Data prep only; experiments run in C++.
# Usage: python filter_cross_species_gbm1.py in.txt out.txt s1 s2 ... sK
#   s1..sK = per-species genome counts, in matrix column order.
import sys

def main():
    inp, out = sys.argv[1], sys.argv[2]
    counts = [int(x) for x in sys.argv[3:]]
    bounds = []
    off = 0
    for c in counts:
        bounds.append((off, off + c))
        off += c
    N = off
    print(f"N={N} species={len(counts)} bounds={bounds}")
    kept = 0; total = 0
    with open(inp, 'rb') as fi, open(out, 'wb') as fo:
        header = fi.readline()
        toks = header.split()
        assert toks[0] == b'GBM1'
        M = int(toks[2])
        fo.write(header)
        for ln, line in enumerate(fi):
            name, bits = line.split(b' ', 1)
            bits = bits.rstrip(b'\n').rstrip(b'\r')
            assert len(bits) == N, f"row {ln}: {len(bits)} bits != {N}"
            arr = bits
            span = 0
            # count species with >=1 presence
            present = []
            for sp, (a, b) in enumerate(bounds):
                seg = arr[a:b]
                if seg.find(b'1') >= 0:
                    present.append(sp)
            total += 1
            if len(present) >= 2:
                kept += 1
                fo.write(name + b' ' + bits + b'\n')
            if ln % 50000 == 0:
                print(f"  {ln}/{M} kept={kept}", flush=True)
    print(f"kept {kept}/{total} families spanning >=2 species")

if __name__ == '__main__':
    main()
