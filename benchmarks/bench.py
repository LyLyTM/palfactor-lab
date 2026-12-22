"""Benchmarks for palfactor-lab: 8 tables, exact integer combinatorics.

Run:  python3 -m benchmarks.bench
"""

import itertools
import random
import time
from collections import Counter

from palfactor.core import (
    anneal_extremal,
    census,
    census_summary,
    extremal_construction,
    periodic_profile,
    pl_table,
    psf,
    random_word,
    shortest_extremal,
)


def table1_binary_census():
    print("== 1. Census nhi phan do dai 1..20 (moi tu, P/S/F chinh xac) ==")
    print("len    total   maxP maxF  max(F-P)  extremal  F=P%   F>max(P,S)%  meanP  meanF")
    pl = pl_table(2, 20)
    cen = census(2, 20, pl)
    for length in range(1, 21):
        c = cen[length]
        s = census_summary(c)
        tot = s["total"]
        mean_p = sum(p * n for (p, _, _), n in c.items()) / tot
        mean_f = sum(f * n for (_, _, f), n in c.items()) / tot
        print(f"{length:3d} {tot:9d} {s['max_p']:5d} {s['max_f']:4d} "
              f"{s['max_f_minus_p']:8d} {s['extremal']:9d} "
              f"{100 * s['f_eq_p'] / tot:6.2f} "
              f"{100 * s['f_gt_max_p_s'] / tot:11.3f} "
              f"{mean_p:6.3f} {mean_f:6.3f}")
    print("max(F-(2P-1)) tren toan census:",
          max(census_summary(cen[l])["max_f_minus_2p_minus_1"]
              for l in cen))
    return pl, cen


def table2_joint(cen):
    print("\n== 2. Phan bo chung (P,F) tai do dai 20, slack = 2P-1-F ==")
    joint = Counter()
    slack = Counter()
    for (P, S, F), n in cen[20].items():
        joint[(P, F)] += n
        slack[2 * P - 1 - F] += n
    for P in sorted({p for p, _ in joint}):
        row = sorted((F, n) for (p, F), n in joint.items() if p == P)
        print(f"P={P}: " + "  ".join(f"F={F}:{n}" for F, n in row))
    print("slack:", sorted(slack.items()))


def table3_shortest(pl):
    print("\n== 3. Tu cuc tri F=2P-1 ngan nhat (census chinh xac) ==")
    print("nhi phan <=20:", shortest_extremal(2, 20, pl))
    pl3 = pl_table(3, 12)
    print("tam phan <=12:", shortest_extremal(3, 12, pl3))
    return pl3


def table4_ternary(pl3):
    print("\n== 4. Census tam phan do dai 1..12 ==")
    cen3 = census(3, 12, pl3)
    for length in range(1, 13):
        s = census_summary(cen3[length])
        print(f"len {length:2d} total {s['total']:7d} maxP {s['max_p']:2d} "
              f"max(F-P) {s['max_f_minus_p']} extremal {s['extremal']:5d} "
              f"F=P {100 * s['f_eq_p'] / s['total']:.2f}%")


def table5_periodic():
    print("\n== 5. Tu tuan hoan nhi phan: chu ky 1..8, tien to dai 96 ==")
    for per in range(1, 9):
        rows = []
        for bits in itertools.product("01", repeat=per):
            pat = "".join(bits)
            if pat[0] != "0":
                continue
            if any(per % d == 0 and pat == pat[:d] * (per // d)
                   for d in range(1, per)):
                continue
            P, S, F = psf((pat * 30)[:96])
            rows.append((P, F, pat))
        unbounded = [r for r in rows if r[0] > 3]
        print(f"chu ky {per}: {len(rows)} mau nguyen thuy, "
              f"P>3: {len(unbounded)}, maxP {max(r[0] for r in rows)}, "
              f"vi du {sorted(unbounded, reverse=True)[:3]}")


def table6_period_six_growth():
    print("\n== 6. Tang truong theo tien to: mau chu ky sau 011010 vs mau bi chan ==")
    for pat in ("011010", "001101", "011110", "010101"):
        prof = periodic_profile(pat, 192)
        print(pat, prof)


def table7_construction_and_search():
    print("\n== 7. Xay dung cuc tri tuong minh (dau dao nguoc + duoi chu ky sau) ==")
    for p in range(5, 25):
        w = extremal_construction(p)
        P, S, F = psf(w)
        print(f"p={p:2d} len={len(w):3d} P={P} S={S} F={F} 2P-1={2 * P - 1}")
    print("leo doi doi chung (khong dung cau truc):")
    for length, target in ((30, 4), (36, 5), (52, 6)):
        print(f"  L={length} P>={target}:",
              anneal_extremal(length, target, steps=6000, seed=length,
                              restarts=2))


def table8_random():
    print("\n== 8. Tu ngau nhien dai: P, F tang tuyen tinh, F-P nho ==")
    rng = random.Random(7)
    for base in (2, 3):
        for length in (30, 60, 120, 240):
            vals = [psf(random_word(length, base, rng)) for _ in range(30)]
            print(f"base {base} L={length:3d} meanP "
                  f"{sum(v[0] for v in vals) / 30:.2f} meanF "
                  f"{sum(v[2] for v in vals) / 30:.2f} "
                  f"max(F-P) {max(v[2] - v[0] for v in vals)}")


def main():
    t0 = time.time()
    pl, cen = table1_binary_census()
    table2_joint(cen)
    pl3 = table3_shortest(pl)
    table4_ternary(pl3)
    table5_periodic()
    table6_period_six_growth()
    table7_construction_and_search()
    table8_random()
    print(f"\nTong thoi gian: {time.time() - t0:.1f} giay")


if __name__ == "__main__":
    main()
