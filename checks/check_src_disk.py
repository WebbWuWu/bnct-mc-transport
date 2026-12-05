# -*- coding: utf-8 -*-
# ============================================================
#  check_src_disk.py  --  T2 判据 S-1：盘源抽点 sample_disk + cosⁿ 抽方向 sample_cosn_dir
#  Claude 2026-12-05 写（判据归 Claude，成品直接跑）。被测：transport3d.sample_disk(R, rng)、
#  transport3d.sample_cosn_dir(n, rng)（用户 12/5 写）。
#
#  用法：VS Code 打开本文件，Ctrl+F5（openmc (3.10.20) 环境）。不读截面库（import transport3d 会检查库在不在），约 10 秒。
#        全过最后打印「S-1 全过」。
#
#  两条路（纪律 2）：程序抽 N 次的统计量 vs 闭式解（T2 框架讲解里推的）。比的是同一个量。
#    圆盘（半径 R，均匀）：p(r) = 2r/R²，F(r) = r²/R²
#      D1 ⟨r²⟩ = R²/2                       抓：r = Rξ（⟨r²⟩ = R²/3）
#      D2 落在 r < R/2 的份额 = 1/4          抓：r = Rξ（份额 1/2）
#      D3 r²/R² 应在 [0, 1) 均匀：10 格 χ²   抓：r 的分布任何形状错
#      D4 方位角 atan2(Δy, Δx) 应在 (−π, π] 均匀：8 格 χ²   抓：少了 2π（只抽到半圈）、cos/sin 用错
#      D5（精确）每个点 r ≤ R；每次调用正好用 2 个随机数
#    cosⁿ 方向（n = 3，另用 n = 1 再判一遍：n 不是写死的）：p(μ) = (n+1)μⁿ，F(μ) = μ^(n+1)，μ = w
#      C1 ⟨w⟩ = (n+1)/(n+2)（n = 3：0.8；n = 1：2/3）     抓：指数写成 1/n、括号漏了、u 和 w 对调
#      C2 ⟨1/w⟩ = (n+1)/n（n = 3：4/3 → J/φ = 0.75）     抓：同上（流 / 通量比，T2 框架第 1 问）
#         n = 1 时不判：1/w 的方差对数发散（E[1/w²] = 2∫dμ/μ，和面通量估计的 1/|μ| 同一件事），z 没有意义
#      C3 w^(n+1) 应在 [0, 1) 均匀：10 格 χ²              抓：μ 的分布任何形状错
#      C4 ⟨u⟩ = ⟨v⟩ = 0，方位角 atan2(v, u) 8 格 χ²       抓：少 2π、u / v 只有一侧
#      C5（精确）u² + v² + w² = 1（差 < 1e-12）；w > 0；每次调用正好用 2 个随机数
#
#  门槛（12/5 写文件时、看数据之前定）：
#    均值类 |z| ≤ 4（z = (样本均值 − 闭式解) / (样本标准差 / √N)）；χ² 的 p 值 ≥ 1e-4。
#    用 4 不用 3：这里一共 14 个统计判断，全对时用 3 至少误报一个的概率约 4%；用 4 约 0.1%。
#    改坏的版本都是大错（下面自检），z 都在几十以上，门槛 3 还是 4 不影响抓不抓得到。
#
#  自检（纪律 4）：判据自己写 5 个改坏的版本（不碰你的文件），每个都必须让某条响：
#    M1 圆盘 r = Rξ        M2 圆盘 φ = πξ（少 2）
#    M3 方向 μ = (1 − ξ)^(1/n)      M4 方向 (1 − ξ)**1/(n+1)（括号漏了）      M5 方向 u 和 w 对调
#
#  盲区：只判这两个函数单独抽出来的分布；接进 run_geom 以后的顺序（能量 → 位置 → 方向）和「开关关着不多抽」
#        由回归（T1a、T1b、check_split 照样逐位）管；盘心加没加对、源在不在 z = 0 由 T2 管。
# ============================================================

import os, sys
_MY_CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _sub in ("checks", ""):
    _p = os.path.join(_MY_CODE, _sub) if _sub else _MY_CODE
    if _p not in sys.path:
        sys.path.insert(0, _p)

import math
import numpy as np

from rng import lcg
from transport3d import sample_disk, sample_cosn_dir

N = 100_000
R_TEST = 3.7          # 不取 1（纪律 5）
SEED = 20261205
Z_MAX = 4.0
P_MIN = 1e-4


def chi2_p(counts):
    """等概率分格的 χ²，返回 (χ², 自由度, p 值)。p 值用正则化不完全伽马函数（自己算，不依赖 scipy）。"""
    counts = np.asarray(counts, dtype=float)
    k = len(counts)
    e = counts.sum() / k
    x2 = float(((counts - e) ** 2 / e).sum())
    return x2, k - 1, _chi2_sf(x2, k - 1)


def _chi2_sf(x, dof):
    """P(χ²_dof ≥ x)：上不完全伽马 Q(dof/2, x/2)，级数 / 连分式（Numerical Recipes 的做法）。"""
    a, xx = dof / 2.0, x / 2.0
    if xx <= 0:
        return 1.0
    gln = math.lgamma(a)
    if xx < a + 1:
        ap, s, d = a, 1.0 / a, 1.0 / a
        for _ in range(1000):
            ap += 1
            d *= xx / ap
            s += d
            if abs(d) < abs(s) * 1e-15:
                break
        return 1.0 - s * math.exp(-xx + a * math.log(xx) - gln)
    b = xx + 1 - a
    c = 1e300
    d = 1 / b
    h = d
    for i in range(1, 1000):
        an = -i * (i - a)
        b += 2
        d = an * d + b
        d = 1e-300 if abs(d) < 1e-300 else d
        c = b + an / c
        c = 1e-300 if abs(c) < 1e-300 else c
        d = 1 / d
        h *= d * c
        if abs(d * c - 1) < 1e-15:
            break
    return math.exp(-xx + a * math.log(xx) - gln) * h


def zmean(arr, ref):
    m = float(np.mean(arr))
    se = float(np.std(arr, ddof=1)) / math.sqrt(len(arr))
    return m, (m - ref) / se


def run_disk(fn, verbose=True):
    """返回不过的条目名字列表。"""
    rng = lcg(SEED)
    dx = np.empty(N); dy = np.empty(N)
    n_bad_count = 0
    for i in range(N):
        n0 = rng.n
        a, b = fn(R_TEST, rng)
        if rng.n - n0 != 2:
            n_bad_count += 1
        dx[i], dy[i] = a, b
    r2 = (dx * dx + dy * dy) / R_TEST ** 2
    bad = []
    rows = []
    m, z = zmean(r2, 0.5)
    rows.append(("D1 ⟨r²⟩/R² = 1/2", "%.5f" % m, "z = %+.2f" % z, abs(z) <= Z_MAX))
    m, z = zmean((r2 < 0.25).astype(float), 0.25)
    rows.append(("D2 r < R/2 的份额 = 1/4", "%.5f" % m, "z = %+.2f" % z, abs(z) <= Z_MAX))
    x2, dof, p = chi2_p(np.histogram(r2, bins=10, range=(0, 1))[0])
    rows.append(("D3 r²/R² 均匀（10 格）", "χ² = %.1f / %d" % (x2, dof), "p = %.2g" % p, p >= P_MIN))
    ang = np.arctan2(dy, dx)
    x2, dof, p = chi2_p(np.histogram(ang, bins=8, range=(-math.pi, math.pi))[0])
    rows.append(("D4 方位角均匀（8 格）", "χ² = %.1f / %d" % (x2, dof), "p = %.2g" % p, p >= P_MIN))
    ok5 = bool(np.all(r2 <= 1.0 + 1e-12)) and n_bad_count == 0
    rows.append(("D5 r ≤ R、每次 2 个随机数（精确）", "max r/R = %.6f" % math.sqrt(r2.max()),
                 "用量不对 %d 次" % n_bad_count, ok5))
    for name, a, b, ok in rows:
        if verbose:
            print("  %-34s %-18s %-14s %s" % (name, a, b, "✅" if ok else "❌"))
        if not ok:
            bad.append(name.split()[0])
    return bad


def run_dir(fn, n, verbose=True):
    rng = lcg(SEED + n)
    U = np.empty(N); V = np.empty(N); W = np.empty(N)
    n_bad_count = 0
    for i in range(N):
        n0 = rng.n
        U[i], V[i], W[i] = fn(n, rng)
        if rng.n - n0 != 2:
            n_bad_count += 1
    bad = []
    rows = []
    m, z = zmean(W, (n + 1) / (n + 2))
    rows.append(("C1 ⟨w⟩ = %.4f" % ((n + 1) / (n + 2)), "%.5f" % m, "z = %+.2f" % z, abs(z) <= Z_MAX))
    if n <= 1:
        # n = 1（余弦）时 E[1/w²] = (n+1)∫μ^(n−2)dμ = 2∫dμ/μ 对数发散 → 1/w 的方差无穷，样本标准差不收敛，z 没有意义，不判。
        # （和面通量估计 1/|μ| 方差发散是同一件事；n > 1 时 E[1/w²] = (n+1)/(n−1) 有限。）
        rows.append(("C2 ⟨1/w⟩（n = 1 方差发散，不判）", "—", "", True))
    elif np.all(W > 0):
        m, z = zmean(1.0 / W, (n + 1) / n)
        rows.append(("C2 ⟨1/w⟩ = %.4f（J/φ = %.3f）" % ((n + 1) / n, n / (n + 1)), "%.5f" % m, "z = %+.2f" % z,
                     abs(z) <= Z_MAX))
    else:
        rows.append(("C2 ⟨1/w⟩", "有 w ≤ 0", "", False))
    Wc = np.clip(W, 0.0, None)
    x2, dof, p = chi2_p(np.histogram(Wc ** (n + 1), bins=10, range=(0, 1))[0])
    rows.append(("C3 w^(n+1) 均匀（10 格）", "χ² = %.1f / %d" % (x2, dof), "p = %.2g" % p, p >= P_MIN))
    mu_, zu = zmean(U, 0.0)
    mv_, zv = zmean(V, 0.0)
    x2, dof, p = chi2_p(np.histogram(np.arctan2(V, U), bins=8, range=(-math.pi, math.pi))[0])
    ok4 = abs(zu) <= Z_MAX and abs(zv) <= Z_MAX and p >= P_MIN
    rows.append(("C4 ⟨u⟩=⟨v⟩=0、方位角均匀", "z_u %+.1f z_v %+.1f" % (zu, zv), "p = %.2g" % p, ok4))
    norm = float(np.max(np.abs(U * U + V * V + W * W - 1.0)))
    ok5 = norm < 1e-12 and bool(np.all(W > 0)) and n_bad_count == 0
    rows.append(("C5 单位向量、w > 0、2 个随机数（精确）", "|u²+v²+w²−1| %.1e" % norm,
                 "用量不对 %d 次" % n_bad_count, ok5))
    for name, a, b, ok in rows:
        if verbose:
            print("  %-34s %-18s %-14s %s" % (name, a, b, "✅" if ok else "❌"))
        if not ok:
            bad.append(name.split()[0])
    return bad


# ---------------- 自检：判据自己写的改坏版本 ----------------
def m1_disk(R, rng):                      # r = Rξ
    r = R * rng.random(); ph = 2 * math.pi * rng.random()
    return r * math.cos(ph), r * math.sin(ph)


def m2_disk(R, rng):                      # φ = πξ
    r = R * math.sqrt(rng.random()); ph = math.pi * rng.random()
    return r * math.cos(ph), r * math.sin(ph)


def _dir(mu, ph):
    st = math.sqrt(max(0.0, 1 - mu * mu))
    return st * math.cos(ph), st * math.sin(ph), mu


def m3_dir(n, rng):                       # 指数 1/n
    mu = (1 - rng.random()) ** (1 / n); return _dir(mu, 2 * math.pi * rng.random())


def m4_dir(n, rng):                       # 括号漏了：(1−ξ)**1/(n+1)
    mu = (1 - rng.random()) ** 1 / (n + 1); return _dir(mu, 2 * math.pi * rng.random())


def m5_dir(n, rng):                       # u 和 w 对调
    u, v, w = _dir((1 - rng.random()) ** (1 / (n + 1)), 2 * math.pi * rng.random())
    return w, v, u


def main():
    print("=" * 72)
    print("S-1 盘源：sample_disk（R = %.1f）和 sample_cosn_dir（n = 3、n = 1），各抽 %d 次" % (R_TEST, N))
    print("门槛：均值 |z| ≤ %.0f，χ² p ≥ %.0e，精确的逐个成立" % (Z_MAX, P_MIN))
    print("=" * 72)
    print("圆盘：")
    bad_d = run_disk(sample_disk)
    print("方向 n = 3：")
    bad_3 = run_dir(sample_cosn_dir, 3)
    print("方向 n = 1（查 n 没写死）：")
    bad_1 = run_dir(sample_cosn_dir, 1)
    assert not bad_d, "S-1 圆盘不过：%s" % bad_d
    assert not bad_3, "S-1 方向 n = 3 不过：%s" % bad_3
    assert not bad_1, "S-1 方向 n = 1 不过：%s" % bad_1

    print("\n自检：改坏的版本必须响")
    res = []
    for name, fn in (("M1 圆盘 r = Rξ", m1_disk), ("M2 圆盘 φ = πξ", m2_disk)):
        b = run_disk(fn, verbose=False)
        res.append((name, bool(b), b))
    for name, fn in (("M3 方向 指数 1/n", m3_dir), ("M4 方向 括号漏了", m4_dir), ("M5 方向 u、w 对调", m5_dir)):
        b = run_dir(fn, 3, verbose=False)
        res.append((name, bool(b), b))
    for name, ok, b in res:
        print("  %s  %-20s 响的：%s" % ("✅ 响了" if ok else "❌ 没响", name, "、".join(b) if b else "—"))
    assert all(r[1] for r in res), "自检有没响的"
    print("自检 %d 个全响\n\nS-1 全过" % len(res))


if __name__ == "__main__":
    main()
