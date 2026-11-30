# -*- coding: utf-8 -*-
"""Parse field attitude points (Ovital CSV) and prepare cross-section data.

Input  : lon,lat,alt,dip_dir_mag,dip
Output : console table, profile_data.csv, section.svg
"""
import csv, math, os, statistics, sys

HERE = os.path.dirname(os.path.abspath(__file__))
CSV_PATH = os.path.join(HERE, "data", "points_demo.csv")
OUT_DIR = os.path.join(HERE, "output")
MAG_DECL = -5.0          # 磁偏角（度）：东偏为正，西偏为负；须按测区核定
VE = 5.0                 # 垂直放大倍数
A_ID = "D01"             # 剖面 A 端（起点）点号，可改
B_ID = "D09"             # 剖面 B 端（终点）点号，可改
R = 6371008.8

os.makedirs(OUT_DIR, exist_ok=True)


def norm180(a):
    a = (a % 360 + 360) % 360
    return a - 360 if a > 180 else a


def rad(d):
    return math.radians(d)


def read_points(path):
    pts = []
    with open(path, "r", encoding="utf-8-sig", newline="") as f:
        for row in csv.reader(f):
            if not row or len(row) < 5:
                continue
            try:
                lon, lat, alt, dd, dip = (float(row[i]) for i in range(5))
            except ValueError:
                continue
            if not (70 < lon < 140 and 3 < lat < 55):
                continue
            pts.append(dict(lon=lon, lat=lat, alt=alt, dip_dir=dd, dip=dip))
    for i, p in enumerate(pts, 1):
        p["id"] = "D%02d" % i
    return pts


def to_enu(pts, lon0, lat0):
    for p in pts:
        p["x"] = rad(p["lon"] - lon0) * R * math.cos(rad(lat0))
        p["y"] = rad(p["lat"] - lat0) * R
    return pts


def bearing(dx, dy):
    return (math.degrees(math.atan2(dx, dy)) + 360) % 360


def pca_axis(pts):
    mx = statistics.fmean(p["x"] for p in pts)
    my = statistics.fmean(p["y"] for p in pts)
    cxx = sum((p["x"] - mx) ** 2 for p in pts)
    cyy = sum((p["y"] - my) ** 2 for p in pts)
    cxy = sum((p["x"] - mx) * (p["y"] - my) for p in pts)
    theta = 0.5 * math.atan2(2 * cxy, cxx - cyy)     # principal axis orientation in ENU
    ux, uy = math.cos(theta), math.sin(theta)        # unit vector along axis
    return (mx, my), (ux, uy), theta


def project(pts, A, B):
    az = bearing(B["x"] - A["x"], B["y"] - A["y"])
    L = math.hypot(B["x"] - A["x"], B["y"] - A["y"])
    ux, uy = math.sin(rad(az)), math.cos(rad(az))
    for p in pts:
        ex, ny = p["x"] - A["x"], p["y"] - A["y"]
        p["s"] = ex * ux + ny * uy
        p["off"] = -ex * uy + ny * ux
    return az, L


def attitude(p, az):
    dd_true = (p["dip_dir"] + MAG_DECL) % 360 if p["dip_dir"] is not None else None
    diff = norm180(dd_true - az)
    beta = math.degrees(math.atan(math.tan(rad(p["dip"])) * abs(math.cos(rad(diff)))))
    if abs(abs(diff) - 90) < 0.5:
        toward = "平行走向"
    else:
        toward = "B端" if abs(diff) < 90 else "A端"
    p.update(dd_true=dd_true, omega=diff, beta=beta, toward=toward)
    return p


def main():
    global CSV_PATH
    if len(sys.argv) > 1:                 # 可选：python section_prep.py 你的点位.csv
        CSV_PATH = sys.argv[1]
    pts = read_points(CSV_PATH)
    if not pts:
        raise SystemExit("未解析到有效点位")
    lon0 = statistics.fmean(p["lon"] for p in pts)
    lat0 = statistics.fmean(p["lat"] for p in pts)
    to_enu(pts, lon0, lat0)

    # sequential route stats
    print("点序路线（导线）统计：")
    cum = 0.0
    for i, p in enumerate(pts):
        if i == 0:
            p["wire_s"], p["wire_az"] = 0.0, None
        else:
            q = pts[i - 1]
            dx, dy = p["x"] - q["x"], p["y"] - q["y"]
            d = math.hypot(dx, dy)
            cum += d
            p["wire_s"], p["wire_az"] = cum, bearing(dx, dy)
        print("  %s alt=%5.1f  s_wire=%7.1f m  az_prev=%s" % (
            p["id"], p["alt"], p["wire_s"],
            "-" if p.get("wire_az") is None else "%.1f" % p["wire_az"]))

    (mx, my), (ux, uy), theta = pca_axis(pts)
    print("\nPCA 主轴方位 = %.1f deg，中心 E=%.1f N=%.1f" % (bearing(ux, uy), mx, my))

    # candidate 1: first -> last point
    A1, B1 = pts[0], pts[-1]
    az1, L1 = project(pts, A1, B1)
    offs1 = [p["off"] for p in pts]
    print("直线剖面 1（%s -> %s）：方位 %.1f deg，长度 %.1f m，垂距 %.1f ~ %.1f m" % (
        A1["id"], B1["id"], az1, L1, min(offs1), max(offs1)))

    # candidate 2: extreme points along PCA axis
    proj = sorted(pts, key=lambda p: (p["x"] - mx) * ux + (p["y"] - my) * uy)
    A2, B2 = proj[0], proj[-1]
    az2, L2 = project(pts, A2, B2)
    offs2 = [p["off"] for p in pts]
    print("直线剖面 2（PCA 端点 %s -> %s）：方位 %.1f deg，长度 %.1f m，垂距 %.1f ~ %.1f m" % (
        A2["id"], B2["id"], az2, L2, min(offs2), max(offs2)))

    # choose: explicit A_ID/B_ID wins, else the smaller max |offset|
    ids = {p["id"]: p for p in pts}
    if A_ID in ids and B_ID in ids:
        A, B = ids[A_ID], ids[B_ID]
        az, L = project(pts, A, B)
        tag = "指定 %s→%s" % (A_ID, B_ID)
    elif max(abs(o) for o in offs1) <= max(abs(o) for o in offs2):
        A, B, az, L, tag = A1, B1, az1, L1, "首末点"
    else:
        A, B, az, L, tag = A2, B2, az2, L2, "PCA端点"
    az, L = project(pts, A, B)
    for p in pts:
        attitude(p, az)

    rows = sorted(pts, key=lambda p: p["s"])
    print("\n剖面方案：A=%s B=%s（%s），方位 %.1f deg，长度 %.1f m" % (A["id"], B["id"], tag, az, L))
    print("\n%-4s %10s %9s %9s %8s %8s %8s %7s %7s %8s" % (
        "点号", "s(m)", "垂距(m)", "海拔(m)", "倾向磁", "倾向真", "倾角", "视倾角", "倾向端", "线段方位"))
    for p in rows:
        print("%-4s %10.1f %9.1f %9.1f %8.0f %8.1f %8.0f %7.1f %7s %8s" % (
            p["id"], p["s"], p["off"], p["alt"], p["dip_dir"], p["dd_true"], p["dip"], p["beta"],
            p["toward"], "-" if p.get("wire_az") is None else "%.0f" % p["wire_az"]))

    # sensitivity to declination
    for dcl in (0.0, -4.0, -5.0, -6.0):
        diffs = []
        for p in pts:
            dd = (p["dip_dir"] + dcl) % 360
            b = math.degrees(math.atan(math.tan(rad(p["dip"])) *
                                       abs(math.cos(rad(norm180(dd - az))))))
            diffs.append(b - p["beta"])
        print("磁偏角 %+.1f deg -> 视倾角相对 -5deg 的变化: %.2f ~ %.2f deg" % (
            dcl, min(diffs), max(diffs)))

    with open(os.path.join(OUT_DIR, "profile_data.csv"), "w", encoding="utf-8-sig", newline="") as f:
        w = csv.writer(f)
        w.writerow(["id", "lon", "lat", "alt_m", "dip_dir_mag", "dip_dir_true", "dip_deg",
                    "section_az_deg", "s_m", "offset_m", "apparent_dip_deg", "tilt_toward",
                    "wire_s_m", "wire_az_deg"])
        for p in rows:
            w.writerow([p["id"], "%.6f" % p["lon"], "%.6f" % p["lat"], "%.1f" % p["alt"],
                        "%.0f" % p["dip_dir"], "%.1f" % p["dd_true"], "%.0f" % p["dip"],
                        "%.2f" % az, "%.1f" % p["s"], "%.1f" % p["off"],
                        "%.2f" % p["beta"], p["toward"], "%.1f" % p["wire_s"],
                        "" if p.get("wire_az") is None else "%.1f" % p["wire_az"]])

    meta = dict(A=A["id"], B=B["id"], az=az, L=L, VE=VE, decl=MAG_DECL,
                zmin=min(p["alt"] for p in pts), zmax=max(p["alt"] for p in pts))
    print("\n剖面参数：方位 %.2f°，长度 %.1f m，高程 %.1f~%.1f m，VE=%.0f" % (
        az, L, meta["zmin"], meta["zmax"], VE))
    with open(os.path.join(OUT_DIR, "profile_meta.txt"), "w", encoding="utf-8") as f:
        for k, v in meta.items():
            f.write("%s=%s\n" % (k, v))

    # ---------------- SVG ----------------
    W = 1520
    ml, mr, mt = 110, 300, 74
    pw = W - ml - mr
    xs = [p["s"] for p in rows]
    zs = [p["alt"] for p in rows]
    s0, s1 = min(xs), max(xs)
    zmin, zmax = min(zs), max(zs)
    kx = pw / (s1 - s0)                     # px per metre, horizontal
    blen = 60.0                             # dip-bar horizontal projection, metres
    depth = max(math.tan(rad(p["beta"])) * blen for p in rows)
    z_lo = zmin - depth * 1.08 - 3
    z_hi = zmax + max(6.0, (zmax - zmin) * 0.18)
    ky = kx * VE
    ve_actual = ky / kx
    ph = (z_hi - z_lo) * ky
    H = int(mt + ph + 66 + 34 + 16 * len(rows) + 30)

    def X(s):
        return ml + (s - s0) * kx

    def Yv(z):
        return mt + ph - (z - z_lo) * ky

    parts = []
    parts.append('<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" viewBox="0 0 %d %d" font-family="Segoe UI, Microsoft YaHei, sans-serif">' % (W, H, W, H))
    parts.append('<defs><clipPath id="plot"><rect x="%d" y="%d" width="%d" height="%.1f"/></clipPath></defs>' % (ml, mt, pw, ph))
    parts.append('<rect width="%d" height="%d" fill="#ffffff"/>' % (W, H))
    parts.append('<text x="%d" y="34" font-size="19" font-weight="700" fill="#1b2430">剖面图（点位控制）</text>' % ml)
    parts.append('<text x="%d" y="56" font-size="12" fill="#5b6675">A=%s → B=%s ｜ 剖面方位 %.1f° ｜ 长度 %.0f m ｜ 垂直放大 %.1f× ｜ 磁偏角 %+.1f° ｜ 坐标按 WGS84/CGCS2000 解释</text>' % (
        ml, A["id"], B["id"], az, L, ve_actual, MAG_DECL))
    # frame
    parts.append('<rect x="%d" y="%d" width="%d" height="%d" fill="#fcfcfd" stroke="#c9d1da"/>' % (ml, mt, pw, ph))
    # grid + y axis (true elevation labels)
    for i in range(0, 9):
        z = z_lo + (z_hi - z_lo) * i / 8
        y = Yv(z)
        parts.append('<line x1="%d" y1="%.1f" x2="%d" y2="%.1f" stroke="#e6eaef"/>' % (ml, y, ml + pw, y))
        if z >= -0.5:
            parts.append('<text x="%d" y="%.1f" font-size="10.5" fill="#6b7684" text-anchor="end">%.0f</text>' % (ml - 8, y + 4, z))
    parts.append('<text x="%d" y="%d" font-size="11" fill="#6b7684" transform="rotate(-90 %d %d)" text-anchor="middle">海拔 / m（真实）</text>' % (ml - 52, mt + ph / 2, ml - 52, mt + ph / 2))
    # x axis
    step = 200 if L > 1200 else 100
    s_tick = math.ceil(s0 / step) * step
    while s_tick <= s1 + 1:
        x = X(s_tick)
        parts.append('<line x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke="#e6eaef"/>' % (x, mt, x, mt + ph))
        parts.append('<line x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke="#9aa5b1"/>' % (x, mt + ph, x, mt + ph + 5))
        parts.append('<text x="%.1f" y="%d" font-size="10.5" fill="#6b7684" text-anchor="middle">%d</text>' % (x, mt + ph + 19, s_tick))
        s_tick += step
    parts.append('<text x="%.1f" y="%d" font-size="11" fill="#6b7684" text-anchor="middle">沿剖面距离 s / m（A → B）</text>' % (ml + pw / 2, mt + ph + 40))
    parts.append('<text x="%d" y="%d" font-size="10.5" fill="#8a5a2e">A 端  %s</text>' % (ml + 8, mt + 16, A["id"]))
    parts.append('<text x="%d" y="%d" font-size="10.5" fill="#8a5a2e" text-anchor="end">%s  B 端</text>' % (ml + pw - 8, mt + 16, B["id"]))

    # terrain polygon
    pts_str = " ".join("%.1f,%.1f" % (X(p["s"]), Yv(p["alt"])) for p in rows)
    parts.append('<polygon points="%d,%.1f %s %d,%.1f" fill="#e8e2d6" stroke="none" opacity="0.85"/>' % (
        X(rows[0]["s"]), mt + ph, pts_str, X(rows[-1]["s"]), mt + ph))
    parts.append('<polyline points="%s" fill="none" stroke="#7a6647" stroke-width="2.2"/>' % pts_str)

    # attitude bars + labels
    for p in rows:
        x, y = X(p["s"]), Yv(p["alt"])
        parts.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#c2b49a" stroke-width="1" stroke-dasharray="3,3"/>' % (x, y, x, mt + ph))
        # dip symbol direction on section: +s to the right (B side)
        sign = -1 if p["toward"] == "A端" else 1
        dx = sign * blen * kx
        dy = math.tan(rad(p["beta"])) * blen * ky
        t = 1.0
        if dy > 0 and y + dy > mt + ph:
            t = min(t, (mt + ph - y) / dy)
        if dx > 0 and x + dx > ml + pw:
            t = min(t, (ml + pw - x) / dx)
        if dx < 0 and x + dx < ml:
            t = min(t, (ml - x) / dx)
        ex, ey = x + dx * t, y + dy * t
        parts.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#b23b2e" stroke-width="2"/>' % (x, y, ex, ey))
        parts.append('<circle cx="%.1f" cy="%.1f" r="3.4" fill="%s" stroke="#1b2430" stroke-width="1.2"/>' % (
            x, y, "#ffffff" if abs(p["off"]) > 300 else "#1b2430"))
        if abs(p["off"]) > 300:
            parts.append('<text x="%.1f" y="%.1f" font-size="9.5" fill="#8a5a2e" text-anchor="middle">偏线 %.0f m</text>' % (
                x, y - 26, abs(p["off"])))
        parts.append('<text x="%.1f" y="%.1f" font-size="11" font-weight="700" fill="#1b2430" text-anchor="middle">%s</text>' % (x, y - 12, p["id"]))
        if ex <= ml + 26:
            lx2, ly2 = ex + 12, ey - 4
        elif ex >= ml + pw - 26:
            lx2, ly2 = ex - 12, ey - 4
        else:
            lx2 = ex + (8 if dx >= 0 else -8)
            ly2 = ey - 8 if ey >= mt + ph - 4 else ey + 12
        parts.append('<text x="%.1f" y="%.1f" font-size="10" font-weight="600" fill="#8a3a2e" text-anchor="middle" stroke="#ffffff" stroke-width="2.5" paint-order="stroke">%d°</text>' % (
            lx2, ly2, round(p["beta"])))

    # legend / notes
    lx = ml + pw + 26
    ny0 = mt + 6
    parts.append('<text x="%d" y="%.1f" font-size="12" font-weight="700" fill="#1b2430">图例与说明</text>' % (lx, ny0))
    notes = [
        "橙褐线：地形线，仅 9 个实测高程点，",
        "点间直线内插，非 DEM 连续地形。",
        "红线：产状在剖面内的投影（视倾角）。",
        "实心点：点位投影；空心点：偏离",
        "剖面线 >300 m，投影仅供参考。",
        "",
        "垂直放大 %.1f×：图上量角 =" % ve_actual,
        "arctan(tanβ×%.1f)，须按 β 反算，" % ve_actual,
        "不能直接量图取倾角。",
        "",
        "视倾角 β = arctan(tanα·|cosω|)，",
        "ω = 剖面方位 − 倾向。",
        "磁偏角暂按 %+.1f°（须按测区核定）。" % MAG_DECL,
        "",
        "未画地层界线：缺地层分界点、岩性、",
        "断层资料；本图只表达产状投影，",
        "不能替代正式地质剖面。",
    ]
    for i, t in enumerate(notes):
        parts.append('<text x="%d" y="%.1f" font-size="10" fill="#4b5664">%s</text>' % (lx, ny0 + 24 + i * 16, t))

    # table under plot
    ty = mt + ph + 66
    parts.append('<text x="%d" y="%d" font-size="11.5" font-weight="700" fill="#1b2430">点位数据（按 s 排序）</text>' % (ml, ty))
    cols = ["点号", "s/m", "垂距/m", "海拔/m", "倾向磁", "倾向真", "倾角", "视倾角", "倾向端"]
    cw = [70, 66, 70, 66, 66, 66, 60, 66, 74]
    cx = ml
    for c, w in zip(cols, cw):
        parts.append('<text x="%d" y="%d" font-size="10" fill="#6b7684">%s</text>' % (cx, ty + 18, c))
        cx += w
    for j, p in enumerate(rows):
        cy = ty + 34 + j * 16
        if cy > H - 12:
            break
        vals = [p["id"], "%.0f" % p["s"], "%.0f" % p["off"], "%.0f" % p["alt"],
                "%.0f" % p["dip_dir"], "%.0f" % p["dd_true"], "%.0f" % p["dip"],
                "%.1f" % p["beta"], p["toward"]]
        cx = ml
        for v, w in zip(vals, cw):
            parts.append('<text x="%d" y="%d" font-size="10" fill="#2a3340">%s</text>' % (cx, cy, v))
            cx += w
    parts.append('</svg>')

    svg_path = os.path.join(OUT_DIR, "section.svg")
    with open(svg_path, "w", encoding="utf-8") as f:
        f.write("".join(parts))
    print("\n写出：%s" % svg_path)
    print("写出：%s" % os.path.join(OUT_DIR, "profile_data.csv"))


if __name__ == "__main__":
    main()
