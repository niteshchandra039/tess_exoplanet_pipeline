import numpy as np

f = np.load("periodogram_data.npz")
x = f["tls_periods_p0"]
y = f["tls_power_p0"]
best = float(f["period_p0"])
sde = float(f["sde_p0"])
w, h = 1000, 620
L, R, T, B = 90, 35, 55, 75
xmin, xmax = float(x.min()), float(x.max())
ymin, ymax = float(y.min()), float(y.max())
px = lambda v: L + (v - xmin) / (xmax - xmin) * (w - L - R)
py = lambda v: h - B - (v - ymin) / (ymax - ymin) * (h - T - B)
pts = " ".join(f"{px(a):.2f},{py(b):.2f}" for a, b in zip(x, y))
xb = px(best)
yb = py(float(y[np.argmin(abs(x - best))]))
xt = [xmin, (xmin + xmax) / 2, xmax]
yt = [ymin, (ymin + ymax) / 2, ymax]
sx = "".join(f'<line x1="{px(v):.2f}" y1="{h-B}" x2="{px(v):.2f}" y2="{h-B+8}" stroke="#334155"/><text x="{px(v):.2f}" y="{h-B+30}" text-anchor="middle">{v:.3f}</text>' for v in xt)
sy = "".join(f'<line x1="{L-8}" y1="{py(v):.2f}" x2="{L}" y2="{py(v):.2f}" stroke="#334155"/><text x="{L-14}" y="{py(v)+5:.2f}" text-anchor="end">{v:.2f}</text>' for v in yt)
svg = f'''<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">
<rect width="100%" height="100%" fill="white"/>
<text x="{w/2}" y="28" text-anchor="middle" font-family="Arial,sans-serif" font-size="20" font-weight="bold">TIC 381979901 — Transit Least Squares Periodogram</text>
<line x1="{L}" y1="{T}" x2="{L}" y2="{h-B}" stroke="#334155"/><line x1="{L}" y1="{h-B}" x2="{w-R}" y2="{h-B}" stroke="#334155"/>{sx}{sy}
<polyline points="{pts}" fill="none" stroke="#2563eb" stroke-width="2.5"/>
<line x1="{xb:.2f}" y1="{T}" x2="{xb:.2f}" y2="{h-B}" stroke="#dc2626" stroke-dasharray="7,5"/><circle cx="{xb:.2f}" cy="{yb:.2f}" r="6" fill="#dc2626"/>
<text x="{xb+12:.2f}" y="{yb-12:.2f}" font-family="Arial,sans-serif" font-size="14" fill="#7f1d1d">Best period = {best:.7f} d; SDE = {sde:.4f}</text>
<text x="{(L+w-R)/2}" y="{h-18}" text-anchor="middle" font-family="Arial,sans-serif" font-size="16">Trial period (days)</text>
<text x="22" y="{(T+h-B)/2}" transform="rotate(-90 22 {(T+h-B)/2})" text-anchor="middle" font-family="Arial,sans-serif" font-size="16">TLS power</text>
</svg>'''
open("periodogram_TIC_381979901.svg", "w").write(svg)
print("saved periodogram_TIC_381979901.svg")
