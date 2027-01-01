"""Write fig-spectrum.tex for the family of the last section.

The picture shows the Fourier coefficients of Theta at the vertical
frequencies l = h q of the two columns h = 16, 17, against l / (H J)
with H = J = 16.  Run:  python make_figure.py ; pdflatex fig-spectrum.tex
Standard library only.
"""

H, J = 16, 16
COLUMNS = (16, 17)
VMAX = 2          # half width of the horizontal axis
XS, YS = 3.3, 2.9  # centimetres per unit


def riesz(limit):
    """Frequencies of the Riesz product up to limit, with coefficients."""
    out = {0: 1.0}
    power = 1
    while power // 2 <= limit:
        step = {}
        for lam, val in out.items():
            for eps in (-1, 0, 1):
                step[lam + eps * power] = val * (0.5 if eps else 1.0)
        out = step
        power *= 4
    return {k: v for k, v in out.items() if abs(k) <= limit}


def gamma_hat(q):
    """Coefficient of Gamma = sum_k k^-2 e(2^k t) K_{2^k}(t)."""
    total = 0.0
    for k in range(1, 40):
        m = 2 ** k
        total += max(0.0, 1.0 - abs(q - m) / m) / k ** 2
    return total


def theta_hat(q, omega):
    if q == 0:
        return 0.0
    return gamma_hat(q) + omega.get(q, 0.0)


def main():
    qmax = VMAX * H * J // min(COLUMNS)
    omega = riesz(qmax)
    n = 2  # 4^n = 16 lies in {J, 2J}
    lo = (H + 1) * (4 ** n - 1) / 3 / (H * J)
    hi = H * (2 * 4 ** n + 1) / 3 / (H * J)
    lines = [r"\documentclass[border=2pt]{standalone}",
             r"\usepackage{tikz}",
             r"\begin{document}",
             r"\begin{tikzpicture}[x=%.2fcm,y=%.2fcm,font=\footnotesize]" % (XS, YS),
             r"\fill[black!15] (%.5f,0) rectangle (%.5f,1.15);" % (-hi, -lo),
             r"\node[above] at (%.5f,1.15) {$I$};" % (-(lo + hi) / 2),
             r"\draw (-%.2f,0) -- (%.2f,0);" % (VMAX + 0.06, VMAX + 0.06),
             r"\draw (-%.2f,0) -- (-%.2f,1.2);" % (VMAX + 0.06, VMAX + 0.06)]
    for tick in (-2, -1, 0, 1, 2):
        lines.append(r"\draw (%d,0) -- (%d,-0.03) node[below] {$%d$};" % (tick, tick, tick))
    for tick, label in ((0.5, "0.5"), (1.0, "1")):
        lines.append(r"\draw (-%.2f,%.2f) -- (-%.3f,%.2f) node[left] {$%s$};"
                     % (VMAX + 0.06, tick, VMAX + 0.085, tick, label))
    lines.append(r"\node[below] at (0,-0.17) {$l/(HJ)$};")
    for h, style, mark in ((COLUMNS[1], "black!45", "rect"),
                           (COLUMNS[0], "black", "circle")):
        q = -(VMAX * H * J // h)
        while q <= VMAX * H * J // h:
            val = theta_hat(q, omega)
            if val > 0:
                x = h * q / (H * J)
                lines.append(r"\draw[%s,line width=%spt] (%.5f,0) -- (%.5f,%.5f);"
                             % (style, "0.4" if mark == "circle" else "0.9", x, x, val))
                if mark == "circle":
                    lines.append(r"\fill[%s] (%.5f,%.5f) circle[radius=1.5pt];" % (style, x, val))
                else:
                    lines.append(r"\draw[%s,line width=0.5pt] (%.5f,%.5f) +(-2pt,-2pt) rectangle +(2pt,2pt);"
                                 % (style, x, val))
            q += 1
    lines += [r"\fill[black] (0.85,1.08) circle[radius=1.5pt];",
              r"\node[right] at (0.88,1.08) {$h=16$};",
              r"\draw[black!45,line width=0.5pt] (1.45,1.08) +(-2pt,-2pt) rectangle +(2pt,2pt);",
              r"\node[right] at (1.48,1.08) {$h=17$};",
              r"\end{tikzpicture}",
              r"\end{document}", ""]
    with open("fig-spectrum.tex", "w", encoding="ascii", newline="\n") as fh:
        fh.write("\n".join(lines))
    print("interval", -hi, -lo)


if __name__ == "__main__":
    main()
