#!/usr/bin/env python3
"""Build presentation/results_table.tex (Beamer frames) from points/out/summary.csv."""
import csv
import os

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
rows = list(csv.DictReader(open(os.path.join(REPO, "points", "out", "summary.csv"))))


def f(x, fmt):
    return format(float(x), fmt)


inp = [r"\begin{frame}{Benchmarks: inputs}",
       r"\small Common: $\tan\beta=1$, $c_{\beta-\alpha}=0$, $s_\theta=0.35$, "
       r"$\lambda_3=\lambda_{P1}=\lambda_{P2}=\lambda_a=3$, $m_\chi=100$, $y_\chi=0.267$ ($g_\chi=y_\chi c_\theta=0.25$), $C_5=1$, $\Lambda_5=10$ TeV.",
       r"\begin{center}\begin{tabular}{lrrrrrr}\toprule",
       r"Point & $M_a$ & $M_A{=}M_H{=}M_{H^\pm}$ & $c_s^2$ & $\kappa$ & $Z_a$ & $\xi$ [GeV$^{-2}$]\\\midrule"]
for i, r in enumerate(rows, 1):
    inp.append(f"P{i} & {f(r['ma'], '.0f')} & {f(r['mA'], '.0f')} & {f(r['cs2'], 'g')} & "
               f"{f(r['kappa'], 'g')} & {f(r['Za'], 'g')} & {f(r['xi'], '.2e')}\\\\")
inp += [r"\bottomrule\end{tabular}\end{center}", r"\end{frame}"]

out = [r"\begin{frame}{Benchmarks: SPheno output + $\phi\phi$ channel}",
       r"\begin{center}\small\begin{tabular}{lrrrrrr}\toprule",
       r"Point & $\Gamma_a$ [GeV] & $\Gamma_a/M_a$ & BR$(t\bar t)$ & BR$(\chi\bar\chi)$ & \tocheck{BR$(\phi\phi)$} & $S$ \\\midrule"]
for i, r in enumerate(rows, 1):
    out.append(f"P{i} & {f(r['Gtot_Ah2'], '.3g')} & {float(r['Gtot_Ah2']) / float(r['m_Ah2']):.2e} & "
               f"{f(r['BRtt_Ah2'], '.3f')} & {f(r['BRchichi_Ah2'], '.3f')} & {f(r['BRinvDE_Ah2'], '.1e')} & "
               f"{f(r['S'], '.1e')}\\\\")
out += [r"\bottomrule\end{tabular}\end{center}",
        r"\footnotesize All points pass perturbative unitarity (eq.~17) and boundedness from below (eq.~18) of 2212.14788. "
        r"$|T|,|U|\lesssim10^{-4}$ (degenerate spectrum $M_A=M_H=M_{H^\pm}$)."
        r" \tocheck{Red: uses $\Gamma_{\phi\phi}=\xi m^3/(128\pi)$, $4\times$ the paper draft (to confirm).}",
        r"\end{frame}"]

with open(os.path.join(REPO, "presentation", "results_table.tex"), "w") as fh:
    fh.write("\n".join(inp + [""] + out) + "\n")
print("wrote presentation/results_table.tex")
