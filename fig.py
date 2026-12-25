"""Figure 2: Phi_theta(12,1) and P_theta(H) at p=10^4, q=100 (clique rates infinite), from the two exact scripts."""
from fractions import Fraction

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

import certify
import limit

dots = [Fraction(1), Fraction(5, 4), Fraction(2), Fraction(20), Fraction(100)]
ts = sorted({Fraction(round(100 ** (i / 48) * 16), 16) for i in range(49)} | set(dots))
x = [float(t) for t in ts]

fig, ax = plt.subplots(figsize=(5.2, 3.0))
for br, style, label in (
    (limit.brackets(12, 1, thetas=ts), "-", "limit"),
    (certify.brackets(12, 1, 10 ** 4, 100, thetas=ts), "--", r"$p=10^4$, $q=100$"),
):
    ax.plot(x, [1000 * float(br[t][0]) for t in ts], style, color="black", lw=1.2, label=label)
    ax.plot([float(t) for t in dots], [1000 * float(br[t][0]) for t in dots], "ko", ms=3.2)
ax.set_xscale("log")
ax.set_xticks([1, 2, 5, 10, 20, 50, 100], ["1", "2", "5", "10", "20", "50", "100"])
ax.minorticks_off()
ax.set_xlabel(r"loop weight $\theta$")
ax.set_ylabel(r"$10^3$ times the probability")
ax.legend(frameon=False)
fig.tight_layout()
fig.savefig("fig_theta.pdf", metadata={"CreationDate": None})
print(len(ts), "points written")
