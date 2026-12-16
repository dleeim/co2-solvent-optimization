"""Generate the README rank matrix from the replay results using only the standard library."""

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parent
LABELS = {
    "balanced": "Equal weights",
    "red_only": "RED only",
    "cp_only": "Heat capacity only",
    "density_only": "Density only",
    "red_cp": "RED + heat capacity",
    "cp_density": "Heat capacity + density",
}


def read(name):
    with (ROOT / name).open(newline="") as source:
        return list(csv.DictReader(source))


def render():
    ranks = {int(r["balanced_rank"]): r for r in read("results/replay-ranks.csv")}
    designs = sorted({int(r["balanced_rank"]) for r in read("results/replay-winners.csv")})
    weights = read("data/weights.csv")
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1100 536" width="1100" height="536" role="img" aria-labelledby="title desc">',
        '<title id="title">Solvent rankings under six objective weightings</title>',
        '<desc id="desc">Columns identify designs by equal-weight rank. A highlighted cell indicates first place among all feasible designs.</desc>',
        '<rect width="1100" height="536" rx="16" fill="#102333"/>',
        '<g font-family="Arial, Helvetica, sans-serif">',
    ]

    def label(x, y, value, size=18, colour="#c3d2de", bold=False, anchor="start"):
        svg.append(
            f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" font-weight="{700 if bold else 400}" fill="{colour}">{value}</text>'
        )

    label(38, 42, "CAMD    /    WEIGHT SENSITIVITY", 15, "#77e1cd", True)
    label(38, 85, "Six weighting schemes, four distinct winners", 32, "white", True)
    label(
        38,
        124,
        f"Each cell shows the rank among {len(ranks):,} feasible designs. The column labels use the equal-weight ranking.",
        19,
    )
    label(38, 178, "Objective", 18, "white", True)
    label(370, 178, "Weights", 18, "white", True, "middle")
    for j, design in enumerate(designs):
        label(542 + j * 149, 178, f"Design #{design}", 18, "white", True, "middle")
    for i, weight in enumerate(weights):
        y = 192 + 46 * i
        case = weight["scenario"]
        label(38, y + 28, LABELS[case], 19, "#e4edf6")
        signed = ", ".join(weight[k].replace("-", "−") for k in ("red", "cp", "rho"))
        label(370, y + 28, f"({signed})", 18, anchor="middle")
        for j, design in enumerate(designs):
            rank = int(ranks[design]["balanced_rank" if case == "balanced" else case])
            x = 542 + j * 149
            bg, fg = ("#77e1cd", "#092434") if rank == 1 else ("#203a50", "#f2f7fc")
            svg.append(f'<rect x="{x - 70}" y="{y}" width="140" height="40" rx="6" fill="{bg}"/>')
            label(x, y + 28, rank, 21, fg, rank == 1, "middle")
    label(
        38,
        506,
        "Weights in order of RED, heat capacity and molar density. Negative weight rewards higher density.",
        17,
    )
    svg.append("</g></svg>")
    return "\n".join(svg) + "\n"


if __name__ == "__main__":
    (ROOT / "docs/rankings.svg").write_text(render(), encoding="utf-8")
