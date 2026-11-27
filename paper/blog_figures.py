"""Draw selected paper figures as theme-following inline SVG for a blog post.

Reuses the drawing code in figures.py, recolors the output to the blog's CSS
variables so the charts follow its light/dark toggle, and writes each chart into
the post between `<!-- fig:NAME -->` and `<!-- /fig:NAME -->` markers. A marker
pair that is missing is appended at the end of the post.

Usage (from bounds/): paper/py.sh paper/blog_figures.py POST.md [NAME ...]
NAME defaults to sizes and cost.
"""
import io
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figures  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

DRAW = {
    "sizes": figures.fig_sizes,
    "cost": figures.fig_cost,
    "ladder": figures.fig_ladder,
    "lowloss": figures.fig_lowloss,
    "time": figures.fig_time,
    "share": figures.fig_share,
}

# Paper color -> blog color. Text and axes take the page's theme variables. The
# paper's dark blue is too dark on a dark page, so it moves to a mid blue.
RECOLOR = {
    figures.INK: "var(--text-primary)",
    figures.MUTED: "var(--text-muted)",
    "#e3e6ec": "var(--border)",
    "#ffffff": "var(--bg)",
    "#f4f5f8": "var(--bg-elevated)",
    figures.TIGHT: "#4a8fc7",
}

# Wording that points into the paper.
TEXT = {"; see Table 1)": ")"}

ALT = {
    "sizes": "Pixels in the largest design region each group reports, in two panels: per-pixel bounds and few-constraint bounds, with this work's bar in each",
    "cost": "Dollars per bound against the side of the square, for both methods, with projections past the sizes that ran",
    "ladder": "Per-pixel bound and best design found against the side of the square",
    "lowloss": "Bounds and designs at low loss against the side of the square",
    "time": "Solve time against pixel count, with fitted growth rates",
    "share": "Share of the bound reached by the best design, by starting point",
}


def render(name):
    captured = {}

    def save(fig, n):
        buf = io.StringIO()
        fig.savefig(buf, format="svg", transparent=True)
        plt.close(fig)
        captured[n] = buf.getvalue()

    figures.save = save
    plt.rcParams["svg.fonttype"] = "none"
    plt.rcParams["text.color"] = figures.INK
    plt.rcParams["legend.labelcolor"] = figures.INK
    plt.rcParams["svg.hashsalt"] = name
    DRAW[name]()
    svg = captured[name]
    svg = svg[svg.index("<svg"):]
    svg = re.sub(r"<metadata>.*?</metadata>", "", svg, flags=re.S)
    for old, new in TEXT.items():
        svg = svg.replace(old, new)
    for old, new in RECOLOR.items():
        svg = re.sub(re.escape(old), new, svg, flags=re.I)
    svg = re.sub(r'\swidth="[^"]*pt"\sheight="[^"]*pt"', "", svg, count=1)
    svg = svg.replace("<svg ", f'<svg role="img" aria-label="{ALT[name]}" style="width: 100%; height: auto; display: block;" ', 1)
    # A blank line ends an HTML block in Markdown.
    return "\n".join(line for line in svg.splitlines() if line.strip())


def main():
    post, names = sys.argv[1], sys.argv[2:] or ["sizes", "cost"]
    text = open(post).read()
    for name in names:
        block = f'<!-- fig:{name} -->\n<figure style="margin: 32px 0;">\n{render(name)}\n</figure>\n<!-- /fig:{name} -->'
        pat = re.compile(rf"<!-- fig:{name} -->.*?<!-- /fig:{name} -->", re.S)
        text = pat.sub(lambda _: block, text) if pat.search(text) else text.rstrip("\n") + "\n\n" + block + "\n"
        print("wrote", name)
    # Write beside the post and rename, so a failed write cannot truncate it.
    tmp = post + ".tmp"
    with open(tmp, "w") as f:
        f.write(text)
        f.flush()
        os.fsync(f.fileno())
    os.replace(tmp, post)


if __name__ == "__main__":
    main()
